"""HDF5 backend for vtkhdf_tools.py.

Neko writes temporal VTKHDF output as a main file ``<stem>.vtkhdf`` (mesh
and step metadata) whose PointData are virtual datasets (VDS) over one HDF5
file per output step, ``<stem>.data/<step>.h5``. This module reads such
files with bounded memory and writes derived files without ever modifying
the originals:

- inputs and per-step source files are only opened through open_input(),
  read-only, one source file at a time;
- an input PointData VDS is never sized, sliced or read: its shape, len(),
  ndim and repr() make HDF5 open every per-step file. Only its dtype,
  is_virtual and creation property list are used, and step data is read
  from the source file directly;
- bulk data is only read through copy_rows() and same_rows(), whose
  buffers total at most BLOCK_BYTES, or copied whole by shutil.copy2
  where a merge cannot hard link a per-step file; metadata reads are
  O(NSteps + number of parts);
- a split chunk copies only the mesh: its point data are virtual datasets
  referencing the original per-step files, so it moves no field data;
- a merged file gets a per-step directory of its own, laid out as Neko
  writes one, whose files are hard links to the originals (copies only
  where the file system refuses a link) and are never opened for writing.
"""

import contextlib
import errno
import math
import os
import re
import secrets
import shutil
import stat
from collections.abc import Callable, Iterator
from dataclasses import dataclass, replace
from fractions import Fraction
from pathlib import Path

import h5py
import numpy as np
from h5py import h5a, h5d, h5p, h5s

BLOCK_BYTES = 64 * 1024**2
"""Largest buffer used for any bulk copy."""

TIME_EPS = 1e-9
"""Relative tolerance used to compare times."""

MESH_DATASETS = ("Points", "Connectivity", "Offsets", "Types")
COUNT_DATASETS = ("NumberOfPoints", "NumberOfCells", "NumberOfConnectivityIds")
STEP_OFFSETS = ("PartOffsets", "PointOffsets", "CellOffsets",
                "ConnectivityIdOffsets")
SIZE_UNITS = "KMGT"
SIZE_PATTERN = re.compile(
    r"\s*(\d+(?:\.\d*)?|\.\d+)\s*(?:([KMGT])(i?)B?|(B))?\s*", re.IGNORECASE)
CHUNK_OVERHEAD = 1024**2
"""Fixed allowance for a chunk's HDF5 metadata in size estimates."""
MAPPING_OVERHEAD = 256
"""Allowance per step and field for a VDS mapping (about 90 B)."""
RESTART_NAME = re.compile(r"(.+)_([0-9]+)\.vtkhdf")
"""Neko's name for the output of a run (re)started at global step N."""
STEP_FILE = re.compile(r"[0-9]+\.h5")
"""Name of a per-step file in a <name>.data directory."""

StepSources = tuple[int, list[Path], int]
"""(step, distinct source files, their total bytes)."""


class VtkhdfError(Exception):
    """A file or request the tool cannot handle; the message says why."""


@dataclass(frozen=True)
class FieldInfo:
    """One PointData array of an input file.

    kind is "printf" (one %b mapping, as Neko writes), "explicit" (one
    mapping per step) or "inline" (a regular dataset in the main file).
    names holds the stored VDS source file name(s): one for printf, one per
    step for explicit, none for inline. dset is the source dataset name, or
    for inline the dataset's path in the main file.
    """
    name: str
    dtype: np.dtype
    row_shape: tuple[int, ...]
    kind: str
    names: tuple[str, ...]
    dset: str


@dataclass(frozen=True)
class Chunk:
    """One planned split chunk.

    files are the per-step files it references, relative to the input's
    directory, in step order; source_bytes is their total size and
    estimate the planned footprint (chunk file plus files).
    """
    steps: range
    path: Path
    manifest: Path
    files: tuple[str, ...]
    source_bytes: int
    estimate: int


@dataclass
class FileInfo:
    """Validated metadata of an input file.

    A non-temporal file has n_steps == 1 and times None. part_counts maps
    each NumberOf* dataset name to its P per-part entries. derived_from
    holds the files named by a chunk's or extract's source_file attribute
    or a merged file's source_files, resolved next to it.
    """
    path: Path
    vtk_type: str
    version: tuple[int, ...]
    temporal: bool
    n_steps: int
    times: np.ndarray | None
    n_parts: int
    n_points: int
    n_cells: int
    n_conn: int
    part_counts: dict[str, np.ndarray]
    fields: list[FieldInfo]
    warnings: list[str]
    derived_from: tuple[Path, ...] = ()


@dataclass(frozen=True)
class Protected:
    """Originals an output must never replace: files (real paths and
    (st_dev, st_ino) identities) and directories of per-step files."""
    files: frozenset[str]
    file_ids: frozenset[tuple[int, int]]
    dirs: frozenset[str]
    dir_ids: frozenset[tuple[int, int]]


# --------------------------------------------------------------------------
# Reading and validating


def stat_problem(path: Path) -> str | None:
    """Why path is not a readable regular file, or None if it is."""
    try:
        st = os.stat(path)
    except OSError as err:
        return ("no such file"
                if err.errno == errno.ENOENT else err.strerror or str(err))
    if not stat.S_ISREG(st.st_mode):
        return "not a regular file"
    if not os.access(path, os.R_OK):
        return os.strerror(errno.EACCES)
    return None


def open_input(path: Path) -> h5py.File:
    """Open an input or per-step source file; the only way either is
    opened."""
    problem = stat_problem(path)
    if problem:
        raise VtkhdfError(f"{path}: {problem}")
    try:
        return h5py.File(path, "r", locking="best-effort")
    except OSError as err:
        raise VtkhdfError(f"{path}: cannot open as HDF5: {err}") from None


def inspect(f: h5py.File, path: Path) -> FileInfo:
    """Read and validate the metadata of an open input file."""
    root = f.get("VTKHDF")
    if not isinstance(root, h5py.Group):
        raise VtkhdfError(f"{path}: no /VTKHDF group, not a VTKHDF file")
    vtk_type = attr_text(root, "Type")
    if vtk_type != "UnstructuredGrid":
        raise VtkhdfError(f"{path}: VTKHDF type {vtk_type!r} is not "
                          "supported, only UnstructuredGrid")
    version = np.ravel(root.attrs.get("Version", np.array([], np.int32)))
    if version.dtype.kind not in "iu":
        raise VtkhdfError(f"{path}: /VTKHDF Version is {version.tolist()}, "
                          "expected integers")
    version = tuple(int(v) for v in version)
    warnings: list[str] = []

    steps = root.get("Steps")
    temporal = steps is not None
    if temporal:
        group(root, "Steps", path)
        n_steps = int(scalar_attr(steps, "NSteps", path))
        if n_steps < 1:
            raise VtkhdfError(f"{path}: Steps/NSteps is {n_steps}")
        times = head(steps, "Values", n_steps, path).astype(np.float64)
        bad = np.flatnonzero(~np.isfinite(times))
        if len(bad):
            many = "s" if len(bad) > 1 else ""
            warnings.append(f"{path}: non-finite time{many} at step{many} "
                            f"{list_steps(bad)}; --time ignores them")
        parts = head(steps, "NumberOfParts", n_steps, path)
        if np.any(parts != parts[0]):
            raise VtkhdfError(f"{path}: NumberOfParts changes between "
                              "steps: time-varying mesh/partitioning not "
                              "supported")
        n_parts = int(parts[0])
        for name in STEP_OFFSETS:
            if np.any(head(steps, name, n_steps, path) != 0):
                raise VtkhdfError(f"{path}: Steps/{name} is non-zero: "
                                  "time-varying mesh/partitioning not "
                                  "supported")
    else:
        n_steps, times = 1, None
        n_parts = dataset(root, "NumberOfPoints", path).shape[0]
    if n_parts < 1:
        raise VtkhdfError(f"{path}: the file has {n_parts} parts")

    part_counts = {
        name: head(root, name, n_parts, path)
        for name in COUNT_DATASETS
    }
    n_points, n_cells, n_conn = (int(part_counts[name].sum())
                                 for name in COUNT_DATASETS)
    expect_shape(root, "Points", (n_points, 3), path)
    expect_shape(root, "Types", (n_cells, ), path)
    expect_shape(root, "Offsets", (n_cells + n_parts, ), path)
    expect_shape(root, "Connectivity", (n_conn, ), path)

    cell_data = root.get("CellData")
    if isinstance(cell_data, h5py.Group) and len(cell_data):
        raise VtkhdfError(f"{path}: CellData is not supported")
    field_data = root.get("FieldData")
    if isinstance(field_data, h5py.Group):
        extra = sorted(set(field_data) - {"Time"})
        if extra:
            warnings.append(f"{path}: input FieldData is ignored: " +
                            ", ".join(extra))

    fields = []
    point_data = root.get("PointData")
    if point_data is not None:
        group(root, "PointData", path)
        offsets = None
        if temporal and "PointDataOffsets" in steps:
            offsets = group(steps, "PointDataOffsets", path)
        for name in point_data:
            fields.append(
                inspect_field(point_data, name, offsets, n_steps, n_points,
                              temporal, path))
    if (os.environ.get("HDF5_VDS_PREFIX")
            and any(fld.kind != "inline" for fld in fields)):
        warnings.append("HDF5_VDS_PREFIX is set: HDF5 and VTK resolve "
                        "relative VDS sources against it first, this tool "
                        "against the input's directory")

    origins = [f.attrs.get("source_file")]
    many = f.attrs.get("source_files")
    if isinstance(many, np.ndarray) and many.ndim == 1:
        origins.extend(many.tolist())
    derived_from = tuple(
        path.parent / os.fsdecode(origin) for origin in origins
        if isinstance(origin, (bytes, str)) and origin)
    return FileInfo(path, vtk_type, version, temporal, n_steps, times, n_parts,
                    n_points, n_cells, n_conn, part_counts, fields, warnings,
                    derived_from)


def inspect_field(point_data: h5py.Group, name: str,
                  offsets: h5py.Group | None, n_steps: int, n_points: int,
                  temporal: bool, path: Path) -> FieldInfo:
    """Validate one PointData array and classify its storage."""
    ds = point_data[name]
    where = f"{path}: PointData/{name}"
    if not isinstance(ds, h5py.Dataset):
        raise VtkhdfError(f"{where} is not a dataset")
    if temporal:
        if offsets is None:
            raise VtkhdfError(f"{path}: Steps/PointDataOffsets is missing")
        got = head(offsets, name, n_steps, path)
        if not np.array_equal(got, np.arange(n_steps) * n_points):
            raise VtkhdfError(f"{path}: Steps/PointDataOffsets/{name} is "
                              "not step * NumberOfPoints: time-varying "
                              "mesh/partitioning not supported")

    if not ds.is_virtual:
        shape = ds.shape
        rows = n_steps * n_points
        if not shape or shape[0] < rows or (not temporal and shape[0] != rows):
            raise VtkhdfError(f"{where} has shape {shape}, expected "
                              f"{rows} rows")
        return FieldInfo(name, ds.dtype, shape[1:], "inline", (), ds.name)
    if not temporal:
        raise VtkhdfError(f"{where} is virtual in a non-temporal file: "
                          "not supported")

    dcpl = ds.id.get_create_plist()
    count = dcpl.get_virtual_count()
    if count == 0:
        raise VtkhdfError(f"{where} is a VDS without mappings")
    try:
        names = tuple(dcpl.get_virtual_filename(i) for i in range(count))
        dsets = {dcpl.get_virtual_dsetname(i) for i in range(count)}
    except UnicodeDecodeError:
        raise VtkhdfError(f"{where}: a VDS source name is not valid UTF-8: "
                          "not supported") from None
    row_shape = tuple(dcpl.get_virtual_vspace(0).shape[1:])
    for stored in names:
        check_vds_name(stored, where)
    if len(dsets) != 1 or "%" in next(iter(dsets)):
        raise VtkhdfError(f"{where}: VDS source dataset names "
                          f"{sorted(dsets)} not supported")
    if any(
            dcpl.get_virtual_srcspace(i).get_select_type() != h5s.SEL_ALL
            for i in range(count)):
        raise VtkhdfError(f"{where}: VDS source selection is not ALL: "
                          "not supported")

    if count == 1 and "%b" in names[0]:
        if not is_printf_mapping(dcpl.get_virtual_vspace(0), n_points,
                                 row_shape):
            raise VtkhdfError(f"{where}: printf VDS mapping is not "
                              "N rows per step: not supported")
        kind = "printf"
    elif count == n_steps and not any("%b" in n for n in names):
        for i in range(count):
            if not is_step_rows(dcpl.get_virtual_vspace(i), i, n_points,
                                row_shape):
                raise VtkhdfError(f"{where}: VDS mapping {i} does not "
                                  f"cover exactly the rows of step {i}: "
                                  "not supported")
        kind = "explicit"
    else:
        raise VtkhdfError(f"{where}: VDS with {count} mappings for "
                          f"{n_steps} steps is not supported")
    return FieldInfo(name, ds.dtype, row_shape, kind, names, dsets.pop())


def check_vds_name(name: str, where: str) -> None:
    """Refuse a VDS source name with a '%' other than '%b'.

    HDF5 printf-parses every VDS source name, so any other '%' would be
    interpreted differently by HDF5 and by this tool.
    """
    if re.search(r"%(?!b)", name):
        raise VtkhdfError(f"{where}: VDS source name {name!r} contains a "
                          "'%' other than %b: not supported")


def is_printf_mapping(vspace: h5s.SpaceID, n_points: int,
                      row_shape: tuple[int, ...]) -> bool:
    """True for Neko's mapping: blocks of N rows from row 0, unlimited."""
    if (vspace.get_select_type() != h5s.SEL_HYPERSLABS
            or not vspace.is_regular_hyperslab()):
        return False
    start, stride, count, block = vspace.get_regular_hyperslab()
    return (all(s == 0 for s in start) and stride[0] == block[0] == n_points
            and count[0] == h5s.UNLIMITED and all(c == 1 for c in count[1:])
            and tuple(block[1:]) == row_shape)


def is_step_rows(vspace: h5s.SpaceID, step: int, n_points: int,
                 row_shape: tuple[int, ...]) -> bool:
    """True if the selection is exactly rows [step*N, (step+1)*N)."""
    if vspace.get_select_npoints() != n_points * math.prod(row_shape):
        return False
    low, high = vspace.get_select_bounds()
    return (tuple(vspace.shape[1:]) == row_shape
            and low == (step * n_points, ) + (0, ) * len(row_shape) and high
            == ((step + 1) * n_points - 1, ) + tuple(r - 1 for r in row_shape))


def attr_text(obj: h5py.HLObject, name: str) -> str:
    """A string attribute as text, fixed- or variable-length."""
    value = obj.attrs.get(name)
    if isinstance(value, np.ndarray) and value.size == 1:
        value = value.reshape(-1)[0]
    if isinstance(value, bytes):
        value = value.decode("ascii", "replace")
    return "" if value is None else str(value).rstrip("\0")


def scalar_attr(obj: h5py.HLObject, name: str, path: Path):
    """A one-element integer attribute as a numpy scalar."""
    if name not in obj.attrs:
        raise VtkhdfError(f"{path}: attribute {obj.name}/{name} missing")
    value = np.asarray(obj.attrs[name])
    if value.size != 1 or value.dtype.kind not in "iu":
        raise VtkhdfError(f"{path}: attribute {obj.name}/{name} is "
                          f"{value.tolist()}, expected one integer")
    return value.reshape(-1)[0]


def group(parent: h5py.Group, name: str, path: Path) -> h5py.Group:
    """A member that must be a group."""
    obj = parent.get(name)
    if not isinstance(obj, h5py.Group):
        raise VtkhdfError(f"{path}: {parent.name.rstrip('/')}/{name} is not "
                          "a group")
    return obj


def list_steps(steps, limit: int = 8) -> str:
    """Step indices for a message, shortened after limit of them."""
    shown = ", ".join(str(int(s)) for s in steps[:limit])
    return shown + (f" (+{len(steps) - limit} more)"
                    if len(steps) > limit else "")


def dataset(group: h5py.Group, name: str, path: Path) -> h5py.Dataset:
    """A required dataset of group."""
    ds = group.get(name)
    if not isinstance(ds, h5py.Dataset):
        raise VtkhdfError(f"{path}: dataset {group.name}/{name} missing")
    return ds


def head(group: h5py.Group, name: str, n: int, path: Path) -> np.ndarray:
    """The first n entries of a required 1-D metadata dataset."""
    ds = dataset(group, name, path)
    if len(ds.shape) != 1 or ds.shape[0] < n:
        raise VtkhdfError(f"{path}: {ds.name} has shape {ds.shape}, "
                          f"expected at least {n} entries")
    if ds.dtype.kind not in "iuf":
        raise VtkhdfError(f"{path}: {ds.name} has dtype {ds.dtype}, "
                          "expected numbers")
    return ds[:n]


def expect_shape(group: h5py.Group, name: str, shape: tuple[int, ...],
                 path: Path) -> None:
    """Require a dataset of exactly the given shape."""
    ds = dataset(group, name, path)
    if ds.shape != shape:
        raise VtkhdfError(f"{path}: {ds.name} has shape {ds.shape}, "
                          f"expected {shape}")


def cell_types(f: h5py.File) -> list[int]:
    """The distinct VTK cell types, read in bounded blocks."""
    ds = f["VTKHDF/Types"]
    found: set[int] = set()
    block = max(1, BLOCK_BYTES // ds.dtype.itemsize)
    for row0 in range(0, ds.shape[0], block):
        found.update(np.unique(ds[row0:row0 + block]).tolist())
    return sorted(found)


# --------------------------------------------------------------------------
# Locating step data


def step_source(info: FileInfo, field: FieldInfo,
                step: int) -> tuple[Path, str, int]:
    """Where the rows of one step live: (file, dataset, first row).

    VDS source names are resolved like HDF5 does without HDF5_VDS_PREFIX:
    absolute as stored, relative against the input file's directory.
    """
    if field.kind == "inline":
        return info.path, field.dset, step * info.n_points
    name = field.names[0] if field.kind == "printf" else field.names[step]
    source = Path(name.replace("%b", str(step)))
    if not source.is_absolute():
        source = info.path.parent / source
    return source, field.dset, 0


def step_files(info: FileInfo, step: int) -> list[Path]:
    """The distinct per-step source files of one step."""
    files = dict.fromkeys(
        step_source(info, fld, step)[0] for fld in info.fields
        if fld.kind != "inline")
    return list(files)


def stat_sources(
        info: FileInfo) -> tuple[dict[Path, int], list[tuple[int, Path, str]]]:
    """Sizes of the present per-step files, and (step, file, reason) for
    each one that is missing or unreadable. Uses stat only; no source file
    is opened."""
    sizes: dict[Path, int] = {}
    problems = []
    for step in range(info.n_steps):
        for source in step_files(info, step):
            if source in sizes:
                continue
            problem = stat_problem(source)
            if problem:
                problems.append((step, source, problem))
            else:
                sizes[source] = source.stat().st_size
    return sizes, problems


def check_sources(info: FileInfo,
                  steps: range | list[int]) -> list[StepSources]:
    """Validate the source data of each step.

    Each referenced file is opened read-only, one at a time, and every
    field's dataset in it must have exactly the step's N rows of the right
    row shape: a VDS mapping selects the whole source, and HDF5 refuses to
    read a mapping whose source has a different size. HDF5 would read a
    missing source silently as fill values, so this runs before anything
    is written.
    """
    result = []
    for step in steps:
        by_file: dict[Path, list[tuple[FieldInfo, str]]] = {}
        for fld in info.fields:
            if fld.kind != "inline":
                source, dset, _ = step_source(info, fld, step)
                by_file.setdefault(source, []).append((fld, dset))
        nbytes = 0
        for source, items in by_file.items():
            problem = stat_problem(source)
            if problem == "no such file":
                raise VtkhdfError(f"step {step}: per-step file {source} "
                                  "is missing")
            if problem:
                raise VtkhdfError(f"step {step}: per-step file {source}: "
                                  f"{problem}")
            with open_input(source) as src:
                for fld, dset in items:
                    ds = src.get(dset)
                    want = (info.n_points, ) + fld.row_shape
                    if not isinstance(ds, h5py.Dataset):
                        raise VtkhdfError(f"step {step}: {source} has no "
                                          f"dataset {dset!r}")
                    if ds.shape != want:
                        raise VtkhdfError(f"step {step}: {source}:{dset} "
                                          f"has shape {ds.shape}, expected "
                                          f"{want}")
            nbytes += source.stat().st_size
        result.append((step, list(by_file), nbytes))
    return result


def find_step(info: FileInfo,
              step: int | None = None,
              time: float | None = None) -> int:
    """Resolve --step (negative counts from the end) or --time (nearest
    step; a tie is an error naming the candidates)."""
    if not info.temporal:
        raise VtkhdfError(f"{info.path} is not temporal (no Steps group): "
                          "it already is a single snapshot")
    n = info.n_steps
    if step is not None:
        index = step + n if step < 0 else step
        if not 0 <= index < n:
            raise VtkhdfError(f"step {step} is out of range: "
                              f"{info.path} has {n} steps (0..{n - 1})")
        return index
    if time is None or not math.isfinite(time):
        raise VtkhdfError(f"invalid time {time}")
    times = info.times
    finite = np.isfinite(times)
    if not finite.any():
        raise VtkhdfError(f"{info.path} has no finite step time")
    dist = np.where(finite, np.abs(times - time), np.inf)
    best = int(np.argmin(dist))
    # A tie is two steps equally far away up to float noise, measured
    # against their own spacing; equal times (restarts) always tie.
    # Non-finite times are never candidates.
    with np.errstate(invalid="ignore"):
        ties = np.flatnonzero(finite & (dist - dist[best] <= TIME_EPS *
                                        np.abs(times - times[best])))
    if len(ties) > 1:
        cands = ", ".join(f"{s} (t = {times[s]:g})" for s in ties)
        raise VtkhdfError(f"time {time:g} is equally close to steps "
                          f"{cands}; choose one with --step")
    return best


def select_fields(info: FileInfo, names: list[str]) -> list[str]:
    """Resolve --fields: the names without duplicates, in the order given;
    an unknown name is an error listing the fields there are."""
    names = list(dict.fromkeys(names))
    known = [fld.name for fld in info.fields]
    unknown = [name for name in names if name not in known]
    if unknown:
        many = "s" if len(unknown) > 1 else ""
        have = (f"has fields {', '.join(map(repr, known))}"
                if known else "has no point data fields")
        raise VtkhdfError(f"unknown field{many} "
                          f"{', '.join(map(repr, unknown))}: {info.path} "
                          f"{have}")
    return names


def step_label(n_steps: int, step: int) -> str:
    """The step index zero-padded to the width of n_steps - 1."""
    return f"{step:0{len(str(n_steps - 1))}d}"


def strictly_increasing(times: np.ndarray) -> bool:
    """True if all times are finite and each exceeds the previous one."""
    return bool(np.all(np.isfinite(times)) and np.all(np.diff(times) > 0))


def time_order_warning(info: FileInfo) -> str | None:
    """A warning naming the first step whose time does not increase
    (a non-finite time never does)."""
    with np.errstate(invalid="ignore"):
        bad = np.flatnonzero(~(np.diff(info.times) > 0))
    if not len(bad):
        return None
    s = int(bad[0]) + 1
    return (f"{info.path}: times are not strictly increasing (step {s} has "
            f"t = {info.times[s]:g} after t = {info.times[s - 1]:g}); "
            "each chunk keeps them as they are")


# --------------------------------------------------------------------------
# Chunk planning


def plan_by_count(n_steps: int, k: int) -> list[range]:
    """Consecutive runs of k steps; the last one may be shorter."""
    if k < 1:
        raise VtkhdfError(f"--steps-per-chunk must be at least 1, got {k}")
    return [range(a, min(a + k, n_steps)) for a in range(0, n_steps, k)]


def plan_by_time(times: np.ndarray, width: float) -> list[range]:
    """Group steps by absolute window [m W, (m + 1) W); empty windows are
    skipped. TIME_EPS absorbs float noise at window edges."""
    if not (math.isfinite(width) and width > 0):
        raise VtkhdfError(f"--time-window must be positive and finite, got "
                          f"{width:g}")
    bad = np.flatnonzero(~np.isfinite(times))
    if len(bad):
        raise VtkhdfError(f"--time-window needs finite times, and steps "
                          f"{list_steps(bad)} have non-finite ones; use "
                          "--steps-per-chunk or --max-size")
    if not strictly_increasing(times):
        raise VtkhdfError("--time-window needs strictly increasing times, "
                          "and this file's are not; use --steps-per-chunk "
                          "or --max-size")
    with np.errstate(over="ignore"):
        scaled = times / width + TIME_EPS
    if not (np.all(np.isfinite(scaled)) and np.max(np.abs(scaled)) < 2.0**62):
        raise VtkhdfError(f"--time-window {width:g} is too small for times "
                          f"up to {np.max(np.abs(times)):g}")
    index = np.floor(scaled).astype(np.int64)
    edges = [0, *(np.flatnonzero(np.diff(index)) + 1).tolist(), len(times)]
    return [range(a, b) for a, b in zip(edges[:-1], edges[1:])]


def plan_by_size(step_bytes: list[int], fixed_bytes: int,
                 limit: int) -> list[range]:
    """Greedy packing: add steps while fixed_bytes plus the steps' bytes
    stay within limit. A step that alone exceeds it is an error."""
    chunks, start, used = [], 0, fixed_bytes
    for step, nbytes in enumerate(step_bytes):
        need = fixed_bytes + nbytes
        if need > limit:
            raise VtkhdfError(f"step {step} alone needs about "
                              f"{format_size(need)} ({need} B: mesh, chunk "
                              "overhead and its per-step files), more than "
                              f"--max-size {format_size(limit)} ({limit} B)")
        if used + nbytes > limit:
            chunks.append(range(start, step))
            start, used = step, fixed_bytes
        used += nbytes
    chunks.append(range(start, len(step_bytes)))
    return chunks


def mesh_bytes(f: h5py.File) -> int:
    """Payload bytes of the mesh datasets a chunk copies."""
    root = f["VTKHDF"]
    return sum(root[name].dtype.itemsize * math.prod(root[name].shape)
               for name in MESH_DATASETS)


def size_model(f: h5py.File, info: FileInfo,
               sizes: dict[Path, int]) -> tuple[int, list[int]]:
    """The footprint estimate behind split --max-size and info's minimum
    split: (fixed, per_step).

    A chunk of steps S is estimated as fixed + sum(per_step[s] for s in
    S): fixed is the mesh payload the chunk copies plus CHUNK_OVERHEAD,
    and per_step[s] the bytes of step s's per-step files (those in sizes;
    missing ones count 0) plus MAPPING_OVERHEAD per field.
    """
    fixed = mesh_bytes(f) + CHUNK_OVERHEAD
    mappings = MAPPING_OVERHEAD * len(info.fields)
    per_step = [
        sum(sizes.get(p, 0) for p in step_files(info, s)) + mappings
        for s in range(info.n_steps)
    ]
    return fixed, per_step


def chunk_estimate(fixed: int, per_step: list[int], steps: range) -> int:
    return fixed + sum(per_step[s] for s in steps)


def smallest_max_size(fixed: int, per_step: list[int]) -> int:
    """The smallest --max-size split accepts: the largest single step."""
    return fixed + max(per_step)


def source_relpath(info: FileInfo, source: Path) -> str:
    """A per-step file's path relative to the input's directory, as a
    chunk's VDS mapping and manifest store it.

    It must lie inside that directory, or an rsync --files-from manifest
    cannot ship it; name the same file (a '..' after a symlinked directory
    does not); and be UTF-8 without '%', which h5py needs to read the
    mapping back and HDF5 would printf-parse.
    """
    input_dir = info.path.parent
    rel = os.path.relpath(os.path.abspath(source), os.path.abspath(input_dir))
    if ".." in Path(rel).parts:
        raise VtkhdfError(f"per-step file {source} is outside the input's "
                          "directory, so a chunk manifest cannot ship it")
    if not os.path.samefile(input_dir / rel, source):
        raise VtkhdfError(f"per-step file {source} resolves through a "
                          f"symlink to a different file than {rel}: not "
                          "supported in a chunk")
    if "%" in rel:
        raise VtkhdfError(f"per-step file {rel!r} contains '%': not "
                          "supported in a chunk's VDS mapping")
    try:
        rel.encode("utf-8")
    except UnicodeEncodeError:
        raise VtkhdfError(f"per-step file {rel!r} is not valid UTF-8: not "
                          "supported in a chunk's VDS mapping") from None
    return rel


def chunk_stem(info: FileInfo, steps: range) -> str:
    first = step_label(info.n_steps, steps[0])
    last = step_label(info.n_steps, steps[-1])
    return f"{info.path.stem}_steps_{first}-{last}"


def prepare_split(f: h5py.File,
                  info: FileInfo,
                  *,
                  steps_per_chunk: int | None = None,
                  time_window: float | None = None,
                  max_size: int | None = None,
                  overwrite: bool = False) -> tuple[list[Chunk], list[str]]:
    """Validate everything a split needs and plan its chunks: returns the
    chunks and any warnings. Writes nothing.

    Exactly one of steps_per_chunk, time_window and max_size selects the
    planning mode. Every per-step file is checked with check_sources, and
    every planned output with check_output, before anything is written.
    """
    if not info.temporal:
        raise VtkhdfError(f"{info.path} is not temporal (no Steps group): "
                          "nothing to split")
    inline = [fld.name for fld in info.fields if fld.kind == "inline"]
    if inline:
        raise VtkhdfError(f"{info.path}: point data {', '.join(inline)} "
                          "are stored inline in the main file, so a chunk "
                          "has nothing to reference; use extract")
    warnings = []
    order = time_order_warning(info)
    if order and time_window is None:
        warnings.append(order)

    checked = check_sources(info, range(info.n_steps))
    sizes = {p: p.stat().st_size for _, files, _ in checked for p in files}
    rel = {p: source_relpath(info, p) for p in sizes}
    fixed, per_step = size_model(f, info, sizes)
    if steps_per_chunk is not None:
        plan = plan_by_count(info.n_steps, steps_per_chunk)
    elif time_window is not None:
        plan = plan_by_time(info.times, time_window)
    else:
        plan = plan_by_size(per_step, fixed, max_size)

    protected = protected_paths(info)
    chunks = []
    for steps in plan:
        stem = chunk_stem(info, steps)
        path = info.path.parent / f"{stem}.vtkhdf"
        manifest = info.path.parent / f"{stem}.files"
        for out in (path, manifest):
            check_output(out, overwrite, protected)
        files = list(dict.fromkeys(p for s in steps for p in checked[s][1]))
        chunks.append(
            Chunk(steps, path, manifest, tuple(rel[p] for p in files),
                  sum(sizes[p] for p in files),
                  chunk_estimate(fixed, per_step, steps)))
    return chunks, warnings


# --------------------------------------------------------------------------
# Merge planning


@dataclass(frozen=True)
class MergePart:
    """One input of a merge.

    first is the global step of its step 0, from its name
    <stem>_<first>.vtkhdf; steps are its own steps the output takes, and
    files their per-step files, one per step (set by prepare_merge).
    """
    info: FileInfo
    first: int
    steps: range
    files: tuple[Path, ...] = ()


def restart_name(path: Path) -> tuple[str, int] | None:
    """(stem, first global step) of a file named <stem>_<N>.vtkhdf, as
    Neko names the output of a run started or restarted at step N; None
    for any other name."""
    match = RESTART_NAME.fullmatch(path.name)
    return (match[1], int(match[2])) if match else None


def merge_inputs(args: list[Path]) -> list[tuple[Path, int]]:
    """Resolve merge's FILE arguments to (file, first global step), ordered
    by first step.

    Files named <stem>_<N>.vtkhdf are taken as given. A single argument not
    so named is a pattern: <dir>/<stem>, with or without .vtkhdf, stands
    for every <dir>/<stem>_<N>.vtkhdf. Two files with the same N are an
    error, as neither is the later restart.
    """
    if len(args) == 1 and restart_name(args[0]) is None:
        found = find_restarts(args[0])
    else:
        found = []
        for path in args:
            parsed = restart_name(path)
            if parsed is None:
                raise VtkhdfError(f"{path} is not named <stem>_<step>.vtkhdf, "
                                  "so its first step is unknown")
            found.append((path, parsed[1]))
    found.sort(key=lambda item: item[1])
    for (a, n), (b, m) in zip(found, found[1:]):
        if n == m:
            raise VtkhdfError(f"{a} and {b} both start at step {n}")
    return found


def find_restarts(pattern: Path) -> list[tuple[Path, int]]:
    """Every <dir>/<stem>_<N>.vtkhdf of a pattern <dir>/<stem>[.vtkhdf]."""
    stem = pattern.name.removesuffix(".vtkhdf")
    folder = pattern.parent
    try:
        names = os.listdir(folder)
    except OSError as err:
        raise VtkhdfError(f"{folder}: {err.strerror or err}") from None
    found = []
    for name in names:
        parsed = restart_name(Path(name))
        if parsed is not None and parsed[0] == stem:
            found.append((folder / name, parsed[1]))
    if not found:
        raise VtkhdfError(f"no file {folder / stem}_<step>.vtkhdf found")
    return found


def merge_output(paths: list[Path]) -> Path:
    """The default merge output <dir>/<stem>.vtkhdf: the inputs' common
    directory and stem, without the step."""
    stems = {restart_name(p)[0] for p in paths}
    folders = {os.path.abspath(p.parent) for p in paths}
    if len(stems) > 1 or len(folders) > 1:
        raise VtkhdfError("the inputs do not share one directory and stem, "
                          "so there is no default output: give one with -o")
    return paths[0].parent / f"{stems.pop()}.vtkhdf"


def plan_merge(
    inputs: list[tuple[FileInfo, int]]
) -> tuple[list[MergePart], list[str]]:
    """Plan a merge of restarts: returns the parts and any warnings.

    inputs are (file, first global step) with strictly increasing first
    steps. A restart supersedes its predecessors from its first step on,
    so each input gives its steps up to the next input's first step and
    the last input all of its steps: a step several inputs hold comes from
    the latest. Warns about global steps no input has, about superseded
    steps no later input has (they are dropped), about a restart whose
    first time is not nearest to that of the step it replaces, and about
    merged times that do not increase.
    """
    for info, _ in inputs:
        if not info.temporal:
            raise VtkhdfError(f"{info.path} is not temporal (no Steps "
                              "group): nothing to merge")
    parts, warnings = [], []
    for i, (info, first) in enumerate(inputs):
        if i + 1 == len(inputs):
            parts.append(MergePart(info, first, range(info.n_steps)))
            break
        nxt, start = inputs[i + 1]
        keep = min(info.n_steps, start - first)
        parts.append(MergePart(info, first, range(keep)))
        end = first + info.n_steps
        if end < start:
            warnings.append(f"no input has global step(s) "
                            f"{step_ranges(range(end, start))}: {info.path} "
                            f"ends at step {end - 1} and {nxt.path} starts "
                            f"at {start}")
        elif not nearest_step(info.times, keep, nxt.times[0]):
            warnings.append(f"{nxt.path} starts at t = {nxt.times[0]:g}, "
                            f"but the step it replaces, step {keep} of "
                            f"{info.path}, has t = {info.times[keep]:g}: "
                            "the steps in the file names may not line up")
    covered = set()
    for part in parts:
        covered.update(range(part.first, part.first + len(part.steps)))
    for part in parts:
        lost = [
            part.first + s
            for s in range(part.steps.stop, part.info.n_steps)
            if part.first + s not in covered
        ]
        if lost:
            warnings.append(f"{part.info.path}: global step(s) "
                            f"{step_ranges(lost)} come after the restart at "
                            f"step {part.first + part.steps.stop} and no "
                            "later input has them; they are dropped")
    times = merged_times(parts)
    with np.errstate(invalid="ignore"):
        bad = np.flatnonzero(~(np.diff(times) > 0))
    if len(bad):
        s = int(bad[0]) + 1
        warnings.append(f"the merged times are not strictly increasing "
                        f"(output step {s} has t = {times[s]:g} after "
                        f"t = {times[s - 1]:g}); they are kept as they are")
    return parts, warnings


def nearest_step(times: np.ndarray, step: int, time: float) -> bool:
    """True if time is at least as near to times[step] as to any other
    finite time; also when either is non-finite, as inspect warns about
    those already."""
    if not (np.isfinite(time) and np.isfinite(times[step])):
        return True
    with np.errstate(invalid="ignore"):
        dist = np.where(np.isfinite(times), np.abs(times - time), np.inf)
    return bool(dist[step] <= dist.min())


def step_ranges(steps) -> str:
    """Ascending step numbers as ranges for a message, e.g. '3-5, 9'."""
    runs: list[list[int]] = []
    for s in steps:
        if runs and s == runs[-1][1] + 1:
            runs[-1][1] = s
        else:
            runs.append([s, s])
    return ", ".join(str(a) if a == b else f"{a}-{b}" for a, b in runs)


def merged_times(parts: list[MergePart]) -> np.ndarray:
    """The times of a merge's output steps."""
    return np.concatenate(
        [part.info.times[part.steps.start:part.steps.stop] for part in parts])


def same_rows(a: h5py.Dataset, b: h5py.Dataset) -> bool:
    """True if two datasets have the same shape and values; read through
    two reused buffers of at most BLOCK_BYTES together."""
    if a.shape != b.shape:
        return False
    rows, row_shape = a.shape[0], a.shape[1:]
    row_bytes = max(a.dtype.itemsize, b.dtype.itemsize) * math.prod(row_shape)
    block = max(1, BLOCK_BYTES // (2 * row_bytes))
    buf_a = np.empty((min(block, rows), ) + row_shape, dtype=a.dtype)
    buf_b = np.empty((min(block, rows), ) + row_shape, dtype=b.dtype)
    for done in range(0, rows, block):
        n = min(block, rows - done)
        a.read_direct(buf_a, np.s_[done:done + n], np.s_[:n])
        b.read_direct(buf_b, np.s_[done:done + n], np.s_[:n])
        if not np.array_equal(buf_a[:n], buf_b[:n]):
            return False
    return True


def check_same_mesh(f: h5py.File, info: FileInfo, ref_f: h5py.File,
                    ref: FileInfo) -> None:
    """Refuse an input whose mesh, partitioning or point data fields differ
    from the reference input's: a merged file holds one mesh, by which the
    point data of every step must be ordered. The mesh is compared value
    by value."""
    pair = f"{info.path} and {ref.path}"
    if info.n_parts != ref.n_parts or any(
            not np.array_equal(info.part_counts[name], ref.part_counts[name])
            for name in COUNT_DATASETS):
        how = (f"{info.n_parts} and {ref.n_parts} parts"
               if info.n_parts != ref.n_parts else
               f"{ref.n_parts} parts of different sizes")
        raise VtkhdfError(f"{pair} are partitioned differently ({how}; was "
                          "the restart run on another number of ranks?), "
                          "so they cannot share one mesh")
    for name in MESH_DATASETS:
        a, b = f["VTKHDF"][name], ref_f["VTKHDF"][name]
        if a.dtype != b.dtype or not same_rows(a, b):
            raise VtkhdfError(f"{pair} have different meshes (VTKHDF/{name} "
                              "differs), so they cannot share one mesh")
    mine = {fld.name: (fld.dtype, fld.row_shape, fld.dset)
            for fld in info.fields}
    theirs = {fld.name: (fld.dtype, fld.row_shape, fld.dset)
              for fld in ref.fields}
    if mine == theirs:
        return
    details = []
    for path, have, lack in ((info.path, mine, theirs),
                             (ref.path, theirs, mine)):
        only = sorted(have.keys() - lack.keys())
        if only:
            details.append(f"only {path} has {', '.join(only)}")
    changed = sorted(name for name in mine.keys() & theirs.keys()
                     if mine[name] != theirs[name])
    if changed:
        details.append(f"{', '.join(changed)} differ in type, components "
                       "or per-step dataset name")
    raise VtkhdfError(f"{pair} have different point data fields: " +
                      "; ".join(details))


def merge_data_dir(out: Path) -> Path:
    """The per-step directory of a merged file <name>.vtkhdf: <name>.data
    next to it, as Neko names it."""
    return out.with_name(f"{out.stem}.data")


def stray_entry(folder: Path) -> str | None:
    """The name of an entry of folder that is not a regular <j>.h5 file, as
    a merge writes them, or None if there is none."""
    with os.scandir(folder) as entries:
        for entry in entries:
            if not (STEP_FILE.fullmatch(entry.name)
                    and entry.is_file(follow_symlinks=False)):
                return entry.name
    return None


def is_merged_file(path: Path) -> bool:
    """True if path is a file a merge wrote: one with source_files."""
    try:
        with open_input(path) as f:
            return "source_files" in f.attrs
    except VtkhdfError:
        return False


def check_merge_output(out: Path, overwrite: bool,
                       protected: Protected) -> None:
    """Check a merged file out with check_output, and its per-step
    directory: refuse one that is one of the originals, has a name HDF5
    would misread in a VDS pattern, or exists without overwrite.

    With overwrite, an existing directory is deleted, so only one a merge
    wrote is: out must exist and be a merged file (is_merged_file), and
    the directory a real one holding only <j>.h5 files. Their removal
    keeps the data of any original they are hard links to. A Neko run's
    own <name>.data looks the same but has no merged <name>.vtkhdf.
    """
    check_output(out, overwrite, protected)
    path = merge_data_dir(out)
    if "%" in path.name:
        raise VtkhdfError(f"output {path}: a name with '%' is not supported "
                          "in a VDS pattern")
    try:
        path.name.encode("utf-8")
    except UnicodeEncodeError:
        raise VtkhdfError(f"output {path}: the name is not valid UTF-8: not "
                          "supported in a VDS pattern") from None
    real, ident = os.path.realpath(path), file_id(path)
    if (real in protected.dirs or real in protected.files
            or ident in protected.dir_ids or ident in protected.file_ids):
        raise VtkhdfError(f"refusing to write {path}: it is an original "
                          "the inputs depend on")
    if not os.path.lexists(path):
        return
    if not overwrite:
        raise VtkhdfError(f"output {path} already exists (use --overwrite "
                          "to replace it)")
    if path.is_symlink() or not path.is_dir():
        raise VtkhdfError(f"refusing to replace {path}: it is not a "
                          "directory")
    if not is_merged_file(out):
        raise VtkhdfError(f"refusing to replace {path}: {out} is not a "
                          "merged file, so it may hold a run's original "
                          "per-step files; remove it yourself")
    stray = stray_entry(path)
    if stray is not None:
        raise VtkhdfError(f"refusing to replace {path}: it holds {stray!r}, "
                          "not only <step>.h5 files as a merge writes them; "
                          "remove it yourself")


def copy_bytes(parts: list[MergePart], out: Path) -> list[int]:
    """For each part, the bytes of its per-step files on another file
    system than out's directory: those a merge will copy, as a hard link
    cannot cross file systems. Other refusals show only when linking."""
    device = os.stat(os.path.abspath(out.parent)).st_dev
    result = []
    for part in parts:
        stats = [os.stat(p) for p in part.files]
        result.append(sum(st.st_size for st in stats if st.st_dev != device))
    return result


def prepare_merge(files: list[h5py.File], inputs: list[tuple[FileInfo, int]],
                  out: Path,
                  overwrite: bool) -> tuple[list[MergePart], list[str]]:
    """Validate everything a merge needs and plan it (plan_merge): returns
    the parts, with their per-step files, and any warnings. Writes nothing.

    inputs are (file, first global step) with strictly increasing first
    steps, and files their open main files. The last input is the
    reference whose mesh the output copies; every other one must have
    the same mesh, partitioning and fields (check_same_mesh). The output
    and its per-step directory are checked with check_merge_output, and
    every per-step file it takes with check_sources, before anything is
    written. All fields of a step must be in one
    per-step file, as Neko writes them: it becomes the output's <j>.h5.
    """
    parts, warnings = plan_merge(inputs)
    for info, _ in inputs:
        inline = [fld.name for fld in info.fields if fld.kind == "inline"]
        if inline:
            raise VtkhdfError(f"{info.path}: point data {', '.join(inline)} "
                              "are stored inline in the main file, not in "
                              "per-step files, so they cannot be merged")
    check_merge_output(out, overwrite,
                       protected_paths(*(i for i, _ in inputs)))
    ref_f, ref = files[-1], inputs[-1][0]
    for f, (info, _) in zip(files[:-1], inputs[:-1]):
        check_same_mesh(f, info, ref_f, ref)
    resolved = []
    for part in parts:
        taken = []
        for step, sources, _ in check_sources(part.info, part.steps):
            if len(sources) != 1:
                raise VtkhdfError(f"step {step} of {part.info.path} has its "
                                  f"fields in {len(sources)} files; a merge "
                                  "needs one per-step file per step")
            taken.append(sources[0])
        resolved.append(replace(part, files=tuple(taken)))
    return resolved, warnings


def prepare_delete(infos: list[FileInfo], out: Path) -> list[list[Path]]:
    """Plan merge --delete-inputs: for each input, the existing per-step
    files of all its steps, merged or not, to delete with it once the
    merge is written and verified. Writes nothing.

    Every per-step file of an input must lie in its own <stem>.data
    directory, as Neko lays them out; a file elsewhere may belong to
    another run, so then nothing is deleted.
    """
    out_dir = os.path.realpath(merge_data_dir(out))
    result = []
    for info in infos:
        data_dir = merge_data_dir(info.path)
        real_dir = os.path.realpath(data_dir)
        if real_dir == out_dir:
            raise VtkhdfError(f"--delete-inputs: {data_dir} is the output's "
                              "per-step directory; not deleting anything")
        files = []
        for step in range(info.n_steps):
            for source in step_files(info, step):
                if os.path.realpath(source.parent) != real_dir:
                    raise VtkhdfError(
                        f"--delete-inputs: {info.path} has per-step file "
                        f"{source} outside {data_dir}, so it may belong to "
                        "another run; not deleting anything")
                if os.path.lexists(source):
                    files.append(source)
        result.append(list(dict.fromkeys(files)))
    return result


# --------------------------------------------------------------------------
# Writing


def file_id(path: Path | str) -> tuple[int, int] | None:
    try:
        st = os.stat(path)
    except OSError:
        return None
    return st.st_dev, st.st_ino


def protected_paths(*infos: FileInfo) -> Protected:
    """The originals no output may replace, for one or more inputs.

    Files: the inputs, every per-step file they reference, the files they
    were derived from (source_file, source_files) and the main file
    <stem>.vtkhdf of each <stem>.data directory. Directories: those
    directly holding per-step files, except the inputs' own, where
    outputs go by default; no output may be written directly in them, so
    neither a step file an input does not reference (another chunk's, or
    one past NSteps in a live run) nor a new file lands among the
    originals.
    Both are kept as real paths and as (st_dev, st_ino), which also
    catches aliases realpath misses (hard links, case-insensitive file
    systems, bind mounts).
    """
    files, dirs = set(), set()
    for info in infos:
        files.add(info.path)
        files.update(info.derived_from)
        for step in range(info.n_steps):
            for source in step_files(info, step):
                files.add(source)
                dirs.add(source.parent)
    for folder in dirs:
        if folder.name.endswith(".data"):
            files.add(folder.parent / (folder.name[:-5] + ".vtkhdf"))
    input_dirs = {os.path.realpath(info.path.parent) for info in infos}
    real_dirs = {os.path.realpath(d) for d in dirs} - input_dirs
    input_dir_ids = set(map(file_id, input_dirs))
    return Protected(
        frozenset(os.path.realpath(p) for p in files),
        frozenset(filter(None, map(file_id, files))), frozenset(real_dirs),
        frozenset(i for i in map(file_id, real_dirs)
                  if i is not None and i not in input_dir_ids))


def check_output(path: Path, overwrite: bool, protected: Protected) -> None:
    """Refuse an output that is or lies among originals, exists without
    overwrite, or cannot be created."""
    real = Path(os.path.realpath(path))
    out_id = file_id(path)
    if str(real) in protected.files or out_id in protected.file_ids:
        raise VtkhdfError(f"refusing to write {path}: it is the input or "
                          "an original file it depends on")
    folder = Path(os.path.abspath(path)).parent
    if (str(real.parent) in protected.dirs
            or file_id(folder) in protected.dir_ids):
        raise VtkhdfError(f"refusing to write {path}: it lies in "
                          f"{path.parent}, a directory of the input's "
                          "per-step files")
    if path.is_dir():
        raise VtkhdfError(f"output {path} is a directory")
    if not path.parent.is_dir():
        raise VtkhdfError(f"output directory {path.parent} does not exist")
    if os.path.lexists(path) and not overwrite:
        raise VtkhdfError(f"output {path} already exists (use --overwrite "
                          "to replace it)")


@contextlib.contextmanager
def atomic_output(path: Path, overwrite: bool) -> Iterator[Path]:
    """Yield a new, empty temporary file next to path, which the caller
    overwrites (h5py mode "w"); move it into place on success, delete it
    on any error. The name is unique (pid and random) and created
    exclusively, so only a file this call created is ever deleted.
    """
    tmp = path.with_name(f".{path.name}.tmp-{os.getpid()}-"
                         f"{secrets.token_hex(4)}")
    os.close(os.open(tmp, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o666))
    try:
        yield tmp
        if not overwrite and os.path.lexists(path):
            raise VtkhdfError(f"output {path} appeared while writing; "
                              "not replaced")
        os.replace(tmp, path)
    except BaseException:
        with contextlib.suppress(FileNotFoundError):
            tmp.unlink()
        raise


def copy_attrs(src: h5py.HLObject,
               dst: h5py.HLObject,
               skip: tuple[str, ...] = ()) -> None:
    """Copy attributes byte-exactly, keeping each one's stored type.

    h5py's high-level writes would turn fixed-length NULLTERM strings into
    NULLPAD or variable-length ones.
    """
    for name in src.attrs:
        if name in skip:
            continue
        key = name.encode()
        attr = h5a.open(src.id, key)
        ftype, space = attr.get_type(), attr.get_space()
        if space.get_simple_extent_type() == h5s.NULL:
            h5a.create(dst.id, key, ftype, space)
            continue
        buf = np.empty(space.shape, dtype=ftype.dtype)
        attr.read(buf, mtype=ftype)
        h5a.create(dst.id, key, ftype, space).write(buf, mtype=ftype)


def copy_rows(src: h5py.Dataset,
              row0: int,
              nrows: int,
              dst: h5py.Dataset,
              dst_row0: int = 0) -> None:
    """Copy rows [row0, row0 + nrows) of src to dst from row dst_row0,
    through one reused buffer of at most BLOCK_BYTES."""
    row_shape = dst.shape[1:]
    row_bytes = dst.dtype.itemsize * math.prod(row_shape)
    block = max(1, BLOCK_BYTES // row_bytes)
    buf = np.empty((min(block, nrows), ) + row_shape, dtype=dst.dtype)
    for done in range(0, nrows, block):
        n = min(block, nrows - done)
        src.read_direct(buf, np.s_[row0 + done:row0 + done + n], np.s_[:n])
        dst.write_direct(buf, np.s_[:n],
                         np.s_[dst_row0 + done:dst_row0 + done + n])


def copy_mesh(src_vtkhdf: h5py.Group, dst_vtkhdf: h5py.Group) -> None:
    """Copy the static mesh datasets as contiguous datasets."""
    for name in MESH_DATASETS:
        src = src_vtkhdf[name]
        dst = dst_vtkhdf.create_dataset(name, src.shape, dtype=src.dtype)
        copy_rows(src, 0, src.shape[0], dst)
        copy_attrs(src, dst)


def write_part_counts(info: FileInfo, dst_vtkhdf: h5py.Group,
                      repeats: int) -> None:
    """Write the P per-part NumberOf* entries repeats times, one write per
    repeat (VTK counts pieces as entries / steps)."""
    p = info.n_parts
    for name, counts in info.part_counts.items():
        dst = dst_vtkhdf.create_dataset(name, (repeats * p, ),
                                        dtype=counts.dtype)
        for r in range(repeats):
            dst[r * p:(r + 1) * p] = counts


def fill_value(dtype: np.dtype):
    """Fill for a chunk's VDS, read wherever a source is missing: NaN for
    floats, the most negative value for signed and the largest for
    unsigned integers, HDF5's default (zero) otherwise."""
    if dtype.kind in "fc":
        return np.nan
    if dtype.kind == "i":
        return np.iinfo(dtype).min
    if dtype.kind == "u":
        return np.iinfo(dtype).max
    return None


def write_steps(info: FileInfo, times: np.ndarray,
                dst_vtkhdf: h5py.Group) -> None:
    """The output's Steps group: the times of its k steps, P parts, zero
    offsets and PointDataOffsets j * N."""
    k = len(times)
    group = dst_vtkhdf.create_group("Steps")
    group.attrs.create("NSteps", k, dtype=np.int32)
    group.create_dataset("Values", data=times)
    group.create_dataset("NumberOfParts",
                         data=np.full(k, info.n_parts, dtype=np.int64))
    for name in STEP_OFFSETS:
        group.create_dataset(name, data=np.zeros(k, dtype=np.int64))
    offsets = group.create_group("PointDataOffsets")
    for fld in info.fields:
        offsets.create_dataset(fld.name,
                               data=np.arange(k, dtype=np.int64) *
                               info.n_points)


def write_vds(info: FileInfo, field: FieldInfo, sources: list[tuple[str,
                                                                     str]],
              src: h5py.Dataset, dst_group: h5py.Group) -> None:
    """A fixed-shape VDS whose mapping j covers rows [jN, (j+1)N) and
    selects all of dataset sources[j][1] in file sources[j][0]; mappings
    are added in ascending j because Neko's reader uses mapping index ==
    step."""
    n, rows = info.n_points, field.row_shape
    shape = (len(sources) * n, ) + rows
    dcpl = vds_dcpl(field)
    vspace = h5s.create_simple(shape)
    src_space = h5s.create_simple((n, ) + rows)
    for j, (name, dset) in enumerate(sources):
        vspace.select_hyperslab((j * n, ) + (0, ) * len(rows),
                                (1, ) * len(shape),
                                block=(n, ) + rows)
        dcpl.set_virtual(vspace, name.encode(), dset.encode(), src_space)
    dsid = h5d.create(dst_group.id,
                      field.name.encode(),
                      src.id.get_type(),
                      h5s.create_simple(shape),
                      dcpl=dcpl)
    copy_attrs(src, h5py.Dataset(dsid))


def write_printf_vds(info: FileInfo, field: FieldInfo, pattern: str,
                     src: h5py.Dataset, dst_group: h5py.Group) -> None:
    """Neko's VDS: one mapping of blocks of N rows from row 0, unlimited,
    block b selecting all of dataset field.dset in file pattern with %b
    replaced by b. Created with one step's rows, as Neko does: HDF5
    derives the extent from the per-step files present."""
    n, rows = info.n_points, field.row_shape
    dcpl = vds_dcpl(field)
    vspace = h5s.create_simple((n, ) + rows, (h5s.UNLIMITED, ) + rows)
    vspace.select_hyperslab((0, ) * (1 + len(rows)),
                            (h5s.UNLIMITED, ) + (1, ) * len(rows),
                            stride=(n, ) + rows,
                            block=(n, ) + rows)
    dcpl.set_virtual(vspace, pattern.encode(), field.dset.encode(),
                     h5s.create_simple((n, ) + rows))
    dsid = h5d.create(dst_group.id,
                      field.name.encode(),
                      src.id.get_type(),
                      h5s.create_simple((n, ) + rows,
                                        (h5s.UNLIMITED, ) + rows),
                      dcpl=dcpl)
    copy_attrs(src, h5py.Dataset(dsid))


def vds_dcpl(field: FieldInfo) -> h5p.PropDCID:
    """Creation properties of an output VDS: fill_value's fill and no
    timestamps in the object header, as h5py's create_dataset does, so
    that outputs are reproducible."""
    dcpl = h5p.create(h5p.DATASET_CREATE)
    dcpl.set_obj_track_times(False)
    fill = fill_value(field.dtype)
    if fill is not None:
        dcpl.set_fill_value(np.array(fill, dtype=field.dtype))
    return dcpl


def write_chunk(f: h5py.File,
                info: FileInfo,
                steps: range,
                out: Path,
                overwrite: bool,
                protected: Protected | None = None) -> list[Path]:
    """Write one split chunk: the mesh, Steps for its k steps and point
    data as VDS referencing the original per-step files; FieldData/Time
    only when k == 1, as VTK reads a 1-step file as static. Returns the
    referenced files. protected defaults to protected_paths(info).
    """
    if any(fld.kind == "inline" for fld in info.fields):
        raise VtkhdfError(f"{info.path}: inline point data cannot be "
                          "referenced by a chunk")
    check_output(out, overwrite,
                 protected if protected is not None else protected_paths(info))
    sources = {
        fld.name: [(source_relpath(info, step_source(info, fld, s)[0]),
                    fld.dset) for s in steps]
        for fld in info.fields
    }
    with atomic_output(out, overwrite) as tmp, h5py.File(tmp, "w") as dst:
        write_temporal(
            dst, f, info, info.times[steps.start:steps.stop],
            lambda fld, src, group: write_vds(info, fld, sources[fld.name],
                                              src, group))
        dst.attrs["source_file"] = np.bytes_(os.fsencode(info.path.name))
        dst.attrs["source_steps"] = np.array([steps[0], steps[-1]],
                                             dtype=np.int64)
    return list(dict.fromkeys(p for s in steps for p in step_files(info, s)))


def write_temporal(
        dst: h5py.File, f: h5py.File, info: FileInfo, times: np.ndarray,
        write_field: Callable[[FieldInfo, h5py.Dataset, h5py.Group],
                              None]) -> None:
    """Fill dst, a new file, as a temporal VTKHDF file over per-step files:
    the mesh of f, Steps for the k times, and each field's point data as
    the VDS write_field(field, input dataset, PointData group) creates;
    FieldData/Time only when k == 1, as VTK reads a 1-step file as
    static."""
    src_root = f["VTKHDF"]
    root = dst.create_group("VTKHDF")
    copy_attrs(src_root, root)
    copy_mesh(src_root, root)
    write_part_counts(info, root, len(times))
    write_steps(info, times, root)
    point_data = root.create_group("PointData")
    for fld in info.fields:
        write_field(fld, src_root["PointData"][fld.name], point_data)
    if len(times) == 1:
        root.create_group("FieldData").create_dataset("Time", data=times)


@contextlib.contextmanager
def atomic_merge_output(out: Path, data_dir: Path,
                        overwrite: bool) -> Iterator[tuple[Path, Path]]:
    """Yield a new, empty temporary file and directory next to out and
    data_dir, which the caller fills; on success move both into place,
    the directory first, replacing an existing output with overwrite; on
    any error delete them and put back any directory they replaced.
    Names are unique (pid and random) and created exclusively, so only
    what this call created is ever deleted, and a replaced data_dir
    (see check_merge_output).
    """
    token = f"{os.getpid()}-{secrets.token_hex(4)}"
    tmp = out.with_name(f".{out.name}.tmp-{token}")
    tmp_dir = data_dir.with_name(f".{data_dir.name}.tmp-{token}")
    old_dir = data_dir.with_name(f".{data_dir.name}.old-{token}")
    os.close(os.open(tmp, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o666))
    made = moved_old = placed = False
    try:
        os.mkdir(tmp_dir)
        made = True
        yield tmp, tmp_dir
        if not overwrite and (os.path.lexists(out)
                              or os.path.lexists(data_dir)):
            raise VtkhdfError(f"output {out} or {data_dir} appeared while "
                              "writing; not replaced")
        if os.path.lexists(data_dir):
            if (data_dir.is_symlink() or not data_dir.is_dir()
                    or stray_entry(data_dir) is not None):
                raise VtkhdfError(f"output {data_dir} changed while "
                                  "writing; not replaced")
            os.rename(data_dir, old_dir)
            moved_old = True
        os.rename(tmp_dir, data_dir)
        placed = True
        os.replace(tmp, out)
    except BaseException:
        if placed:
            with contextlib.suppress(OSError):
                os.rename(data_dir, tmp_dir)
        if moved_old:
            with contextlib.suppress(OSError):
                os.rename(old_dir, data_dir)
        if made:
            shutil.rmtree(tmp_dir, ignore_errors=True)
        with contextlib.suppress(FileNotFoundError):
            tmp.unlink()
        raise
    if moved_old:
        try:
            shutil.rmtree(old_dir)
        except OSError as err:
            raise VtkhdfError(f"wrote {out}, but could not remove the "
                              f"replaced {data_dir}, now {old_dir}: "
                              f"{err}") from None


def link_or_copy(source: Path, dest: Path) -> OSError | None:
    """Hard link dest to source or, where the file system refuses (another
    file system, no hard links, not permitted), copy source with its
    permissions and times, as shutil.copy2. Returns the link's error if
    it copied, else None. A link shares the original's data, so neither
    must ever be opened for writing."""
    try:
        os.link(source, dest)
    except OSError as err:
        shutil.copy2(source, dest)
        return err
    return None


def write_merge(
        f: h5py.File, parts: list[MergePart], out: Path,
        overwrite: bool) -> tuple[int, int, int, OSError | None]:
    """Write a merge planned by prepare_merge, laid out as Neko writes a
    run: out holds the mesh and attributes of f, the latest input, and
    printf VDS over <name>.data/%b.h5 (merge_data_dir), whose <j>.h5 is
    the per-step file of output step j, hard linked or else copied
    (link_or_copy). source_files (the inputs relative to out's directory)
    and source_steps (the first and last step taken from each) record
    its origin. Returns (files linked, files copied, bytes copied, the
    first link error or None)."""
    sources = [path for part in parts for path in part.files]
    times = merged_times(parts)
    if len(sources) != len(times):
        raise VtkhdfError("internal: the merge parts have no per-step files; "
                          "plan them with prepare_merge")
    data_dir = merge_data_dir(out)
    check_merge_output(out, overwrite,
                       protected_paths(*(part.info for part in parts)))
    ref = parts[-1].info
    pattern = f"{data_dir.name}/%b.h5"
    names = [
        os.fsencode(
            os.path.relpath(os.path.abspath(part.info.path),
                            os.path.abspath(out.parent))) for part in parts
    ]
    linked = copied = nbytes = 0
    first_error = None
    with atomic_merge_output(out, data_dir, overwrite) as (tmp, tmp_dir):
        for j, source in enumerate(sources):
            error = link_or_copy(source, tmp_dir / f"{j}.h5")
            if error is None:
                linked += 1
                continue
            copied += 1
            nbytes += source.stat().st_size
            first_error = first_error or error
        with h5py.File(tmp, "w") as dst:
            write_temporal(
                dst, f, ref, times,
                lambda fld, src, group: write_printf_vds(
                    ref, fld, pattern, src, group))
            dst.attrs["source_files"] = np.array(names, dtype=np.bytes_)
            dst.attrs["source_steps"] = np.array(
                [[part.steps[0], part.steps[-1]] for part in parts],
                dtype=np.int64)
    return linked, copied, nbytes, first_error


def verify_merge(out: Path, parts: list[MergePart]) -> None:
    """Check a written merge before its inputs are deleted: out must read
    as a temporal file of the planned steps and times, every per-step file
    must hold its fields in the right shapes (check_sources), and output
    step j's file must be the size of the input step file it came from."""
    sources = [path for part in parts for path in part.files]
    with open_input(out) as f:
        info = inspect(f, out)
    if (not info.temporal or info.n_steps != len(sources)
            or not np.array_equal(info.times, merged_times(parts),
                                  equal_nan=True)):
        raise VtkhdfError(f"not deleting the inputs: {out} does not hold "
                          "the planned steps and times")
    try:
        checked = check_sources(info, range(info.n_steps))
    except VtkhdfError as err:
        raise VtkhdfError(f"not deleting the inputs: {err}") from None
    for (step, files, _), source in zip(checked, sources):
        if len(files) != 1 or os.stat(files[0]).st_size != os.stat(
                source).st_size:
            raise VtkhdfError(f"not deleting the inputs: step {step} of "
                              f"{out} is not the size of {source}")


def delete_input(info: FileInfo, files: list[Path]) -> tuple[int, str | None]:
    """Delete an input of a verified merge: its main file first, so that it
    no longer looks like a run, then the per-step files prepare_delete
    planned (any already gone are skipped), then its <stem>.data
    directory if that is empty. Returns the number of per-step files
    deleted and, if the directory was kept, the name of an entry left in
    it."""
    info.path.unlink()
    deleted = 0
    for path in files:
        with contextlib.suppress(FileNotFoundError):
            path.unlink()
            deleted += 1
    data_dir = merge_data_dir(info.path)
    if not data_dir.is_dir():
        return deleted, None
    with os.scandir(data_dir) as entries:
        left = next((entry.name for entry in entries), None)
    if left is None:
        data_dir.rmdir()
    return deleted, left


def write_manifest(path: Path, entries: list[str], overwrite: bool) -> None:
    """Write one path per line, atomically, as the file system's bytes."""
    with atomic_output(path, overwrite) as tmp:
        with open(tmp, "wb") as handle:
            handle.writelines(os.fsencode(entry) + b"\n" for entry in entries)


def write_extract(f: h5py.File, info: FileInfo, step: int, fields: list[str],
                  out: Path, overwrite: bool) -> None:
    """Write one step as a standalone non-temporal VTKHDF file: no Steps
    group, no VDS, the step's time kept as FieldData/Time."""
    if not info.temporal:
        raise VtkhdfError(f"{info.path} is not temporal: nothing to "
                          "extract")
    fields = select_fields(info, fields)
    check_sources(info, [step])
    check_output(out, overwrite, protected_paths(info))
    src_root = f["VTKHDF"]
    with atomic_output(out, overwrite) as tmp, h5py.File(tmp, "w") as dst:
        root = dst.create_group("VTKHDF")
        copy_attrs(src_root, root)
        copy_mesh(src_root, root)
        write_part_counts(info, root, 1)
        point_data = root.create_group("PointData")
        for fld in info.fields:
            if fld.name not in fields:
                continue
            out_ds = point_data.create_dataset(fld.name, (info.n_points, ) +
                                               fld.row_shape,
                                               dtype=fld.dtype)
            copy_attrs(src_root["PointData"][fld.name], out_ds)
            source, dset, row0 = step_source(info, fld, step)
            if fld.kind == "inline":
                copy_rows(f[dset], row0, info.n_points, out_ds)
            else:
                with open_input(source) as src:
                    copy_rows(src[dset], row0, info.n_points, out_ds)
        # A scalar dataspace is rejected by VTK, so Time has shape (1,).
        root.create_group("FieldData").create_dataset("Time",
                                                      data=np.array(
                                                          [info.times[step]],
                                                          dtype=np.float64))
        dst.attrs["source_file"] = np.bytes_(os.fsencode(info.path.name))
        dst.attrs["source_step"] = np.int64(step)


# --------------------------------------------------------------------------
# Sizes


def parse_size(text: str) -> int:
    """Bytes from a size as format_size prints it, or as typed: '512',
    '40M', '1.5G', '233.5MiB', '1.5 GiB' or '1023 B'. K, M, G, T and KiB,
    MiB, GiB, TiB are all powers of 1024, in any case; a fraction of a
    byte is dropped. KB, MB, GB, TB are refused as ambiguous.
    """
    match = SIZE_PATTERN.fullmatch(text)
    if match is None:
        raise VtkhdfError(f"invalid size {text!r}: expected a positive "
                          "number of bytes, optionally with K, M, G, T or "
                          "KiB, MiB, GiB, TiB (powers of 1024)")
    number, prefix, binary, _ = match.groups()
    if prefix and not binary and text.strip()[-1] in "bB":
        raise VtkhdfError(f"ambiguous size {text!r}: use {prefix.upper()}iB "
                          f"(or {prefix.upper()}) for powers of 1024")
    power = SIZE_UNITS.index(prefix.upper()) + 1 if prefix else 0
    nbytes = math.floor(Fraction(number) * 1024**power)
    if nbytes < 1:
        raise VtkhdfError(f"invalid size {text!r}: must be at least 1 byte")
    return nbytes


def format_size(nbytes: int, round_up: bool = False) -> str:
    """Bytes as a short string in powers of 1024 that parse_size reads
    back, e.g. '233.5 MiB'. With round_up, the printed value is rounded
    up at its precision, so parse_size(...) >= nbytes."""
    if nbytes < 1024:
        return f"{nbytes} B"
    power = 1
    while power < len(SIZE_UNITS) and nbytes >= 1024**(power + 1):
        power += 1
    scale = 1024**power
    tenths = (-(-10 * nbytes // scale) if round_up else round(
        Fraction(10 * nbytes, scale)))
    return f"{tenths // 10}.{tenths % 10} {SIZE_UNITS[power - 1]}iB"
