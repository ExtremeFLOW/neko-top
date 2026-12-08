"""Tools for Inspection, extraction from, splitting and merging of Neko's
temporal VTKHDF output.

Neko and Neko-TOP write temporal VTKHDF output as a small main file,
<stem>.vtkhdf, holding the mesh and the step metadata, plus one HDF5 file
per output step, <stem>.data/<step>.h5, joined through virtual datasets.
This tool works on such output with bounded memory and never modifies it;
only merge --delete-inputs deletes it.

Usage:
    python3 vtkhdf_tools.py info FILE
    python3 vtkhdf_tools.py extract FILE (--step S | --time T)
                                      [-f FIELD [FIELD ...]] [-o OUT]
                                      [--overwrite]
    python3 vtkhdf_tools.py split FILE (--steps-per-chunk N
                                    | --time-window W | --max-size SIZE)
                                    [--dry-run] [--overwrite]
    python3 vtkhdf_tools.py merge FILE [FILE ...] [-o OUT] [--delete-inputs]
                                    [--dry-run] [--overwrite]

For every command, FILE is the first argument after the command name. This is
enforced so that a list supplied to --fields cannot be mistaken for FILE.

info
    Print the type and version, the steps and their time range, the mesh
    sizes and cell types, and every field with its dtype, components and
    storage (printf VDS, explicit VDS or inline). Then the sizes: main
    file, per-step files and total, the size of one step's files (min,
    mean and max if they differ), any missing or unreadable per-step
    files (excluded from the sizes), and the minimum split: the smallest
    --max-size split accepts, rounded up as printed, then in bytes. The
    per-step files are only stat'ed, never opened.

extract
    Write one step as a standalone, non-temporal VTKHDF file: the mesh, the
    step's point data with all data materialised (no virtual datasets) and
    the step's time as FieldData/Time. --step accepts negative values (-1
    is the last step); --time picks the nearest step and refuses a tie.
    --fields writes only the named fields (default all); a name repeated
    is written once, and an unknown one is an error. The default output
    is <input_dir>/<stem>_step_<s>.vtkhdf, with <s> zero-padded to the
    width of the last step index.

split
    Write chunks <stem>_steps_<a>-<b>.vtkhdf next to the input, each a
    temporal VTKHDF file for steps a..b (original times kept): a copy of
    the mesh plus point data as virtual datasets referencing the original
    per-step files, so no field data is copied. A manifest
    <stem>_steps_<a>-<b>.files lists the chunk and its per-step files
    relative to the input's directory, so that
        rsync -a --files-from=<manifest> <input_dir>/ HOST:DEST/
    ships exactly one self-contained chunk. Chunks hold N consecutive steps
    (--steps-per-chunk), the steps of each absolute time window
    [m W, (m+1) W) (--time-window, needs strictly increasing times), or as
    many steps as fit within SIZE bytes of estimated footprint, chunk file
    plus its per-step files (--max-size; info prints the smallest SIZE
    accepted as its minimum split).
    SIZE is bytes, optionally with K, M, G, T or KiB, MiB, GiB, TiB (all
    powers of 1024, any case, e.g. 40G or "233.5 MiB"); every size the
    tool prints is accepted. KB, MB, GB, TB are refused as ambiguous.
    A 1-step chunk also gets FieldData/Time, as VTK reads it as static.
    a and b are step indices of FILE, so a chunk can itself be split or
    extracted from. Every per-step file and every output name is validated
    before anything is written; --dry-run does the same validation and
    prints the plan but writes nothing.

merge
    Join the output of a restarted run into one temporal VTKHDF file. A
    run (re)started at global step N writes <stem>_<N>.vtkhdf, whose step
    j is global step N + j. FILE ... are such files, in any order, or one
    pattern <dir>/<stem> (or <dir>/<stem>.vtkhdf) standing for every
    <dir>/<stem>_<N>.vtkhdf. A restart supersedes everything from its
    first step on, so each input gives its steps up to the next input's
    N, the last one all of its steps: a step several inputs hold comes
    from the latest. E.g. <stem>_0.vtkhdf with global steps 0-8 and
    <stem>_5.vtkhdf with 5-10 give 0-4 from the first and 5-10 from the
    second. A warning names global steps no input has, superseded steps
    no later input has (which are dropped), a restart whose first time
    is not that of the step it replaces, and merged times that do not
    increase. All inputs need the same mesh, partitioning and fields, so
    a restart on another number of ranks cannot be merged; the mesh is
    compared value by value.
    The output OUT = <name>.vtkhdf is laid out as Neko writes a run
    without restarts, ready to ship with
        rsync -a <name>.vtkhdf <name>.data HOST:DEST/
    OUT holds the mesh of the latest input and the steps' times, and
    <name>.data/<j>.h5 is the per-step file of output step j: a hard link
    to the input's file, so no field data is copied and no space used,
    or a copy where the file system refuses a link (another file system,
    or not permitted). The plan says which it expects; never modify the
    linked files, as that modifies the originals. The default OUT is
    <dir>/<stem>.vtkhdf; inputs from several directories or stems need
    -o. --overwrite also replaces an existing <name>.data, but only that
    of an earlier merge (OUT exists and was written by merge), never a
    run's own.
    --delete-inputs deletes the inputs once OUT is written and verified
    (it reads as planned, every per-step file holds its fields, and each
    is the size of the input file it came from): each input file, then
    the per-step files of all its steps, including those the merge does
    not take, then its <stem>_<N>.data if that is empty. Hard-linked
    data live on in <name>.data. It is refused, before anything is
    written, if an input has per-step files outside its own .data
    directory. Split chunks of an input break when it is deleted.
    --dry-run validates and prints the plan, including what
    --delete-inputs would delete, but writes and deletes nothing.

An existing output is only replaced with --overwrite, and never if it is
the input or one of its per-step files. Nothing is deleted except by
merge --delete-inputs, and an earlier merge's <name>.data that
merge --overwrite replaces. Each output is written to a
temporary file (and directory) and moved into place, so an error never
leaves a partial output behind.

Errors are reported as a single line on stderr with exit status 1;
SIGTERM, SIGHUP and Ctrl-C remove any partial output and exit with
128 + the signal number. Set VTKHDF_TOOLS_TRACEBACK=1 to see the
traceback of an unexpected (internal) error.
Requires h5py and numpy (see requirements.txt).
"""

import contextlib
import os
import re
import shlex
import signal
import sys
import textwrap
from argparse import ArgumentParser, HelpFormatter, Namespace
from pathlib import Path

import numpy as np

from vtkhdf_backend import (Chunk, FileInfo, MergePart, VtkhdfError,
                            cell_types, copy_bytes, delete_input, find_step,
                            format_size, inspect, merge_data_dir,
                            merge_inputs, merge_output, merged_times,
                            open_input, parse_size, prepare_delete,
                            prepare_merge, prepare_split, protected_paths,
                            size_model, smallest_max_size, stat_sources,
                            step_files, step_label, strictly_increasing,
                            verify_merge, write_chunk, write_extract,
                            write_manifest, write_merge)

VTK_CELL_NAMES = {
    9: "VTK_QUAD",
    12: "VTK_HEXAHEDRON",
    70: "VTK_LAGRANGE_QUADRILATERAL",
    72: "VTK_LAGRANGE_HEXAHEDRON",
}
STORAGE_NAMES = {
    "printf": "printf VDS",
    "explicit": "explicit VDS",
    "inline": "inline",
}
MAX_MISSING_LISTED = 10
LABEL_WIDTH = len("minimum split") + 2
"""Column where info's values start: its longest label and two spaces."""


class Terminated(BaseException):
    """Raised by the SIGTERM/SIGHUP handler, so that partial outputs are
    removed on the way out."""

    def __init__(self, signum: int):
        super().__init__(signum)
        self.signum = signum


class Formatter(HelpFormatter):
    """argparse's help layout without line breaks at hyphens, which would
    split names such as per-step or --files-from."""

    def _split_lines(self, text: str, width: int) -> list[str]:
        return textwrap.wrap(re.sub(r"\s+", " ", text).strip(),
                             width,
                             break_on_hyphens=False)

    def _fill_text(self, text: str, width: int, indent: str) -> str:
        return textwrap.fill(re.sub(r"\s+", " ", text).strip(),
                             width,
                             initial_indent=indent,
                             subsequent_indent=indent,
                             break_on_hyphens=False)


def file_first_usage(command: ArgumentParser, *lines: str) -> str:
    """A command's usage with FILE right after the command name, as the tool
    requires; argparse's own lists positional arguments last. Each line
    after the first is aligned under FILE."""
    indent = " " * len(f"usage: {command.prog} ")
    head = " ".join(["%(prog)s FILE", *lines[:1]])
    return f"\n{indent}".join([head, *lines[1:]])


def parse_args(argv: list[str] | None = None) -> Namespace:
    parser = ArgumentParser(
        formatter_class=Formatter,
        description="Inspect, extract steps from, split and merge Neko's "
        "temporal VTKHDF output.",
        epilog="Run '%(prog)s COMMAND --help' for what a command does and "
        "its options.")
    commands = parser.add_subparsers(dest="command", required=True)

    info = commands.add_parser(
        "info",
        formatter_class=Formatter,
        help="describe a VTKHDF file and its per-step files",
        description="Describe a VTKHDF file and its per-step files: the "
        "time steps and their time range, the mesh, the fields, the disk "
        "space used, any missing per-step files, and the smallest chunk "
        "size 'split --max-size' accepts. Nothing is written.")
    info.usage = file_first_usage(info)
    info.add_argument("file",
                      type=Path,
                      metavar="FILE",
                      help="main .vtkhdf file")

    extract = commands.add_parser(
        "extract",
        formatter_class=Formatter,
        help="write one step as a static VTKHDF file",
        description="Write one step as a static VTKHDF file: a standalone "
        "file with the mesh and that step's data, which needs no per-step "
        "files, e.g. to fetch a single snapshot. Choose the step with "
        "--step or --time. FILE is left as it is.")
    extract.usage = file_first_usage(extract, "(--step S | --time T)",
                                     "[-f FIELD [FIELD ...]] [-o OUT]",
                                     "[--overwrite]")
    extract.add_argument("file",
                         type=Path,
                         metavar="FILE",
                         help="main .vtkhdf file")
    which = extract.add_mutually_exclusive_group(required=True)
    which.add_argument("--step",
                       type=int,
                       metavar="S",
                       help="step index; negative counts from the end")
    which.add_argument("--time",
                       type=float,
                       metavar="T",
                       help="pick the step nearest to this time")
    extract.add_argument("-f",
                         "--fields",
                         nargs="+",
                         metavar="FIELD",
                         help="field names to extract (FILE must come first)")
    extract.add_argument(
        "-o",
        "--output",
        type=Path,
        default=None,
        metavar="OUT",
        help="output file (default <input_dir>/<stem>_step_<s>.vtkhdf)")
    extract.add_argument("--overwrite",
                         action="store_true",
                         help="replace an existing output file")

    split = commands.add_parser(
        "split",
        formatter_class=Formatter,
        help="write chunks of steps that reference the originals",
        description="Write chunks of steps that reference the originals: "
        "each chunk <stem>_steps_<a>-<b>.vtkhdf holds steps a to b of FILE "
        "and uses FILE's per-step files, so no field data is copied. Next "
        "to it, <stem>_steps_<a>-<b>.files lists everything the chunk "
        "needs, for 'rsync --files-from'. Keep FILE and its per-step files "
        "until the chunks are transferred.")
    split.usage = file_first_usage(split, "(--steps-per-chunk N",
                                   "| --time-window W | --max-size SIZE)",
                                   "[--dry-run] [--overwrite]")
    split.add_argument("file",
                       type=Path,
                       metavar="FILE",
                       help="main .vtkhdf file")
    mode = split.add_mutually_exclusive_group(required=True)
    mode.add_argument("--steps-per-chunk",
                      type=int,
                      metavar="N",
                      help="N consecutive steps per chunk")
    mode.add_argument("--time-window",
                      type=float,
                      metavar="W",
                      help="one chunk per time window [m W, (m+1) W)")
    mode.add_argument(
        "--max-size",
        metavar="SIZE",
        help="largest footprint per chunk: bytes, or with K, M, G, T or "
        "KiB, MiB, GiB, TiB (powers of 1024), e.g. 40G or '233.5 MiB'")
    split.add_argument("--dry-run",
                       action="store_true",
                       help="validate and print the plan, write nothing")
    split.add_argument("--overwrite",
                       action="store_true",
                       help="replace existing chunks and manifests")

    merge = commands.add_parser(
        "merge",
        formatter_class=Formatter,
        help="join the output of a restarted run into one",
        description="Join the output of a restarted run into one: the "
        "files <stem>_<N>.vtkhdf, where N is the step a run started or "
        "restarted at, become <stem>.vtkhdf and <stem>.data, laid out like "
        "a run that was never restarted. Where files overlap, the latest "
        "restart wins. The per-step files are hard linked, or copied where "
        "that fails, so the inputs are kept unless --delete-inputs is "
        "given. Use --dry-run to see the plan first.")
    merge.usage = file_first_usage(merge, "[FILE ...] [-o OUT]",
                                   "[--delete-inputs] [--dry-run]",
                                   "[--overwrite]")
    merge.add_argument("files",
                       nargs="+",
                       type=Path,
                       metavar="FILE",
                       help="<stem>_<step>.vtkhdf files, or one pattern "
                       "<dir>/<stem> for all of them")
    merge.add_argument("-o",
                       "--output",
                       type=Path,
                       default=None,
                       metavar="OUT",
                       help="output file (default <dir>/<stem>.vtkhdf)")
    merge.add_argument("--delete-inputs",
                       action="store_true",
                       help="once the output is written and verified, "
                       "delete the input files and the per-step files of "
                       "all their steps")
    merge.add_argument("--dry-run",
                       action="store_true",
                       help="validate and print the plan, write nothing")
    merge.add_argument("--overwrite",
                       action="store_true",
                       help="replace the output of an earlier merge, its "
                       "per-step folder included")
    arguments = sys.argv[1:] if argv is None else argv
    if (len(arguments) >= 2
            and arguments[0] in {"info", "extract", "split", "merge"}
            and arguments[1] not in {"-h", "--help"}
            and arguments[1].startswith("-")):
        parser.error(f"{arguments[0]} requires FILE as its first argument")
    return parser.parse_args(arguments)


def print_warnings(info: FileInfo) -> None:
    for message in info.warnings:
        print(f"warning: {message}", file=sys.stderr)


def describe_rows(row_shape: tuple[int, ...]) -> str:
    if not row_shape:
        return "scalar"
    if len(row_shape) == 1:
        return f"{row_shape[0]} components"
    return "x".join(str(n) for n in row_shape) + " components"


def describe_time(info: FileInfo) -> str:
    if not info.temporal:
        return "no (static)"
    times = info.times
    finite = times[np.isfinite(times)]
    span = (f"t = {finite[0]:g} .. {finite[-1]:g}"
            if len(finite) else "no finite time")
    order = ("strictly increasing"
             if strictly_increasing(times) else "NOT strictly increasing")
    if len(finite) < len(times):
        order += f", {len(times) - len(finite)} non-finite"
    return f"yes: {info.n_steps} steps, {span}, {order}"


def sized(nbytes: int) -> str:
    return f"{format_size(nbytes)} ({nbytes} B)"


def row(label: str, text: str) -> None:
    """One line of info: the label, then text from column LABEL_WIDTH; an
    empty label continues the line above."""
    print(f"{label:<{LABEL_WIDTH}}{text}")


def print_sizes(f, info: FileInfo) -> None:
    """Sizes from stat only, and the minimum split: the smallest --max-size
    split accepts, from the same size_model split plans with."""
    main = info.path.stat().st_size
    row("main file", sized(main))
    if not any(fld.kind != "inline" for fld in info.fields):
        row("step files", "none (all point data inline)")
        row("total", sized(main))
        row("minimum split", "not possible: no per-step files to reference")
        return
    sizes, problems = stat_sources(info)
    bad = {path for _, path, _ in problems}
    complete = [
        s for s in range(info.n_steps)
        if not bad.intersection(step_files(info, s))
    ]
    row("step files", (f"{sized(sum(sizes.values()))} in {len(sizes)} "
                       f"files, {len(complete)} of {info.n_steps} steps "
                       "complete"))
    row("total", sized(main + sum(sizes.values())))
    per = [sum(sizes[p] for p in step_files(info, s)) for s in complete]
    if per and min(per) == max(per):
        row("per step", sized(per[0]))
    elif per:
        row("per step", (f"min {sized(min(per))}, mean "
                         f"{format_size(round(sum(per) / len(per)))},"))
        row("", f"max {sized(max(per))}")
    if problems:
        row("missing", (f"{len(problems)} file(s), excluded from the sizes "
                        "above:"))
        for step, path, why in problems[:MAX_MISSING_LISTED]:
            print(f"  step {step}: {path} ({why})")
        if len(problems) > MAX_MISSING_LISTED:
            print(f"  ... and {len(problems) - MAX_MISSING_LISTED} more")
    else:
        row("missing", "none")
    if not info.temporal:
        return
    smallest = smallest_max_size(*size_model(f, info, sizes))
    row("minimum split",
        f"{format_size(smallest, round_up=True)} ({smallest} B)")


def run_info(args: Namespace) -> None:
    with open_input(args.file) as f:
        info = inspect(f, args.file)
        types = cell_types(f)
        print_warnings(info)
        version = ".".join(str(v) for v in info.version) or "?"
        type_names = ", ".join(f"{t} ({VTK_CELL_NAMES.get(t, 'unknown')})"
                               for t in types)
        row("file", str(info.path))
        row("type", f"{info.vtk_type}, VTKHDF version {version}")
        row("temporal", describe_time(info))
        row("mesh",
            (f"{info.n_points} points, {info.n_cells} cells, "
             f"{info.n_conn} connectivity ids, {info.n_parts} part(s)"))
        row("cell types", type_names or "none")
        row("fields", str(len(info.fields)))
        width = max((len(fld.name) for fld in info.fields), default=0)
        for fld in info.fields:
            storage = STORAGE_NAMES[fld.kind]
            if fld.kind == "printf":
                storage += f" {fld.names[0]}"
            elif fld.kind == "explicit":
                storage += f" ({len(fld.names)} mappings)"
            print(f"  {fld.name:<{width}}  {str(fld.dtype):<8} "
                  f"{describe_rows(fld.row_shape):<13} {storage}")
        print_sizes(f, info)


def run_extract(args: Namespace) -> None:
    with open_input(args.file) as f:
        info = inspect(f, args.file)
        print_warnings(info)
        step = find_step(info, args.step, args.time)
        fields = args.fields or [fld.name for fld in info.fields]
        out = args.output
        if out is None:
            label = step_label(info.n_steps, step)
            out = info.path.parent / f"{info.path.stem}_step_{label}.vtkhdf"
        write_extract(f, info, step, fields, out, args.overwrite)
    print(f"extracted step {step} (t = {info.times[step]:g}) of "
          f"{info.path} -> {out} ({format_size(out.stat().st_size)})")


def describe_chunk(info: FileInfo, chunk: Chunk, footprint: str) -> None:
    steps, times = chunk.steps, info.times
    print(f"{chunk.path.name}  steps {steps[0]}-{steps[-1]} "
          f"({len(steps)})  t = {times[steps[0]]:g} .. "
          f"{times[steps[-1]]:g}  footprint {footprint}")
    source_dir = shlex.quote(f"{info.path.parent}/")
    print(f"  rsync -a --files-from={shlex.quote(str(chunk.manifest))} "
          f"{source_dir} HOST:DEST/")


def run_split(args: Namespace) -> None:
    max_size = None if args.max_size is None else parse_size(args.max_size)
    with open_input(args.file) as f:
        info = inspect(f, args.file)
        print_warnings(info)
        chunks, warnings = prepare_split(f,
                                         info,
                                         steps_per_chunk=args.steps_per_chunk,
                                         time_window=args.time_window,
                                         max_size=max_size,
                                         overwrite=args.overwrite)
        for message in warnings:
            print(f"warning: {message}", file=sys.stderr)
        print(f"split {info.path}: {info.n_steps} steps into "
              f"{len(chunks)} chunk(s)")
        if args.dry_run:
            for chunk in chunks:
                describe_chunk(info, chunk,
                               f"~{format_size(chunk.estimate)} (estimate)")
            print("dry run: nothing written")
            return
        protected = protected_paths(info)
        for chunk in chunks:
            write_chunk(f, info, chunk.steps, chunk.path, args.overwrite,
                        protected)
            write_manifest(chunk.manifest, [chunk.path.name, *chunk.files],
                           args.overwrite)
            footprint = chunk.path.stat().st_size + chunk.source_bytes
            describe_chunk(info, chunk, format_size(footprint))
            if max_size is not None and footprint > max_size:
                print(
                    f"warning: {chunk.path.name} footprint "
                    f"{format_size(footprint)} exceeds --max-size "
                    f"{format_size(max_size)}",
                    file=sys.stderr)


def describe_part(part: MergePart, first_out: int, to_copy: int) -> None:
    """One line of a merge plan: the output steps a part gives, from
    first_out on, where they come from, and whether its per-step files
    will be hard linked or (to_copy bytes of them) copied."""
    steps, times = part.steps, part.info.times
    how = (f"copy {format_size(to_copy)} (another file system)"
           if to_copy else "hard link")
    print(f"  steps {first_out}-{first_out + len(steps) - 1} <- "
          f"{part.info.path} steps {steps[0]}-{steps[-1]} ({len(steps)} of "
          f"its {part.info.n_steps}), t = {times[steps[0]]:g} .. "
          f"{times[steps[-1]]:g}, {how}")


def run_merge(args: Namespace) -> None:
    found = merge_inputs(args.files)
    out = args.output
    if out is None:
        out = merge_output([path for path, _ in found])
    with contextlib.ExitStack() as stack:
        files = [stack.enter_context(open_input(path)) for path, _ in found]
        inputs = [(inspect(f, path), first)
                  for f, (path, first) in zip(files, found)]
        for info, _ in inputs:
            print_warnings(info)
        parts, warnings = prepare_merge(files, inputs, out, args.overwrite)
        doomed = (prepare_delete([info for info, _ in inputs], out)
                  if args.delete_inputs else [])
        for message in warnings:
            print(f"warning: {message}", file=sys.stderr)
        times = merged_times(parts)
        data_dir = merge_data_dir(out)
        print(f"merge {len(parts)} file(s) into {out} and {data_dir}: "
              f"{len(times)} steps, t = {times[0]:g} .. {times[-1]:g}")
        first_out = 0
        for part, to_copy in zip(parts, copy_bytes(parts, out)):
            describe_part(part, first_out, to_copy)
            first_out += len(part.steps)
        if args.dry_run:
            for (info, _), victims in zip(inputs, doomed):
                print(f"  would delete {info.path} and {len(victims)} "
                      f"per-step file(s) in {merge_data_dir(info.path)}")
            print("dry run: nothing written or deleted")
            return
        linked, copied, nbytes, error = write_merge(files[-1], parts, out,
                                                    args.overwrite)
    if copied:
        print(f"warning: copied {copied} per-step file(s), "
              f"{format_size(nbytes)}, as hard linking failed: "
              f"{error.strerror or error}", file=sys.stderr)
    print(f"wrote {out} ({format_size(out.stat().st_size)}) and {data_dir}: "
          f"{linked} file(s) hard linked, {copied} copied")
    print(f"  rsync -a {shlex.quote(str(out))} {shlex.quote(str(data_dir))} "
          "HOST:DEST/")
    if not args.delete_inputs:
        return
    # The inputs are closed by now; delete only after a full check of OUT.
    verify_merge(out, parts)
    for (info, _), victims in zip(inputs, doomed):
        deleted, left = delete_input(info, victims)
        folder = merge_data_dir(info.path)
        kept = (f"removed {folder}" if left is None else
                f"kept {folder}, which still holds {left!r}")
        print(f"deleted {info.path} and {deleted} per-step file(s); {kept}")


def on_signal(signum: int, frame) -> None:
    raise Terminated(signum)


def main() -> None:
    args = parse_args()
    # Paths are printed as the file system's bytes, whatever the locale.
    sys.stdout.reconfigure(errors="surrogateescape")
    for name in ("SIGTERM", "SIGHUP"):
        if hasattr(signal, name):
            signal.signal(getattr(signal, name), on_signal)
    commands = {
        "info": run_info,
        "extract": run_extract,
        "split": run_split,
        "merge": run_merge,
    }
    try:
        commands[args.command](args)
    except (VtkhdfError, OSError) as error:
        print(f"error: {error}", file=sys.stderr)
        sys.exit(1)
    except Terminated as stop:
        print(f"error: terminated by {signal.Signals(stop.signum).name}",
              file=sys.stderr)
        sys.exit(128 + stop.signum)
    except KeyboardInterrupt:
        print("error: interrupted", file=sys.stderr)
        sys.exit(130)
    except Exception as error:  # last resort: no traceback for users
        if os.environ.get("VTKHDF_TOOLS_TRACEBACK"):
            raise
        print(f"error: internal error: {type(error).__name__}: {error}",
              file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
