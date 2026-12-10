"""Every case file of the repository against the schemas, in two layers.

The files are the `*.case` files below `examples/` and `tests/` that git
tracks, which includes the fixtures of this directory. There is no table of
known failures: a case file that a schema rejects is fixed.

**Neko's layer.** A Neko-TOP case is a Neko case: every file passes Neko's
own root. When Neko's schemas change, the case files are updated and this
module is not. Only the `EXPECTED_REJECTED` fixtures are left out.

**Neko-TOP's layer.** Every file passes Neko-TOP's part of the root (the
`top_validator` fixture), with two kinds of exception, neither of which is a
list of files to fix:

* the `EXPECTED_REJECTED` fixtures are built to make the code abort, and the
  schema must reject each at the path of that abort;
* a case of an example with a driver of its own (`DRIVER_TYPE "custom"` in
  the CMakeLists.txt of its directory, see `vcs.has_custom_driver`) is read
  by code the Neko-TOP schemas do not describe, so only Neko's layer applies.
"""

from __future__ import annotations

import os
import subprocess
from pathlib import Path

import pytest

import validate_case_schema as vcs
from schema_helpers import FIXTURES, TOP_ROOT, error_paths, errors, short


def tracked_case_files() -> list[str]:
    """The case files git tracks; every one on disk if this is no checkout.

    Local runs leave generated, ignored case files behind (for example under
    examples/benchmark), which are nobody's to fix.
    """
    try:
        out = subprocess.run(
            ["git", "ls-files", "-z", "--", "examples", "tests"],
            cwd=TOP_ROOT, capture_output=True, text=True, check=True).stdout
        names = [n for n in out.split("\0") if n.endswith(".case")]
    except (OSError, subprocess.CalledProcessError):
        names = []
    if not names:
        names = [p.relative_to(TOP_ROOT).as_posix()
                 for top in ("examples", "tests")
                 for p in (TOP_ROOT / top).rglob("*.case")]
    return sorted(n for n in names if (TOP_ROOT / n).is_file())


CASE_FILES = tracked_case_files()

# --------------------------------------------------------------------------- #
# Fixtures built to make the code abort: file -> (fragment of the path of the
# error that must be reported, what the code does).
# --------------------------------------------------------------------------- #
EXPECTED_REJECTED = {
    "tests/unit/sensitivity/unsteady_variable_timestep.case": (
        "variable_timestep",
        "an unsteady run with case.time.variable_timestep aborts "
        "(simulation.f90:283)"),
    "tests/unit/sensitivity/unsteady_variable_timestep_without_timestep.case":
    ("variable_timestep",
     "the same abort, without the `timestep` that caps the first step"),
    "tests/unit/sensitivity/unsteady_exact_output_time.case": (
        "exact_output_time",
        "an unsteady run with case.time.exact_output_time aborts "
        "(simulation.f90:289-297) before Neko asks for a variable timestep"),
    "tests/unit/sensitivity/unsteady_steady_component.case": (
        "simulation_components",
        "an unsteady run with a `steady` simulation component aborts "
        "(simulation.f90:301-303)"),
    "tests/unit/sensitivity/brinkman_dissipation_dealias_mismatch.case": (
        "dealias_sensitivity",
        "dealias_sensitivity and dealias_forcing differ "
        "(brinkman_dissipation_objective.f90:162)"),
}

NEKO_CASE_FILES = [n for n in CASE_FILES if n not in EXPECTED_REJECTED]
TOP_CASE_FILES = [n for n in NEKO_CASE_FILES
                  if not vcs.has_custom_driver(TOP_ROOT / n)]


# --------------------------------------------------------------------------- #
# Neko's layer: a Neko-TOP case is a Neko case.
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("name", NEKO_CASE_FILES, ids=NEKO_CASE_FILES)
def test_case_file_passes_nekos_schema(neko_validator, name):
    """If this fails after a change of Neko's schemas, update the case file:
    the simulation it describes is no longer one Neko accepts."""
    instance = vcs.parse_case(TOP_ROOT / name, strict_syntax=False)
    found = errors(neko_validator, instance)
    assert not found, f"{name}: {short(found)}"


# --------------------------------------------------------------------------- #
# Neko-TOP's layer
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("name", TOP_CASE_FILES, ids=TOP_CASE_FILES)
def test_case_file_passes_neko_tops_schema(top_validator, name):
    """If this fails, fix the case file (or the schema, if the code does
    read what the file says)."""
    instance = vcs.parse_case(TOP_ROOT / name, strict_syntax=False)
    found = errors(top_validator, instance)
    assert not found, f"{name}: {short(found)}"


@pytest.mark.parametrize("name", sorted(EXPECTED_REJECTED))
def test_abort_fixture_is_rejected(top_validator, name):
    fragment, _ = EXPECTED_REJECTED[name]
    instance = vcs.parse_case(TOP_ROOT / name, strict_syntax=False)
    paths = error_paths(top_validator, instance)
    assert any(fragment in p for p in paths), (
        f"{name} is not rejected at {fragment}: {sorted(paths)}")


def test_expected_rejected_names_existing_files():
    assert set(EXPECTED_REJECTED) <= set(CASE_FILES), sorted(
        set(EXPECTED_REJECTED) - set(CASE_FILES))


def test_the_fixtures_are_valid():
    names = {p.relative_to(TOP_ROOT).as_posix()
             for p in FIXTURES.glob("*.case")}
    assert {"tests/schema/fixtures/topopt_steady.case",
            "tests/schema/fixtures/topopt_unsteady.case",
            "tests/schema/fixtures/neko_driver.case"} <= names
    assert names <= set(TOP_CASE_FILES)


def neko_examples(neko_dir: Path) -> list[Path]:
    """Case files of the Neko tree the schemas come from, if there is one."""
    env = os.environ.get("NEKO_SOURCE_DIR")
    candidates = [Path(env)] if env else []
    candidates += [neko_dir.parents[i] for i in (1, 2, 3) if
                   len(neko_dir.parents) > i]
    for root in candidates:
        found = sorted((root / "examples").rglob("*.case"))
        if found:
            return found
    return []


def test_nekos_own_examples_still_pass(validator, neko_validator, loaded):
    """A case that Neko's root accepts and that has no Neko-TOP key is
    accepted by the Neko-TOP root."""
    files = neko_examples(Path(loaded.neko_dir))
    if not files:
        pytest.skip("no Neko examples next to the Neko schemas "
                    "(set NEKO_SOURCE_DIR)")
    checked = 0
    for path in files:
        try:
            instance = vcs.parse_case(path)
        except ValueError:
            continue
        if error_paths(neko_validator, instance):
            continue
        checked += 1
        assert not error_paths(validator, instance), str(path)
    assert checked > 10


def test_neko_only_cases_of_this_repository_pass(validator):
    """Cases that Neko-TOP ships without an `optimization` object."""
    for name in ("examples/easy-E/easy-E_1.case",
                 "examples/thermal_mix_channel/laminar.case",
                 "examples/thermal_mix_channel/turbulent.case",
                 "tests/schema/fixtures/neko_driver.case"):
        instance = vcs.parse_case(TOP_ROOT / name)
        assert not error_paths(validator, instance), name
