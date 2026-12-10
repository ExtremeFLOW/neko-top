"""Shared fixtures for the Neko-TOP case-file schema tests."""

from __future__ import annotations

import os
import sys
from pathlib import Path

import pytest

for _module in ("jsonschema", "referencing", "json5"):
    pytest.importorskip(_module)

TOP_ROOT = Path(
    os.environ.get("NEKO_TOP_SOURCE_DIR") or Path(__file__).resolve().parents[2]
)
sys.path.insert(0, str(TOP_ROOT / "scripts" / "python"))

import validate_case_schema as vcs  # noqa: E402


@pytest.fixture(scope="session")
def loaded():
    """Both projects' schemas, loaded and probed; skips if Neko's are not
    usable (the same condition run_schema_tests.py turns into exit 77)."""
    try:
        return vcs.load_all()
    except vcs.SchemaSetupError as exc:
        if os.environ.get("NEKO_TOP_REQUIRE_SCHEMA_TESTS") == "1":
            pytest.fail(str(exc), pytrace=False)
        pytest.skip(str(exc))
    except vcs.TopSchemaError as exc:
        pytest.fail(str(exc), pytrace=False)


@pytest.fixture(scope="session")
def registry(loaded):
    return loaded.registry


@pytest.fixture(scope="session")
def schemas(loaded):
    """`$id -> schema` for every Neko and Neko-TOP schema."""
    return loaded.schemas


@pytest.fixture(scope="session")
def validator(loaded):
    """Validator for the Neko-TOP collected root."""
    return loaded.validator


@pytest.fixture(scope="session")
def top_validator(loaded):
    """Validator for Neko-TOP's part of the root alone.

    The root is `allOf: [Neko's root, Neko-TOP's part]` (test_files checks
    that shape). The rules of Neko-TOP are tested on its part, so that a
    change of Neko's schemas shows up in one place only: the case files that
    Neko's root no longer accepts (test_case_files), which are then updated.
    """
    return vcs.strict_validator_class()(
        {"$ref": vcs.ROOT_IDS["neko-top"] + "#/allOf/1"},
        registry=loaded.registry)


@pytest.fixture(scope="session")
def top_dir(loaded):
    return loaded.top_dir


@pytest.fixture(scope="session")
def top_schemas(schemas):
    return {k: v for k, v in schemas.items() if k.startswith(vcs.TOP_PREFIX)}


@pytest.fixture(scope="session")
def neko_validator(registry, schemas):
    """Validator for Neko's own root, with the same registry."""
    return vcs.make_validator(registry, schemas, "neko")
