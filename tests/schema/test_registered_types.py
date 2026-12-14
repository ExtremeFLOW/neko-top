"""Objectives, constraints, designs and solvers of a user-registered type.

A `type` that is not a built-in name is looked up among the types that user
code registered with `register_objective`, `register_constraint`,
`register_design` or `register_optimizer`. The schemas cannot know those
types, so they accept any other `type` string with free keys, and check the
built-in types in full. The allocators compare `trim(type)` with the
built-in names case-sensitively, so only a built-in name with or without
trailing blanks is the built-in type; a built-in name in another case, with
other separators or with leading blanks is a legal registered name.

Like test_tables, the rows are checked against Neko-TOP's part of the root
alone (the `top_validator` fixture).
"""

from __future__ import annotations

import pytest

from schema_helpers import DEL, build, error_paths, errors, short

S, U = "steady", "unsteady"

# The four places a registered type can appear, with the edits that make the
# rest of the fixture valid around it. (family, base, path, other edits)
PLACES = {
    "objective": (S, "optimization.objectives[0]", {}),
    "constraint": (S, "optimization.constraints[0]", {}),
    # A non-Brinkman design cannot carry the volume constraint.
    "design": (S, "optimization.design", {"optimization.constraints": DEL}),
    # The steepest descent solver takes no constraints, a registered one
    # may; the fixture with mma is used.
    "solver": (S, "optimization.solver", {}),
}

# Free keys of every JSON kind, nested too.
FREE_KEYS = {"my_real": 1.5, "my_integer": 2, "my_string": "x",
             "my_list": [1, "a", {"b": None}], "my_object": {"c": [True]},
             "mask_name": 3, "weight": "not a number", "mapping": "none"}


def registered(family: str, type_name, **keys):
    """The fixture with an entry of `type_name` and `keys` at the family's
    place."""
    base, path, other = PLACES[family]
    entry = {"type": type_name, **keys} if type_name is not DEL else keys
    return build(base, {**other, path: entry})


# --------------------------------------------------------------------------- #
# Accepted: a registered type with arbitrary keys. (id, family, type, keys)
# --------------------------------------------------------------------------- #
ACCEPTED = [
    # The rows that test_tables rejected while the factories had no
    # fallback: these names are now valid registered types.
    ("objective_drag", "objective", "drag", {}),
    ("constraint_perimeter", "constraint", "perimeter", {}),
    ("solver_gradient_flow", "solver", "gradient_flow", {}),
    ("design_my_design", "design", "my_design", {}),
]
for _family in PLACES:
    ACCEPTED += [
        (f"{_family}_with_free_keys", _family, f"my_{_family}", FREE_KEYS),
        # The names of 1d_beam, mma and the registry unit tests.
        (f"{_family}_name_with_digits", _family, f"{_family}_2d", {}),
        (f"{_family}_64_characters", _family, "t" * 64, {}),
        # Trailing blanks are trimmed before the registry is searched.
        (f"{_family}_64_characters_and_blanks", _family,
         "t" * 64 + " " * 2, {}),
    ]
# Built-in names embedded in a longer name are other names.
ACCEPTED += [
    ("objective_builtin_prefix", "objective", "scalar_mixing_2", {}),
    ("constraint_builtin_prefix", "constraint", "volume_fraction", {}),
    ("design_builtin_prefix", "design", "brinkman_ramp", {}),
    ("solver_builtin_prefix", "solver", "mma_gpu", {}),
]
# A built-in name in another case, with other separators or with leading
# blanks is not a built-in name: the allocators compare case-sensitively
# and register_* refuses only the exact names.
_LOOKALIKES = {
    "objective": ["Viscous_Dissipation", "scalar-mixing",
                  "brinkman dissipation", "BRINKMANDISSIPATION",
                  " scalar_mixing"],
    "constraint": ["Volume", "VOLUME", " volume"],
    "design": ["Brinkman", "SIMPLE", " brinkman"],
    "solver": ["MMA", "Mma", "steepest-descent", "SteepestDescent", " mma"],
}
for _family, _names in _LOOKALIKES.items():
    ACCEPTED += [(f"{_family}_lookalike_{_index}", _family, _type, {})
                 for _index, _type in enumerate(_names)]
ACCEPTED += [
    ("objective_beam_weight", "objective", "beam_weight", {}),
    ("constraint_beam_stress", "constraint", "beam_stress",
     {"name": "stress_con_1", "global_index": 1, "sigma_max": 250e6}),
    ("solver_registered_with_base_keys", "solver", "my_optimizer",
     {"max_iterations": 50}),
]


@pytest.mark.parametrize("row", ACCEPTED, ids=[row[0] for row in ACCEPTED])
def test_registered_type_is_accepted(top_validator, validator, row):
    name, family, type_name, keys = row
    instance = registered(family, type_name, **keys)
    found = errors(top_validator, instance)
    assert not found, f"{name}: {short(found)}"
    found = errors(validator, instance)
    assert not found, f"{name}: {short(found)}"


# --------------------------------------------------------------------------- #
# Rejected. (id, family, type or DEL, keys, fragment of the error path)
# --------------------------------------------------------------------------- #
_WHERE = {"objective": "objectives[0]", "constraint": "constraints[0]",
          "design": "optimization.design", "solver": "optimization.solver"}
# The built-in names with trailing blanks are the built-in types, which
# trim(type) selects: they do not pass as registered types.
_TRAILING_BLANKS = {
    "objective": ["scalar_mixing ", "brinkman_dissipation" + " " * 3],
    "constraint": ["volume "],
    "design": ["brinkman ", "simple "],
    "solver": ["mma ", "steepest_descent" + " " * 2],
}
REJECTED = []
for _family, _where in _WHERE.items():
    REJECTED += [
        (f"{_family}_without_type", _family, DEL, {"my_key": 1}, _where),
        (f"{_family}_empty_type", _family, "", {}, _where),
        # Empty once trimmed.
        (f"{_family}_blank_type", _family, " " * 3, {}, _where),
        (f"{_family}_type_not_a_string", _family, 3, {}, _where),
        # A registered name is held in 64 characters: a longer one never
        # matches.
        (f"{_family}_type_65_characters", _family, "t" * 65, {}, _where),
    ]
    REJECTED += [(f"{_family}_trailing_blanks_{_index}", _family, _type, {},
                  _where)
                 for _index, _type in enumerate(_TRAILING_BLANKS[_family])]
REJECTED += [
    ("simple_design", "design", "simple", {}, "optimization.design"),
]


@pytest.mark.parametrize("row", REJECTED, ids=[row[0] for row in REJECTED])
def test_rejected(top_validator, row):
    name, family, type_name, keys, where = row
    paths = error_paths(top_validator, registered(family, type_name, **keys))
    assert paths, f"{name} is accepted"
    assert any(where in path for path in paths), (
        f"{name}: rejected, but not at {where}: {sorted(paths)}")


# --------------------------------------------------------------------------- #
# A built-in type with one bad parameter does not pass as a registered type:
# each row edits a valid entry of a fixture. (id, base, edits, where)
# --------------------------------------------------------------------------- #
BUILT_IN_WITH_A_BAD_PARAMETER = [
    ("volume_unknown_key", S, {"optimization.constraints[0].my_key": 1},
     "constraints[0]"),
    ("volume_limit_boolean", S, {"optimization.constraints[0].limit": True},
     "constraints[0]"),
    ("volume_without_limit", S, {"optimization.constraints[0].limit": DEL},
     "constraints[0]"),
    ("scalar_mixing_unknown_key", S,
     {"optimization.objectives[0].my_key": 1}, "objectives[0]"),
    ("scalar_mixing_without_phi_ref", S,
     {"optimization.objectives[0].phi_ref": DEL}, "objectives[0]"),
    ("viscous_dissipation_weight_string", S,
     {"optimization.objectives[1].weight": [1.0, "2"]}, "objectives[1]"),
    ("brinkman_dissipation_unknown_key", U,
     {"optimization.objectives[0].my_key": 1}, "objectives[0]"),
    ("brinkman_design_unknown_key", S, {"optimization.design.my_key": 1},
     "optimization.design"),
    ("brinkman_design_domain_type", S,
     {"optimization.design.domain.type": "box"}, "optimization.design"),
    ("mma_unknown_key", S, {"optimization.solver.my_key": 1},
     "optimization.solver"),
    ("mma_max_iterations_real", S,
     {"optimization.solver.max_iterations": 1.5}, "optimization.solver"),
    ("steepest_descent_unknown_key", U, {"optimization.solver.my_key": 1},
     "optimization.solver"),
]


@pytest.mark.parametrize("name, base, edits, where",
                         BUILT_IN_WITH_A_BAD_PARAMETER,
                         ids=[row[0] for row in BUILT_IN_WITH_A_BAD_PARAMETER])
def test_built_in_type_with_a_bad_parameter(top_validator, name, base, edits,
                                            where):
    found = errors(top_validator, build(base, {}))
    assert not found, f"the {base} fixture is invalid: {short(found)}"
    paths = error_paths(top_validator, build(base, edits))
    assert paths, f"{name} is accepted"
    assert any(where in path for path in paths), (
        f"{name}: rejected, but not at {where}: {sorted(paths)}")


# --------------------------------------------------------------------------- #
# brinkman_dissipation_objective.f90:210-219 and volume_constraint.f90:
# 305-311 abort unless the design is the Brinkman design.
# --------------------------------------------------------------------------- #
def test_registered_design_rejects_the_volume_constraint(top_validator):
    instance = build(S, {"optimization.design": {"type": "my_design"}})
    paths = error_paths(top_validator, instance)
    assert any("constraints[0]" in path for path in paths), sorted(paths)


def test_registered_design_rejects_brinkman_dissipation(top_validator):
    instance = build(U, {"optimization.design": {"type": "my_design"}})
    paths = error_paths(top_validator, instance)
    assert any("objectives[0]" in path for path in paths), sorted(paths)


def test_registered_design_takes_other_functionals(top_validator):
    instance = build(S, {"optimization.design": {"type": "my_design"},
                         "optimization.constraints[0]":
                         {"type": "my_constraint"}})
    found = errors(top_validator, instance)
    assert not found, short(found)


def test_brinkman_design_takes_registered_functionals(top_validator):
    instance = build(U, {"optimization.objectives[1]":
                         {"type": "my_objective", "weight": [1, 2]}})
    found = errors(top_validator, instance)
    assert not found, short(found)
