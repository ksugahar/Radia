"""Small shared readers answer the same way for every caller.

Guards: ``radia_mcp._shared.values`` and the list/pair readers added to
``radia_mcp._shared.numbers`` when near-copies were merged.
Assumes: nothing beyond the standard library.
"""

from __future__ import annotations

import pytest

from radia_mcp._shared.numbers import complex_pair, finite_values, values_agree
from radia_mcp._shared.values import (
    contains_in_order, first_present, json_object, name_list, nonempty_text, object_rows, payload_sha256,
    truthy,
)


def test_command_fragments_must_appear_in_order():
    commands = ["reset", "import step 'a.step'", "mesh volume all"]
    assert contains_in_order(commands, ["import step", "mesh volume"])
    assert not contains_in_order(commands, ["mesh volume", "import step"])


def test_names_come_from_text_lists_or_named_items():
    assert name_list("a; b, ,c") == ["a", "b", "c"]
    assert name_list([{"label": "p1"}, " p2 ", {"id": ""}]) == ["p1", "p2"]


def test_first_present_skips_none_and_flags_read_text():
    assert first_present({"a": None, "b": 0}, "a", "b") == 0
    assert (truthy("Yes"), truthy("off"), truthy(1)) == (True, False, True)


def test_rows_text_and_objects_are_refused_by_name():
    with pytest.raises(ValueError, match="cases must contain at least 2 objects"):
        object_rows([{}], "cases", 2)
    with pytest.raises(ValueError, match="label must be nonempty"):
        nonempty_text("  ", "label")
    with pytest.raises(TypeError):
        json_object("[1]")


def test_payload_digest_ignores_its_own_field():
    assert payload_sha256({"a": 1, "sha": "x"}, exclude="sha") == payload_sha256({"a": 1}, exclude="sha")


def test_list_and_pair_readers_name_the_bad_item():
    with pytest.raises(ValueError, match=r"b\[1\] must be numeric"):
        finite_values([1, "x"], "b")
    with pytest.raises(ValueError, match="b must contain 3 values"):
        finite_values([1, 2], "b", 3)
    with pytest.raises(ValueError, match=r"z must contain \[real, imag\]"):
        complex_pair([1.0], "z")
    assert values_agree([1.0, 1.0005], 1e-3) and not values_agree([1.0, 1.1], 1e-3)
