"""The shared number readers accept and refuse the same values everywhere.

Guards: ``radia_mcp._shared.numbers``: which inputs each reader accepts, and
that a refusal names the field.
Assumes: nothing beyond the standard library.
"""

from __future__ import annotations

import math

import pytest

from radia_mcp._shared.numbers import (
    finite_field, finite_number, finite_or, finite_values, is_finite_real, parses_finite,
    real_number, strict_finite,
)


@pytest.mark.parametrize("value, kwargs, message", [
    ("x", {}, "gap must be numeric"),
    (math.inf, {}, "gap must be finite"),
    (0.0, {"positive": True}, "gap must be positive"),
    (-1.0, {"nonnegative": True}, "gap must be nonnegative"),
])
def test_finite_number_names_the_field_it_refuses(value, kwargs, message):
    with pytest.raises(ValueError, match=message):
        finite_number(value, "gap", **kwargs)


def test_text_parses_but_only_real_number_refuses_it():
    assert finite_number("1.5", "gap") == 1.5
    with pytest.raises(ValueError, match="finite real number"):
        real_number("1.5", "gap")


def test_a_bool_is_refused_by_the_strict_readers_only():
    assert finite_number(True, "flag") == 1.0
    with pytest.raises(ValueError):
        strict_finite(True, "flag")
    assert (is_finite_real(True), parses_finite(True)) == (False, True)


def test_a_field_is_read_by_key_or_alias_and_missing_is_named():
    assert finite_field({"camelCase": 2}, "snake_case", "camelCase") == 2.0
    with pytest.raises(ValueError, match="missing snake_case"):
        finite_field({}, "snake_case")


def test_values_must_be_nonempty_and_fallback_is_nan():
    with pytest.raises(ValueError, match="nonempty"):
        finite_values([], "response")
    assert math.isnan(finite_or("x")) and finite_or(math.inf, 0.0) == 0.0
