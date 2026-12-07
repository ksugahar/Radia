"""Number readers shared by every radia-mcp gate and workflow.

Each question about an input number is answered once here, so two gates that
read the same field refuse the same values with the same message. Readers
raise ``ValueError`` naming the field; predicates (``is_*``, ``parses_*``)
return a bool. Nothing here imports more than the standard library at module
load, so servers without numpy can use it.
"""

from __future__ import annotations

import math
from collections.abc import Iterable, Mapping, Sequence
from typing import Any


def finite_number(value: object, name: str, *, positive: bool = False, nonnegative: bool = False) -> float:
    """``value`` as a finite float; text and bools are parsed as ``float`` does."""
    try:
        parsed = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{name} must be numeric") from exc
    if not math.isfinite(parsed):
        raise ValueError(f"{name} must be finite")
    if positive and parsed <= 0.0:
        raise ValueError(f"{name} must be positive")
    if nonnegative and parsed < 0.0:
        raise ValueError(f"{name} must be nonnegative")
    return parsed


def strict_finite(value: Any, name: str, *, positive: bool = False) -> float:
    """``value`` as a finite float; a bool is refused, not read as 0/1."""
    if isinstance(value, bool):
        raise ValueError(f"{name} must be finite")
    try:
        result = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{name} must be finite") from exc
    if not math.isfinite(result):
        raise ValueError(f"{name} must be finite")
    if positive and result <= 0.0:
        raise ValueError(f"{name} must be positive")
    return result


def real_number(value: object, name: str, positive: bool = False) -> float:
    """An ``int`` or ``float`` (not a bool, not text) that is finite."""
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"{name} must be a finite real number")
    return finite_number(value, name, positive=positive)


def finite_field(mapping: Mapping[str, Any], key: str, alias: str | None = None) -> float:
    """``mapping[key]`` (or ``mapping[alias]``) as a finite float."""
    value = mapping.get(key)
    if value is None and alias is not None:
        value = mapping.get(alias)
    if value is None:
        raise ValueError(f"missing {key}")
    return finite_number(value, key)


def finite_values(values: object, name: str, count: int | None = None, *,
                  nonempty: bool = True) -> list[float]:
    """A sequence of finite floats; item ``i`` is reported as ``name[i]``."""
    if isinstance(values, (str, bytes, Mapping)) or not isinstance(values, Iterable):
        raise ValueError(f"{name} must be an array")
    result = [finite_number(item, f"{name}[{index}]") for index, item in enumerate(values)]
    if nonempty and not result:
        raise ValueError(f"{name} must be nonempty")
    if count is not None and len(result) != count:
        raise ValueError(f"{name} must contain {count} values")
    return result


def finite_field_values(mapping: Mapping[str, Any], key: str) -> list[float]:
    """``mapping[key]`` as a nonempty sequence of finite floats."""
    return finite_values(mapping.get(key), key)


def parse_finite_values(value: object) -> list[float] | None:
    """A nonempty sequence of finite floats, or ``None`` when it is not one."""
    try:
        return finite_values(value, "value")
    except ValueError:
        return None


def finite_or(value: object, default: float = math.nan) -> float:
    """``value`` as a finite float, or ``default`` when it is not one."""
    try:
        parsed = float(value)
    except (TypeError, ValueError):
        return default
    return parsed if math.isfinite(parsed) else default


def values_agree(values: Sequence[float], rtol: float) -> bool:
    """The spread of ``values`` is within ``rtol`` of their largest magnitude (at least 1)."""
    if len(values) <= 1:
        return True
    scale = max([1.0] + [abs(value) for value in values])
    return (max(values) - min(values)) <= rtol * scale


def is_finite_real(value: object, *, positive: bool = False, nonnegative: bool = False) -> bool:
    """An ``int`` or ``float`` (not a bool, not text) that is finite."""
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        return False
    number = float(value)
    return math.isfinite(number) and (not positive or number > 0.0) and (not nonnegative or number >= 0.0)


def parses_finite(value: object, *, positive: bool = False, nonnegative: bool = False) -> bool:
    """``float(value)`` succeeds and is finite (text and bools parse)."""
    number = finite_or(value)
    return math.isfinite(number) and (not positive or number > 0.0) and (not nonnegative or number >= 0.0)


def complex_pair(value: Any, name: str) -> complex:
    """A ``[real, imag]`` pair as a finite complex."""
    if not isinstance(value, Sequence) or isinstance(value, (str, bytes)) or len(value) != 2:
        raise ValueError(f"{name} must contain [real, imag]")
    return complex(strict_finite(value[0], name), strict_finite(value[1], name))


def finite_complex(value: Any, name: str) -> complex:
    """A real number or a ``[real, imag]`` pair as a finite complex."""
    if isinstance(value, Sequence) and not isinstance(value, (str, bytes)):
        return complex_pair(value, f"{name} complex pair")
    return complex(strict_finite(value, name), 0.0)


def time_axis(value: Any):
    """``time_s``: 2 to 2000 nonnegative, strictly increasing samples (numpy array)."""
    import numpy as np  # only the time-stepping workflows need numpy

    if not isinstance(value, Sequence) or isinstance(value, (str, bytes)) or len(value) < 2:
        raise ValueError("time_s must contain at least two samples")
    times = np.asarray([strict_finite(item, "time_s") for item in value], dtype=float)
    if times[0] < 0.0 or np.any(np.diff(times) <= 0.0):
        raise ValueError("time_s must be nonnegative and strictly increasing")
    if times.size > 2000:
        raise ValueError("time_s is limited to 2000 samples")
    return times
