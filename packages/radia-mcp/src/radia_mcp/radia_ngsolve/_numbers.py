"""Number readers shared by the radia_ngsolve gates and 2D workflows.

Each question about an input number is answered once here, so two gates that
read the same field refuse the same values with the same message.
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from typing import Any


def finite_number(value: object, name: str, *, positive: bool = False) -> float:
    """``value`` as a finite float (positive when asked); bools read as 0/1."""
    try:
        parsed = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{name} must be numeric") from exc
    if not math.isfinite(parsed):
        raise ValueError(f"{name} must be finite")
    if positive and parsed <= 0.0:
        raise ValueError(f"{name} must be positive")
    return parsed


def strict_finite(value: Any, label: str) -> float:
    """``value`` as a finite float; a bool is refused, not read as 0/1."""
    if isinstance(value, bool):
        raise ValueError(f"{label} must be finite")
    try:
        result = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{label} must be finite") from exc
    if not math.isfinite(result):
        raise ValueError(f"{label} must be finite")
    return result


def finite_complex(value: Any, label: str) -> complex:
    """A real number or a ``[real, imag]`` pair as a finite complex."""
    if isinstance(value, Sequence) and not isinstance(value, (str, bytes)):
        if len(value) != 2:
            raise ValueError(f"{label} complex pair must contain [real, imag]")
        return complex(strict_finite(value[0], label), strict_finite(value[1], label))
    return complex(strict_finite(value, label), 0.0)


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
