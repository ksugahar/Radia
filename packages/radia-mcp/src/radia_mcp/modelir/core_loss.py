"""Tabulated total core-loss density and versioned record validation."""

from .registration import require_schema_registration

from dataclasses import dataclass
from itertools import pairwise
from math import exp, log

from .._shared.numbers import is_finite_real
from .laws import _fail, _linear_table_value, _token, _value


_COLUMNS = ("frequencies", "rowCounts", "fluxDensities", "lossDensities")
_TOKENS = (("interpolation", "log_log"), ("extrapolation", "log_log_end_slope"),
           ("content", "total_core_loss"))


def _positive_increasing(values):
    return (values is not None and len(values) > 0
            and all(is_finite_real(value, positive=True) for value in values)
            and all(left < right for left, right in pairwise(values)))


def _check_table(frequencies, row_counts, flux_densities, loss_densities):
    if not _positive_increasing(frequencies):
        raise ValueError("frequencies require finite, positive, strictly increasing entries")
    if (row_counts is None or len(row_counts) != len(frequencies)
            or any(type(count) is not int or count < 2 for count in row_counts)):
        raise ValueError("rowCounts requires one integer of at least two per frequency")
    for name, values in (("fluxDensities", flux_densities), ("lossDensities", loss_densities)):
        if values is None or len(values) != sum(row_counts):
            raise ValueError(f"{name} length must equal the sum of rowCounts")
        start = 0
        for count in row_counts:
            stop = start + count
            if not _positive_increasing(values[start:stop]):
                raise ValueError(f"{name} requires finite, positive, strictly increasing values per curve")
            start = stop


@dataclass
class CoreLossTable:
    """Concatenated amplitude and volumetric loss curves ordered by frequency."""

    frequencies: list[float]
    row_counts: list[int]
    flux_densities: list[float]
    loss_densities: list[float]
    interpolation: str = "log_log"
    extrapolation: str = "log_log_end_slope"
    content: str = "total_core_loss"

    def __post_init__(self):
        _check_table(self.frequencies, self.row_counts, self.flux_densities, self.loss_densities)
        for name, expected in _TOKENS:
            if getattr(self, name) != expected:
                raise ValueError(f"{name} requires {expected}")


def _log_line(xs, ys, x):
    if x < xs[0]:
        xs, ys = xs[:2], ys[:2]
    return _linear_table_value(xs, ys, x)


def core_loss_density(table, flux_density, frequency):
    """Evaluate a validated table at a local peak flux amplitude and frequency."""
    if not is_finite_real(flux_density, nonnegative=True) or not is_finite_real(frequency, positive=True):
        raise ValueError("requires nonnegative finite flux density and positive finite frequency")
    if len(table.frequencies) == 1 and frequency != table.frequencies[0]:
        raise ValueError("frequency must match the single tabulated frequency")
    if flux_density == 0:
        return 0.0
    log_flux = log(flux_density)
    start = 0
    losses = []
    for count in table.row_counts:
        stop = start + count
        losses.append(_log_line(
            list(map(log, table.flux_densities[start:stop])),
            list(map(log, table.loss_densities[start:stop])), log_flux,
        ))
        start = stop
    if len(losses) == 1:
        return exp(losses[0])
    return exp(_log_line(list(map(log, table.frequencies)), losses, log(frequency)))


def validate_core_loss_tables(stage):
    require_schema_registration()
    from .usd_io import _stage_version

    version = _stage_version(stage, optional=True)
    if version is not None and version < (1, 1, 0):
        return
    names = {"coreLoss:" + name for name in _COLUMNS}
    names.update("coreLoss:" + name for name, _ in _TOKENS)
    for prim in stage.Traverse():
        authored = {prop.GetName() for prop in prim.GetAuthoredProperties()}
        if not prim.HasAPI("CoreLossTableAPI") and not authored.intersection(names):
            continue
        if not prim.HasAPI("MaterialAPI") or not prim.HasAPI("CoreLossTableAPI"):
            _fail(prim, "coreLoss", "requires MaterialAPI and CoreLossTableAPI")
        try:
            _check_table(*(_value(prim, "coreLoss:" + name) for name in _COLUMNS))
        except ValueError as exc:
            _fail(prim, "coreLoss", str(exc))
        for name, expected in _TOKENS:
            _token(prim, "coreLoss:" + name, (expected,))
