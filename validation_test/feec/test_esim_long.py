"""Long ESIM numerical regressions split from the fast contracts."""

import pytest

from tests.test_esim_envelope import (
    _validate_peak_envelope_matches_bessel,
    cell_solver,
)


pytestmark = pytest.mark.slow


def test_peak_envelope_matches_bessel(cell_solver):
    _validate_peak_envelope_matches_bessel(cell_solver)
