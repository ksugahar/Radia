"""plate_response.py -- alpha(s) frequency sweep + drag/lift crossover.

Helper utilities for ECB plate design: sweep alpha(s) over a frequency band,
identify the drag peak (where -Im[alpha/V] is max) and the lift crossover
(where Re[alpha/V] = 0.5).
"""
from __future__ import annotations

import math
import numpy as np

from ..mixed_galerkin.alpha import ComputeMixedAdmittance, ComputePolarizabilityFromAdmittance
