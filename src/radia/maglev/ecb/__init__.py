"""Eddy-current brake (ECB) force computation + frequency response."""

from .lorentz import (
    compute_lorentz_force_result_via_foster,
    compute_lorentz_force_result_via_hcurl_vim,
    compute_lorentz_force_torque_via_hcurl_vim,
    compute_lorentz_force_via_direct_scalar,
    compute_lorentz_force_via_foster,
    compute_lorentz_force_via_foster_verified,
    compute_lorentz_force_via_hcurl_vim,
)

__all__ = [
    "compute_lorentz_force_result_via_foster",
    "compute_lorentz_force_result_via_hcurl_vim",
    "compute_lorentz_force_torque_via_hcurl_vim",
    "compute_lorentz_force_via_direct_scalar",
    "compute_lorentz_force_via_foster",
    "compute_lorentz_force_via_foster_verified",
    "compute_lorentz_force_via_hcurl_vim",
]
