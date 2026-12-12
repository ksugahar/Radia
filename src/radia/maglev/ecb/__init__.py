"""Eddy-current brake (ECB) force computation + frequency response."""

from .lorentz import (
    ComputeLorentzForceResultViaFoster,
    ComputeLorentzForceResultViaHCurlVIM,
    ComputeLorentzForceTorqueViaHCurlVIM,
    ComputeLorentzForceViaDirectScalar,
    ComputeLorentzForceViaFoster,
    ComputeLorentzForceViaFosterVerified,
    ComputeLorentzForceViaHCurlVIM,
)

__all__ = [
    "ComputeLorentzForceResultViaFoster",
    "ComputeLorentzForceResultViaHCurlVIM",
    "ComputeLorentzForceTorqueViaHCurlVIM",
    "ComputeLorentzForceViaDirectScalar",
    "ComputeLorentzForceViaFoster",
    "ComputeLorentzForceViaFosterVerified",
    "ComputeLorentzForceViaHCurlVIM",
]
