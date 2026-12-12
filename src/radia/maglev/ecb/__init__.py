"""Eddy-current brake (ECB) force computation + frequency response."""

from .lorentz import (
    ComputeLorentzForceResultViaFoster,
    ComputeLorentzForceResultViaHCurlVolumeIntegralMethod,
    ComputeLorentzForceTorqueViaHCurlVolumeIntegralMethod,
    ComputeLorentzForceViaDirectScalar,
    ComputeLorentzForceViaFoster,
    ComputeLorentzForceViaFosterVerified,
    ComputeLorentzForceViaHCurlVolumeIntegralMethod,
)

__all__ = [
    "ComputeLorentzForceResultViaFoster",
    "ComputeLorentzForceResultViaHCurlVolumeIntegralMethod",
    "ComputeLorentzForceTorqueViaHCurlVolumeIntegralMethod",
    "ComputeLorentzForceViaDirectScalar",
    "ComputeLorentzForceViaFoster",
    "ComputeLorentzForceViaFosterVerified",
    "ComputeLorentzForceViaHCurlVolumeIntegralMethod",
]
