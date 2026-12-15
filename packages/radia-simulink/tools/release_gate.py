"""Verify exact results from the installed CPU toolbox."""
import re

CASES = {"cuboid", "opposed_cuboid_pair"}


def _require_bits(actual, reference):
    if (not isinstance(reference, list) or not reference
            or any(not isinstance(word, str) or not re.fullmatch(r"[0-9a-f]{16}", word)
                   for word in reference)
            or actual != reference):
        raise ValueError("Installed CPU result differs from the Python oracle")


def validate_lifecycle(result, fld, filament):
    if result.get("installed") is not True or result.get("uninstalled") is not True:
        raise ValueError("An install and uninstall readback is required")
    if result.get("cuda_runtime_loaded") is not False:
        raise ValueError("CPU acceptance must have a clean CUDA module inventory")
    routes = result.get("routes", {})
    if set(routes) != CASES or set(fld) != CASES:
        raise ValueError("Expected both fixed exterior Fld cases")
    for case, route in routes.items():
        for key in ("first_bits", "repeat_bits", "recovery_bits"):
            _require_bits(route.get(key), fld[case]["bits"])
        if route.get("far_pairs") != 0 or route.get("failure_cleanup") is not True:
            raise ValueError("CPU Fld lifecycle is incomplete")
    _require_bits(result.get("filament_real_bits"), filament["real_bits"])
    _require_bits(result.get("filament_imag_bits"), filament["imag_bits"])
