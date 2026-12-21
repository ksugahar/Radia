"""Build/staging contracts for Radia-owned Python CUDA payloads, not runtime acceptance."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
import re
import shutil

COMPONENTS = (("_gpu_csr", "csr_pcg_python.cpp", "csr_pcg_python_cuda.cu"),
              ("_gpu_resident_amg", "resident_amg_python.cpp", "resident_amg_cuda.cu"),
              ("_gpu_ams", "ams_python.cpp", "ams_python_cuda.cu"),
              ("_hdiv_cuda", "hdiv/hdiv_resident_python.cpp", "hdiv/hdiv_resident_python_cuda.cu"),
              ("_fem_cuda", "fem/fem_python.cpp", "fem/fem_python_cuda.cu"),
              ("_peec_fin_cuda", "peec_fin_python.cpp", "peec_fin_cuda.cu"))
LINUX_PEEC_COMPONENTS = (
    ("_peec_hacapk_cuda", None, "peec_bem/peec_hacapk_binding.cu"),
    ("_peec_bem_cuda", None, "peec_bem/peec_bem_binding.cu"),
)

MODULES = tuple(name for name, _, _ in COMPONENTS)
WINDOWS_ARCHITECTURES = ("75", "80", "86", "89", "90", "100", "120")
# Windows modules embed PTX for the oldest release target; Linux modules embed none.
WINDOWS_PTX_ARCHITECTURES = ("75",)
DIAGNOSTIC_FLAGS = ("fault_injection", "device_fault_injection", "lifecycle_diagnostic")


def verify_payload(binary_name, data, record, source_commit, architectures=WINDOWS_ARCHITECTURES,
                   ptx_architectures=WINDOWS_PTX_ARCHITECTURES):
    """Verify compiled artifact identity; a receipt does not prove a GPU solve."""
    if (record.get("schema") != "radia.native-build-provenance.v1"
            or record.get("source_commit") != source_commit
            or not re.fullmatch(r"[0-9a-f]{40}", source_commit)
            or record.get("source_dirty") is not False
            or record.get("binary_name") != binary_name
            or record.get("binary_sha256") != hashlib.sha256(data).hexdigest()
            or record.get("architectures") != list(architectures)
            or record.get("ptx_architectures") != list(ptx_architectures)
            or any(record.get(k) is not False for k in DIAGNOSTIC_FLAGS)):
        raise ValueError("Python GPU artifact source/hash/architecture/build-mode mismatch: " + binary_name)
    for field in ("source_hashes", "pybind_header_hashes"):
        values = record.get(field)
        if (not isinstance(values, dict) or not values
                or any(not isinstance(k, str) or not isinstance(v, str)
                       or not re.fullmatch(r"[0-9a-f]{64}", v)
                       or Path(k).is_absolute() or ".." in Path(k).parts for k, v in values.items())):
            raise ValueError("Python GPU source/header closure is missing or malformed: " + binary_name)
    return record


def stage(output, package, source_commit, suffix, *, linux=False):
    """Copy only verified owned binaries and public sidecars, never runtime DLLs."""
    output, package = Path(output), Path(package)
    verified = []
    modules = MODULES + tuple(row[0] for row in LINUX_PEEC_COMPONENTS) if linux else MODULES
    architecture, ptx = (("100",), ()) if linux else (WINDOWS_ARCHITECTURES, WINDOWS_PTX_ARCHITECTURES)
    for module in modules:
        binary = output / (module + suffix)
        receipt = Path(str(binary) + ".build.json")
        if binary.is_symlink() or receipt.is_symlink():
            raise ValueError("Python GPU staging refuses linked payloads")
        record = json.loads(receipt.read_text(encoding="utf-8"))
        verify_payload(binary.name, binary.read_bytes(), record, source_commit, architecture, ptx)
        verified.append((binary, receipt))
    # Fail before copying anything if a member or its provenance is invalid.
    for pair in verified:
        for path in pair:
            shutil.copyfile(path, package / path.name)
    return [p.name for pair in verified for p in pair]


if __name__ == "__main__":
    import argparse
    import sysconfig
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--package", type=Path, required=True)
    parser.add_argument("--source-commit", required=True)
    parser.add_argument("--linux", action="store_true", help="Stage the internal Linux GPU payload")
    args = parser.parse_args()
    print(json.dumps(stage(args.output, args.package, args.source_commit,
                           sysconfig.get_config_var("EXT_SUFFIX"), linux=args.linux)))
