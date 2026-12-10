"""Produce production check-vol evidence for MATLAB test meshes."""
import hashlib
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

from radia.vol_check import LABEL_CONTRACT_SCHEMA, main


def check(mesh, boundary, material):
    report_path = mesh.with_suffix(".vol-check.json")
    mesh_hash = hashlib.sha256(mesh.read_bytes()).hexdigest()
    contract = {
        "schema": LABEL_CONTRACT_SCHEMA,
        "strict_labels": True,
        "required": {"materials": [material], "boundaries": [boundary]},
    }
    with TemporaryDirectory() as temporary:
        contract_path = Path(temporary) / "labels.json"
        contract_bytes = (json.dumps(contract, sort_keys=True) + "\n").encode("utf-8")
        contract_path.write_bytes(contract_bytes)
        raw = Path(temporary) / "report.json"
        status = main([str(mesh), "--strict-labels", "--contract", str(contract_path),
                       "--report-json", str(raw)])
        report = json.loads(raw.read_text(encoding="utf-8"))
    if status != 0 or report.get("passed") is not True:
        raise RuntimeError(f"Production check-vol rejected {mesh}")
    if hashlib.sha256(mesh.read_bytes()).hexdigest() != mesh_hash:
        raise RuntimeError(f"Mesh changed during check-vol: {mesh}")
    report.update(vol_file=mesh.name, mesh_sha256=mesh_hash,
                  contract_sha256=hashlib.sha256(contract_bytes).hexdigest())
    report["labels"].pop("contract_path", None)
    report_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    check(Path(sys.argv[1]), sys.argv[2], sys.argv[3])
