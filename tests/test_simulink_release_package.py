from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[1]


def test_ih_resident_start_requires_explicit_magnetic_mode_without_rewriting_it():
    """Source boundary contract; does not claim MATLAB or native execution."""
    source = (ROOT / "packages/radia-simulink/matlab/+radia/+simulink/ihResidentSFunction.m").read_text(encoding="utf-8")
    start = source.split("function start(block)\n", 1)[1].split("\nfunction ", 1)[0]
    assert "cfg=block.DialogPrm(1).Data;" in start
    guard = "if ~isfield(cfg,'bh_mode')\n    error('radia:ih:MissingMagneticMode','Explicit bh_mode is required.');\nend"
    assert guard in start
    assert start.index(guard) < start.index("radia_mex('cuda.ih','gpu','create',cfg)")
    # Any explicit mode, including nonlinear, reaches native unchanged.
    # Its runtime acceptance/rejection remains a separate native gate.
    assert start.count("cfg=") == 1
    assert "cfg.bh_mode=" not in source
    assert "cfg.('bh_mode')=" not in source


import importlib.util as _scratch_import
_scratch_spec = _scratch_import.spec_from_file_location(
    "repository_contract_scratch", Path(__file__).resolve().parents[1] / "tools/repository_contract_scratch.py")
_scratch_module = _scratch_import.module_from_spec(_scratch_spec)
_scratch_spec.loader.exec_module(_scratch_module)
isolated_engine_contract_scratch = _scratch_module.isolated_controller_scratch


def test_mex_build_verifier_rejects_missing_and_changed_binaries(tmp_path):
    verifier = load_module(
        "verify_radia_mex_build_test",
        ROOT / "packages/radia-simulink/tools" / "verify_radia_mex_provenance.py",
    )
    mex = tmp_path / "radia_mex.mexw64"
    mex.write_bytes(fake_x64_pe())
    with pytest.raises(RuntimeError, match="provenance is missing"):
        verifier.verify(mex)
    write_test_mex_provenance(tmp_path, "a" * 40)
    assert verifier.verify(mex) == "a" * 40
    mex.write_bytes(b"changed")
    with pytest.raises(RuntimeError, match="does not match"):
        verifier.verify(mex)


def load_module(name, path):
    import importlib.util

    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def write_test_mex_provenance(mex_dir, source_commit):
    import json
    import hashlib

    mex = mex_dir / "radia_mex.mexw64"
    data = {
        "schema": "radia.native-build-provenance.v1",
        "source_commit": source_commit,
        "source_dirty": False,
        "binary_name": mex.name,
        "binary_bytes": mex.stat().st_size,
        "binary_sha256": hashlib.sha256(mex.read_bytes()).hexdigest(),
    }
    (mex_dir / "radia_mex.mexw64.build.json").write_text(
        json.dumps(data), encoding="utf-8")


def fake_x64_pe():
    payload = bytearray(2048)
    payload[:2] = b"MZ"
    payload[60:64] = (128).to_bytes(4, "little")
    payload[128:132] = b"PE\0\0"
    payload[132:134] = (0x8664).to_bytes(2, "little")
    return bytes(payload)


def test_ih_direct_create_checks_linear_mode_before_gpu_initialization():
    source = (ROOT / "packages/radia-simulink/native/radia_cuda_ih.cu").read_text(encoding="utf-8")
    dispatch = source[source.index("void dispatchIh("):]
    guard = dispatch.index('text(field(in[1],"bh_mode"))!="linear"')
    assert dispatch.index('if(command=="create")') < guard < dispatch.index("mxInitGPU();")
    assert guard < dispatch.index("std::make_unique<Context>")
    bh_fields = dispatch.index('mxGetField(in[1],0,"bh_knots")||mxGetField(in[1],0,"bh_coefficients")')
    assert guard < bh_fields < dispatch.index("mxInitGPU();")
    assert bh_fields < dispatch.index("std::make_unique<Context>")
    context = source[source.index("struct ElementMaterial {"):source.index("struct QuadratureThermal {")]
    assert 'mxGetField(cfg,0,"bh_knots")' not in context
    assert 'mxGetField(cfg,0,"bh_coefficients")' not in context
