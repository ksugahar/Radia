"""Guards: receipt content/options/provenance fail before FE/GPU entry and relocation.

Assumes: reports are synthetic transport fixtures, not checker or GPU acceptance.
The build-host oracle separately executes the authoritative installed checker.
"""
import base64
import copy
import gzip
import hashlib
import importlib.util
import json
import os
from importlib import metadata
import sys
import types
from pathlib import Path
import pytest

ROOT=Path(__file__).resolve().parents[1]

def api(monkeypatch):
    package = types.ModuleType("_hdiv_receipt_test")
    package.__path__ = []

    def require_release_route(route):
        # Open only the excluded setup route to exercise its receipt checks.
        assert route == "hdiv-prepared-setup"

    package._require_release_route = require_release_route
    monkeypatch.setitem(sys.modules, package.__name__, package)
    spec=importlib.util.spec_from_file_location(f"{package.__name__}.hdiv_gpu",ROOT/"packages/radia-gpu/src/radia_gpu/hdiv_gpu.py")
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module);return module


@pytest.mark.parametrize("name",["hex_pair","tet_pyramid_hex"])
def test_committed_receipt_still_binds_the_fixture(name, monkeypatch):
    base = ROOT / "tests/fixtures/hdiv"
    receipt = (base / f"{name}.receipt.json").read_bytes()
    provenance = json.loads((base / f"{name}.receipt.json.provenance.json").read_bytes())
    args = (
        (base / f"{name}.vol").read_bytes(),
        (base / f"{name}.labels.json").read_bytes(),
        receipt,
        hashlib.sha256(receipt).hexdigest(),
        provenance,
    )
    module = api(monkeypatch)
    producer = json.loads(receipt)["ngsolve_version"]
    runtime = module.metadata.version("ngsolve-radia")
    if runtime != producer:
        with pytest.raises(ValueError, match="checker/runtime ABI mismatch"):
            module._verify_mesh_receipt(*args)
    # Check the original evidence under its recorded ABI, independently of
    # whether the installed CPU SDK can consume that historical GPU receipt.
    monkeypatch.setattr(module.metadata, "version", lambda name: producer)
    module._verify_mesh_receipt(*args)


def fixture(tmp_path,compressed=False):
    data=(ROOT/"tests/fixtures/hdiv/hex_pair.vol").read_bytes()
    if compressed:data=gzip.compress(data,mtime=0)
    mesh=tmp_path/("relocated.vol.gz" if compressed else "relocated.vol");mesh.write_bytes(data)
    contract=tmp_path/"caller-labels.json"
    labels=dict(schema="radia.vol-label-contract.v1",required=dict(materials=["body"],boundaries=["exterior"]),allowed=dict(materials=["body"],boundaries=["exterior"]))
    contract.write_text(json.dumps(labels))
    producer="C:/producer/input/mesh.vol"+(".gz" if compressed else "")
    report=dict(schema="radia.vol-check.v1",passed=True,warnings=[],vol_file=producer,json_file=None,
        cad_reference=dict(available=False,auto_discovered=False),
        labels=dict(schema=labels['schema'],passed=True,strict_labels=True,warnings=[],required=labels['required'],allowed=labels['allowed']),
        quality=dict(passed=True,warnings=[]),boundary_domain_ownership=dict(issues=[]),
        versions=dict(radia="5.4.7",ngsolve="6.2.2608"))
    checker=dict(distribution="radia",version="5.4.7",record_sha256="b"*64)
    value=dict(schema="radia.checked-vol-receipt.v1",checker=checker,ngsolve_version="6.2.2608",python_version="recorded-only",
        argv=["C:/producer/python.exe","-m","radia.vol_check",producer,"--strict-labels","--contract","C:/producer/input/labels.json","--format","json"],
        returncode=0,mesh_sha256=hashlib.sha256(data).hexdigest(),contract_sha256=hashlib.sha256(contract.read_bytes()).hexdigest())
    receipt=tmp_path/"check.receipt.json"
    return mesh,contract,receipt,value,report


def pins(receipt,value,report):
    raw=json.dumps(report).encode();value['report_base64']=base64.b64encode(raw).decode();value['report_sha256']=hashlib.sha256(raw).hexdigest()
    receipt.write_text(json.dumps(value))
    return dict(mesh_check_receipt=receipt,mesh_check_receipt_sha256=hashlib.sha256(receipt.read_bytes()).hexdigest(),
        mesh_check_provenance=copy.deepcopy({k:value[k] for k in ('checker','argv','ngsolve_version')}))


@pytest.mark.parametrize('compressed',[False,True])
def test_valid_receipt_relocates_and_preserves_compressed_snapshot(tmp_path,monkeypatch,compressed):
    module=api(monkeypatch);mesh,contract,receipt,value,report=fixture(tmp_path,compressed);options=pins(receipt,value,report)
    monkeypatch.setattr(module.metadata,'version',lambda name:'6.2.2608')
    expected=mesh.read_bytes()
    def initialize(self,snapshot,law,order,aca,curve_order,images,q2_deformation,lattice_byte_limit):
        assert snapshot.name==('mesh.vol.gz' if compressed else 'mesh.vol')
        assert snapshot.read_bytes()==expected
    monkeypatch.setattr(module.PreparedHDivNonlinear,'_initialize',initialize)
    module.PreparedHDivNonlinear(mesh,{},backend='gpu',label_contract=contract,**options)


@pytest.mark.parametrize("mutation, rejection", [
    pytest.param("mesh", "content mismatch: mesh_sha256", id="mesh"),
    pytest.param("contract", "content mismatch: contract_sha256", id="contract"),
    pytest.param("report", "raw report SHA256 mismatch", id="report"),
    pytest.param("options", "canonical argv/default options mismatch", id="options"),
    pytest.param("checker", "approved provenance mismatch: checker", id="checker"),
    pytest.param("quality", "authoritative component failed: quality", id="quality"),
    pytest.param("strict", "strict label contract was not executed", id="strict"),
    pytest.param("warnings", "authoritative report did not pass", id="warnings"),
    pytest.param("digest", "external receipt SHA256 mismatch", id="digest"),
    pytest.param("cad", "must not use unbound sibling CAD", id="cad"),
    pytest.param("abi", "checker/runtime ABI mismatch", id="abi"),
    pytest.param("provenance", "Externally approved checker provenance is required", id="provenance"),
    pytest.param("duplicate", "Duplicate checked-mesh JSON key", id="duplicate"),
    pytest.param("nonfinite", "Nonfinite checked-mesh JSON", id="nonfinite"),
])
def test_bad_receipt_cannot_reach_workflow_native_or_fe(tmp_path,monkeypatch,mutation,rejection):
    module=api(monkeypatch);mesh,contract,receipt,value,report=fixture(tmp_path)
    if mutation=='quality':report['quality']['passed']=False
    if mutation=='strict':report['labels']['strict_labels']=False
    if mutation=='warnings':report['warnings']=['finding']
    if mutation=='cad':report['cad_reference']['available']=True
    if mutation=='options':value['argv']+=['--no-quality']
    if mutation=='abi':value['ngsolve_version']='0.0.0'
    options=pins(receipt,value,report)
    if mutation=='mesh':mesh.write_bytes(b'modified')
    if mutation=='contract':contract.write_bytes(b'{}')
    if mutation=='report':
        value['report_base64']=base64.b64encode(b'{}').decode();receipt.write_text(json.dumps(value));options['mesh_check_receipt_sha256']=hashlib.sha256(receipt.read_bytes()).hexdigest()
    if mutation=='checker':options['mesh_check_provenance']['checker']['record_sha256']='c'*64
    if mutation=='digest':options['mesh_check_receipt_sha256']='0'*64
    if mutation=='provenance':options['mesh_check_provenance']={}
    if mutation in ('duplicate','nonfinite'):
        receipt.write_text('{"schema":"radia.checked-vol-receipt.v1","schema":"again"}' if mutation=='duplicate' else '{"value":NaN}')
        options['mesh_check_receipt_sha256']=hashlib.sha256(receipt.read_bytes()).hexdigest()
    monkeypatch.setattr(module.metadata,'version',lambda name:'6.2.2608')
    touched=[]
    monkeypatch.setattr(module,'_prepare_device_components',lambda *a,**kw:touched.append('device-staging'))
    def native_constructor(*args, **kwargs):
        touched.append('native-constructor')
        raise AssertionError('Native constructor before receipt')
    native = types.SimpleNamespace(_ResidentHDiv=native_constructor,
                                   _ResidentBHMaterial=native_constructor)
    def native_import(name):
        touched.append(name)
        raise AssertionError('Native import before receipt')
    gpu = types.ModuleType(f'{module.__package__}.gpu')
    gpu._native = native_import
    monkeypatch.setitem(sys.modules, gpu.__name__, gpu)
    monkeypatch.setitem(sys.modules, 'radia.gpu', gpu)
    monkeypatch.setitem(sys.modules, '_hdiv_cuda', native)
    import builtins
    original=builtins.__import__
    def guarded(name,*args,**kwargs):
        if name in ('ngsolve','radia.gpu','_hdiv_cuda') or (name == 'gpu' and '_native' in (args[2] if len(args)>2 else ())):
            touched.append(name);raise AssertionError('Workflow import before receipt')
        return original(name,*args,**kwargs)
    monkeypatch.setattr(builtins,'__import__',guarded)
    with pytest.raises(ValueError, match=rejection):
        module.PreparedHDivNonlinear(mesh,{},backend='gpu',label_contract=contract,**options)
    with pytest.raises(ValueError, match=rejection):
        module.PreparedHDivNonlinear.FromBHTable(mesh,[],backend='gpu',label_contract=contract,**options)
    with pytest.raises(ValueError, match=rejection):
        module.PrepareHDivDeviceSetup(mesh,backend='gpu',label_contract=contract,**options)
    assert touched==[],touched


def test_setup_publisher_stages_fp64_without_a_precision_option(tmp_path, monkeypatch):
    from contextlib import nullcontext

    module = api(monkeypatch)
    mesh = tmp_path / "body.vol"
    monkeypatch.setattr(module, "_checked_mesh_snapshot",
                        lambda *args: nullcontext((mesh, "mesh-hash", "contract-hash")))
    native = object()
    gpu = types.ModuleType(f"{module.__package__}.gpu")
    gpu._native = lambda name: native
    monkeypatch.setitem(sys.modules, gpu.__name__, gpu)

    charge_gram = {"compression": "dense"}
    def stage(path, order, backend, *, aca, compression, curve_order, precision):
        assert (path, backend, precision) == (mesh, native, "fp64")
        return dict(family="affine-tet", dofs=1, charge_gram=charge_gram,
                    evaluation_tables={}, material_budget={}, rhs_operator=[], mean_operator=[])

    monkeypatch.setattr(module, "_prepare_device_components", stage)
    options = dict(backend="gpu", label_contract=None, mesh_check_receipt=None,
                   mesh_check_receipt_sha256=None, mesh_check_provenance=None,
                   gram_compression="dense")
    result = module.PrepareHDivDeviceSetup(mesh, **options)
    assert result["charge_gram"] == charge_gram
    with pytest.raises(TypeError, match="Precision"):
        module.PrepareHDivDeviceSetup(mesh, Precision="fp32", **options)


def test_fp32_pair_products_reject_a_hex_only_mesh(monkeypatch):
    pytest.importorskip("ngsolve")
    module = api(monkeypatch)
    mesh = ROOT / "tests/fixtures/hdiv/hex_pair.vol"
    with pytest.raises(ValueError, match="tetrahedral touching/near blocks"):
        module._prepare_device_components(mesh, 1, None, aca=None, compression="dense", precision="fp32")
