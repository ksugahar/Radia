"""Guards: check-vol measures volumes, areas and edge lengths of a curved .vol
with quadrature fine enough for its geometry order, so the CAD gate compares
the mesh, not a quadrature error.

A curved order-5 cylinder's volume read at NGSolve's default integration order
(5) is off by about 1e-6 relative; the reference here is the same integral at
order 30, converged to about 1e-14.

Assumes: NGSolve with netgen.occ is importable.
"""
import os
import json
from collections import Counter
import math

import pytest

if os.environ.get("RADIA_SOURCE_ONLY_CONTRACTS") == "1":
    pytest.skip("requires the NGSolve runtime", allow_module_level=True)

import ngsolve
from netgen.occ import Axes, Cylinder, OCCGeometry, Pnt, X, Z  # noqa: E402
from ngsolve import BBND, BND, CF, Integrate, Mesh, TaskManager  # noqa: E402

from radia.vol_check import LoadCheckedMesh  # noqa: E402

ORDER = 5
REFERENCE_ORDER = 30


def _curved_cylinder(path):
    body = Cylinder(Axes(Pnt(0, 0, 0), n=Z, h=X), r=0.05, h=0.04)
    body.mat("body")
    body.faces.name = "skin"
    body.edges.name = "rim"
    mesh = Mesh(OCCGeometry(body).GenerateMesh(maxh=0.04))
    mesh.Curve(ORDER)
    mesh.ngmesh.Save(str(path))
    return Mesh(str(path))


def test_curved_measures_match_converged_quadrature(tmp_path):
    vol = tmp_path / "cylinder.vol"
    with TaskManager():
        mesh = _curved_cylinder(vol)
        assert mesh.GetCurveOrder() == ORDER, mesh.GetCurveOrder()
        expected = {
            ("materials", "body", "ng_volume"): Integrate(CF(1), mesh, order=REFERENCE_ORDER),
            ("boundaries", "skin", "ng_area"): Integrate(CF(1), mesh, BND, order=REFERENCE_ORDER),
            ("edges", "rim", "ng_length"): Integrate(CF(1), mesh, BBND, order=REFERENCE_ORDER),
        }
    report = LoadCheckedMesh(str(vol), quality=False)[1]
    errors = {}
    for (group, name, key), reference in expected.items():
        entry = next(e for e in report[group] if e["name"] == name)
        errors[f"{group}.{name}.{key}"] = (entry[key], reference, entry[key] / reference - 1.0)
    bad = {k: v for k, v in errors.items() if not math.isclose(v[0], v[1], rel_tol=1e-11)}
    assert not bad, f"(actual, expected, relative error): {bad}"


def test_edge_regions_exclude_partitions_and_detect_missing_edge(tmp_path):
    vol = tmp_path / "cylinder.vol"
    with TaskManager():
        mesh = _curved_cylinder(vol)
        actual = Counter()
        lengths = Integrate(CF(1), mesh, BBND, order=REFERENCE_ORDER, element_wise=True)
        for element, length in zip(mesh.ngmesh.Elements1D(), lengths, strict=True):
            actual[element.index] += length
        assert actual
        sidecar = {
            "edges": {f"curve_{i}": length for i, length in actual.items()},
            "edge_regions": {f"curve_{i}": i for i in actual},
        }
        sidecar["edges"]["partition"] = sum(actual.values()) / 2
        reference = tmp_path / "edges.json"
        reference.write_text(json.dumps(sidecar), encoding="utf-8")
        report = LoadCheckedMesh(vol, reference, quality=False)[1]
        assert not any("edge" in warning.lower() for warning in report["warnings"])
        assert math.isclose(report["total_edge_length"]["cad"], sum(actual.values()))
        assert next(row for row in report["edges"] if row["name"] == "partition")[
            "cad_reference_status"
        ] == "outside_mesh_edge_topology"

        missing = next(iter(sidecar["edge_regions"]))
        sidecar["edge_regions"][missing] = max(actual) + 1
        reference.write_text(json.dumps(sidecar), encoding="utf-8")
        report = LoadCheckedMesh(vol, reference, quality=False)[1]
        assert not report["passed"]
        assert any(f'Edge "{missing}": -1.00e+02%' in warning for warning in report["warnings"])
        assert math.isclose(report["total_edge_length"]["error_pct"], 0.0, abs_tol=1e-8)
