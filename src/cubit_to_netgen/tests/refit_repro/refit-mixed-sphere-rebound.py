"""Compare Curve and refit on a tet/prism sphere with analytic projection."""
import hashlib
import json
import math
import sys
from pathlib import Path

import ngsolve as ng
import numpy as np
from netgen import occ
from netgen.meshing import BoundaryLayerParameters, Mesh


def measure(mesh, order, types, reference_sign):
    measure = {}
    rules = {kind: ng.IntegrationRule(kind, 2 * order + 4) for kind in types}
    points = mesh.MapToAllElements(rules, ng.VOL)
    jacobians = np.asarray(ng.specialcf.JacobianMatrix(3)(points)).reshape(-1, 3, 3)
    by_type = {kind: [] for kind in types}
    start = 0
    for element in mesh.Elements(ng.VOL):
        end = start + len(rules[element.type])
        by_type[element.type].append(jacobians[start:end])
        start = end
    assert start == len(jacobians)
    for kind, count in types.items():
        jac = np.asarray(by_type[kind])
        det = np.linalg.det(jac) * reference_sign[kind]
        scale = np.prod(np.linalg.norm(jac, axis=-2), axis=-1)
        scaled = np.divide(det, scale, out=np.zeros_like(det), where=scale > 0)
        measure[str(kind)] = {"elements": count, "minimum_scaled_jacobian": float(scaled.min()),
                              "sampled_invalid": int(np.any(det <= 0, axis=1).sum())}
    value = ng.Integrate(ng.CF(1), mesh, order=3 * order + 4)
    energy = ng.Integrate(ng.x**2, mesh, order=5 * order + 4)
    return {"volume_relative_error": abs(value / (4 * math.pi / 3) - 1),
            "energy_relative_error": abs(energy / (4 * math.pi / 15) - 1), "types": measure}


def run(scratch, output, bind_unit_sphere, refit):
    rows = []
    for maxh in (0.6, 0.35):
        solid = occ.Sphere(occ.Pnt(0, 0, 0), 1)
        solid.faces.name = "wall"
        path = scratch / f"refit-mixed-{maxh}.vol"
        occ.OCCGeometry(solid).GenerateMesh(
            maxh=maxh, boundary_layers=[BoundaryLayerParameters(boundary="wall", thickness=[0.04])]
        ).Save(str(path))
        for order in range(1, 6):
            native = Mesh(dim=3)
            native.Load(str(path))
            descriptors = {native.FaceDescriptor(i).surfnr
                           for i in range(1, native.GetNFaceDescriptors() + 1)}
            assert len(descriptors) == 1, descriptors
            bind_unit_sphere(native)
            native.Curve(order)
            mesh = ng.Mesh(native)
            types = {kind: sum(el.type == kind for el in mesh.Elements(ng.VOL))
                     for kind in {el.type for el in mesh.Elements(ng.VOL)}}
            assert {ng.ET.TET, ng.ET.PRISM} <= types.keys(), types
            # NGSolve's tetrahedron and prism reference maps have opposite orientation.
            signs = {kind: (-1 if kind == ng.ET.PRISM else 1) for kind in types}
            before = measure(mesh, order, types, signs)
            native.Save(str(scratch / f"rebound-{maxh}-p{order}-curve.vol"))
            stats = refit(native)
            after = measure(ng.Mesh(native), order, types, signs)
            native.Save(str(scratch / f"rebound-{maxh}-p{order}-refit.vol"))
            assert all(value["sampled_invalid"] == 0 for value in after["types"].values())
            if order >= 3:
                assert stats["edges_accepted"] > 0 and stats["faces_accepted"] > 0, stats
            rows.append({"maxh": maxh, "order": order, "curve": before,
                         "refit": after, "global_refit_counters": stats})
            output.write_text(json.dumps({
                "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                "comparisons": rows}, indent=2) + "\n", encoding="utf-8")
    coarse = [row for row in rows if row["maxh"] == 0.6 and row["order"] >= 3]
    curve = [row["curve"]["volume_relative_error"] for row in coarse]
    candidate = [row["refit"]["volume_relative_error"] for row in coarse]
    assert candidate[0] > candidate[1] > candidate[2], candidate
    assert candidate[2] < curve[2] and candidate[0] / candidate[2] > curve[0] / curve[2], (
        curve, candidate)


if __name__ == "__main__":
    extension, scratch, output = map(Path, sys.argv[1:])
    sys.path.insert(0, str(extension))
    from _netgen_curving import bind_unit_sphere, geometric_refit
    ng.SetNumThreads(1)
    scratch.mkdir(parents=True, exist_ok=True)
    with ng.TaskManager():
        run(scratch, output, bind_unit_sphere, geometric_refit)
