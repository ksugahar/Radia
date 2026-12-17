"""Evaluate classic CPU fields on the public stencil."""
import math
from pathlib import Path
import json

import numpy as np

VERTICES = np.array([[-1,-1,-1],[1,-1,-1],[1,1,-1],[-1,1,-1],
                     [-1,-1,1],[1,-1,1],[1,1,1],[-1,1,1]])
CASES = {
    "magnet": [.005,.005,.005],
    "thin": [.01,.01,.001],
    "rotated": [.01,.01,.001],
    "prisms": [.005,.005,.005],
    "current": [.005,.005,.005],
    "bar": [.01,.001,.001],
}
POLYHEDRA = {
    "tetrahedron": (VERTICES[[0,1,3,4]]*.005, [(0,1,2),(0,1,3),(0,2,3),(1,2,3)], 1/6),
    "pyramid": (VERTICES[:5]*.005, [(0,3,2,1),(0,1,4),(1,2,4),(2,3,4),(3,0,4)], 1/3),
}
CASES.update({name: [.005]*3 for name in POLYHEDRA})
MAGNET = [2e5,-4e5,8.5e5]
CURRENT = [3e6,-2e6,5e6]
RAYS = np.array([[.72,.51,.47],[-.89,.29,.35],[.03,.01,-1.],[-.44,-.82,.29]])
RAYS /= np.linalg.norm(RAYS, axis=1)[:, None]


def stencil(name):
    half = np.array(CASES[name])
    points = {"near": half*np.array([[1.3,.1,-.2],[1.3,1.4,-.23],[1.3,1.4,1.5]])}
    for ratio in (32.01, 64., 1000.):
        points[str(ratio)] = ratio*np.linalg.norm(half)*RAYS
    if name == "bar":
        # A public observation near the extended corner line.
        points["64.0"] = np.vstack((points["64.0"], [.65,.0010001,.0010002]))
        points["32.01"] = np.vstack((points["32.01"], [.333,.0010001,.0010002]))
        points["1000.0"] = np.vstack((points["1000.0"], [10.1,.0010001,.0010002]))
    if name in POLYHEDRA:
        vertices, _, _ = POLYHEDRA[name]
        center = vertices.mean(axis=0)
        radius = max(np.linalg.norm(vertices-center, axis=1))
        for ratio in (32.01, 64., 1000.):
            points[str(ratio)] = center + ratio*radius*RAYS
    return points


def measure(references, evaluate=None):
    import radia

    rows = {}
    radia.SetLengthRandomization(False)
    try:
        for name, dimensions in CASES.items():
            half = np.array(dimensions)
            magnetic = name not in {"current", "bar"}
            density = MAGNET if magnetic else CURRENT
            rotation = np.eye(3)
            if name == "rotated":
                rotation = np.array([[.6,-.8,0.],[.8,.6,0.],[0.,0.,1.]])
            vertices = VERTICES*half
            if name == "prisms":
                indices = ([0,1,2,4,5,6], [0,2,3,4,6,7])
                obj = radia.Compound([radia.Prism(vertices[i].tolist(), density) for i in indices])
            elif name in POLYHEDRA:
                vertices, _, _ = POLYHEDRA[name]
                obj = getattr(radia, name.capitalize())(vertices.tolist(), density)
            elif magnetic:
                obj = radia.Hexahedron((vertices @ rotation.T).tolist(), (rotation @ density).tolist())
            else:
                obj = radia.BoxCurrent([0.,0.,0.], (2*half).tolist(), density)
            for level, points in stencil(name).items():
                actual = np.asarray(radia.Field(obj, "H", points @ rotation.T)) @ rotation
                if evaluate is not None:
                    actual = evaluate(name, level, points, actual)
                reference = references[name][level]
                center, fraction = (np.zeros(3), 1)
                if name in POLYHEDRA:
                    vertices, _, fraction = POLYHEDRA[name]
                    center = vertices.mean(axis=0)
                scale = (np.linalg.norm(density)*8*np.prod(half)*fraction
                         /(4*math.pi*np.linalg.norm(points-center,axis=1)**(3 if magnetic else 2)))
                errors = np.linalg.norm(actual - reference["field"],axis=1)/scale
                rows[f"{name}-{level}"] = {"errors": errors.tolist(), "error": float(np.max(errors)),
                                          "reference_delta": float(np.max(np.array(reference["delta"])/scale))}
    finally:
        radia.SetLengthRandomization(True)
    return rows


def run(criterion, evaluate=None):
    from validation_adoption import threshold_verdict

    refs = json.loads(Path(__file__).with_name("reference.json").read_text(encoding="utf-8"))
    rows = measure(refs, evaluate)
    verdict = threshold_verdict(criterion, rows)
    return {"status": "passed" if verdict == "PASS" else "failed", "rows": rows}
