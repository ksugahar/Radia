"""Recompute the scalar surface-snapshot campaign and render its receipt."""

import argparse
import hashlib
from inspect import getsource
import json
from pathlib import Path
import subprocess

import numpy as np
from scipy.linalg import eigh

from pencil import condense, model, response

ROOT = Path(__file__).resolve().parent
from skin_band import demonstrate, extend, shifted

CASES = ("cylinder", "sphere", "square", "cube", "L-shape")
BUDGET = 17


def save(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    pending = path.with_suffix(".pending")
    pending.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n",
                       encoding="utf-8", newline="\n")
    pending.replace(path)


def checkpoint(root, name, calculate):
    path = root/f"{name}.json"
    if path.is_file():
        return json.loads(path.read_text(encoding="utf-8"))
    data = calculate()
    save(path, data)
    return data


def fixed(pencil, basis, s):
    values, vectors = eigh((basis.T*pencil.operator) @ basis)
    port = vectors.T @ (basis.T @ pencil.port)
    return 1-s*((port**2) @ (1/(1+values[:, None]*s)))/pencil.volume


def record(s, values, truth):
    return {
        "error": float(np.max(np.abs(values/truth-1))),
        "tail_slope": float(np.polyfit(np.log(s[-8:].imag), np.log(abs(values[-8:])), 1)[0]),
        "tail_coefficient_ratio_real_imag": [
            float((values[-1]*np.sqrt(s[-1])).real),
            float((values[-1]*np.sqrt(s[-1])).imag),
        ],
    }


def adaptive(pencil, s, bulk, curvature):
    """Build one projected pencil per sample and solve all bulk prefixes."""
    answers = np.empty((bulk.shape[1], len(s)), complex)
    for j, point in enumerate(s):
        surface = pencil.snapshots(point, curvature)
        surface /= np.linalg.norm(surface, axis=0)
        trial = np.column_stack((bulk, surface))
        mat = (trial.T*(1+point*pencil.operator)) @ trial
        port = trial.T @ pencil.port
        surfaces = np.arange(bulk.shape[1], trial.shape[1])
        for i in range(bulk.shape[1]):
            selection = np.r_[np.arange(i+1), surfaces]
            b = port[selection]
            answer = b @ condense(mat[np.ix_(selection, selection)], b, i+1)
            answers[i,j] = 1-point*answer/pencil.volume
    return answers


def low_frequency(pencil, exact, small):
    prefix = shifted(pencil, 0, 2)
    one = prefix[:, :1]
    rows = {}
    for name, basis in (("bulk CLN", one), ("rank-one block", one), ("cosh envelope", prefix)):
        t = (basis.T*pencil.operator) @ basis
        port = basis.T @ pencil.port
        coeffs = [1., *[
            (-1)**j*(port @ np.linalg.matrix_power(t, j-1) @ port)/pencil.volume
            for j in range(1, 4)
        ]]
        defects = np.abs(np.asarray(coeffs)-exact["moments"][:4])
        errors = []
        for s in small:
            if name == "rank-one block":
                y = fixed(pencil, one, np.array([s]))[0]
                errors.append(abs(y + pencil.area*np.sqrt(s)/(pencil.volume*(1+s))
                                  - exact["small"][len(errors)]))
            else:
                layer = pencil.snapshots(s) if name == "cosh envelope" else None
                _, state = response(pencil, s, one, layer, condensed=True)
                residual = pencil.port-(1+s*pencil.operator)*state
                errors.append(abs(s*((residual**2) @ (1/(1+s*pencil.operator)))/pencil.volume))
        rows[name] = dict(defects=defects.tolist(), slope=float(np.polyfit(
            np.log(small), np.log(errors), 1)[0]))
    return rows


def sweep(name, s, analytic, references):
    cells, order = (20, 3) if name == "L-shape" else (28, 4)
    pencil = model(name, cells, order)
    truth = analytic
    if truth is None:
        fine_cells = cells+4 if name == "L-shape" else cells+8
        levels = ((cells, order), (fine_cells, order), (fine_cells, order+1))
        refs = []
        for n, order in levels:
            refs.append(checkpoint(references, f"{name}-{n}-{order}", lambda: {
                "s": s.imag.tolist(), "response": complex_pairs(model(name,n,order).full(s)),
            }))
        assert all(ref["s"] == s.imag.tolist() for ref in refs)
        curves = [from_pairs(ref["response"]) for ref in refs]
        truth = curves[-1]
        convergence = [record(s, a, b)["error"] for a, b in zip(curves, curves[1:])]
    else:
        convergence = []
    zero = shifted(pencil, 0, BUDGET)
    shifts = np.r_[s[0].imag/10, np.geomspace(s[0].imag, s[-1].imag, 7), s[-1].imag*10]
    shift_bases = [shifted(pencil, w, BUDGET) for w in shifts]
    rows = {key: {} for key in ("bulk CLN", "best shifted CLN", "bulk + greedy", "bulk + surface")}
    basis = zero[:, :1]
    for count in range(1, BUDGET+1):
        if count >= 2:
            rows["bulk CLN"][count] = record(s, fixed(pencil, zero[:, :count], s), truth)
            candidates = [dict(shift=float(w), **record(s, fixed(pencil, b[:, :count], s), truth))
                          for w, b in zip(shifts, shift_bases)]
            rows["best shifted CLN"][count] = min(candidates, key=lambda row: row["error"])
            rows["bulk + greedy"][count] = record(s, fixed(pencil, basis, s), truth)
        if count == BUDGET:
            break
        mat = (basis.T*pencil.operator) @ basis
        port = basis.T @ pencil.port
        coordinates = np.linalg.solve(np.eye(len(port))+s[:, None, None]*mat,
                                      np.broadcast_to(port, (len(s),len(port)))[...,None])
        defects = np.empty(len(s))
        for first in range(0, len(s), 6):
            block = slice(first, first+6)
            state = basis @ coordinates[block, :, 0].T
            residual = pencil.port[:, None]-(1+pencil.operator[:, None]*s[block])*state
            defects[block] = np.linalg.norm(residual, axis=0)
        for index in np.argsort(defects)[::-1]:
            expanded = extend(basis, pencil.state(s[index].imag))
            if expanded.shape[1] > basis.shape[1]:
                basis = expanded
                break
        else:
            break
    for curvature in range(1+{"sphere": 1, "cylinder": 3}.get(name, 0)):
        method = "bulk + surface" if not curvature else f"surface + {curvature} curvature"
        curves = adaptive(pencil, s, zero[:, :BUDGET-1-curvature], curvature)
        rows[method] = {i+2+curvature: record(s, values, truth) for i, values in enumerate(curves)}
    diagnostics = dict()
    if name == "cylinder":
        b = zero[:, :2]
        differences = []
        for point in s:
            layer = pencil.snapshots(point)
            a, _ = response(pencil, point, b, layer)
            c, _ = response(pencil, point, b, layer, condensed=True)
            differences.append(abs(a-c))
        diagnostics["condensation_max_absolute"] = max(differences)
    print(f"Finished {name}", flush=True)
    return dict(rows=rows, cells=cells, order=order, convergence=convergence,
                predicted_coefficient=pencil.area/pencil.volume,
                reference=record(s, truth, truth), diagnostics=diagnostics)


def complex_pairs(values):
    return np.column_stack((np.real(values), np.imag(values))).tolist()


def from_pairs(values):
    parts = np.asarray(values)
    return parts[:,0]+1j*parts[:,1]


def wolfram(scratch, omega, small):
    inputs = dict(omega=omega.tolist(), small=small.tolist(), degree=4)
    key = hashlib.sha256(json.dumps(inputs, sort_keys=True).encode()).hexdigest()[:16]
    target = scratch/f"oracle-{key}.json"
    if not target.is_file():
        source = scratch/f"oracle-input-{key}.json"
        pending = target.with_suffix(".pending")
        save(source, inputs)
        subprocess.run(["wolframscript", "-file", str(ROOT/"surface_reference.wls"),
                        str(source), str(pending)], check=True)
        json.loads(pending.read_text(encoding="utf-8"))
        pending.replace(target)
    return json.loads(target.read_text(encoding="utf-8"))


def main():
    from ngsolve import SetNumThreads
    from render_surface import render
    from time_domain import time_domain
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scratch", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--render-only", action="store_true")
    args = parser.parse_args()
    output = ROOT/"surface.json"
    if not args.render_only:
        SetNumThreads(args.threads)
        args.scratch.mkdir(parents=True, exist_ok=True)
        omega = 2*np.geomspace(.03,300,121)**2
        small = np.geomspace(.002,.03,14)
        s = 1j*omega
        ref = wolfram(args.scratch, omega, small)
        source_key = hashlib.sha256(
            "".join(map(getsource, (sweep, adaptive, record, fixed))).encode()
            +Path(__file__).with_name("pencil.py").read_bytes()
        ).hexdigest()[:12]
        cases = {
            name: checkpoint(args.scratch, f"{name}-{source_key}", lambda: sweep(
                name, s, from_pairs(ref[name]["harmonic"]) if name in ref else None,
                args.scratch)) for name in CASES
        }
        low = {name: low_frequency(model(name, 2, 4, graded_mesh=False), ref[name], small)
               for name in ("cylinder","slab")}
        rectangle = checkpoint(args.scratch, "rectangle", lambda: demonstrate(
            (0.8, 0.5), tensor_only=True))
        time_key = hashlib.sha256(
            Path(__file__).with_name("time_domain.py").read_bytes()
            +(ROOT/"surface_step.wls").read_bytes()
        ).hexdigest()[:12]
        time = checkpoint(args.scratch, f"time-{source_key}-{time_key}", lambda: time_domain(
            model("cube",24,3), s, args.scratch))
        save(output, dict(omega=omega.tolist(), small=small.tolist(), cases=cases, low=low,
                          rectangle=rectangle, time=time))
    render(json.loads(output.read_text(encoding="utf-8")), ROOT/"surface.md")


if __name__ == "__main__":
    main()
