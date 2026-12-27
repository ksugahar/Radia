"""Compare a passive fixed Galerkin realization and an adaptive-transfer AAA fit."""

import json
from pathlib import Path
import subprocess

import numpy as np
from scipy.interpolate import AAA
from scipy.linalg import eigh

from pencil import response


def time_domain(pencil, s, scratch):
    from skin_band import extend, shifted

    bulk = shifted(pencil, 0, 4)
    fixed = bulk
    snapshot_rates = np.geomspace(s[0].imag, s[-1].imag, 8)
    for rate in snapshot_rates:
        snapshot = pencil.snapshots(rate)[:,0].real
        fixed = extend(fixed, snapshot)
    eigenvalues, vectors = eigh((fixed.T*pencil.operator) @ fixed)
    port = (vectors.T @ (fixed.T @ pencil.port))**2/pencil.volume
    fixed_poles = -1/eigenvalues
    fixed_residues = port/eigenvalues**2
    fixed_dc = 1.0

    def samples(points):
        return np.array([response(pencil, point, bulk, pencil.snapshots(point), True)[0]
                         for point in points])

    abscissas = np.r_[0, np.geomspace(s[0].imag/10, s[-1].imag*10, 180)]
    fit = AAA(abscissas, np.r_[1., samples(abscissas[1:]).real],
              rtol=1e-9, max_terms=45)
    target = samples(s)
    check = 1j*np.r_[0, np.geomspace(s[0].imag/100, s[-1].imag*100, 401)]
    times = 1/np.geomspace(s[-1].imag, s[-1].imag/100, 50)
    source = scratch/"step-input.json"
    oracle = scratch/"step-oracle.json"
    specification = json.dumps(dict(times=times.tolist(), coefficient=pencil.area/pencil.volume))
    if not oracle.is_file() or not source.is_file() or source.read_text(encoding="utf-8") != specification:
        source.write_text(specification, encoding="utf-8", newline="\n")
        script = Path(__file__).with_name("surface_step.wls")
        subprocess.run(["wolframscript", "-file", str(script), str(source), str(oracle)], check=True)
    asymptote = np.array(json.loads(oracle.read_text(encoding="utf-8")))

    def frequency(points):
        return fixed_dc - (fixed_residues/fixed_poles) @ (
            1/(1-points[None,:]/fixed_poles[:,None])-1)

    def summary(poles, residues, dc, evaluate):
        # The unit-step response starts at the feedthrough of Y(s).
        feed = dc + np.sum(residues/poles)
        step = feed + (residues/poles) @ np.expm1(poles[:,None]*times)
        return dict(poles=len(poles), worst_pole_real=float(poles.real.max()),
                    stable=bool(np.all(poles.real < 0)),
                    min_real=float(evaluate(check).real.min()),
                    frequency_error=float(np.max(np.abs(evaluate(s)/target-1))),
                    early_error=float(np.max(np.abs(step/asymptote-1))),
                    initial_feedthrough=float(feed.real),
                    pole_positions=np.column_stack((poles.real,poles.imag)).tolist(),
                    step_values=np.column_stack((step.real,step.imag)).tolist())

    return dict(fixed=summary(fixed_poles, fixed_residues, fixed_dc, frequency),
                aaa=summary(fit.poles(), fit.residues(), fit(0).item(), fit),
                times=times.tolist(), rates=snapshot_rates.tolist(),
                step_reference=asymptote.tolist(),
                real_axis_training=abscissas.tolist(), imaginary_axis_check=check.imag.tolist())
