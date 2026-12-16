"""Coil-only excitation of an axisymmetric induction-heating workpiece."""

from contextlib import ExitStack
from copy import copy
import hashlib
import json
import os
from pathlib import Path
from tempfile import NamedTemporaryFile, TemporaryDirectory
import time

import numpy as np

from radia.esim_lazy_table import _cache_dir


def _cache_key(**inputs):
    payload = json.dumps(inputs, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return hashlib.sha256(payload.encode()).hexdigest()


def _digest(path):
    with open(path, "rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def _coil_identity(args, cad):
    import netgen
    import ngsolve
    import scipy
    import radia._radia_pybind as native
    from radia import coil_builder, coil_from_cad, peec_bundle, peec_matrices, peec_proximity
    from radia.panels import calc_inductance

    controls = ("frequency", "current", "coil_sigma", "peec_n_peri", "peec_proximity",
                "peec_proximity_max_iter", "peec_proximity_tol", "peec_proximity_relax")
    modules = (native, coil_builder, coil_from_cad, peec_bundle, peec_matrices,
               peec_proximity, calc_inductance)
    return _cache_key(
        cad=hashlib.sha256(cad).hexdigest(), controls={name: getattr(args, name) for name in controls},
        accept_unconverged_peec_proximity=getattr(args, "accept_unconverged_peec_proximity", False),
        software=[np.__version__, scipy.__version__, netgen.__version__, ngsolve.__version__],
        implementation=_digest(__file__),
        sources=[_digest(module.__file__) for module in modules])


def _get_cached(directory, key, build):
    if directory is None:
        return build(), False
    path = directory / f"{key}.npz"
    try:
        with np.load(path, allow_pickle=False) as data:
            if data["key"].item() != key:
                raise ValueError("wrong IH excitation cache identity")
            return {name: data[name] for name in data.files if name != "key"}, True
    except FileNotFoundError:
        pass
    data = build()
    with NamedTemporaryFile(prefix="ih-", suffix=".npz", dir=directory, delete=False) as handle:
        temporary = Path(handle.name)
    try:
        np.savez(temporary, key=key, **data)
        os.replace(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)
    return data, False


def _pack_coil(args, cad):
    from radia.panels.calc_inductance import _solve_coil_peec

    # The legacy topology builder can write beside its STEP input. Stage
    # the exact hashed bytes in scratch so those files never touch the input.
    with TemporaryDirectory(prefix="radia-ih-coil-") as folder:
        staged = Path(folder) / "coil.step"
        staged.write_bytes(cad)
        coil_args = copy(args)
        coil_args.coil_step = str(staged)
        coil = _solve_coil_peec(coil_args)
    paths = coil["paths"]
    return dict(segments=np.concatenate(paths), offsets=np.cumsum([len(p) for p in paths])[:-1],
                currents=np.asarray(coil["I_fil"], complex),
                topology_seconds=coil["t_coil_topology_s"], solve_seconds=coil["t_coil_solve_s"])


def _native_coil(stack, paths, currents):
    from radia import Compound, FilamentCurrent

    sources = []
    for phase in (currents.real, currents.imag):
        handles = []
        for segments, current in zip(paths, phase):
            if current == 0:
                continue
            # An open polyline contributes only its listed segments. Split
            # disconnected runs so no artificial segment joins them.
            breaks = np.flatnonzero(np.any(segments[1:, 0] != segments[:-1, 1], axis=1)) + 1
            for group in np.split(segments, breaks):
                points = np.vstack((group[:, 0], group[-1, 1]))
                handle = FilamentCurrent(points.tolist(), float(current))
                handles.append(handle)
        if handles:
            sources.append(Compound(handles))
        else:
            sources.append(None)
    stack.callback(sources.clear)
    return sources


def _project_field(sources, selector, rz, phi):
    from radia import Field

    cosine, sine = np.cos(phi), np.sin(phi)
    r, z = rz.T[:, :, None]
    points = np.stack((r*cosine, r*sine, np.broadcast_to(z, (len(rz), len(phi)))), axis=-1)
    samples = np.zeros(points.shape, dtype=complex)
    for handle, coefficient in zip(sources, (1., 1j)):
        if handle is not None:
            field = np.asarray(Field(handle, selector, points.reshape(-1, 3)))
            samples += coefficient * field.reshape(points.shape)
    if selector == "a":
        a_phi = -samples[:, :, 0]*sine + samples[:, :, 1]*cosine
        return 2*np.pi*rz[:, 0]*a_phi.mean(axis=1)
    h_r = samples[:, :, 0]*cosine + samples[:, :, 1]*sine
    return np.column_stack((h_r.mean(axis=1), samples[:, :, 2].mean(axis=1)))


def _converged(value, previous):
    return np.linalg.norm(value-previous) <= 1e-4 * max(np.linalg.norm(value), 1e-30)


def _meridian_potential(coil, rz, closed):
    endpoints = np.roll(rz, -1, axis=0) if closed else rz[1:]
    starts = rz if closed else rz[:-1]
    edges = endpoints - starts
    lengths = np.linalg.norm(edges, axis=1)
    quadrature, weights = np.polynomial.legendre.leggauss(3)
    points = starts[:, None, :] + ((1+quadrature)/2)[None, :, None] * edges[:, None, :]
    paths = np.split(coil["segments"], coil["offsets"])
    previous_drop = previous_flux = None
    with ExitStack() as stack:
        sources = _native_coil(stack, paths, coil["currents"])
        for rings in (8, 16, 32, 64, 128, 256):
            # A doubled periodic trapezoid grid retains all previous points.
            start, step = (0, 1) if previous_drop is None else (1, 2)
            phi = 2*np.pi*np.arange(start, rings, step) / rings
            h = _project_field(sources, "h", points.reshape(-1, 2), phi)
            drop = -np.einsum("ijk,ik,j->i", h.reshape(points.shape), edges, weights/2)
            flux = _project_field(sources, "a", rz, phi) if closed else np.array([], complex)
            if previous_drop is not None:
                drop = (drop + previous_drop)/2
                flux = (flux + previous_flux)/2
                if _converged(drop, previous_drop) and _converged(flux, previous_flux):
                    break
            previous_drop, previous_flux = drop, flux
        else:
            raise RuntimeError("coil azimuthal integration did not converge on the meridian")
    if not np.isfinite(drop).all() or not np.isfinite(flux).all():
        raise RuntimeError("coil incident field is nonfinite")
    if closed:
        circulation = drop.sum()
        if abs(circulation) > 1e-4 * np.abs(drop).sum():
            raise RuntimeError("coil meridian field is inconsistent with a single-valued potential")
        drop = (drop - circulation * lengths / lengths.sum())[:-1]
    return dict(potential=np.r_[0j, np.cumsum(drop)], flux=flux, azimuth_samples=rings)


def _meridian_drive(args, rz, closed, cache_dir):
    """Compute or load the coil's m=0 potential and linked flux on the generator."""
    if args.coil_solver != "peec" or not args.coil_step or args.backend != "cpu":
        raise ValueError("the regular IH route requires CPU PEEC and --coil-step")
    started = time.perf_counter()
    directory = None
    if cache_dir is not False:
        directory = (_cache_dir().with_name("ih") if cache_dir is None else Path(cache_dir)).resolve()
        package = Path(__file__).resolve().parent
        if (directory.is_relative_to(package)
                or any((parent / ".git").exists() for parent in (directory, *directory.parents))):
            raise ValueError("IH cache directory must be outside the package and source checkouts")
        directory.mkdir(parents=True, exist_ok=True)
    cad = Path(args.coil_step).read_bytes()
    coil_key = _coil_identity(args, cad)
    identity = _cache_key(coil=coil_key, meridian=rz.tolist(), closed=closed)
    profile = {}

    def build():
        coil, hit = _get_cached(directory, coil_key, lambda: _pack_coil(args, cad))
        profile["coil_cache_hit"] = hit
        profile["coil_topology_seconds"] = 0.0 if hit else float(coil["topology_seconds"])
        profile["coil_solve_seconds"] = 0.0 if hit else float(coil["solve_seconds"])
        stamp = time.perf_counter()
        drive = _meridian_potential(coil, rz, closed)
        profile["meridian_field_seconds"] = time.perf_counter() - stamp
        return drive

    result, hit = _get_cached(directory, identity, build)
    profile.update(incident_cache_hit=hit, azimuth_samples=int(result["azimuth_samples"]),
                   coil_and_incident_seconds=time.perf_counter()-started)
    return result["potential"], result["flux"] if closed else None, profile
