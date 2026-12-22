"""Axial surface impedance of a uniform straight or circular conductor sweep."""

import re

import numpy as np

from radia.analytical_formulas.conductor_impedance import MU_0


def CheckContourResolution(edge_lengths, omega, conductivity):
    """Return the skin depth after checking the contour admission limit."""
    lengths = np.asarray(edge_lengths, dtype=float)
    if lengths.ndim != 1 or not lengths.size:
        raise ValueError("expected a nonempty sequence of contour edge lengths")
    if not np.all(np.isfinite(lengths)) or np.any(lengths <= 0):
        raise ValueError("contour edge lengths must be finite and positive")
    if not np.isfinite(omega) or omega <= 0:
        raise ValueError("omega must be finite and positive")
    if not np.isfinite(conductivity) or conductivity <= 0:
        raise ValueError("conductivity must be finite and positive")
    depth = np.sqrt(2 / omega / MU_0 / conductivity)
    ratio = lengths.max() / depth
    if not ratio <= 3:
        raise ValueError(f"longest contour edge is {ratio:.6g} skin depths; limit is 3")
    return float(depth)


class SectionImpedance:
    """Map constant magnetic traces on named contour segments to electric traces.

    The section is a planar NGSolve mesh in metres. For a bend, x is the
    outward radial offset and bend_radius is measured to x=0. The returned
    electric trace is averaged in the centerline metric (h times axial E).
    Pair it with the input using the contour lengths to compute complex work
    per unit centerline length. Inputs and outputs use peak phasors.
    """

    def __init__(self, mesh, omega, conductivity, *, bend_radius=None, order=3):
        from ngsolve import (
            BilinearForm, H1, Integrate, LinearForm,
            ds, dx, grad, x,
        )
        from scipy.sparse import coo_matrix
        from scipy.sparse.linalg import splu

        if mesh.dim != 2:
            raise ValueError("SectionImpedance requires a planar section mesh")
        if not np.isfinite(omega) or omega <= 0:
            raise ValueError("omega must be finite and positive")
        if not np.isfinite(conductivity) or conductivity <= 0:
            raise ValueError("conductivity must be finite and positive")
        labels = tuple(dict.fromkeys(mesh.GetBoundaries()))
        if not labels:
            raise ValueError("the section must have named contour segments")
        if any(not label or "|" in label for label in labels):
            raise ValueError("invalid contour boundary label")

        metric = 1
        if bend_radius is not None:
            if not np.isfinite(bend_radius) or bend_radius <= 0:
                raise ValueError("bend_radius must be finite and positive")
            if any(vertex.point[0] <= -bend_radius for vertex in mesh.vertices):
                raise ValueError("section must lie outside the bend axis")
            metric = 1 + x / bend_radius

        space = H1(mesh, order=order, complex=True)
        trial, test = space.TnT()
        diffusion = 1j * omega * MU_0
        form = BilinearForm(space)
        form += (grad(trial) * grad(test) + diffusion * conductivity * trial * test) / metric * dx
        form.Assemble()
        rows, cols, values = form.mat.COO()
        system = coo_matrix(
            (np.asarray(values), (np.asarray(rows), np.asarray(cols))),
            shape=(space.ndof, space.ndof),
        ).tocsc()
        factor = splu(system)

        lengths = []
        loads = []
        for label in labels:
            region = mesh.Boundaries(re.escape(label))
            length = Integrate(1, mesh, definedon=region)
            if length <= 0:
                raise ValueError(f"empty contour segment {label!r}")
            load = LinearForm(space)
            load += test * ds(definedon=region)
            load.Assemble()
            loads.append(load.vec.FV().NumPy().copy())
            lengths.append(length)

        pairing = np.stack(loads, axis=1)
        rhs = diffusion * pairing
        solution = factor.solve(rhs)
        residual = np.linalg.norm(system @ solution - rhs, axis=0)
        self.relative_residual = float(np.max(residual / np.linalg.norm(rhs, axis=0)))
        if not self.relative_residual <= 1e-6:
            raise RuntimeError(f"section solve residual {self.relative_residual:.3g} exceeds 1e-6")

        self.labels = labels
        self.contour_lengths = np.asarray(lengths)
        self.matrix = (pairing.T @ solution) / self.contour_lengths[:, None]

    def Apply(self, magnetic_trace):
        """Return segment-averaged metric-weighted axial electric field."""
        trace = np.asarray(magnetic_trace, dtype=np.complex128)
        if trace.shape != self.contour_lengths.shape or not np.all(np.isfinite(trace)):
            raise ValueError("expected one finite magnetic trace per contour segment")
        return self.matrix @ trace


def AssembleExteriorTrace(space, *, separate=False, use_fmm=False):
    """Assemble the weak exterior magnetic trace of a surface sheet.

    The returned operator maps RT0 sheet coefficients to weak pairings
    against the same surface space. Apply the inverse surface mass matrix
    when coefficients of the projected trace are needed. An impressed
    magnetic field contributes a separate weak right-hand side.
    """
    from ngsolve import BilinearForm, Cross, ds, specialcf
    from ngsolve.bem import MaxwellDL

    trial, test = space.TnT()
    normal = specialcf.normal(3)
    mass = BilinearForm(space)
    mass += trial.Trace() * test.Trace() * ds
    mass.Assemble()
    principal_value = MaxwellDL(trial.Trace() * ds, 0, use_fmm=use_fmm)
    principal_value = principal_value * Cross(test.Trace(), normal) * ds
    if separate:
        return principal_value.mat, mass.mat
    return principal_value.mat + 0.5 * mass.mat, mass.mat
