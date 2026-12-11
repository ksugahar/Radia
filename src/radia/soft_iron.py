"""radia.SoftIron -- the unified, intent-based soft-iron object.

"Place soft iron, solve it, read the field" on the FEEC HDiv-VIM route.  Geometry comes from a
``.vol`` file (the canonical, correctly-oriented netgen interchange) or an in-memory NGSolve mesh; the
Radia element representation (Hexahedron / ...) is an INTERNAL detail the user no longer touches.

This is the user-facing layer of the 2-layer API (see CLAUDE.md "Reduce Proprietary API Surface").

Example::

    import radia
    iron = radia.SoftIron("yoke.vol", mu_r=1000)          # or bh_table=[[H,B],...]
    coil = radia.Compound(my_coilbuilder.to_radia())
    radia.Solve(iron, sources=[coil])
    B = radia.Field(iron, "b", [[0, 0, 0.05]])
"""
import os

import radia


class SoftIron:
    """A soft-iron body for either demag backend, built from a ``.vol`` file or an NGSolve mesh.

    Parameters
    ----------
    geometry : str | os.PathLike | ngsolve.Mesh
        A netgen ``.vol`` path (recommended -- netgen owns the orientation) or an NGSolve ``Mesh``.
    mu_r : float, optional
        Linear relative permeability.  Give exactly one of ``mu_r`` / ``bh_table``.
    bh_table : list[[H, B]], optional
        Nonlinear B-H curve.
    material : LinearMaterial or dict, optional
        Planar linear material, either uniform or keyed by mesh region.
    order : int, optional
        HDiv finite-element order, 1 (BDM1) or 2 (BDM2).
    """

    def __init__(self, geometry, mu_r=None, bh_table=None, material_filter=None, verbose=False,
                 order=1, *, material=None):
        self._planar_material = None
        if material is not None:
            from radia.planar_materials import _PlanarLinearMaterial
            if mu_r is not None or bh_table is not None:
                raise ValueError("Supply exactly one of material, mu_r or bh_table")
            if isinstance(geometry, (str, os.PathLike)):
                from ngsolve import Mesh
                geometry = Mesh(os.fspath(geometry))
            if geometry.dim != 2:
                raise NotImplementedError("SoftIron(material=...) currently requires a planar mesh")
            values = material.values() if isinstance(material, dict) else (material,)
            if not values or not all(isinstance(value, _PlanarLinearMaterial) for value in values):
                raise NotImplementedError("A planar mesh requires a planar LinearMaterial")
            self._planar_material = material
            self._mesh = geometry
            self._geometry = "<ngsolve.Mesh>"
            self.mu_r = self.bh_table = self.result = None
            self.order = int(order)
            return
        from radia.vim import _radsolve
        if isinstance(geometry, (str, os.PathLike)):
            self.container = _radsolve.soft_iron_from_vol(
                geometry, mu_r=mu_r, bh_table=bh_table,
                material_filter=material_filter, verbose=verbose, order=order,
            )
            self._geometry = os.fspath(geometry)
        else:
            self.container = _radsolve.soft_iron_from_mesh(
                geometry, mu_r=mu_r, bh_table=bh_table,
                material_filter=material_filter, verbose=verbose, order=order,
            )
            self._geometry = "<ngsolve.Mesh>"
        self.mu_r = mu_r
        self.bh_table = bh_table
        self.order = int(order)
        self.result = None          # last solve() return (HDiv dict)
        self._solved_object = self.container
        self._spatial_magnets = ()

    def _solve_planar(self, *, H_external=(0.0, 0.0), sources=None, ngauss=6):
        from radia.planar_aniso import _solve_linear_material

        regional = sources if isinstance(sources, dict) else None
        independent = () if sources is None or regional is not None else tuple(sources)
        if any(not isinstance(source, radia.MagnetizationSource) or source.mesh.dim != 2
               for source in independent):
            raise TypeError("Planar SoftIron sources must be planar MagnetizationSource objects")
        if any(source.magnetization.dtype.kind == "c" for source in independent):
            raise NotImplementedError("Planar linear SoftIron requires real magnetization sources")

        def applied_at_centroids(points):
            return sum(source.Field(points) for source in independent)

        self.result = _solve_linear_material(
            self._mesh, self._planar_material, H_external, pm=regional, ngauss=ngauss,
            applied_at_centroids=applied_at_centroids if independent else None,
        )
        self._planar_applied_field = tuple(H_external)
        self._planar_sources = independent
        return self.result

    def _planar_charge_cloud(self):
        from radia.planar_charges import mn_edge_cloud
        if self.result is None:
            raise ValueError("Solve SoftIron before evaluating its field")
        return mn_edge_cloud(self._mesh, self.result["M"])

    def _field_planar(self, field_type, points, *, include_source=True):
        import numpy as np
        from radia.planar_charges import charge_az, charge_field

        field = str(field_type).lower()
        coords = np.asarray(points, dtype=float)
        single = coords.ndim == 1
        if coords.ndim not in (1, 2) or coords.shape[-1] != 2:
            raise ValueError("Planar field points must have shape (2,) or (N, 2)")
        coords = coords.reshape(-1, 2)
        cloud = self._planar_charge_cloud()
        applied = self._planar_applied_field if include_source else (0.0, 0.0)
        if field == "a":
            values = charge_az(*cloud, coords)
            values = values + radia.MU0 * (applied[0] * coords[:, 1] - applied[1] * coords[:, 0])
            if include_source:
                for source in self._planar_sources:
                    values += radia.Field(source, "a", coords)
        elif field in {"b", "bx", "by", "h", "hx", "hy"}:
            values = charge_field(*cloud, coords) + applied
            if field[0] == "b":
                for index, point in enumerate(coords):
                    element = self._mesh(*point).nr
                    if element >= 0:
                        values[index] += self.result["M"][element]
                values *= radia.MU0
            if include_source:
                for source in self._planar_sources:
                    values += radia.Field(source, field[0], coords)
            if len(field) == 2:
                values = values[:, "xy".index(field[1])]
        else:
            raise NotImplementedError(f"Unsupported planar field selector: {field_type!r}")
        return values[0] if single else values

    def _coefficient_planar(self, field_type):
        import ngsolve
        from radia.planar_charges import field_cf
        field = str(field_type).lower()
        if field not in {"h", "hx", "hy"}:
            raise NotImplementedError("Planar linear iron supports H field coefficients")
        coefficient = field_cf(*self._planar_charge_cloud()) + ngsolve.CF(self._planar_applied_field)
        for source in self._planar_sources:
            coefficient = coefficient + radia.FieldCoefficient(source, "h")
        return coefficient if field == "h" else coefficient["xy".index(field[1])]

    def solve(self, source=None, backend="auto", prec=1e-6, maxiter=2000, method=0, image=None):
        """Solve the demagnetization in the applied field ``source``.

        Parameters
        ----------
        source : Radia handle | sequence of handles, optional
            The applied-field object(s) -- a coil container, ``radia.BackgroundField``, a permanent magnet, ...
            Combined with the iron for the solve.  ``None`` = self-demag only (M stays 0 without a source).
        backend : {"auto", "hdiv"}
            ``"auto"`` dispatches to the HDiv-VIM for supported mesh-backed soft iron;
            ``"hdiv"`` is accepted for explicitness.  (Per-call; the global default is restored afterwards.)
        image : str, optional
            IMA mirror symmetry (e.g. ``"+x-z"``), passed to both backends.
        """
        return self._solve_spatial(
            prec, maxiter, method, sources=source, image=image, demag_backend=backend,
        )

    def _solve_spatial(self, *args, sources=None, H_external=None, **kwargs):
        if isinstance(sources, (radia.Object, radia.MagnetizationSource)):
            sources = [sources]
        elif sources is None:
            sources = []
        else:
            sources = list(sources)
        native = []
        magnets = []
        for source in sources:
            if isinstance(source, radia.Object):
                native.append(source)
            elif isinstance(source, radia.MagnetizationSource) and source.mesh.dim == 3:
                magnets.append(source)
            else:
                raise TypeError("3D SoftIron requires owning Radia sources on 3D geometry")
        top = radia.Compound([self.container, *native]) if native else self.container
        if magnets:
            import ngsolve

            if H_external is not None and not isinstance(H_external, ngsolve.CoefficientFunction):
                H_external = ngsolve.CoefficientFunction(tuple(H_external))
            for source in magnets:
                coefficient = radia.FieldCoefficient(source, "h")
                H_external = coefficient if H_external is None else H_external + coefficient
        if H_external is not None:
            kwargs["H_external"] = H_external
        self.result = radia.Solve(top, *args, **kwargs)
        self._solved_object = top
        self._spatial_magnets = tuple(magnets)
        return self.result

    def field(self, kind, points, include_source=True):
        """Field of the solved system (analytic open boundary).  ``kind`` = 'b'|'h'|'a'|'m'.
        By default includes the applied source from the last ``solve`` (the TOTAL field)."""
        if self._planar_material is not None:
            return self._field_planar(kind, points, include_source=include_source)
        obj = self._solved_object if include_source else self.container
        values = radia.Field(obj, kind, points)
        if include_source and str(kind).lower().startswith(("h", "b")):
            for source in self._spatial_magnets:
                values = values + radia.Field(source, kind, points)
        return values

    def magnetization(self):
        """Return each volume element center and magnetization vector."""
        return [(element.center, element.magnetization) for element in self.container]

    def __repr__(self):
        mat = f"mu_r={self.mu_r}" if self.mu_r is not None else "bh_table=<%d pts>" % len(self.bh_table or [])
        return f"SoftIron({self._geometry!r}, {mat}, order={self.order})"
