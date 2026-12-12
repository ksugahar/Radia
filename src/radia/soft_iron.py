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
        Linear relative permeability. Give one of ``mu_r`` or ``bh_table`` for
        a fixed material. For repeated 3D loads, omit both and select material
        at each solve. The body then retains its geometry operators.
    bh_table : list[[H, B]], optional
        Nonlinear B-H curve.
    material : LinearMaterial or dict, optional
        Planar linear material, either uniform or keyed by mesh region.
    order : int, optional
        HDiv finite-element order, 1 (BDM1) or 2 (BDM2).
    """

    def __init__(self, geometry, mu_r=None, bh_table=None, material_filter=None, verbose=False,
                 order=1, *, material=None, leaf=64, **geometry_options):
        from radia.mesh_curve import LoadNetgenVolumeMesh

        is_path = isinstance(geometry, (str, os.PathLike))
        self._geometry = os.fspath(geometry) if is_path else "<ngsolve.Mesh>"
        mesh = LoadNetgenVolumeMesh(geometry) if is_path else geometry
        self._dimension = mesh.dim
        self._planar_material = None
        if material is not None:
            from radia.planar_materials import _PlanarLinearMaterial
            if mu_r is not None or bh_table is not None:
                raise ValueError("Supply exactly one of material, mu_r or bh_table")
            if self._dimension != 2:
                raise NotImplementedError("SoftIron(material=...) currently requires a planar mesh")
            values = material.values() if isinstance(material, dict) else (material,)
            if not values or not all(isinstance(value, _PlanarLinearMaterial) for value in values):
                raise NotImplementedError("A planar mesh requires a planar LinearMaterial")
            self._planar_material = material
        elif self._dimension == 2 and (mu_r is None) == (bh_table is None):
            raise ValueError("Supply exactly one of material, mu_r or bh_table")
        self.mu_r = mu_r
        self.bh_table = bh_table
        self.order = int(order)
        self.result = None
        self._mesh = mesh
        self._spatial_solver = None
        if self._dimension == 3 and mu_r is None and bh_table is None:
            if material_filter is not None:
                raise ValueError("A reusable SoftIron body requires its own mesh")
            from .vim._solver import _SpatialIronSolver

            self._spatial_solver = _SpatialIronSolver(
                mesh, order=order, leaf=leaf, **geometry_options)
            self._cached_applied_field = None
            return
        if leaf != 64 or geometry_options:
            raise TypeError("Set geometry options on a reusable 3D SoftIron body")
        if self._dimension == 2:
            if material_filter is not None:
                raise NotImplementedError("Planar SoftIron requires its own mesh")
            return

        from radia.vim import _radsolve
        self.container = _radsolve.soft_iron_from_mesh(
            mesh, mu_r=mu_r, bh_table=bh_table, material_filter=material_filter,
            verbose=verbose, order=order,
        )
        self._solved_object = self.container
        self._spatial_magnets = ()

    def _solve_planar(self, *, H_external=(0.0, 0.0), sources=None, ngauss=6):
        import ngsolve
        from radia.planar_aniso import _solve_linear_material

        regional = sources if isinstance(sources, dict) else None
        independent = () if sources is None or regional is not None else tuple(sources)
        if any(not isinstance(source, radia.MagnetizationSource) or source.mesh.dim != 2
               for source in independent):
            raise TypeError("Planar SoftIron sources must be planar MagnetizationSource objects")
        if any(source.magnetization.dtype.kind == "c" for source in independent):
            raise NotImplementedError("Planar linear SoftIron requires real magnetization sources")

        def applied_at_centroids(points):
            return sum(radia.Field(source, "h", points) for source in independent)

        if self._planar_material is None:
            if regional is not None:
                raise NotImplementedError("Regional fixed magnets require planar tensor materials")
            applied = ngsolve.CF(tuple(H_external))
            for source in independent:
                applied = applied + radia.FieldCoefficient(source, "h")
            self.result = radia.Solve(
                self._mesh, mu_r=self.mu_r, bh_table=self.bh_table, order=self.order, H_ext=applied,
            )
            body = self.result["body"]
            self._planar_magnetization = ngsolve.GridFunction(body.fes)
            self._planar_magnetization.vec.FV().NumPy()[:] = self.result["m"]
        else:
            self.result = _solve_linear_material(
                self._mesh, self._planar_material, H_external, pm=regional, ngauss=ngauss,
                applied_at_centroids=applied_at_centroids if independent else None,
            )
        self._planar_applied_field = tuple(H_external)
        self._planar_sources = independent
        return self.result

    def _planar_charge_cloud(self):
        from radia.planar_charges import _mn_edge_cloud
        if self.result is None:
            raise ValueError("Solve SoftIron before evaluating its field")
        return _mn_edge_cloud(self._mesh, self.result["M"])

    def _field_planar(self, field_type, points, *, include_source=True):
        import numpy as np
        from radia.planar_charges import _charge_az, _charge_field

        field = str(field_type).lower()
        coords = np.asarray(points, dtype=float)
        single = coords.ndim == 1
        if coords.ndim not in (1, 2) or coords.shape[-1] != 2:
            raise ValueError("Planar field points must have shape (2,) or (N, 2)")
        coords = coords.reshape(-1, 2)
        if self.result is None:
            raise ValueError("Solve SoftIron before evaluating its field")
        body = self.result.get("body")
        applied = self._planar_applied_field if include_source else (0.0, 0.0)
        if field == "a":
            values = (_charge_az(*self._planar_charge_cloud(), coords) if body is None
                      else body.Az_at(coords, self.result["m"]))
            values = values + radia.MU0 * (applied[0] * coords[:, 1] - applied[1] * coords[:, 0])
            if include_source:
                for source in self._planar_sources:
                    values += radia.Field(source, "a", coords)
        elif field in {"b", "bx", "by", "h", "hx", "hy"}:
            demag = (_charge_field(*self._planar_charge_cloud(), coords) if body is None
                     else body.H_at(coords, self.result["m"]))
            values = demag + applied
            if field[0] == "b":
                for index, point in enumerate(coords):
                    mapped = self._mesh(*point)
                    if mapped.nr >= 0:
                        values[index] += (self.result["M"][mapped.nr] if body is None
                                          else self._planar_magnetization(mapped))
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
        from radia.planar_charges import _charge_field_coefficient
        field = str(field_type).lower()
        if field not in {"h", "hx", "hy"}:
            raise NotImplementedError("Planar linear iron supports H field coefficients")
        if self.result is None:
            raise ValueError("Solve SoftIron before building a field coefficient")
        body = self.result.get("body")
        demag = (_charge_field_coefficient(*self._planar_charge_cloud()) if body is None
                 else body.field_cf(self.result["m"]))
        coefficient = demag + ngsolve.CF(self._planar_applied_field)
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

    @property
    def operator_build_count(self):
        """Number of geometry-operator builds for a reusable 3D body."""
        if self._spatial_solver is None:
            raise AttributeError("Operator reuse is available on a reusable 3D SoftIron body")
        return self._spatial_solver.operator_build_count

    def _solve_reusable(self, mu_r=None, H_ext=None, *, H_external=None, **kwargs):
        if H_ext is not None and H_external is not None:
            raise TypeError("Specify only one applied field")
        applied = H_ext if H_external is None else H_external
        import ngsolve

        coefficient = applied
        if applied is not None and not isinstance(applied, ngsolve.CoefficientFunction):
            coefficient = ngsolve.CoefficientFunction(tuple(applied))
        self.result = self._spatial_solver.Solve(mu_r, coefficient, **kwargs)
        self._cached_applied_field = applied
        return self.result

    def _solve_history(self, h_steps, play=None, material=None, **kwargs):
        if self._spatial_solver is None:
            raise NotImplementedError("History requires a reusable 3D SoftIron body")
        try:
            h_steps = tuple(h_steps)
        except TypeError as error:
            raise ValueError("SolveHysteresis requires a sequence of applied fields") from error
        self.result = self._spatial_solver.SolveHysteresis(
            h_steps, play, material, **kwargs)
        self._cached_applied_field = h_steps[-1]
        return self.result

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
        if self._dimension == 2:
            return self._field_planar(kind, points, include_source=include_source)
        if self._spatial_solver is not None:
            if self.result is None:
                raise ValueError("Solve SoftIron before evaluating its field")
            from .vim._field_batch import field_from_solution, magnetization_from_solution
            import numpy as np

            selector = str(kind).lower()
            coordinates = np.asarray(points, dtype=float)
            if coordinates.ndim not in (1, 2) or coordinates.shape[-1] != 3:
                raise ValueError("3D field points must have shape (3,) or (N, 3)")
            single = coordinates.ndim == 1
            coordinates = coordinates.reshape(-1, 3)
            result = self.result
            applied = self._cached_applied_field
            if selector in {"m", "mx", "my", "mz"}:
                values = magnetization_from_solution(result, coordinates)
            elif selector in {"h", "hx", "hy", "hz", "b", "bx", "by", "bz"}:
                values = field_from_solution(result, coordinates)
                if include_source and applied is not None:
                    if callable(applied):
                        values += np.asarray([applied(self._mesh(*p)) for p in coordinates])
                    else:
                        values += applied
                if selector[0] == "b":
                    values = radia.MU0 * (values + magnetization_from_solution(result, coordinates))
            else:
                raise NotImplementedError("Reusable 3D SoftIron supports B, H and M")
            if len(selector) == 2:
                values = values[:, "xyz".index(selector[1])]
            return values[0] if single else values
        obj = self._solved_object if include_source else self.container
        values = radia.Field(obj, kind, points)
        if include_source and str(kind).lower().startswith(("h", "b")):
            for source in self._spatial_magnets:
                values = values + radia.Field(source, kind, points)
        return values

    def magnetization(self):
        """Return each volume element center and magnetization vector."""
        if self._dimension == 2:
            from radia.planar_aniso import _extract_geometry

            if self.result is None:
                raise ValueError("Solve SoftIron before reading planar magnetization")
            _, _, centers, _ = _extract_geometry(self._mesh)
            return list(zip(centers, self.result["M"], strict=True))
        if self._spatial_solver is not None:
            if self.result is None:
                raise ValueError("Solve SoftIron before reading its magnetization")
            result = self.result["steps"][-1] if "steps" in self.result else self.result
            from ngsolve import VOL
            centers = [
                tuple(sum(self._mesh.vertices[v.nr].point[i] for v in el.vertices) / len(el.vertices)
                      for i in range(3))
                for el in self._mesh.Elements(VOL)
            ]
            return list(zip(centers, result["M"], strict=True))
        return [(element.center, element.magnetization) for element in self.container]

    def __repr__(self):
        if self._planar_material is not None:
            mat = f"material={self._planar_material!r}"
        elif self.bh_table is None:
            mat = f"mu_r={self.mu_r}"
        else:
            mat = "bh_table=<regional>" if isinstance(self.bh_table, dict) else f"bh_table=<{len(self.bh_table)} pts>"
        return f"SoftIron({self._geometry!r}, {mat}, order={self.order})"
