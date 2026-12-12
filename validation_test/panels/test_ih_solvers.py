"""Integration tests for IH (BEM) and IH (FEM) solver pipelines.

Tests the calc scripts directly (no Cubit, using OCC fallback meshes).
Requires: NGSolve + ngsolve.bem.

Run: python -m pytest validation_test/panels/test_ih_solvers.py -v
"""

import json
import math
import os
import subprocess
import sys
import tempfile
import importlib.util

import pytest

ngsolve = pytest.importorskip("ngsolve")

_repo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
_src_dir = os.path.join(_repo, "src")
_panels_dir = os.path.join(_repo, "src", "radia", "panels")
_radia_src = os.path.join(_repo, "src", "radia")

# Add to path for direct imports
for p in [_src_dir, _panels_dir, _radia_src]:
    if p not in sys.path:
        sys.path.insert(0, p)

try:
    from ngsolve.bem import BiotSavartCF  # noqa: F401
    _HAS_BEM = True
except ImportError:
    _HAS_BEM = False

_HAS_BEM_INDUCTANCE = (
    importlib.util.find_spec("radia.bem_inductance") is not None)


def _run_script(script_name, args, timeout=120):
    """Run a calc script as subprocess and return parsed JSON."""
    script = os.path.join(_panels_dir, script_name)
    cmd = [sys.executable, script] + args

    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)

    # Parse JSON from stdout (last JSON line)
    result = None
    for line in proc.stdout.strip().splitlines():
        line = line.strip()
        if line.startswith("{"):
            try:
                result = json.loads(line)
            except json.JSONDecodeError:
                continue

    if result is None and proc.returncode != 0:
        pytest.fail(f"{script_name} failed (exit {proc.returncode}):\n"
                    f"STDERR: {proc.stderr[-500:]}")
    return result, proc.stderr


# ============================================================
# IH (BEM): calc_inductance.py with OCC fallback
# ============================================================
class TestIHBEM:
    """Test BEM inductance + workpiece impedance pipeline."""

    @pytest.fixture(scope="class")
    def occ_surface_mesh(self):
        """Create a torus surface mesh via OCC (no Cubit).

        Returns path to .vol file + metadata.
        """
        from ngsolve import Mesh, TaskManager
        from netgen.occ import (WorkPlane, Axes, Pnt, Dir, Axis,
                                 OCCGeometry, Glue)

        R = 0.03
        a = 0.003
        gap_deg = 10

        wp = WorkPlane(Axes(p=Pnt(R, 0, 0), n=Dir(0, 1, 0), h=Dir(0, 0, 1)))
        circle = wp.Circle(a).Face()
        torus = circle.Revolve(Axis(Pnt(0, 0, 0), Dir(0, 0, 1)),
                               360 - gap_deg)

        # Label faces
        expected_area = math.pi * a**2
        for f in torus.faces:
            area = f.mass
            if abs(area - expected_area) / expected_area < 0.3:
                angle = math.atan2(f.center.y, f.center.x)
                if abs(angle) < math.radians(gap_deg):
                    f.name = "source"
                else:
                    f.name = "sink"
            else:
                f.name = "default"
            f.maxh = a * 2

        geo = OCCGeometry(Glue(torus.faces))
        with TaskManager():
            ngmesh = geo.GenerateMesh(maxh=a * 3)
            mesh = Mesh(ngmesh)
            mesh.Curve(2)

        tmpdir = tempfile.mkdtemp(prefix="radia_test_bem_")
        vol_path = os.path.join(tmpdir, "coil.vol")
        mesh.ngmesh.Save(vol_path)

        return {
            "vol_path": vol_path,
            "tmpdir": tmpdir,
            "R": R,
            "a": a,
            "n_elements": mesh.GetNE(ngsolve.BND),
        }

    @pytest.mark.skipif(not (_HAS_BEM and _HAS_BEM_INDUCTANCE),
                        reason="ngsolve.bem or radia.bem_inductance "
                               "not available")
    def test_inductance_direct_call(self, occ_surface_mesh):
        """Test BEM solver called directly (not as subprocess).

        Tests the source/sink BEM inductance API.  Per the 2026-04-19
        IH panel restructure, the production IH workflow does NOT use
        BEM inductance -- this test is a research safety net only.
        """
        from radia.bem_inductance import ComputeInductanceSourceSink
        from netgen.meshing import Mesh as NetgenMesh

        vol_path = occ_surface_mesh["vol_path"]
        ngmesh = NetgenMesh()
        ngmesh.Load(vol_path)
        mesh = ngsolve.Mesh(ngmesh)

        boundaries = list(set(mesh.GetBoundaries()))
        if "source" not in boundaries or "sink" not in boundaries:
            pytest.skip("OCC mesh missing source/sink labels")

        with ngsolve.TaskManager():
            sol = ComputeInductanceSourceSink(mesh, "source", "sink", 0)

        assert "error" not in sol, f"Solver error: {sol.get('error')}"
        L = sol["L"]
        assert L > 0, f"Inductance must be positive, got {L}"
        # Torus analytical: L ~ mu0*R*(ln(8R/a)-2)
        mu0 = 4e-7 * math.pi
        L_analytical = mu0 * occ_surface_mesh["R"] * (
            math.log(8 * occ_surface_mesh["R"] / occ_surface_mesh["a"]) - 2)
        # Allow large tolerance (BEM on coarse mesh)
        assert abs(L - L_analytical) / L_analytical < 0.5, \
            f"L={L*1e9:.1f} nH vs analytical {L_analytical*1e9:.1f} nH"


# ============================================================
# IH (FEM): calc_fem_kelvin.py with OCC fallback
# ============================================================
class TestIHFEM:
    """Test FEM-SIBC solver pipeline."""

    @pytest.fixture(scope="class")
    def occ_fem_mesh(self):
        """Create 3D IH mesh via OCC (no Cubit).

        Uses BuildOpenCascadeIHMeshThreeDimensional from calc_common.
        """
        from calc_common import BuildOpenCascadeIHMeshThreeDimensional

        mesh, info = BuildOpenCascadeIHMeshThreeDimensional(
            R_coil=0.030, a_coil=0.003, gap_deg=10,
            R_wp=0.010, H_wp=0.020,
            a_kelvin=0.060, kelvin_offset=0.300,
            maxh_coil=0.008, maxh_air=0.020,
            order=1)

        tmpdir = tempfile.mkdtemp(prefix="radia_test_fem_")
        vol_path = os.path.join(tmpdir, "ih_model.vol")
        mesh.ngmesh.Save(vol_path)

        return {
            "vol_path": vol_path,
            "tmpdir": tmpdir,
            "mesh": mesh,
            "info": info,
        }

    def test_occ_mesh_has_materials(self, occ_fem_mesh):
        """OCC mesh should have coil + air (hole approach: no workpiece)."""
        mesh = occ_fem_mesh["mesh"]
        mats = set(mesh.GetMaterials())
        assert "coil" in mats, f"Missing 'coil', got {mats}"
        assert "air" in mats or any("default" in m for m in mats), \
            f"Missing 'air', got {mats}"
        # Hole approach: workpiece NOT in materials
        assert "workpiece" not in mats, \
            f"Hole approach: 'workpiece' should NOT be in materials, got {mats}"

    def test_occ_mesh_has_boundaries(self, occ_fem_mesh):
        """OCC mesh should expose a 'sibc' boundary (hole approach)."""
        mesh = occ_fem_mesh["mesh"]
        bnds = set(mesh.GetBoundaries())
        assert "sibc" in bnds, f"Missing 'sibc' (hole approach), got {bnds}"

    # End-to-end FEM test removed 2026-04-18 together with the T0 path:
    # SolveFiniteElement now requires --peec-step, but BuildOpenCascadeIHMeshThreeDimensional does
    # not emit a companion STEP.  Coverage is retained by the 3-way
    # compare in docs/peec_integration/demos/filament_coil/
    # compare_fem_vs_peec_skin.py (A-V T0 row excluded, PEEC+BR validated
    # to analytical 88.55 nH on the gapped torus sample).


class TestCalcCommonProtocol:
    """Test calc_common protocol used by both IH solvers."""

    def test_progress_format(self, capsys):
        """progress() writes TAG:msg to stderr."""
        from calc_common import ReportProgress
        ReportProgress("BEM-SIBC", "wp R=10.0mm, sigma=2e6")
        captured = capsys.readouterr()
        assert "BEM-SIBC:wp R=10.0mm, sigma=2e6" in captured.err

    def test_sigma_for_material(self):
        """SigmaForMaterial returns reasonable values."""
        from calc_common import SigmaForMaterial
        assert SigmaForMaterial("steel") == 2e6
        assert SigmaForMaterial("copper") == 5.8e7
        assert SigmaForMaterial("aluminum") == 3.5e7
        assert SigmaForMaterial("unknown") == 2e6  # default

    def test_get_bh_curve_steel(self):
        """Built-in steel BH curve should be monotonic."""
        from calc_common import GetFluxDensityFieldStrengthCurve
        bh, mu_r = GetFluxDensityFieldStrengthCurve("steel")
        assert bh is not None
        assert mu_r is None
        # Check monotonicity
        for i in range(1, len(bh)):
            assert bh[i][0] >= bh[i-1][0], "H not monotonic"
            assert bh[i][1] >= bh[i-1][1], "B not monotonic"

    def test_get_bh_curve_copper(self):
        """Copper has no BH curve, just mu_r=1."""
        from calc_common import GetFluxDensityFieldStrengthCurve
        bh, mu_r = GetFluxDensityFieldStrengthCurve("copper")
        assert bh is None
        assert mu_r == 1.0


class TestEMMaterial:
    """Test EMMaterial class and its integration."""

    def test_from_name_steel(self):
        from em_material import EMMaterial
        mat = EMMaterial.FromName("steel")
        assert mat.sigma == 2e6
        assert mat.mu_r == 100.0
        assert mat.bh_curve is not None
        assert mat.is_magnetic
        assert mat.is_nonlinear
        assert mat.is_conducting

    def test_from_name_copper(self):
        from em_material import EMMaterial
        mat = EMMaterial.FromName("copper")
        assert mat.sigma == 5.8e7
        assert mat.mu_r == 1.0
        assert mat.bh_curve is None
        assert not mat.is_magnetic
        assert not mat.is_nonlinear

    def test_from_name_aluminum(self):
        from em_material import EMMaterial
        mat = EMMaterial.FromName("aluminum")
        assert mat.sigma == 3.5e7
        assert mat.mu_r == 1.0

    def test_from_name_unknown(self):
        from em_material import EMMaterial
        with pytest.raises(ValueError, match="Unknown material"):
            EMMaterial.FromName("unobtanium")

    def test_custom(self):
        from em_material import EMMaterial
        mat = EMMaterial.Custom(sigma=1e7, mu_r=50)
        assert mat.name == "custom"
        assert mat.sigma == 1e7
        assert mat.mu_r == 50

    def test_skin_depth(self):
        from em_material import EMMaterial
        mat = EMMaterial.FromName("copper")
        delta = mat.ComputeSkinDepth(50000)
        # Copper at 50 kHz: delta ~ 0.3 mm
        assert 0.0002 < delta < 0.0005

    def test_skin_depth_dc(self):
        from em_material import EMMaterial
        mat = EMMaterial.FromName("copper")
        assert mat.ComputeSkinDepth(0) == float("inf")

    def test_dowell_Zs(self):
        from em_material import EMMaterial
        mat = EMMaterial.FromName("copper")
        Z = mat.ComputeDowellSurfaceImpedance(50000, 0.01)
        assert Z.real > 0
        assert Z.imag > 0

    def test_dowell_Zs_dc(self):
        from em_material import EMMaterial
        mat = EMMaterial.FromName("copper")
        Z = mat.ComputeDowellSurfaceImpedance(0, 0.01)
        assert Z == 0

    def test_rho(self):
        from em_material import EMMaterial
        mat = EMMaterial.FromName("copper")
        assert abs(mat.rho - 1.0 / 5.8e7) < 1e-15

    def test_get_bh_curve_method(self):
        from em_material import EMMaterial
        mat = EMMaterial.FromName("steel")
        bh, mu = mat.GetFluxDensityFieldStrengthCurve()
        assert bh is not None
        assert mu is None

        mat2 = EMMaterial.FromName("copper")
        bh2, mu2 = mat2.GetFluxDensityFieldStrengthCurve()
        assert bh2 is None
        assert mu2 == 1.0

    def test_from_args_preset(self):
        """--material copper should auto-set sigma=5.8e7."""
        import argparse
        from em_material import EMMaterial, AddMaterialArguments
        parser = argparse.ArgumentParser()
        AddMaterialArguments(parser)
        args = parser.parse_args(["--material", "copper"])
        mat = EMMaterial.FromArguments(args)
        assert mat.sigma == 5.8e7
        assert mat.mu_r == 1.0
        assert mat.name == "copper"

    def test_from_args_preset_override_sigma(self):
        """--material steel --sigma 5e6 should override sigma only."""
        import argparse
        from em_material import EMMaterial, AddMaterialArguments
        parser = argparse.ArgumentParser()
        AddMaterialArguments(parser)
        args = parser.parse_args(["--material", "steel", "--sigma", "5e6"])
        mat = EMMaterial.FromArguments(args)
        assert mat.sigma == 5e6
        assert mat.bh_curve is not None  # steel BH still present

    def test_from_args_custom(self):
        """--material custom --sigma 1e7 --mu-r 50."""
        import argparse
        from em_material import EMMaterial, AddMaterialArguments
        parser = argparse.ArgumentParser()
        AddMaterialArguments(parser, include_custom=True)
        args = parser.parse_args(["--material", "custom",
                                  "--sigma", "1e7", "--mu-r", "50"])
        mat = EMMaterial.FromArguments(args)
        assert mat.sigma == 1e7
        assert mat.mu_r == 50

    def test_from_args_default_steel(self):
        """Default (no args) should be steel."""
        import argparse
        from em_material import EMMaterial, AddMaterialArguments
        parser = argparse.ArgumentParser()
        AddMaterialArguments(parser)
        args = parser.parse_args([])
        mat = EMMaterial.FromArguments(args)
        assert mat.name == "steel"
        assert mat.sigma == 2e6

    def test_linear_mode(self):
        """--material linear for accelerator yoke."""
        from em_material import EMMaterial
        mat = EMMaterial.FromName("linear")
        assert mat.mu_r == 1000.0
        assert mat.bh_curve is None
        assert not mat.is_nonlinear
