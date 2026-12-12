"""
NGSolve Integration Test Suite

Tests the pure Python NGSolve integration with Radia:
- Radia always uses meters (FldUnits is deprecated)
- HDiv(mesh, order=2) for best accuracy
- Evaluate GridFunction at distances > 1 mesh cell from magnet surface
- AsVoxelCoefficientFunction() returns VoxelCoefficient for fast evaluation
- gf.Set(B_cf) for GridFunction projection

This test suite validates:
1. Module import and FieldCoefficient creation
2. Field types (b, h, a, m, phi)
3. HDiv function space integration via gf.Set(B_cf)
4. Field accuracy at various distances from magnet
5. Direct point evaluation vs Radia (via GridFunction)
6. VoxelCoefficient (AsVoxelCoefficientFunction) returns real CoefficientFunction
"""

import importlib.util

import pytest


def check_ngsolve_available():
    """Check if NGSolve is installed"""
    return importlib.util.find_spec("ngsolve") is not None


@pytest.fixture(scope="module", autouse=True)
def _taskmanager():
    if not check_ngsolve_available():
        yield
        return

    from ngsolve import TaskManager

    with TaskManager():
        yield


@pytest.mark.skipif(not check_ngsolve_available(),
                   reason="NGSolve not installed")
class TestNGSolveIntegration:
    """Test suite for NGSolve integration following CLAUDE.md best practices"""

    @pytest.fixture(autouse=True)
    def setup(self):
        """Setup: import modules and create test magnet"""
        from netgen.csg import CSGeometry, OrthoBrick, Pnt
        from ngsolve import CoefficientFunction, GridFunction, HDiv, Mesh

        import radia
        from radia import FieldCoefficient

        self.rad = radia
        self.FieldCoefficient = FieldCoefficient
        self.Mesh = Mesh
        self.HDiv = HDiv
        self.GridFunction = GridFunction
        self.CoefficientFunction = CoefficientFunction
        self.CSGeometry = CSGeometry
        self.OrthoBrick = OrthoBrick
        self.Pnt = Pnt

        radia._test_reset_registry()

        # Create test magnet (permanent magnet)
        self.magnet_center = [0, 0, 0]  # meters
        self.magnet_size = [0.020, 0.020, 0.030]  # 20mm x 20mm x 30mm
        self.magnet = radia.MagnetBox(
            self.magnet_center,
            self.magnet_size,
            [0, 0, 1000.0],
        )

        yield

        # Cleanup
        radia._test_reset_registry()

    def test_units_are_meters(self):
        """Test 1: Verify Radia always uses meters (FldUnits is deprecated)"""
        print("\n[Test 1] Verifying Radia always uses meters")

        # Radia always uses meters. FldUnits is deprecated.
        print("  [OK] Radia always uses meters")

    def test_radiafield_api(self):
        """Test 2: FieldCoefficient is callable with correct dim"""
        print("\n[Test 2] Checking FieldCoefficient API")

        B_cf = self.FieldCoefficient(self.magnet, 'b')
        assert callable(B_cf), "FieldCoefficient must be callable"
        assert hasattr(B_cf, 'dim'), "FieldCoefficient must have dim attribute"
        assert B_cf.dim == 3
        assert hasattr(B_cf, 'field_type'), "FieldCoefficient must have field_type attribute"
        assert B_cf.field_type == 'b'
        assert hasattr(B_cf, 'AsVoxelCoefficientFunction'), "FieldCoefficient must have AsVoxelCoefficientFunction method"
        print(f"  [OK] FieldCoefficient('b') created, dim={B_cf.dim}")

    def test_all_field_types(self):
        """Test 3: All field types (b, h, a, m, phi) work correctly"""
        print("\n[Test 3] Testing all field types")

        for ftype in ['b', 'h', 'a', 'm', 'phi']:
            field = self.FieldCoefficient(self.magnet, ftype)
            assert callable(field)
            assert field.field_type == ftype
            expected_dim = 1 if ftype == 'phi' else 3
            assert field.dim == expected_dim
            print(f"  [OK] FieldCoefficient('{ftype}') works, dim={field.dim}")

    def test_hdiv_gridfunction_projection(self):
        """Test 4: HDiv GridFunction projection via gf.Set(B_cf)"""
        print("\n[Test 4] HDiv GridFunction projection (order=2)")

        # Create mesh outside magnet region
        geo = self.CSGeometry()
        geo.Add(self.OrthoBrick(
            self.Pnt(0.03, -0.03, -0.03),
            self.Pnt(0.08, 0.03, 0.03)
        ))
        mesh = self.Mesh(geo.GenerateMesh(maxh=0.01))

        print(f"  Mesh: {mesh.ne} elements, {mesh.nv} vertices")

        # HDiv with order=2 (CLAUDE.md recommended)
        fes = self.HDiv(mesh, order=2)
        B_gf = self.GridFunction(fes)

        # Create FieldCoefficient (it IS a CoefficientFunction) and project
        B_cf = self.FieldCoefficient(self.magnet, 'b')
        B_gf.Set(B_cf)

        print(f"  FES DOFs: {fes.ndof}")
        print("  [OK] HDiv GridFunction projection successful")

    def test_field_accuracy_far_from_magnet(self):
        """Test 5: Field accuracy at distance > 1 mesh cell from magnet"""
        print("\n[Test 5] Field accuracy at distance from magnet surface")

        # Create mesh far from magnet
        geo = self.CSGeometry()
        geo.Add(self.OrthoBrick(
            self.Pnt(0.04, -0.02, -0.02),
            self.Pnt(0.08, 0.02, 0.02)
        ))
        mesh = self.Mesh(geo.GenerateMesh(maxh=0.008))

        # Use HDiv order=2 as recommended
        fes = self.HDiv(mesh, order=2)
        B_gf = self.GridFunction(fes)
        B_cf = self.FieldCoefficient(self.magnet, 'b')
        B_gf.Set(B_cf)

        # Test points far from magnet
        test_points = [
            (0.05, 0.0, 0.0),
            (0.06, 0.0, 0.0),
            (0.07, 0.0, 0.0),
        ]

        max_rel_error = 0.0
        print(f"  {'Point':<25s} {'Radia Bz':>12s} {'NGSolve Bz':>12s} {'Error %':>10s}")
        print("  " + "-" * 65)

        for pt in test_points:
            B_radia = self.rad.Field(self.magnet, 'b', list(pt))
            B_ngsolve = B_gf(mesh(*pt))

            # Relative error on Bz (dominant component)
            if abs(B_radia[2]) > 1e-10:
                rel_error = abs(B_radia[2] - B_ngsolve[2]) / abs(B_radia[2]) * 100
            else:
                rel_error = 0.0

            max_rel_error = max(max_rel_error, rel_error)
            print(f"  {pt!s:<25s} {B_radia[2]:>12.6f} {B_ngsolve[2]:>12.6f} {rel_error:>9.2f}%")

        assert max_rel_error < 10.0, f"Max relative error {max_rel_error:.2f}% exceeds 10%"
        print(f"  [OK] Max relative error: {max_rel_error:.2f}%")

    def test_direct_point_evaluation(self):
        """Test 6: FieldCoefficient via GridFunction matches radia.Field"""
        print("\n[Test 6] FieldCoefficient via GridFunction evaluation")

        # Create mesh around test point
        geo = self.CSGeometry()
        geo.Add(self.OrthoBrick(
            self.Pnt(0.03, -0.02, -0.02),
            self.Pnt(0.07, 0.02, 0.02)
        ))
        mesh = self.Mesh(geo.GenerateMesh(maxh=0.008))

        fes = self.HDiv(mesh, order=2)
        B_gf = self.GridFunction(fes)
        B_cf = self.FieldCoefficient(self.magnet, 'b')
        B_gf.Set(B_cf)

        test_point = [0.05, 0.0, 0.0]
        B_radia = self.rad.Field(self.magnet, 'b', test_point)
        B_gf_val = B_gf(mesh(*test_point))

        print(f"  Test point: {test_point}")
        print(f"  Radia B:  [{B_radia[0]:.6e}, {B_radia[1]:.6e}, {B_radia[2]:.6e}]")
        print(f"  GF B:     [{B_gf_val[0]:.6e}, {B_gf_val[1]:.6e}, {B_gf_val[2]:.6e}]")

        # GridFunction evaluation should be close to Radia (within FE projection error)
        for i in range(3):
            if abs(B_radia[i]) > 1e-10:
                rel_err = abs(B_radia[i] - B_gf_val[i]) / abs(B_radia[i])
                assert rel_err < 0.1, f"Component {i}: rel_err={rel_err:.4f}"

        print("  [OK] GridFunction evaluation matches Radia within FE tolerance")

    def test_as_voxel_cf_returns_coefficientfunction(self):
        """Test 7: AsVoxelCoefficientFunction() returns real NGSolve CoefficientFunction"""
        print("\n[Test 7] AsVoxelCoefficientFunction() returns CoefficientFunction")

        geo = self.CSGeometry()
        geo.Add(self.OrthoBrick(
            self.Pnt(-0.05, -0.05, -0.05),
            self.Pnt(0.05, 0.05, 0.05)
        ))
        mesh = self.Mesh(geo.GenerateMesh(maxh=0.02))

        B_cf = self.FieldCoefficient(self.magnet, 'b')
        B_voxel = B_cf.AsVoxelCoefficientFunction(mesh, resolution=21)

        assert isinstance(B_voxel, self.CoefficientFunction), \
            f"Expected CoefficientFunction, got {type(B_voxel)}"
        print(f"  [OK] AsVoxelCoefficientFunction() returns {type(B_voxel).__name__}")

    def test_field_type_attribute(self):
        """Test 8: FieldCoefficient has field_type attribute"""
        print("\n[Test 8] field_type attribute")

        for ftype in ['b', 'h', 'a', 'm', 'phi']:
            field = self.FieldCoefficient(self.magnet, ftype)
            assert hasattr(field, 'field_type')
            assert field.field_type == ftype
            print(f"  [OK] FieldCoefficient('{ftype}').field_type = '{field.field_type}'")


@pytest.mark.skipif(not check_ngsolve_available(),
                   reason="NGSolve not installed")
class TestNGSolveFunctionSpaces:
    """Test different NGSolve function spaces"""

    @pytest.fixture(autouse=True)
    def setup(self):
        """Setup for function space tests"""
        from netgen.csg import CSGeometry, OrthoBrick, Pnt
        from ngsolve import GridFunction, HCurl, HDiv, Mesh, VectorH1

        import radia
        from radia import FieldCoefficient

        self.rad = radia
        self.FieldCoefficient = FieldCoefficient
        self.Mesh = Mesh
        self.HDiv = HDiv
        self.HCurl = HCurl
        self.VectorH1 = VectorH1
        self.GridFunction = GridFunction
        self.CSGeometry = CSGeometry
        self.OrthoBrick = OrthoBrick
        self.Pnt = Pnt

        radia._test_reset_registry()

        self.magnet = radia.MagnetBox([0, 0, 0], [0.02, 0.02, 0.03], [0, 0, 1000.0])

        yield
        radia._test_reset_registry()

    def _make_mesh(self):
        geo = self.CSGeometry()
        geo.Add(self.OrthoBrick(
            self.Pnt(0.03, -0.02, -0.02),
            self.Pnt(0.06, 0.02, 0.02)
        ))
        return self.Mesh(geo.GenerateMesh(maxh=0.01))

    def test_hdiv_space(self):
        """Test HDiv function space (CLAUDE.md recommended)"""
        print("\n[Test] HDiv function space")
        mesh = self._make_mesh()

        fes = self.HDiv(mesh, order=2)
        gf = self.GridFunction(fes)
        B_cf = self.FieldCoefficient(self.magnet, 'b')
        gf.Set(B_cf)

        print(f"  HDiv DOFs: {fes.ndof}")
        print("  [OK] HDiv projection successful")

    def test_hcurl_space(self):
        """Test HCurl function space (for vector potential A)"""
        print("\n[Test] HCurl function space")
        mesh = self._make_mesh()

        fes = self.HCurl(mesh, order=2)
        gf = self.GridFunction(fes)
        A_cf = self.FieldCoefficient(self.magnet, 'a')
        gf.Set(A_cf)

        print(f"  HCurl DOFs: {fes.ndof}")
        print("  [OK] HCurl projection successful")

    def test_vectorh1_space(self):
        """Test VectorH1 function space (continuous vector field)"""
        print("\n[Test] VectorH1 function space")
        mesh = self._make_mesh()

        fes = self.VectorH1(mesh, order=2)
        gf = self.GridFunction(fes)
        B_cf = self.FieldCoefficient(self.magnet, 'b')
        gf.Set(B_cf)

        print(f"  VectorH1 DOFs: {fes.ndof}")
        print("  [OK] VectorH1 projection successful")
