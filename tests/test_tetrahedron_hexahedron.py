"""
Test Tetrahedron and Hexahedron APIs.

These tests verify that the tetrahedron and hexahedron creation APIs
work correctly for creating magnetic elements.
"""
import numpy as np
import pytest

import radia


class TestObjTetrahedron:
    """Tests for Tetrahedron API."""

    def setup_method(self):
        radia._test_reset_registry()

    def test_basic_creation(self):
        """Test basic tetrahedron creation."""
        vertices = [
            [0, 0, 0], [0.1, 0, 0], [0.05, 0.0866, 0], [0.05, 0.0289, 0.0816]
        ]
        tetra = radia.Tetrahedron(vertices, [0, 0, 954930])
        assert isinstance(tetra, radia.Object)

    def test_creation_without_magnetization(self):
        """Test tetrahedron creation without magnetization (defaults to zero)."""
        vertices = [
            [0, 0, 0], [0.1, 0, 0], [0.05, 0.0866, 0], [0.05, 0.0289, 0.0816]
        ]
        tetra = radia.Tetrahedron(vertices, [0, 0, 0])
        assert isinstance(tetra, radia.Object)

    @pytest.mark.parametrize("vertices,magnetization,point,component", [
        ([[0, 0, 0], [0.1, 0, 0], [0.05, 0.0866, 0], [0.05, 0.0289, 0.0816]],
         [0, 0, 954930], [0.05, 0.03, 0.2], "b"),
        ([[0, 0, 0], [0.1, 0, 0], [0, 0.1, 0], [0, 0, 0.1]],
         [0, 0, 12000], [0.15, 0.05, 0.05], "h"),
    ], ids=["regular-B", "right-H"])
    def test_field_computation(self, vertices, magnetization, point, component):
        """Permanent tetrahedra produce finite fields without a soft-iron solve."""
        tetra = radia.Tetrahedron(vertices, magnetization)
        field = radia.Field(tetra, component, point)
        assert len(field) == 3
        assert np.all(np.isfinite(field))
        assert np.linalg.norm(field) > 0

    def test_wrong_vertex_count_3(self):
        """Test that 3 vertices raises error."""
        vertices = [[0, 0, 0], [1, 0, 0], [0.5, 0.866, 0]]
        with pytest.raises(Exception) as excinfo:
            radia.Tetrahedron(vertices, [0, 0, 954930])
        assert "4 vertices" in str(excinfo.value)

    def test_wrong_vertex_count_5(self):
        """Test that 5 vertices raises error."""
        vertices = [
            [0, 0, 0], [1, 0, 0], [0.5, 0.866, 0], [0.5, 0.289, 0.816], [0, 0, 1]
        ]
        with pytest.raises(Exception) as excinfo:
            radia.Tetrahedron(vertices, [0, 0, 954930])
        assert "4 vertices" in str(excinfo.value)

    def test_field_consistency(self):
        """Test that field computation is consistent across multiple calls."""
        vertices = [
            [0, 0, 0], [0.1, 0, 0], [0.05, 0.0866, 0], [0.05, 0.0289, 0.0816]
        ]

        radia._test_reset_registry()
        tetra = radia.Tetrahedron(vertices, [0, 0, 954930])
        B1 = radia.Field(tetra, 'b', [0.05, 0.03, 0.2])
        B2 = radia.Field(tetra, 'b', [0.05, 0.03, 0.2])

        np.testing.assert_allclose(B1, B2, rtol=1e-10)


class TestObjHexahedron:
    """Tests for Hexahedron API."""

    def setup_method(self):
        radia._test_reset_registry()

    def test_basic_creation(self):
        """Test basic hexahedron creation."""
        s = 0.05
        vertices = [
            [-s, -s, -s], [s, -s, -s], [s, s, -s], [-s, s, -s],
            [-s, -s, s], [s, -s, s], [s, s, s], [-s, s, s]
        ]
        hex_obj = radia.Hexahedron(vertices, [0, 0, 954930])
        assert isinstance(hex_obj, radia.Object)

    def test_creation_without_magnetization(self):
        """Test hexahedron creation without magnetization (defaults to zero)."""
        s = 0.05
        vertices = [
            [-s, -s, -s], [s, -s, -s], [s, s, -s], [-s, s, -s],
            [-s, -s, s], [s, -s, s], [s, s, s], [-s, s, s]
        ]
        hex_obj = radia.Hexahedron(vertices, [0, 0, 0])
        assert isinstance(hex_obj, radia.Object)

    def test_field_computation(self):
        """Test field computation from hexahedron."""
        s = 0.05
        vertices = [
            [-s, -s, -s], [s, -s, -s], [s, s, -s], [-s, s, -s],
            [-s, -s, s], [s, -s, s], [s, s, s], [-s, s, s]
        ]
        hex_obj = radia.Hexahedron(vertices, [0, 0, 954930])
        B = radia.Field(hex_obj, 'b', [0, 0, 0.15])
        assert len(B) == 3
        assert abs(B[2]) > 0  # Z-component should be non-zero

    def test_wrong_vertex_count_4(self):
        """Test that 4 vertices raises error."""
        vertices = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]]
        with pytest.raises(Exception) as excinfo:
            radia.Hexahedron(vertices, [0, 0, 954930])
        assert "8 vertices" in str(excinfo.value)

    def test_wrong_vertex_count_10(self):
        """Test that 10 vertices raises error."""
        s = 0.05
        vertices = [
            [-s, -s, -s], [s, -s, -s], [s, s, -s], [-s, s, -s],
            [-s, -s, s], [s, -s, s], [s, s, s], [-s, s, s],
            [0, 0, 0], [0, 0, 1]  # Extra vertices
        ]
        with pytest.raises(Exception) as excinfo:
            radia.Hexahedron(vertices, [0, 0, 954930])
        assert "8 vertices" in str(excinfo.value)

    def test_field_consistency(self):
        """Test that field computation is consistent across multiple calls."""
        s = 0.05
        vertices = [
            [-s, -s, -s], [s, -s, -s], [s, s, -s], [-s, s, -s],
            [-s, -s, s], [s, -s, s], [s, s, s], [-s, s, s]
        ]

        radia._test_reset_registry()
        hex_obj = radia.Hexahedron(vertices, [0, 0, 954930])
        B1 = radia.Field(hex_obj, 'b', [0, 0, 0.15])
        B2 = radia.Field(hex_obj, 'b', [0, 0, 0.15])

        np.testing.assert_allclose(B1, B2, rtol=1e-10)


class TestMaterialApplication:
    """Test material application to tetrahedra and hexahedra."""

    def setup_method(self):
        radia._test_reset_registry()

    def test_tetrahedron_with_linear_material_requires_mesh_backed_hdiv(self):
        """Mesh-less soft iron must be modeled through the mesh-backed HDiv route."""
        vertices = [
            [0, 0, 0], [0.1, 0, 0], [0.05, 0.0866, 0], [0.05, 0.0289, 0.0816]
        ]
        tetra = radia.Tetrahedron(vertices, [0, 0, 0])

        # Apply linear material (mu_r = 1000)
        mat = radia.LinearMaterial(1000)
        tetra.mat = mat

        with pytest.raises(RuntimeError, match="[Mm]esh-less soft iron"):
            radia.Solve(tetra, 0.0001, 100, 0)

    def test_hexahedron_soft_iron_requires_mesh_backed_hdiv(self):
        """Hexahedron + LinearMaterial soft iron is not a supported mesh-less solve path."""
        radia.SetDemagnetizationBackend("auto")
        s = 0.05
        vertices = [
            [-s, -s, -s], [s, -s, -s], [s, s, -s], [-s, s, -s],
            [-s, -s, s], [s, -s, s], [s, s, s], [-s, s, s]
        ]
        hex_obj = radia.Hexahedron(vertices, [0, 0, 0])
        hex_obj.mat = radia.LinearMaterial(1000)
        with pytest.raises(RuntimeError, match="[Mm]esh-less soft iron"):
            radia.Solve(hex_obj, 0.0001, 100, 0)


class TestContainer:
    """Test adding tetrahedra and hexahedra to containers."""

    def setup_method(self):
        radia._test_reset_registry()

    def test_tetrahedra_in_container(self):
        """Test creating container with multiple tetrahedra."""
        vertices1 = [[0, 0, 0], [0.1, 0, 0], [0.05, 0.0866, 0], [0.05, 0.0289, 0.0816]]
        vertices2 = [[0.2, 0, 0], [0.3, 0, 0], [0.25, 0.0866, 0], [0.25, 0.0289, 0.0816]]

        t1 = radia.Tetrahedron(vertices1, [0, 0, 954930])
        t2 = radia.Tetrahedron(vertices2, [0, 0, 954930])

        container = radia.Compound([t1, t2])
        assert isinstance(container, radia.Compound)

        # Field from container should be sum of individual fields
        B = radia.Field(container, 'b', [0.15, 0, 0.2])
        assert len(B) == 3

    def test_mixed_container(self):
        """Test container with both tetrahedra and hexahedra."""
        tetra_verts = [[0, 0, 0], [0.1, 0, 0], [0.05, 0.0866, 0], [0.05, 0.0289, 0.0816]]
        hex_verts = [
            [0.2, -0.05, -0.05], [0.3, -0.05, -0.05], [0.3, 0.05, -0.05], [0.2, 0.05, -0.05],
            [0.2, -0.05, 0.05], [0.3, -0.05, 0.05], [0.3, 0.05, 0.05], [0.2, 0.05, 0.05]
        ]

        tetra = radia.Tetrahedron(tetra_verts, [0, 0, 954930])
        hex_obj = radia.Hexahedron(hex_verts, [0, 0, 954930])

        container = radia.Compound([tetra, hex_obj])
        assert isinstance(container, radia.Compound)

        B = radia.Field(container, 'b', [0.15, 0, 0.2])
        assert len(B) == 3


if __name__ == '__main__':
    pytest.main([__file__, '-v'])
