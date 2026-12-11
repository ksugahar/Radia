"""Fixed-magnetization geometry helpers."""

import radia


def _box_vertices(center, dimensions):
    """Return the eight Hexahedron corners from center and full edge lengths."""
    cx, cy, cz = (float(v) for v in center)
    hx, hy, hz = (float(v) / 2.0 for v in dimensions)
    # 8 vertices: bottom face (z-) CCW, then top face (z+) CCW -- the netgen hexahedron winding
    # expected by Hexahedron.
    verts = [
        [cx - hx, cy - hy, cz - hz], [cx + hx, cy - hy, cz - hz],
        [cx + hx, cy + hy, cz - hz], [cx - hx, cy + hy, cz - hz],
        [cx - hx, cy - hy, cz + hz], [cx + hx, cy - hy, cz + hz],
        [cx + hx, cy + hy, cz + hz], [cx - hx, cy + hy, cz + hz],
    ]
    return verts


def magnet_box(center, dimensions, magnetization):
    """Build a fixed-magnetization Hexahedron using meters and A/m."""
    return radia.Hexahedron(_box_vertices(center, dimensions),
                            [float(value) for value in magnetization])
