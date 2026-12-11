#!/usr/bin/env python
"""Extract Netgen volume elements for radia.Compound.FromMesh."""

import radia
from ngsolve import VOL, ET


# Standard tetrahedral face topology (1-indexed for Radia)
# Face winding from legacy integral solver KK4T definition for compatibility
# Netgen vertices: v0, v1, v2, v3 (0-indexed) -> 1, 2, 3, 4 (Radia 1-indexed)
# Each face is a triangle opposite to one vertex
TETRA_FACES = [
    [1, 2, 4],  # Face 0: opposite to v2 (triangle v0-v1-v3)
    [2, 3, 4],  # Face 1: opposite to v0 (triangle v1-v2-v3)
    [3, 1, 4],  # Face 2: opposite to v1 (triangle v2-v0-v3)
    [1, 3, 2],  # Face 3: opposite to v3 (triangle v0-v2-v1)
]

# Hexahedral face topology (1-indexed for Radia)
# Standard brick/hexahedron with 8 vertices
# Vertices numbered as: v0-v7 (0-indexed) -> 1-8 (Radia 1-indexed)
#
# WARNING: Hexahedral elements have known issues in Radia fixed-magnetization path
# ============================================================
# 1. Non-convex (concave) meshes: Hexahedral meshes from Netgen may produce
#    non-convex (concave) elements, which cause errors in Radia fixed-magnetization path.
#    Radia requires convex polyhedra for correct field computation.
#
# 2. Netgen 3D hex meshing limitations: Netgen's 3D hexahedral meshing
#    functionality is very limited and often produces poor quality meshes.
#
# EXCEPTION: Regular cubic hexahedral meshes (structured grids) are safe
#            and do not produce concave elements. These work correctly in Radia.
#
# Recommended: Use tetrahedral meshes for general geometries
HEX_FACES = [
    [1, 4, 3, 2],  # Bottom face (z=0)
    [5, 6, 7, 8],  # Top face (z=1)
    [1, 2, 6, 5],  # Front face (y=0)
    [3, 4, 8, 7],  # Back face (y=1)
    [1, 5, 8, 4],  # Left face (x=0)
    [2, 3, 7, 6]   # Right face (x=1)
]

# Wedge/Pentahedron face topology (1-indexed for Radia)
# Standard wedge/prism with 6 vertices (triangular prism)
# Vertices: v0-v5 (0-indexed) -> 1-6 (Radia 1-indexed)
# Bottom triangle: v0, v1, v2
# Top triangle: v3, v4, v5
WEDGE_FACES = [
    [1, 3, 2],     # Bottom triangle face (v0-v2-v1)
    [4, 5, 6],     # Top triangle face (v3-v4-v5)
    [1, 2, 5, 4],  # Quad face (v0-v1-v4-v3)
    [2, 3, 6, 5],  # Quad face (v1-v2-v5-v4)
    [3, 1, 4, 6]   # Quad face (v2-v0-v3-v5)
]

# Pyramid face topology (1-indexed for Radia)
# Standard pyramid with 5 vertices
# Vertices: v0-v4 (0-indexed) -> 1-5 (Radia 1-indexed)
# Base quad: v0, v1, v2, v3
# Apex: v4
PYRAMID_FACES = [
    [1, 4, 3, 2],  # Base quad face (v0-v3-v2-v1)
    [1, 2, 5],     # Triangle face (v0-v1-v4)
    [2, 3, 5],     # Triangle face (v1-v2-v4)
    [3, 4, 5],     # Triangle face (v2-v3-v4)
    [4, 1, 5]      # Triangle face (v3-v0-v4)
]


def compute_element_centroid(vertices):
    """
    Compute the centroid of an element from its vertices.

    Parameters
    ----------
    vertices : list of list
        List of vertex coordinates [[x1,y1,z1], [x2,y2,z2], ...]

    Returns
    -------
    list
        Centroid coordinates [cx, cy, cz]
    """
    n = len(vertices)
    cx = sum(v[0] for v in vertices) / n
    cy = sum(v[1] for v in vertices) / n
    cz = sum(v[2] for v in vertices) / n
    return [cx, cy, cz]


def extract_elements(mesh, material_filter=None, allow_hex=False, allow_wedge=False):
    """
    Extract volume elements (tetrahedra and optionally hexahedra) from NGSolve mesh.

    Parameters
    ----------
    mesh : ngsolve.Mesh
        Input mesh from Netgen/NGSolve
    material_filter : str, list of str, or None, optional
        Filter elements by material name(s):
        - str: Import only elements with this material name
        - list of str: Import only elements with these material names
        - None: Import all elements (default)
    allow_hex : bool, optional
        If True, allow hexahedral elements (ET.HEX)
        If False, raise error on non-tetrahedral elements
        Default: False
        WARNING: Hexahedral elements may cause issues in Radia fixed-magnetization path

    Returns
    -------
    tuple of (list of dict, int)
        (elements, skipped_count) where elements is list of dicts:
        {
            'vertices': [[x1,y1,z1], ...],  # 4 for TET, 8 for HEX
            'element_index': int,
            'element_type': str,  # 'TET' or 'HEX'
            'material': str  # Material name
        }

    Raises
    ------
    ValueError
        If mesh contains unsupported element types

    Notes
    -----
    - Vertex coordinates extracted from mesh.vertices
    - Tetrahedral elements (ET.TET): 4 vertices
    - Hexahedral elements (ET.HEX): 8 vertices (if allow_hex=True)
    - Element indices are 0-based
    - Material filtering reduces import time for multi-material meshes
    """
    # Normalize material_filter to set
    if material_filter is None:
        allowed_materials = None
    elif isinstance(material_filter, str):
        allowed_materials = {material_filter}
    elif isinstance(material_filter, (list, tuple)):
        allowed_materials = set(material_filter)
    else:
        raise ValueError(
            f"material_filter must be str, list, or None, got {type(material_filter)}"
        )

    elements = []
    skipped_count = 0
    hex_count = 0
    tet_count = 0
    wedge_count = 0

    for el_idx, el in enumerate(mesh.Elements(VOL)):
        # Check material filter
        if allowed_materials is not None:
            if el.mat not in allowed_materials:
                skipped_count += 1
                continue

        # Check element type
        if el.type == ET.TET:
            element_type = 'TET'
            expected_vertices = 4
            tet_count += 1
        elif el.type == ET.HEX and allow_hex:
            element_type = 'HEX'
            expected_vertices = 8
            hex_count += 1
        elif el.type == ET.PRISM and allow_wedge:
            element_type = 'WEDGE'
            expected_vertices = 6
            wedge_count += 1
        else:
            if el.type == ET.HEX:
                raise ValueError(
                    f"Element {el_idx} is hexahedral (ET.HEX). "
                    f"Hexahedral elements are not allowed by default. "
                    f"Set allow_hex=True to enable (WARNING: may cause magnetic block issues)."
                )
            elif el.type == ET.PRISM:
                raise ValueError(
                    f"Element {el_idx} is a wedge/prism (ET.PRISM). "
                    f"Wedge elements are not allowed by default. "
                    f"Set allow_wedge=True to enable (WARNING: may cause magnetic block issues)."
                )
            else:
                raise ValueError(
                    f"Element {el_idx} has unsupported type {el.type}. "
                    f"Only ET.TET (tetrahedra) and optionally ET.HEX (hexahedra) / "
                    f"ET.PRISM (wedges) supported."
                )

        # Extract vertex NodeId objects (NGSolve format: V0, V1, etc.)
        vert_node_ids = el.vertices

        if len(vert_node_ids) != expected_vertices:
            raise ValueError(
                f"Element {el_idx}: Expected {expected_vertices} vertices for {element_type}, "
                f"got {len(vert_node_ids)}"
            )

        # Get vertex coordinates in original NGSolve order
        vertices = []
        for v_node in vert_node_ids:
            v_idx = v_node.nr  # Get integer index from NodeId
            v = mesh.vertices[v_idx]
            coord = v.point
            vertices.append([coord[0], coord[1], coord[2]])

        elements.append({
            'vertices': vertices,
            'element_index': el_idx,
            'element_type': element_type,
            'material': el.mat
        })

    if hex_count > 0:
        print(f"[WARNING] Imported {hex_count} hexahedral elements. "
              f"Hexahedra may cause numerical issues in Radia fixed-magnetization path.")
    if wedge_count > 0:
        print(f"[WARNING] Imported {wedge_count} wedge/prism elements. "
              f"Wedges may cause numerical issues in Radia fixed-magnetization path.")

    return elements, skipped_count


def _compound_from_mesh(mesh, material, magnetization, material_filter):
    """Create owning polyhedra in Netgen element order."""
    elements, _ = extract_elements(
        mesh, material_filter=material_filter, allow_hex=True, allow_wedge=True,
    )
    constructors = {
        "TET": radia.Tetrahedron,
        "HEX": radia.Hexahedron,
        "WEDGE": radia.Prism,
    }
    per_element = magnetization if callable(magnetization) else None
    members = [
        constructors[element["element_type"]](
            element["vertices"],
            magnetization if per_element is None else per_element(element["element_index"]),
        )
        for element in elements
    ]
    compound = radia.Compound(members)
    if material is not None:
        compound.mat = material
    return compound


# Module-level constants for external use
__version__ = '0.3.0'
__all__ = [
    'extract_elements',
    'compute_element_centroid',
    'TETRA_FACES',
    'HEX_FACES',
    'WEDGE_FACES',
    'PYRAMID_FACES'
]
