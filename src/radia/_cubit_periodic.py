# SPDX-License-Identifier: LGPL-2.1-only
from collections import defaultdict
from dataclasses import dataclass, field
from math import dist, isfinite


@dataclass
class PeriodicIdentification:
    name: str = ""
    master_label: str = ""
    slave_label: str = ""
    translation: tuple = (0., 0., 0.)
    matching_distance: float = 0.
    boundary_pairs: list = field(default_factory=list)


def boundary_data(mesh):
    labels = {}
    owners = {}
    for index in range(1, mesh.GetNFaceDescriptors() + 1):
        face = mesh.FaceDescriptor(index)
        if face.bc < 1:
            raise RuntimeError("Invalid boundary-condition property")
        owners[index] = face.bc
        previous = labels.setdefault(face.bc, face.bcname)
        if previous != face.bcname:
            raise RuntimeError(f"Conflicting labels at boundary {face.bc}")
    faces = defaultdict(list)
    vertices = {}
    for face in mesh.Elements2D():
        bc = owners[face.index]
        numbers = []
        for vertex in face.vertices:
            number = vertex.nr1
            vertices[number] = vertex
            numbers.append(number)
        faces[bc].append(tuple(numbers))
    points = {bc: set(node for nodes in elements for node in nodes) for bc, elements in faces.items()}
    return labels, owners, faces, vertices, points


def translated_distance(mesh, vertices, master, slave, translation):
    p = mesh[vertices[master]].p
    target = [x + d for x, d in zip(p, translation)]
    return dist(target, mesh[vertices[slave]].p)


def kelvin_contract(mesh, translation, match):
    if (len(translation) != 3 or not all(map(isfinite, translation)) or
            not isfinite(match) or not 0 < match < dist(translation, (0., 0., 0.))):
        raise RuntimeError("Invalid Kelvin translation or matching distance")
    labels, _, _, vertices, points = boundary_data(mesh)
    inner = sorted(i for i, name in labels.items() if name == "kelvin_int")
    outer = {i for i, name in labels.items() if name == "kelvin_ext"}
    if not inner or not outer:
        raise RuntimeError("Kelvin pairing needs both kelvin_int and kelvin_ext")
    pairs = []
    for left in inner:
        candidates = [
            right for right in outer if len(points[left]) == len(points[right])
            and points[left] and all(
                any(translated_distance(mesh, vertices, master, slave, translation) <= match
                    for slave in points[right])
                for master in points[left]
            )
        ]
        if len(candidates) != 1:
            raise RuntimeError(f"Expected one matching Kelvin patch for boundary {left}, found {candidates}")
        right, = candidates
        pairs.append((left, right))
    if {right for _, right in pairs} != outer or len(pairs) != len(outer):
        raise RuntimeError("Kelvin patch map is not bijective")
    return PeriodicIdentification("kelvin", "kelvin_int", "kelvin_ext", translation, match, pairs)


def apply_periodic(mesh, contract, original_surfaces):
    if (not contract.name or not contract.master_label or not contract.slave_label or
            contract.master_label == contract.slave_label or len(contract.translation) != 3 or
            not all(map(isfinite, contract.translation)) or
            not isfinite(contract.matching_distance) or contract.matching_distance <= 0 or
            not contract.boundary_pairs):
        raise RuntimeError("Explicit named periodic contract is incomplete")
    if mesh.GetNrIdentifications():
        raise RuntimeError("Pre-existing periodic metadata is unsupported")
    labels, owners, faces, vertices, points = boundary_data(mesh)
    patches = dict(contract.boundary_pairs)
    slaves = set(patches.values())
    if len(patches) != len(contract.boundary_pairs) or len(slaves) != len(patches) or slaves & patches.keys():
        raise RuntimeError("Periodic patch map is not one-to-one")
    for label, patch in ((contract.master_label, set(patches)), (contract.slave_label, slaves)):
        if patch != {index for index, name in labels.items() if name == label}:
            raise RuntimeError(f"Periodic patch map disagrees with boundary label {label}")
        if any(not points.get(index) for index in patch):
            raise RuntimeError("Empty periodic patch")
    left = set().union(*(points[index] for index in patches))
    right = set().union(*(points[index] for index in slaves))
    if len(left) != len(right) or left & right:
        raise RuntimeError("Invalid periodic point-set cardinality or overlap")
    vertex_map = {}
    distances = []
    for master in sorted(left):
        allowed = set.intersection(*(points[j] for i, j in patches.items() if master in points[i]))
        candidates = [
            (slave, translated_distance(mesh, vertices, master, slave, contract.translation))
            for slave in sorted(allowed)
        ]
        near = [(slave, gap) for slave, gap in candidates if gap <= contract.matching_distance]
        if len(near) != 1:
            raise RuntimeError(f"Periodic master point {master} has {len(near)} candidates")
        slave, gap = near[0]
        vertex_map[master] = slave
        distances.append(gap)
    if set(vertex_map.values()) != right:
        raise RuntimeError("Incomplete periodic slave coverage")
    if any(len(cell.vertices) != 4 for cell in mesh.Elements3D()):
        raise RuntimeError("Periodic export requires linear tetrahedral connectivity")
    master_triangles, slave_triangles = [], []
    for i, j in sorted(patches.items()):
        a, b = [sorted(tuple(sorted(tri)) for tri in faces[k]) for k in (i, j)]
        if any(len(tri) != 3 or len(set(tri)) != 3 for tri in a + b):
            raise RuntimeError("Named periodic geometry requires linear, nondegenerate triangles")
        if len(set(a)) != len(a) or len(set(b)) != len(b):
            raise RuntimeError("Duplicate periodic triangles")
        image = [tuple(vertex_map[node] for node in tri) for tri in a]
        if {tuple(sorted(tri)) for tri in image} != set(b):
            raise RuntimeError("Periodic triangle coverage is incomplete")
        master_triangles.extend(a)
        slave_triangles.extend(image)
    triangles = master_triangles, slave_triangles
    copies = mesh.CopyPeriodicCurvature(*triangles) if mesh.GetCurveOrder() > 1 else 0
    for left_node, right_node in vertex_map.items():
        mesh.AddPointIdentification(vertices[left_node], vertices[right_node], 1)
    mesh.SetPeriodicIdentificationName(1, contract.name)
    descriptors = [
        dict(fd=fd, bc=bc, cubit_surface=original_surfaces[fd]) for fd, bc in owners.items()
    ]
    return triangles, dict(name=contract.name, nr=1, type=2, pair_count=len(vertex_map),
                           max_distance=max(distances), descriptor_mapping=descriptors,
                           curved_transfer_count=copies)
