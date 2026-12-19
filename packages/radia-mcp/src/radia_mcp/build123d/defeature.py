"""Find and remove small holes and blends before meshing (lengths in mm)."""

import math

_HOLE_SPAN = math.radians(200)  # a concave blend spans less than this


def _u_span(face):
    from nanocct.BRepAdaptor import BRepAdaptor_Surface

    surface = BRepAdaptor_Surface(face.wrapped)
    return surface.LastUParameter() - surface.FirstUParameter()


def _blend_radius(face):
    """Radius of a cylinder or sphere, or the tube radius of a torus."""
    from nanocct.BRepAdaptor import BRepAdaptor_Surface
    from nanocct.GeomAbs import GeomAbs_SurfaceType

    surface = BRepAdaptor_Surface(face.wrapped)
    kind = surface.GetType()
    if kind == GeomAbs_SurfaceType.GeomAbs_Cylinder:
        return surface.Cylinder().Radius()
    if kind == GeomAbs_SurfaceType.GeomAbs_Torus:
        return surface.Torus().MinorRadius()
    if kind == GeomAbs_SurfaceType.GeomAbs_Sphere:
        return surface.Sphere().Radius()
    return None


def _fills_a_corner(face):
    """True for a concave round: the centre of its small radius lies outside the material."""
    import numpy as np
    from nanocct.BRepAdaptor import BRepAdaptor_Surface
    from nanocct.GeomAbs import GeomAbs_SurfaceType

    surface = BRepAdaptor_Surface(face.wrapped)
    kind = surface.GetType()
    point = face.position_at(0.5, 0.5)
    p = np.array([point.X, point.Y, point.Z])
    n = np.array(list(face.normal_at(point)))  # outward, follows the face orientation
    if kind == GeomAbs_SurfaceType.GeomAbs_Sphere:
        c = surface.Sphere().Location()
        centre = np.array([c.X(), c.Y(), c.Z()])
    else:
        frame = surface.Cylinder().Position() if kind == GeomAbs_SurfaceType.GeomAbs_Cylinder else surface.Torus().Position()
        o, d = frame.Location(), frame.Direction()
        o, d = np.array([o.X(), o.Y(), o.Z()]), np.array([d.X(), d.Y(), d.Z()])
        centre = o + d * (p - o).dot(d)  # nearest point on the axis
        if kind == GeomAbs_SurfaceType.GeomAbs_Torus:
            radial = p - centre
            centre = centre + radial / np.linalg.norm(radial) * surface.Torus().MajorRadius()
    return float((centre - p).dot(n)) > 0


def _real_edges(face):
    from nanocct.BRep import BRep_Tool

    return [e for e in face.edges() if not BRep_Tool.Degenerated_s(e.wrapped)]


def _is_concave(face):
    point = face.position_at(0.5, 0.5)
    axis = face.axis_of_rotation
    return face.normal_at(point).dot(point - axis.position) < 0


def _axis_key(face):
    axis = face.axis_of_rotation
    d, p = axis.direction, axis.position
    sign = 1 if max((d.X, d.Y, d.Z), key=abs) > 0 else -1
    d = d * sign
    foot = p - d * p.dot(d)
    # +0.0 so that -0.0 and 0.0 give one key
    radius = face.radius if hasattr(face, "radius") and face.geom_type.name == "CYLINDER" else 0.0
    return tuple(round(v, 3) + 0.0 for v in (d.X, d.Y, d.Z, foot.X, foot.Y, foot.Z, radius))


def _groups(faces):
    """Connected groups of faces (sharing an edge)."""
    left, out = list(faces), []
    while left:
        group = [left.pop()]
        edges = set(_real_edges(group[0]))
        grown = True
        while grown:
            grown = False
            for f in list(left):
                if edges & set(_real_edges(f)):
                    group.append(f)
                    edges |= set(_real_edges(f))
                    left.remove(f)
                    grown = True
        out.append(group)
    return out


def find_small_features(shape, hole_diameter: float, blend_radius: float,
                        concave_blends: bool = False) -> list[dict]:
    """Holes narrower than hole_diameter and blends smaller than blend_radius.

    Concave blends (inside corners) are left out unless concave_blends: a
    sharp inside corner has no finite peak stress, so removing them changes
    stress results with the mesh.
    """
    from build123d import GeomType

    faces = list(shape.faces())
    holes: dict[tuple, list] = {}
    blends = []
    for face in faces:
        kind = face.geom_type
        if kind == GeomType.CYLINDER and face.radius < hole_diameter / 2 - 1e-6 and _is_concave(face):
            holes.setdefault(_axis_key(face), []).append(face)
        size = _blend_radius(face)
        if size is not None and size < blend_radius - 1e-6:
            if concave_blends or not _fills_a_corner(face):
                blends.append(face)

    features, used = [], set()
    for key, group in holes.items():
        if sum(_u_span(f) for f in group) <= _HOLE_SPAN:
            continue  # part of a round, not a hole
        members = list(group)
        edges = set(e for f in members for e in _real_edges(f))
        for face in faces:
            if face in members:
                continue
            own = set(_real_edges(face))
            # a blind hole's bottom: bounded only by the hole's own edges
            bottom = own and own <= edges
            # a chamfer or countersink at the mouth: a cone on the same axis
            mouth = (face.geom_type == GeomType.CONE and own & edges
                     and _axis_key(face)[:6] == key[:6])
            if bottom or mouth:
                members.append(face)
        used.update(members)
        features.append({"kind": "hole", "diameter_mm": round(2 * key[-1], 4),
                         "axis_direction": list(key[:3]), "axis_point_mm": list(key[3:6]),
                         "faces": members})
    blend_faces = [f for f in blends if f not in used]
    inside = [f for f in blend_faces if _fills_a_corner(f)]
    outside = [f for f in blend_faces if f not in inside]
    for group in _groups(outside) + _groups(inside):
        sizes = [_blend_radius(f) for f in group]
        c = group[0].center()
        features.append({"kind": "blend", "radius_mm": round(max(sizes), 4), "face_count": len(group),
                         "concave": _fills_a_corner(group[0]),
                         "at_mm": [round(v, 3) for v in (c.X, c.Y, c.Z)], "faces": group})
    for number, feature in enumerate(features):
        feature["id"] = number
    return features


def remove_faces(shape, faces):
    """Remove faces and let the neighbours close the gap; returns the new shape."""
    from build123d import Shape
    from nanocct.BRepAlgoAPI import BRepAlgoAPI_Defeaturing

    tool = BRepAlgoAPI_Defeaturing()
    tool.SetShape(shape.wrapped)
    for face in faces:
        tool.AddFaceToRemove(face.wrapped)
    tool.SetRunParallel(False)
    tool.Build()
    if not tool.IsDone():
        raise RuntimeError("the CAD kernel could not remove these faces")
    return Shape.cast(tool.Shape())
