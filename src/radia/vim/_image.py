"""Mirror-image utilities for HDiv-VIM symmetry reduction."""
import math


def parse_image_string(image):
    """Parse tokens such as ``+x-z`` into ``(axis, sign)`` pairs."""
    value = image.strip().lower().replace(" ", "")
    planes = []
    axis_of = {"x": 0, "y": 1, "z": 2}
    index = 0
    while index < len(value):
        if (value[index] not in "+-" or index + 1 >= len(value)
                or value[index + 1] not in axis_of):
            raise ValueError(
                "bad IMA image string %r (expected tokens like '+x','-z')" % image
            )
        planes.append((axis_of[value[index + 1]], 1 if value[index] == "+" else -1))
        index += 2
    axes = [axis for axis, _ in planes]
    if len(set(axes)) != len(axes):
        raise ValueError("IMA image string %r repeats an axis" % image)
    return planes


def image_group(planes):
    """Return every non-empty reflection subset and its product sign."""
    images = []
    for mask in range(1, 1 << len(planes)):
        axes = []
        sign = 1
        for index, (axis, plane_sign) in enumerate(planes):
            if mask & (1 << index):
                axes.append(axis)
                sign *= plane_sign
        images.append((tuple(sorted(axes)), sign))
    return images


def cyclic_image_terms(planes, n_fold, alternating=False):
    """Return the (masks, signs, angles) of an N-fold rotation group, with optional mirrors.

    The mirrors are the ``-z`` midplane and one of ``+x`` and ``+y``, the plane that halves a
    sector. Each term is T = M o R: rotate about +z, then mirror on the mask axes. The rotations
    come first, because the connected sector pairs its seam with the first angle. The
    antisymmetric ``-z`` form leaves the HDiv normal trace free, which is what a field crossing
    the midplane needs.
    """
    planes = list(planes)
    sector = [plane for plane in planes if plane != (2, -1)]
    if len(sector) > 1 or any(plane not in ((0, 1), (1, 1)) for plane in sector):
        raise NotImplementedError(
            "image_cyclic combines only with the '-z' midplane mirror and one of '+x' and '+y'; got planes %r" % (planes,))
    mirrors = [(0, 1.0)] + [(sum(1 << axis for axis in axes), float(sign)) for axes, sign in image_group(planes)]
    terms = [(mask, -sign if alternating and k % 2 else sign, 2.0*math.pi*k/n_fold)
             for mask, sign in mirrors for k in range(n_fold)][1:]
    return tuple([term[column] for term in terms] for column in range(3))


def boundary_points(mesh):
    """The vertices of an NGSolve mesh and, where it is curved or deformed, points along its boundary faces."""
    import ngsolve as ng
    import numpy as np
    points = [np.asarray([vertex.point for vertex in mesh.vertices], dtype=float)]
    if mesh.GetCurveOrder() > 1 or mesh.deformation is not None:
        steps = [k/8 for k in range(9)]
        position, rules = ng.CoefficientFunction((ng.x, ng.y, ng.z)), {}
        for face in mesh.Elements(ng.BND):
            if face.type not in rules:
                grid = [(u, v) for u in steps for v in steps if face.type != ng.ET.TRIG or u + v <= 1]
                rules[face.type] = ng.IntegrationRule(grid, [1.0]*len(grid))
            rule = rules[face.type]
            values = np.asarray(position(mesh.GetTrafo(face)(rule)), dtype=float)
            points.append((values.T if values.shape == (3, len(rule)) else values).reshape(-1, 3))
    return np.concatenate(points)


def check_half_sector(mesh, planes, n_fold):
    """Refuse a sector halved by a ``+x`` or ``+y`` mirror that reaches the next mirror plane of the ring.

    The rotations repeat the mirror plane every pi/N. The normal trace is removed on the coordinate
    plane only, so iron must end before the next one.
    """
    axes = [axis for axis, _ in planes if axis != 2]
    if not axes:
        return
    points = boundary_points(mesh)
    normal, along = (abs(points[:, axis]) for axis in (axes[0], 1 - axes[0]))
    if (points[:, 1 - axes[0]].min() < 0 < points[:, 1 - axes[0]].max()
            or (normal >= math.tan(math.pi/n_fold)*(1 - 1e-9)*along).any()):
        raise ValueError("image_cyclic=%d with a '+%s' mirror needs iron within %g degrees of the plane %s=0, on one side of "
                         "the axis: the next mirror plane of the ring is there"
                         % (n_fold, "xyz"[axes[0]], 180.0/n_fold, "xyz"[axes[0]]))
