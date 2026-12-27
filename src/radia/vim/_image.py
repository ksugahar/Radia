"""Mirror-image utilities for HDiv-VIM symmetry reduction."""
import math
import numbers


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


def check_cyclic_images(image_cyclic, alternating=False):
    """Return the checked rotation count, or ``None`` without rotations. A count is never rounded."""
    if image_cyclic is None:
        if alternating:
            raise ValueError("image_cyclic_alternating requires image_cyclic")
        return None
    if isinstance(image_cyclic, bool) or not isinstance(image_cyclic, numbers.Integral) or image_cyclic < 2:
        raise ValueError("image_cyclic must be an integer N-fold count >= 2; got %r" % (image_cyclic,))
    if alternating and image_cyclic % 2:
        raise ValueError("image_cyclic_alternating needs an even pole count, so that the alternating signs close "
                         "around the ring; got N=%d" % image_cyclic)
    return int(image_cyclic)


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


def _bernstein_rule(degree, triangle, cells):
    """Face points and the matrix from their values to Bernstein coefficients on a subdivision of the face.

    A polynomial of this degree lies in the convex hull of its Bernstein coefficients on each part, so a
    linear bound that holds for the coefficients holds on the whole face, not only at sampled points.
    """
    import numpy as np
    powers = range(degree + 1)
    if triangle:
        index = [(i, j) for i in powers for j in powers if i + j <= degree]
        basis = [[math.factorial(degree)//(math.factorial(i)*math.factorial(j)*math.factorial(degree - i - j))
                  * (a/degree)**i*(b/degree)**j*((degree - a - b)/degree)**(degree - i - j) for i, j in index] for a, b in index]
        parts = [(a, b, 1) for a in range(cells) for b in range(cells - a)]
        parts += [(a, b, -1) for a in range(1, cells) for b in range(1, cells + 1 - a)]
    else:
        index = [(i, j) for i in powers for j in powers]
        line = [[math.comb(degree, i)*(a/degree)**i*(1 - a/degree)**(degree - i) for i in powers] for a in powers]
        basis = np.kron(line, line)
        parts = [(a, b, 1) for a in range(cells) for b in range(cells)]
    points = [((a + s*i/degree)/cells, (b + s*j/degree)/cells) for a, b, s in parts for i, j in index]
    return points, np.linalg.inv(np.asarray(basis, dtype=float)), len(parts)


def boundary_points(mesh, cells=4):
    """Points whose convex hull holds the boundary: the vertices, and Bernstein points of curved or deformed faces."""
    import ngsolve as ng
    import numpy as np
    points = [np.asarray([vertex.point for vertex in mesh.vertices], dtype=float)]
    deformation = mesh.deformation
    degree = max(mesh.GetCurveOrder(), 0 if deformation is None else deformation.space.globalorder)
    if degree > 1 or deformation is not None:
        position, rules = ng.CoefficientFunction((ng.x, ng.y, ng.z)), {}
        if deformation is not None:
            points = []   # the undeformed vertices are not on the body
        for face in mesh.Elements(ng.BND):
            if face.type not in rules:
                grid, inverse, parts = _bernstein_rule(max(degree, 1), face.type == ng.ET.TRIG, cells)
                rules[face.type] = ng.IntegrationRule(grid, [1.0]*len(grid)), inverse, parts
            rule, inverse, parts = rules[face.type]
            values = np.asarray(position(mesh.GetTrafo(face)(rule)), dtype=float)
            values = values.T if values.shape == (3, len(rule)) else values
            points.append((inverse @ values.reshape(parts, -1, 3)).reshape(-1, 3))
    return np.concatenate(points)


def check_half_sector(mesh, planes, n_fold):
    """Refuse a sector halved by a ``+x`` or ``+y`` mirror that reaches the next mirror plane of the ring.

    The rotations repeat the mirror plane every pi/N. The normal trace is removed on the coordinate
    plane only, so iron must end before the next one.
    """
    axes = [axis for axis, _ in planes if axis != 2]
    if not axes:
        return
    slope = math.tan(math.pi/n_fold)*(1 - 1e-9)

    def reaches(points):
        normal, side, rounding = abs(points[:, axes[0]]), points[:, 1 - axes[0]], 1e-12*abs(points).max()
        return side.min() < -rounding and side.max() > rounding or (normal >= slope*abs(side)).any()

    # The bound lies a little outside a curved face; a finer subdivision settles a close case.
    if reaches(boundary_points(mesh)) and reaches(boundary_points(mesh, 16)):
        raise ValueError("image_cyclic=%d with a '+%s' mirror needs iron within %g degrees of the plane %s=0, on one side of "
                         "the axis: the next mirror plane of the ring is there"
                         % (n_fold, "xyz"[axes[0]], 180.0/n_fold, "xyz"[axes[0]]))
