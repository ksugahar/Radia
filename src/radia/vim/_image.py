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


def boundary_faces(mesh):
    """The boundary as functions of the subdivision, and their face counts.

    Each returns two arrays (face, point, xyz): points of the faces, and points whose convex hull holds each face.
    """
    import ngsolve as ng
    import numpy as np
    deformation = mesh.deformation
    degree = max(mesh.GetCurveOrder(), 0 if deformation is None else deformation.space.globalorder)
    if degree <= 1 and deformation is None:
        points = np.asarray([vertex.point for vertex in mesh.vertices], dtype=float)
        return [lambda cells, keep: (points[keep, None],)*2], [len(points)]
    position, groups = ng.CoefficientFunction((ng.x, ng.y, ng.z)), {}
    for face in mesh.Elements(ng.BND):
        groups.setdefault(face.type == ng.ET.TRIG, []).append(mesh.GetTrafo(face))

    def bounds(triangle, faces):
        def hull(cells, keep):
            grid, inverse, parts = _bernstein_rule(max(degree, 1), triangle, cells)
            rule = ng.IntegrationRule(grid, [1.0]*len(grid))
            values = [np.asarray(position(faces[k](rule)), dtype=float) for k in keep]
            values = np.stack([v.T if v.shape == (3, len(rule)) else v for v in values])
            return values, (inverse @ values.reshape(len(keep), parts, -1, 3)).reshape(len(keep), -1, 3)
        return hull
    return [bounds(*group) for group in groups.items()], [len(faces) for faces in groups.values()]


def check_half_sector(mesh, planes, n_fold):
    """Refuse a sector halved by a ``+x`` or ``+y`` mirror that reaches the next mirror plane of the ring.

    The rotations repeat the mirror plane every pi/N. The normal trace is removed on the coordinate
    plane only, so iron must end before the next one.
    """
    import numpy as np
    axes = [axis for axis, _ in planes if axis != 2]
    if not axes:
        return
    # Without the axis, a sector within pi/N of the plane is the wedge |normal| < slope*side on one side.
    slope = math.tan(math.pi/n_fold)*(1 - 1e-9)
    hulls, counts = boundary_faces(mesh)
    keep = [np.arange(count) for count in counts]
    sides = np.concatenate([hull(1, faces)[0][..., 1 - axes[0]].ravel() for hull, faces in zip(hulls, keep)])
    sign = 1.0 if sides[np.argmax(abs(sides))] > 0 else -1.0

    def inside(points):
        side = sign*points[..., 1 - axes[0]]
        return ((side > 0) & ((n_fold == 2) | (abs(points[..., axes[0]]) < slope*side))).all(axis=1)

    # The hull lies a little outside a curved face: subdivide the faces that it leaves open.
    crossing = False
    for cells in (1, 4, 16, 64):
        for k, hull in enumerate(hulls):
            if keep[k].size and not crossing:
                on_face, around = hull(cells, keep[k])
                crossing = not inside(on_face).all()
                keep[k] = keep[k][~inside(around)]
    if crossing or any(faces.size for faces in keep):
        raise ValueError("image_cyclic=%d with a '+%s' mirror needs iron within %g degrees of the plane %s=0, on one side of "
                         "the axis: the next mirror plane of the ring is there, or too close to a curved face to tell"
                         % (n_fold, "xyz"[axes[0]], 180.0/n_fold, "xyz"[axes[0]]))


def unidentified_seam_labels(mesh, pair=()):
    """Boundary labels that announce a sector seam outside the identified pair.

    Without a pair, any label containing ``periodic`` or ``cyclic`` counts, in
    either case, so that a forgotten pair is reported for every naming style.
    With a pair, only the reserved lowercase ``periodic_`` and ``cyclic_``
    prefixes count, so other surfaces may carry these words.
    """
    words = ("periodic", "cyclic")
    labels = tuple(dict.fromkeys(mesh.GetBoundaries()))
    if pair:
        prefixes = tuple(word + "_" for word in words)
        return tuple(name for name in labels
                     if name not in pair and name.startswith(prefixes))
    # radia-lint: allow region-name-regex-mismatch: this only stops a solve, it selects no region.
    return tuple(name for name in labels if any(word in name.lower() for word in words))
