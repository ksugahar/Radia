"""Track the changes made to native Radia objects from Python.

A solved soft iron keeps the field of the geometry, material and magnetization it was solved with.
The native objects report neither the transformation of an enclosing Compound nor a rotation about
the object's own center, so the operations are recorded here when they are called.
"""
from weakref import ref

import numpy as np


class ObjectMap:
    """Weak dictionary keyed by the identity of an object, which need not be hashable."""

    def __init__(self):
        self._entries = {}

    def __setitem__(self, owner, value):
        key = id(owner)
        entries = self._entries
        self._entries[key] = (ref(owner, lambda _: entries.pop(key, None)), value)

    def __getitem__(self, owner):
        return self._entries[id(owner)][1]

    def __contains__(self, owner):
        return id(owner) in self._entries

    def __len__(self):
        return len(self._entries)

    def __iter__(self):
        return (owner for reference, _ in list(self._entries.values()) if (owner := reference()) is not None)

    def get(self, owner, default=None):
        return self._entries[id(owner)][1] if id(owner) in self._entries else default

    def clear(self):
        self._entries.clear()


_OPERATIONS = ObjectMap()   # object -> [(method name, arguments), ...] in the order applied
_FOLD_LENGTH = 256
values_revision = 0                 # changes when a material or a magnetization is assigned
structure_revision = 0              # changes when a Compound gains a member or an iron is registered


def values_changed():
    global values_revision
    values_revision += 1


def structure_changed():
    global structure_revision
    structure_revision += 1


def _affine(operations):
    """4x4 map of the recorded operations and the largest coordinate reached while applying them.

    Both are read from the motion of small reference magnets.
    """
    import radia

    if operations and operations[0][0] == "affine":
        start, reach = operations[0][1]
        operations = operations[1:]
    else:
        start, reach = np.eye(4), 0.0
    if not operations:
        return start, reach
    corners = ((0., 0., 0.), (1., 0., 0.), (0., 1., 0.), (0., 0., 1.))
    magnets = [radia.MagnetBox(list(corner), [.01] * 3, [0., 0., 0.]) for corner in corners]
    before = np.array([magnet.center for magnet in magnets])
    for name, arguments in operations:
        for magnet in magnets:
            _NATIVE[name](magnet, *arguments)
        reach = max(reach, float(np.max(np.abs([magnet.center for magnet in magnets]))))
    after = np.array([magnet.center for magnet in magnets])
    move = np.eye(4)
    move[:3, :3] = np.linalg.solve(before[1:] - before[0], after[1:] - after[0]).T
    move[:3, 3] = after[0] - move[:3, :3] @ before[0]
    return move @ start, reach


def transformed(owners):
    """Objects among the owners, given as {id: object}, that were moved, rotated or mirrored."""
    if len(_OPERATIONS) < len(owners):
        return [owner for owner in _OPERATIONS if id(owner) in owners]
    return [owner for owner in owners.values() if owner in _OPERATIONS]


def placement(owner):
    """4x4 map of the operations applied to this object, or None without any."""
    operations = _OPERATIONS.get(owner)
    return _affine(operations)[0] if operations else None


def displacement(owner, points):
    """Largest motion of the given points by the operations recorded for this object.

    The rounding of the largest coordinate reached is added, because operations that cancel leave it
    in the native geometry.
    """
    operations = _OPERATIONS.get(owner)
    if not operations:
        return 0.0
    move, reach = _affine(operations)
    points = np.asarray(points, float).reshape(-1, 3)
    motion = np.linalg.norm(points @ move[:3, :3].T + move[:3, 3] - points, axis=1)
    return float(np.max(motion) + np.finfo(float).eps * reach)


def copy_operations(source, target):
    if source in _OPERATIONS:
        _OPERATIONS[target] = list(_OPERATIONS[source])


def _record(owner, name, arguments):
    if owner not in _OPERATIONS:
        _OPERATIONS[owner] = []
    operations = _OPERATIONS[owner]
    operations.append((name, tuple(
        np.array(value, float) if name != "Transform" else value for value in arguments)))
    if len(operations) >= _FOLD_LENGTH:
        operations[:] = [("affine", _affine(operations))]


def _transforming(name, parameters):
    native = _NATIVE[name]

    def method(self, *args, **kwargs):
        native(self, *args, **kwargs)
        _record(self, name, args + tuple(kwargs[key] for key in parameters[len(args):]))
    method.__name__ = name
    method.__doc__ = native.__doc__
    return method


_NATIVE = {}


def install(native_object, native_compound):
    """Record the operations on native objects. Called once when radia is imported."""
    for name, parameters in (("Move", ("vector",)), ("Rotate", ("point", "axis", "angle")),
                             ("Mirror", ("point",)), ("Transform", ("transform",))):
        _NATIVE[name] = getattr(native_object, name)
        setattr(native_object, name, _transforming(name, parameters))

    for name in ("mat", "magnetization"):
        native = getattr(native_object, name)

        def assign(self, value, native=native):
            native.__set__(self, value)
            values_changed()
        setattr(native_object, name, property(native.__get__, assign, doc=native.__doc__))

    native_add = native_compound.Add

    def Add(self, member):
        native_add(self, member)
        structure_changed()
    Add.__doc__ = native_add.__doc__
    native_compound.Add = Add

    native_copy = native_object.Copy

    def Copy(self):
        duplicate = native_copy(self)
        _copy_state(self, duplicate)
        return duplicate
    Copy.__doc__ = native_copy.__doc__
    native_object.Copy = Copy


def _copy_state(source, duplicate):
    import sys

    solver = sys.modules.get("radia.vim._radsolve")
    pending = [(source, duplicate)]
    while pending:
        original, copied = pending.pop()
        copy_operations(original, copied)
        if solver is not None:
            solver.register_copy(original, copied)
        members = getattr(original, "members", ())
        if members:
            pending.extend(zip(members, copied.members, strict=True))
