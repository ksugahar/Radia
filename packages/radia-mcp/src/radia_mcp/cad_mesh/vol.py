"""Names on a Netgen mesh, so that a .vol has the same materials and boundaries whichever mesher made it."""
from .model import need, usable


def name_netgen(mesh, m):
    """write the names of m (from name_mesh on from_netgen(mesh)) into the netgen.meshing.Mesh.
    A face with several names gets them joined by "__"; one without a name is called "unnamed"."""
    for g in ("regions", "faces"):
        for n in m[g]:
            usable(n, g)
    of, face = {}, {}
    for n, r in m["regions"].items():
        for i in r["mesh"]:
            need(i not in of, f"mesh region {i} has two names: {of.get(i)}, {n}")
            of[i] = n
    domains = {e.index for e in mesh.Elements3D()}
    need(domains <= set(of), f"mesh regions {sorted(domains - set(of))} have no name")
    for i in sorted(domains):
        mesh.SetMaterial(i, of[i])
    for n, r in m["faces"].items():
        for i in r["mesh"]:
            face.setdefault(i, []).append(n)
    for i, d in enumerate(mesh.FaceDescriptors(), 1):
        d.bc = i
        mesh.SetBCName(i - 1, "__".join(face.get(i, ["unnamed"])))
    return mesh
