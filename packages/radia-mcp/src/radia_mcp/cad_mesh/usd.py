"""Named bodies as an OpenUSD text layer (.usda, metres, Z up) for Blender and Isaac Sim.

Each body is /World/<name> with one closed Mesh of the same name.  A named face is a GeomSubset with a material of the same name:
both programs keep those, Blender as a material slot.  The other
faces are the subset "unnamed" with the body's material: without it Blender counts them to the first named face.  It is a display and collision mesh; the exact shape stays in STEP."""

try:

    import numpy as np

except ModuleNotFoundError as exc:

    raise ImportError("Install radia-mcp[cad-mesh] for this CAD mesh operation") from exc

from .model import need, number

_COLOURS = [(.45, .5, .56), (.8, .45, .2), (.2, .45, .75), (.75, .2, .2), (.3, .6, .35), (.6, .5, .75), (.8, .7, .3)]


def _facets(solid, tolerance, angle):
    """(points mm, triangles, CAD face of each triangle, a normal at each triangle corner), closed"""
    solid.mesh(tolerance, angle)
    P, T, F, N = [], [], [], []
    for i, f in enumerate(solid.faces()):
        v, t = f.tessellate(tolerance, angle)
        X, t = np.array([tuple(q) for q in v]), np.array(t)
        n = np.cross(X[t[:, 1]] - X[t[:, 0]], X[t[:, 2]] - X[t[:, 0]])
        smooth = np.zeros_like(X)  # smooth inside one CAD face, sharp between two
        for k in range(3):
            np.add.at(smooth, t[:, k], n)
        smooth /= np.maximum(np.linalg.norm(smooth, axis=1), 1e-300)[:, None]
        T.append(t + sum(map(len, P)))
        P.append(X)
        N.append(smooth[t])
        F.append(np.full(len(t), i))
    P, T = np.vstack(P), np.vstack(T)
    _, first, new = np.unique(np.round(P, 6), axis=0, return_index=True, return_inverse=True)
    T, N, F = new.reshape(-1)[T], np.vstack(N), np.concatenate(F)
    keep = (T[:, 0] != T[:, 1]) & (T[:, 1] != T[:, 2]) & (T[:, 2] != T[:, 0])
    T, N, F, P = T[keep], N[keep], F[keep], P[first]
    e = np.vstack([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]])
    way, count = np.unique(e, axis=0, return_counts=True)
    need((count == 1).all() and {tuple(q) for q in way} == {tuple(q[::-1]) for q in way}, "the display mesh of a body is not closed")
    need(np.einsum("ij,ij->", P[T[:, 0]], np.cross(P[T[:, 1]], P[T[:, 2]])) > 0, "the display mesh of a body is inside out")
    return P, T, F, N


def write_usd(shape, bodies, faces, path, tolerance_mm=0.05, angle=0.1, density=None):
    """shape: a read STEP; bodies {name: body}, faces {name: [face numbers]} as from name_shape or settle.
    density {name: kg/m3}: these bodies become rigid bodies for Isaac Sim (collision by convex decomposition)."""
    density = density or {}
    need(set(density) <= set(bodies), f"unknown body {sorted(set(density) - set(bodies))}")
    need(all(number(q) and 0 < q < float("inf") for q in density.values()), "a density is a positive number in kg/m3")
    lost = {n: i for n, i in bodies.items() if i not in shape.volumes_m3}
    need(not lost, f"there is no such body: {lost}")
    need("Looks" not in bodies, "a body cannot be called Looks: that is where the materials are")
    names = [*bodies, *faces]
    for n in names:
        need(isinstance(n, str) and n.isidentifier(), f"{n!r} is not a name USD allows (letters of any language, digits and _; no digit first)")
    need(len(set(names)) == len(names) and "unnamed" not in names, "a body and a face have the same name, or one is called unnamed")
    vec = lambda X: "[" + ", ".join("(%.9g, %.9g, %.9g)" % tuple(q) for q in X) + "]"
    row = lambda X: "[" + ", ".join(str(int(q)) for q in X) + "]"
    out = ["#usda 1.0", "(", '    defaultPrim = "World"', "    metersPerUnit = 1", "    kilogramsPerUnit = 1", '    upAxis = "Z"', ")", "", 'def Xform "World"', "{", '    def Scope "Looks"', "    {"]
    for i, n in enumerate(names):
        c = _COLOURS[i % len(_COLOURS)]
        out += [f'        def Material "{n}"', "        {", f"            token outputs:surface.connect = </World/Looks/{n}/Surface.outputs:surface>", '            def Shader "Surface"', "            {",
                '                uniform token info:id = "UsdPreviewSurface"', "                color3f inputs:diffuseColor = (%g, %g, %g)" % c, "                float inputs:roughness = 0.5", "                token outputs:surface", "            }", "        }"]
    out += ["    }"]
    placed = set()
    for n, b in bodies.items():
        own = [f.number for f in shape.faces if f.body == b]
        solid = shape.native[b]
        need(len(solid.faces()) == len(own), f"{n}: its faces are not known one by one")
        P, T, F, N = _facets(solid, tolerance_mm, angle)
        F = np.array(own)[F]
        rigid = n in density
        out += [f'    def Xform "{n}"' + (' (\n        prepend apiSchemas = ["PhysicsRigidBodyAPI", "PhysicsMassAPI"]\n    )' if rigid else ""), "    {"]
        out += [f"        float physics:density = {density[n]:g}"] if rigid else []
        api = ["MaterialBindingAPI"] + (["PhysicsCollisionAPI", "PhysicsMeshCollisionAPI"] if rigid else [])
        out += ['        def Mesh "' + n + '" (', "            prepend apiSchemas = [" + ", ".join(f'"{a}"' for a in api) + "]", "        )", "        {", f"            point3f[] points = {vec(P * 1e-3)}",
                f"            float3[] extent = {vec([P.min(0) * 1e-3, P.max(0) * 1e-3])}", f"            int[] faceVertexCounts = {row(np.full(len(T), 3))}", f"            int[] faceVertexIndices = {row(T.ravel())}",
                f"            normal3f[] normals = {vec(N.reshape(-1, 3))} (", '                interpolation = "faceVarying"', "            )", '            uniform token subdivisionScheme = "none"', f"            rel material:binding = </World/Looks/{n}>"]
        out += ['            uniform token physics:approximation = "convexDecomposition"'] if rigid else []
        subsets, used = [], np.zeros(len(T), bool)
        for q, numbers in faces.items():
            pick = np.isin(F, numbers)
            if not pick.any():
                continue
            need(not (used & pick).any(), f"{q}: one of its faces has another name already; a face has one material")
            used |= pick
            placed |= set(F[pick].tolist())
            subsets.append((q, q, pick))
        if subsets and not used.all():
            subsets.insert(0, ("unnamed", n, ~used))
        for q, look, pick in subsets:
            out += [f'            def GeomSubset "{q}" (', '                prepend apiSchemas = ["MaterialBindingAPI"]', "            )", "            {", '                uniform token elementType = "face"', '                uniform token familyName = "materialBind"',
                    f"                int[] indices = {row(np.flatnonzero(pick))}", f"                rel material:binding = </World/Looks/{look}>", "            }"]
        out += ["        }", "    }"]
    lost = {i for v in faces.values() for i in v} - placed
    need(not lost, f"faces {sorted(lost)} belong to no named body")
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(out + ["}", ""]))
    return path
