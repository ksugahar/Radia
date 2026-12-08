"""Geometry for the detached analytic sphere regression."""

import math
from netgen.meshing import AttachCallbackGeometry


def unit(x,y,z):
    radius = math.hypot(x,y,z)
    if radius == 0:
        raise ValueError("Sphere projection is undefined at the origin")
    return x/radius,y/radius,z/radius


def bind_unit_sphere(mesh):
    faces = list(mesh.Elements2D())
    edges = list(mesh.Elements1D())
    if mesh.GetNFaceDescriptors() != 1 or not faces or not edges:
        raise ValueError("Sphere fixture requires one surface and one meridian seam")
    edge_ids = {edge.index for edge in edges}
    if len(edge_ids) != 1 or any(abs(mesh[vertex].p[1]) > 1e-8
                                for edge in edges for vertex in edge.vertices):
        raise ValueError("Sphere fixture seam must lie in the x-z plane")
    if any(abs(math.hypot(*mesh[vertex].p)-1) > 1e-8
           for face in faces for vertex in face.vertices):
        raise ValueError("Sphere fixture boundary must lie on the unit sphere")
    mesh.FaceDescriptor(1).surfnr = 0
    mesh.EdgeDescriptor(next(iter(edge_ids))).surfnr = (0,0)
    AttachCallbackGeometry(mesh,1,lambda s,x,y,z,u,v,h: (*unit(x,y,z),0.,0.),
                           lambda s,x,y,z: unit(x,y,z),
                           lambda edge,a,b,x,y,z: (z,0.,-x),
                           lambda edge,a,b,x,y,z: unit(x,0.,z))
