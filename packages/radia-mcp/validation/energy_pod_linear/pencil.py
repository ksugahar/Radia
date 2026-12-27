"""Energy coordinates for scalar diffusion and adaptive Galerkin projection."""

from dataclasses import dataclass
from functools import reduce

import numpy as np
from scipy.linalg import eigh
from ngsolve import (BilinearForm, GridFunction, H1, LinearForm, VOL,
                     dx, grad, x, y)
from ngsolve.meshes import Make1DMesh


def graded(t):
    return 4*t**3 if t <= 0.5 else 1-4*(1-t)**3


def planar_cf(coordinate, length, k, center):
    """The even cosh envelope, evaluated without overflowing."""
    from ngsolve import exp
    left = coordinate + length/2 - center
    right = length-left
    return -(1-exp(-k*left))*(1-exp(-k*right))/(1+np.exp(-k*length))


class Factor:
    """An NGSolve finite-element factor with mass-orthonormal modes."""

    def __init__(self, mesh, order, boundary, weight=1):
        self.mesh = mesh
        self.space = H1(mesh, order=order, dirichlet=boundary, complex=True)
        u, v = self.space.TnT()
        stiffness = BilinearForm(self.space)
        stiffness += weight*grad(u)*grad(v)*dx(bonus_intorder=4)
        mass = BilinearForm(self.space)
        mass += weight*u*v*dx(bonus_intorder=4)
        load = LinearForm(self.space)
        load += weight*v*dx(bonus_intorder=4)
        for form in stiffness, mass, load:
            form.Assemble()
        self.free = np.array(list(self.space.FreeDofs()), dtype=bool)
        m = np.asarray(mass.mat.ToDense())[np.ix_(self.free, self.free)].real
        k = np.asarray(stiffness.mat.ToDense())[np.ix_(self.free, self.free)].real
        self.values, self.modes = eigh(k, m)
        self.transform = self.modes.T @ m
        self.load = self.modes.T @ load.vec.FV().NumPy()[self.free].real
        self.field = GridFunction(self.space)

    def interpolate(self, profile):
        self.field.Set(profile, VOL, bonus_intorder=8)
        return self.transform @ self.field.vec.FV().NumPy()[self.free]


def tensor(values, combine):
    return reduce(lambda a, b: combine(a.ravel()[:, None], b[None, :]), values).ravel()


@dataclass
class Diffusion:
    factors: list
    volume: float
    area: float
    geometry: str

    def __post_init__(self):
        self.stiffness = tensor([factor.values for factor in self.factors], np.add)
        self.root = np.sqrt(self.stiffness)
        self.operator = 1/self.stiffness
        self.port = tensor([factor.load for factor in self.factors], np.multiply)/self.root
        self.load = self.port
        # The complementary load norm is the discrete high-frequency floor.
        self.floor = 1 - np.dot(self.port*self.root, self.port*self.root)/self.volume

    def state(self, s):
        return self.port/(1+s*self.operator)

    def full(self, s):
        load = self.port*self.root
        load_squared = load**2
        return np.array([self.floor + load_squared @ (1/(1+self.operator*point))/self.volume
                         for point in np.ravel(s)])

    def snapshots(self, s, curvature=0):
        from ngsolve import exp
        k = np.sqrt(complex(s))
        if self.geometry in ("cylinder", "sphere", "slab"):
            radial = self.factors[0]
            columns = [radial.interpolate(planar_cf(x, 2, k, 0))]
            for degree in range(1, curvature+1):
                depth = 1-x
                columns.append(radial.interpolate(depth**degree*exp(-k*depth)))
            return self.root[:, None]*np.column_stack(columns)
        if self.geometry == "L-shape":
            plane, height = self.factors
            layer = planar_cf(x, 2, k, 0)*planar_cf(y, 2, k, 0)
            # The two finite step faces are part of the boundary.
            from ngsolve import IfPos, sqrt
            vertical = sqrt(x*x+IfPos(y, 0, y*y))
            horizontal = sqrt(y*y+IfPos(x, 0, x*x))
            layer *= (1-exp(-k*vertical))*(1-exp(-k*horizontal))
            modes = [plane.interpolate(layer), height.interpolate(planar_cf(x, 2, k, 0))]
        else:
            modes = [factor.interpolate(planar_cf(x, 2, k, 0)) for factor in self.factors]
        return (self.root*tensor(modes, np.multiply))[:, None]


def l_mesh(n):
    from netgen.meshing import Element1D, Element2D, Mesh, MeshPoint, Pnt
    from ngsolve import Mesh as NgsMesh
    mesh = Mesh(dim=2)
    region = mesh.AddRegion("interior", dim=2)
    wall = mesh.AddRegion("wall", dim=1)
    coordinates = [graded(i/n)-1 for i in range(n)] + [graded(i/n) for i in range(n+1)]
    points = {}
    edges = {}
    for i in range(2*n):
        for j in range(2*n):
            if i >= n and j >= n:
                continue
            corners = ((i,j), (i+1,j), (i+1,j+1), (i,j+1))
            for point in corners:
                if point not in points:
                    a, b = point
                    points[point] = mesh.Add(MeshPoint(Pnt(coordinates[a], coordinates[b], 0)))
            vertices = [points[point] for point in corners]
            mesh.Add(Element2D(region, vertices))
            for a, b in zip(corners, corners[1:]+corners[:1]):
                key = tuple(sorted((a,b)))
                if key in edges:
                    del edges[key]
                else:
                    edges[key] = points[a], points[b]
    for edge in edges.values():
        mesh.Add(Element1D(list(edge), index=wall))
    return NgsMesh(mesh)


def model(name, cells, order, *, graded_mesh=True):
    if name in ("slab", "cylinder", "sphere"):
        power = ("slab", "cylinder", "sphere").index(name)
        mapping = graded if graded_mesh else None
        factor = Factor(Make1DMesh(cells, mapping), order, "right", x**power if power else 1)
        return Diffusion([factor], 1/(power+1), 1, name)
    line = Factor(Make1DMesh(cells, lambda t: 2*graded(t)-1), order, "left|right")
    if name == "L-shape":
        return Diffusion([Factor(l_mesh(cells//2), order, "wall"), line], 6, 22, name)
    dimension = {"square": 2, "cube": 3}[name]
    volume = 2**dimension
    return Diffusion([line]*dimension, volume, dimension*volume, name)


def orthogonal_surface(bulk, surface, diagonal):
    """Use the complex symmetric pencil as a bilinear form."""
    test = bulk.T*diagonal
    return surface-bulk @ np.linalg.solve(test @ bulk, test @ surface)


def condense(matrix, port, size):
    """Solve in bulk and surface coordinates by eliminating the bulk block."""
    bulk = matrix[:size, :size]
    coupling = matrix[:size, size:]
    eliminated = np.linalg.solve(bulk, np.column_stack((port[:size], coupling)))
    particular, extension = eliminated[:, 0], eliminated[:, 1:]
    surface = np.linalg.solve(matrix[size:, size:]-coupling.T @ extension,
                              port[size:]-coupling.T @ particular)
    return np.r_[particular-extension @ surface, surface]


def response(pencil, s, bulk, surface=None, condensed=False):
    diagonal = 1+s*pencil.operator
    if surface is None:
        trial = bulk
    else:
        residual = orthogonal_surface(bulk, surface, diagonal) if condensed else surface
        scale = np.linalg.norm(residual, axis=0)
        trial = np.column_stack((bulk, residual/scale))
    projected = (trial.T*diagonal) @ trial
    port = trial.T @ pencil.port
    coordinates = np.linalg.solve(projected, port)
    state = trial @ coordinates
    return 1-s*(pencil.port @ state)/pencil.volume, state
