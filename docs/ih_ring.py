"""Synthetic steel cylinder in a mitred square coil, in SI units.

The exterior has zero tangential A. The phasor current density is 1e6 A/m^2.
Steel is linear (relative permeability 100, conductivity 5e6 S/m).
Experimental HDDM example with boundary layers on the entire steel surface.
"""
import argparse
import json
import math

import ngsolve as ng
from netgen import meshing as nm
from netgen.occ import Axis, Box, Cylinder, Face, Glue, OCCGeometry, Pnt, Segment, Vec, Wire, Z
from radia.hddm import HDDM

MU0 = 4e-7 * math.pi
MUR = 100
SIGMA = 5e6
FREQUENCIES = (7000, 150000)


def skin_depth(frequency):
    return math.sqrt(1 / (math.pi * frequency * MU0 * MUR * SIGMA))


def polygon(xy):
    points = [Pnt(x, y, 0) for x, y in xy]
    return Face(Wire([Segment(a, b) for a, b in zip(points, points[1:] + points[:1])]))


def make_mesh(maxh, output, frequency, air_scale=1):
    bottom = -.002
    steel = Cylinder(Pnt(0, 0, bottom), Z, r=.003, h=.004)
    steel.mat("steel")
    steel.faces.name = "skin"
    steel.maxh = maxh
    leg = polygon([(.005, -.005), (.009, -.009), (.009, .009), (.005, .005)])
    leg = leg.Move(Vec(0, 0, bottom)).Extrude(Vec(0, 0, .004))
    legs = [leg.Rotate(Axis(Pnt(0, 0, 0), Z), 90*k) for k in range(4)]
    extent = .044 * air_scale
    air = Box(Pnt(-extent, -extent, -extent), Pnt(extent, extent, extent))
    air.faces.name = "outer"
    air = air - steel
    for k, part in enumerate(legs):
        part.mat(f"leg{k}")
        part.maxh = .002
        air = air - part
    air.mat("air")
    depth = skin_depth(frequency)
    # Three layers in the first skin depth and coarser ones to about 3.5 depths.
    # Layers in the first depth only gave about 20 % too little heat at 150 kHz.
    thickness = [depth*t for t in (.32, .32, .32, .5, .8, 1.2)]
    mesh = OCCGeometry(Glue([steel, *legs, air])).GenerateMesh(
        maxh=.008, grading=.35, boundary_layers=[nm.BoundaryLayerParameters(
            boundary="skin", thickness=thickness, domain="steel", new_material="steel_layer")])
    mesh.Save(str(output))
    layers = [el for el in mesh.Elements3D() if mesh.GetMaterial(el.index) == "steel_layer"]
    assert layers and all(len(el.vertices) == 6 for el in layers)
    assert sum(thickness[:3]) <= depth and sum(thickness) >= 3*depth
    print(json.dumps(dict(frequency_hz=frequency, skin_depth_m=depth,
                          steel_layer_prisms=len(layers), layers_per_surface=len(thickness))))
    return ng.Mesh(mesh)


def solve(mesh, frequency, compare, regularize=True):
    omega = 2*math.pi*frequency
    space = ng.HCurl(mesh, order=0, complex=True, dirichlet="outer")
    u,v = space.TnT()
    sigma = mesh.MaterialCF({"steel": SIGMA, "steel_layer": SIGMA}, default=0)
    reluctivity = mesh.MaterialCF(dict.fromkeys(("steel", "steel_layer"), 1/(MU0*MUR)), default=1/MU0)
    current = mesh.MaterialCF({f"leg{k}": j for k,j in enumerate(
        [(0,1e6,0),(-1e6,0,0),(0,-1e6,0),(1e6,0,0)])}, default=(0,0,0))
    air_mass = mesh.MaterialCF({"steel": 0, "steel_layer": 0}, default=1e-6/MU0/.01**2)
    form = ng.BilinearForm(space)
    form += (reluctivity*ng.curl(u)*ng.curl(v) + (1j*omega*sigma +
             (air_mass if regularize else 0))*u*v)*ng.dx
    source = ng.LinearForm(space)
    source += current*v*ng.dx
    form.Assemble()
    source.Assemble()

    g = ng.GridFunction(space)
    def heat():
        return ng.Integrate(.5*SIGMA*omega**2*ng.InnerProduct(g,g).real,
                            mesh, definedon=mesh.Materials("steel|steel_layer"), order=2)

    direct = None
    if compare:
        g.vec.data = form.mat.Inverse(space.FreeDofs(), inverse="sparsecholesky") * source.vec
        direct = heat()
    solver = HDDM(form)
    g.vec.data = solver.Solve(source.vec)
    actual = heat()
    print(json.dumps(dict(frequency_hz=frequency, workpiece_heat_w=actual,
                          sparsecholesky_heat_w=direct, report=solver.Report), allow_nan=False))
    if compare:
        assert abs(actual/direct - 1) <= 1e-5
    return actual


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--frequency", type=float, choices=FREQUENCIES, default=150000)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--compare", action="store_true")
    p.add_argument("--maxh", type=float)
    p.add_argument("--air-scale", type=float, default=1)
    p.add_argument("--mesh", default="ih_ring.vol")
    args = p.parse_args()
    ng.SetNumThreads(args.threads)
    with ng.TaskManager():
        mesh = make_mesh(args.maxh or (.0006 if args.compare else .0003), args.mesh, args.frequency, args.air_scale)
        solve(mesh,args.frequency,args.compare)


if __name__ == "__main__":
    main()
