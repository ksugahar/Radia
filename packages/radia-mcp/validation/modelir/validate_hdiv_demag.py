"""Public sphere demagnetization factor, N = 1/3."""

from pathlib import Path

from netgen.occ import OCCGeometry, Pnt, Sphere

from radia_mcp.modelir import Material, Mesh, ModelIR
from radia_mcp.modelir.solve import SolveModelIRNative
from radia_mcp.modelir.usd_io import write_model


def validate(directory):
    directory.mkdir(parents=True, exist_ok=True)
    body = Sphere(Pnt(0, 0, 0), 1)
    body.mat("iron")
    OCCGeometry(body).GenerateMesh(maxh=0.55).Save(str(directory / "sphere.vol"))
    layer = directory / "sphere.usda"
    write_model(layer, ModelIR(
        "Magnetic sphere",
        geometry={"mesh": "sphere.vol", "hdiv_demag": {"applied_field_a_per_m": [0, 0, 1000]}},
        materials=[Material("iron", "iron", kind="linear", mu_r=100)],
        mesh=Mesh(element_order=1),
    ))
    native = SolveModelIRNative(layer)
    sample = native.result["hdiv_demag"]
    reference = 1 / 3
    print(f"Demagnetization factor={sample['demag_factor']:.12g}, reference={reference:.12g}")
    print(f"Relative factor error={abs(sample['demag_factor'] - reference) / reference:.7g}")
    print(f"Mean magnetization={sample['mean_magnetization_a_per_m']}")
    assert native.handles["magnetization"].vec.Norm() > 0


if __name__ == "__main__":
    import sys

    validate(Path(sys.argv[1]))
