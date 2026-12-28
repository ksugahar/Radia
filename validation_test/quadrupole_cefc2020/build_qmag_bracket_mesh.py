"""Second-order tetrahedral Kelvin mesh of the CEFC 2020 quadrupole for the coenergy bracket.

The coil-yoke Kelvin builder of the ESRF lane meshes iron, air sphere (0.16 m) and Kelvin exterior; this file adds a size
on the sharp outer iron edges, where the error of both formulations sits. The sizes of the golden meshes are in
``MESHES``. A mesh made with another Cubit version may differ, so the golden stores a hash of the content of every mesh.

Run: python build_qmag_bracket_mesh.py s064 --output-dir <folder>
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ESRF_BUILDER = HERE.parent / "esrf_three_engine" / "build_esrf_coil_yoke_kelvin_mesh.py"
KELVIN_RADIUS_M = 0.16
# iron, air, bore, Kelvin exterior, sharp iron edges (mm; 0 = no size of its own)
_S064 = (6.144, 15.36, 3.072, 25.6)
MESHES = {
    "coarse": (12.0, 30.0, 6.0, 50.0, 0.0), "s100": (9.6, 24.0, 4.8, 40.0, 0.0), "medium": (8.0, 20.0, 4.0, 35.0, 0.0),
    "s080": (7.68, 19.2, 3.84, 32.0, 0.0), "s064": (*_S064, 0.0), "s064e28": (*_S064, 2.8284), "s064e2": (*_S064, 2.0),
    "s064e2r": (6.236, 15.59, 3.118, 25.98, 1.99), "s064e14": (*_S064, 1.4142), "s064e1": (*_S064, 1.0),
}


def _load(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def build_inside_cubit(edge_size_m: float, **sizes) -> None:
    """Called by the journal inside Cubit: the ESRF builder with a size on the sharp outer iron edges."""
    builder = _load(ESRF_BUILDER, "_qmag_esrf_builder")
    gap_surfaces = builder._gap_interface_surfaces

    def with_edge_size(cubit, interface, **kwargs):
        faces: dict[int, list[int]] = {}
        for face in interface:
            for curve in cubit.get_relatives("surface", face, "curve"):
                faces.setdefault(curve, []).append(face)
        sharp = []
        for curve, pair in faces.items():
            box = cubit.curve(curve).bounding_box()
            if abs(box[2]) < 1e-9 and abs(box[5]) < 1e-9:
                continue  # the mesh seam z = 0 is no edge of the magnet
            if len(pair) != 2:
                raise RuntimeError(f"curve {curve} has interface faces {pair}")
            n, m = (cubit.surface(f).normal_at(cubit.get_center_point("curve", curve)) for f in pair)
            if abs(sum(a * b for a, b in zip(n, m))) < 0.999:
                sharp.append(curve)
        if edge_size_m > 0.0:
            cubit.cmd("curve " + " ".join(map(str, sorted(sharp))) + f" size {edge_size_m:.17g}")
        return gap_surfaces(cubit, interface, **kwargs)

    builder._gap_interface_surfaces = with_edge_size
    builder.build_inside_cubit(**sizes)


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("mesh", choices=MESHES)
    p.add_argument("--output-dir", type=Path, required=True)
    o = p.parse_args()
    sys.path[:0] = [str(HERE.parents[1] / "src"), str(HERE)]
    import qmag_case

    builder = _load(ESRF_BUILDER, "_qmag_esrf_builder")
    iron, air, gap, kelvin, edge = (1e-3 * v for v in MESHES[o.mesh])
    folder = o.output_dir.resolve() / o.mesh
    folder.mkdir(parents=True)  # the exporter refuses to replace a mesh
    sizes = dict(iron_step=qmag_case.STEP_PATH.as_posix(), kelvin_radius_m=KELVIN_RADIUS_M, iron_size_m=iron, air_size_m=air,
                 kelvin_size_m=kelvin, gap_size_m=gap, gap_refinement_radius_m=0.026, gap_refinement_half_length_m=0.032,
                 beam_axis=2, kelvin_helper=builder.DEFAULT_KELVIN_HELPER.as_posix())
    play, journal, vol = folder / "play.py", folder / "mesh.jou", folder / "kelvin.vol"
    play.write_text(f"import sys\nsys.path.insert(0, {HERE.as_posix()!r})\nimport build_qmag_bracket_mesh as m\n"
                    f"m.build_inside_cubit({edge!r}, **{sizes!r})\n", encoding="utf-8")
    journal.write_text(f'play "{play.as_posix()}"\n', encoding="utf-8")
    builder.export_vol(journal, vol, curve_order=2, kelvin_pairs=builder._kelvin_pairs(builder.DEFAULT_KELVIN_HELPER, KELVIN_RADIUS_M))
    report = builder.validate_fem_mesh(vol)
    print(json.dumps({"mesh": o.mesh, "elements": report["elements"], "vol": str(vol), "vol_sha256": builder._sha256(vol)}))


if __name__ == "__main__":
    main()
