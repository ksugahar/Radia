"""Compare the Cartesian FFT action with freshly evaluated physical HEX entries."""

import argparse
from itertools import product
import json
from pathlib import Path
from time import perf_counter

import netgen.meshing as nm
import ngsolve as ng
import numpy as np

import radia.vim


def _mesh(size, masked):
    mesh = nm.Mesh(dim=3)
    mesh.SetMaterial(1, "iron")
    skin = mesh.Add(nm.FaceDescriptor(surfnr=1, domin=1, bc=1))
    mesh.SetBCName(0, "skin")
    offsets = ((0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0),
               (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1))
    faces = ((0, -1, (3, 0, 4, 7)), (0, 1, (1, 2, 6, 5)),
             (1, -1, (0, 1, 5, 4)), (1, 1, (2, 3, 7, 6)),
             (2, -1, (0, 3, 2, 1)), (2, 1, (4, 5, 6, 7)))
    occupied = set(product(range(size), repeat=3))
    if masked:
        occupied.remove((size - 1, size - 1, size - 1))
    vertices = {}
    for cell in sorted(occupied):
        nodes = []
        for offset in offsets:
            key = tuple(a + b for a, b in zip(cell, offset, strict=True))
            if key not in vertices:
                vertices[key] = mesh.Add(nm.MeshPoint(nm.Pnt(*(a / size for a in key))))
            nodes.append(vertices[key])
        mesh.Add(nm.Element3D(1, nodes))
        for axis, step, face in faces:
            neighbor = list(cell)
            neighbor[axis] += step
            if tuple(neighbor) not in occupied:
                mesh.Add(nm.Element2D(skin, [nodes[i] for i in face]))
    return ng.Mesh(mesh)


def measure(size, masked):
    fes = ng.HDiv(_mesh(size, masked), order=1)
    start = perf_counter()
    with ng.TaskManager():
        mapping, lattice, _ = radia.vim.LatticeChargeGram(
            fes, Backend="cpu", ByteLimit=1024**3
        )
        elapsed_setup = perf_counter() - start
        reference_mapping, raw, _ = radia.vim.ChargeGram(
            fes, _build_hmatrix=False, _materialize_mass=False
        )
    mapping_difference = mapping - reference_mapping
    if mapping_difference.nnz:
        raise AssertionError(f"Different charge maps: {np.linalg.norm(mapping_difference.data)}")
    dim = mapping.shape[0]
    x = np.stack([mapping @ np.random.default_rng(i).normal(size=fes.ndof) for i in range(4)])
    actual = np.stack([lattice.matvec_sym(q) for q in x])
    rows = (1, 7, dim // 4, dim // 2 + 3, 3 * dim // 4, dim - 5, dim - 2)
    entries = np.empty(dim)
    expected = np.empty((len(x), len(rows)))
    for column, row in enumerate(rows):
        raw._FillLatticeKernel(row, 0, 1, entries)
        expected[:, column] = x @ entries
    error = np.linalg.norm(actual[:, rows] - expected, axis=1) / np.linalg.norm(expected, axis=1)
    return {
        "size": size, "masked": masked, "charge_count": dim, "rows": rows,
        "fft_setup_seconds": elapsed_setup, "relative_l2": error.tolist(),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("size", type=int)
    parser.add_argument("output", type=Path)
    parser.add_argument("--masked", action="store_true")
    args = parser.parse_args()
    ng.SetNumThreads(1)
    result = measure(args.size, args.masked)
    args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(json.dumps(result))


if __name__ == "__main__":
    main()
