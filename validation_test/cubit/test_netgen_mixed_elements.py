"""Mixed element Netgen export through Cubit 2026.12."""

from cubit_helpers import (
    export_vol,
    init_cubit,
    load_ngsolve_mesh,
)


def test_mixed_tet_hex_blocks_export_and_load():
    cubit = init_cubit()
    cubit.cmd("reset")
    cubit.cmd("brick x 1 y 1 z 1")
    cubit.cmd("volume 1 move -0.75 0 0")
    cubit.cmd("brick x 1 y 1 z 1")
    cubit.cmd("volume 2 move 0.75 0 0")

    cubit.cmd("volume 1 scheme map")
    cubit.cmd("volume 1 size 0.5")
    cubit.cmd("mesh volume 1")
    cubit.cmd("volume 2 scheme tetmesh")
    cubit.cmd("volume 2 size 0.5")
    cubit.cmd("mesh volume 2")

    cubit.cmd("block 1 add volume 1")
    cubit.cmd('block 1 name "hex_region"')
    cubit.cmd("block 2 add volume 2")
    cubit.cmd('block 2 name "tet_region"')
    cubit.cmd("block 3 add face all in surface all")  # mixed tri/quad boundary
    cubit.cmd('block 3 name "boundary"')

    n_hex = cubit.get_hex_count()
    n_tet = cubit.get_tet_count()
    assert n_hex > 0 and n_tet > 0
    expected = n_hex + n_tet
    mesh = load_ngsolve_mesh(export_vol(cubit, "mixed", order=2))
    assert mesh.ne == expected
    assert set(mesh.GetMaterials()) == {"hex_region", "tet_region"}
