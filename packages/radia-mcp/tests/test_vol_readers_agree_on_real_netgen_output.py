"""Every .vol reader in radia-mcp reads a file Netgen itself wrote, and they agree.

Guards: ``radia_ngsolve.netgen_vol``, ``cubit.vol_inventory`` and the
``cubit.smoke_test`` section readers against real ``Mesh.Save`` output, which
uses ``surfaceelementsuv`` and CRLF line ends that hand-written text misses.
Assumes: the fixture is the committed bytes named in its provenance file.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

from radia_mcp.cubit.smoke_test import _read_vol_bcnames, _read_vol_materials
from radia_mcp.cubit.vol_inventory import read_netgen_vol_inventory
from radia_mcp.radia_ngsolve.netgen_vol import read_netgen_tri_tet_vol

FIXTURE = Path(__file__).parent / "fixtures" / "netgen" / "two_box_tet.vol"
PROVENANCE = json.loads(FIXTURE.with_name("two_box_tet.provenance.json").read_text(encoding="utf-8"))


def test_the_fixture_is_the_recorded_netgen_output():
    assert hashlib.sha256(FIXTURE.read_bytes()).hexdigest() == PROVENANCE["fixture_sha256"]


def test_every_reader_counts_the_same_mesh():
    mesh = read_netgen_tri_tet_vol(FIXTURE)
    inventory = read_netgen_vol_inventory(FIXTURE)
    expected = {"points": PROVENANCE["points"], "tetrahedra": PROVENANCE["tetrahedra"],
                "surface_triangles": PROVENANCE["surface_triangles"]}
    assert {"points": len(mesh.points), "tetrahedra": len(mesh.tetrahedra),
            "surface_triangles": len(mesh.surface_triangles)} == expected
    assert {"points": inventory["points"], "tetrahedra": inventory["volume_elements"],
            "surface_triangles": inventory["surface_elements"]} == expected
    assert inventory["surface_section"] == PROVENANCE["surface_section"]


def test_every_reader_names_the_same_materials_and_boundaries():
    mesh = read_netgen_tri_tet_vol(FIXTURE)
    inventory = read_netgen_vol_inventory(FIXTURE)
    materials = PROVENANCE["materials"]
    assert _read_vol_materials(FIXTURE) == materials
    assert [inventory["materials"][i] for i in range(1, len(materials) + 1)] == materials
    assert sorted(set(mesh.materials.values()) if isinstance(mesh.materials, dict) else mesh.materials) \
        == sorted(materials)
    bcnames = _read_vol_bcnames(FIXTURE)
    assert len(bcnames) == len(mesh.face_descriptors) == PROVENANCE["face_descriptors"]
    named = {name for name in bcnames if name != "default"}
    assert named == set(PROVENANCE["named_boundaries"])
    assert list(mesh.boundary_names.values()) == bcnames
