"""Exporter-owned tests for Cubit lint rules.

Each test provides intentionally bad code and verifies the rule fires,
then provides correct code and verifies no findings.
"""

import pytest
from radia_mcp.cubit.rules import (
    check_retired_export_vol,
    ALL_RULES,
    check_missing_block_registration,
    check_missing_mesh_command,
    check_geometry_block_for_2nd_order,
    check_missing_cubit_init,
    check_wrong_connectivity_for_2nd_order,
    check_element_type_before_add,
    check_hardcoded_absolute_paths,
    check_missing_boundary_block,
    check_ambiguous_face_block,
    check_manual_curve,
    check_refit_choice,
    check_missing_block_names,
    check_no_pyqt5_imports,
)


# ============================================================
# Helper
# ============================================================

def _run(rule_func, code: str, filepath: str = "test_script.py"):
    lines = code.splitlines()
    return rule_func(filepath, lines)


# ============================================================
# Cubit rules
# ============================================================

class TestRetiredExportVol:
    def test_detects_the_removed_plugin_command(self):
        code = (
            'import cubit\n'
            'cubit.cmd(f\'export vol "{path}" order 2 overwrite\')\n'
        )
        findings = _run(check_retired_export_vol, code)
        assert [(f['line'], f['severity'], f['rule']) for f in findings] == [
            (2, 'CRITICAL', 'retired-export-vol-command')]

    def test_allows_the_radia_converter(self):
        code = (
            'from radia import cubit_to_netgen\n'
            'cubit_to_netgen.build(order=2).Save("output.vol")\n'
        )
        assert _run(check_retired_export_vol, code) == []


class TestMissingBlockRegistration:
    def test_detects_export_without_block(self):
        code = (
            'import cubit\n'
            'cubit_to_netgen.build(order=2).Save("output.vol")\n'
        )
        findings = _run(check_missing_block_registration, code)
        assert len(findings) == 1
        assert findings[0]['severity'] == 'CRITICAL'

    def test_allows_with_block(self):
        code = (
            'import cubit\n'
            'cubit.cmd("block 1 add tet all")\n'
            'cubit_to_netgen.build(order=2).Save("output.vol")\n'
        )
        assert _run(check_missing_block_registration, code) == []

    def test_no_export_no_finding(self):
        code = (
            'import cubit\n'
            'cubit.cmd("mesh volume all")\n'
        )
        assert _run(check_missing_block_registration, code) == []


class TestMissingMeshCommand:
    def test_detects_export_without_mesh(self):
        code = (
            'cubit.cmd("block 1 add tet all")\n'
            'cubit_to_netgen.build(order=2).Save("output.vol")\n'
        )
        findings = _run(check_missing_mesh_command, code)
        assert len(findings) == 1
        assert findings[0]['severity'] == 'CRITICAL'

    def test_allows_with_mesh(self):
        code = (
            'cubit.cmd("mesh volume all")\n'
            'cubit.cmd("block 1 add tet all")\n'
            'cubit_to_netgen.build(order=2).Save("output.vol")\n'
        )
        assert _run(check_missing_mesh_command, code) == []


class TestGeometryBlockFor2ndOrder:
    def test_detects_geometry_block_type_change(self):
        code = (
            'cubit.cmd("block 1 add volume all")\n'
            'cubit.cmd("block 1 element type tetra10")\n'
        )
        findings = _run(check_geometry_block_for_2nd_order, code)
        assert len(findings) == 1
        assert findings[0]['severity'] == 'HIGH'

    def test_allows_element_block(self):
        code = (
            'cubit.cmd("block 1 add tet all")\n'
            'cubit.cmd("block 1 element type tetra10")\n'
        )
        assert _run(check_geometry_block_for_2nd_order, code) == []


class TestMissingCubitInit:
    def test_detects_missing_init(self):
        code = (
            'import cubit\n'
            'cubit.cmd("create brick")\n'
        )
        findings = _run(check_missing_cubit_init, code)
        assert len(findings) == 1
        assert findings[0]['severity'] == 'HIGH'

    def test_allows_with_init(self):
        code = (
            'import cubit\n'
            "cubit.init(['cubit', '-nojournal'])\n"
            'cubit.cmd("create brick")\n'
        )
        assert _run(check_missing_cubit_init, code) == []

    def test_skips_no_cubit(self):
        code = 'import numpy\n'
        assert _run(check_missing_cubit_init, code) == []


class TestWrongConnectivity2ndOrder:
    def test_detects_wrong_connectivity(self):
        code = (
            'cubit.cmd("block 1 element type tetra10")\n'
            'conn = cubit.get_connectivity("tet", eid)\n'
        )
        findings = _run(check_wrong_connectivity_for_2nd_order, code)
        assert len(findings) == 1

    def test_allows_expanded(self):
        code = (
            'cubit.cmd("block 1 element type tetra10")\n'
            'conn = cubit.get_expanded_connectivity("tet", eid)\n'
        )
        assert _run(check_wrong_connectivity_for_2nd_order, code) == []


class TestElementTypeBeforeAdd:
    def test_detects_type_before_add(self):
        code = (
            'cubit.cmd("block 1 element type tetra10")\n'
            'cubit.cmd("block 1 add tet all")\n'
        )
        findings = _run(check_element_type_before_add, code)
        assert len(findings) == 1

    def test_allows_add_before_type(self):
        code = (
            'cubit.cmd("block 1 add tet all")\n'
            'cubit.cmd("block 1 element type tetra10")\n'
        )
        assert _run(check_element_type_before_add, code) == []


class TestCubitHardcodedAbsolutePaths:
    def test_detects_windows_path(self):
        code = "sys.path.insert(0, r'D:\\myproject\\lib')"
        findings = _run(check_hardcoded_absolute_paths, code)
        assert len(findings) == 1

    def test_allows_cubit_path(self):
        code = "sys.path.insert(0, r'C:\\Program Files\\Coreform Cubit 2025.12\\bin')"
        assert _run(check_hardcoded_absolute_paths, code) == []

    def test_allows_ngsolve_path(self):
        code = "sys.path.insert(0, r'C:\\NGSolve\\lib')"
        assert _run(check_hardcoded_absolute_paths, code) == []


class TestMissingBoundaryBlock:
    def test_detects_missing_surface_block(self):
        code = (
            'cubit.cmd("block 1 add tet all")\n'
            'cubit_to_netgen.build(order=2).Save("output.vol")\n'
        )
        findings = _run(check_missing_boundary_block, code)
        assert len(findings) == 1

    def test_allows_with_surface_block(self):
        code = (
            'cubit.cmd("block 1 add tet all")\n'
            'cubit.cmd("block 2 add tri all")\n'
            'cubit_to_netgen.build(order=2).Save("output.vol")\n'
        )
        assert _run(check_missing_boundary_block, code) == []


class TestAmbiguousFaceBlock:
    def test_detects_generic_face_block(self):
        code = (
            'cubit.cmd("block 1 add hex all")\n'
            'cubit.cmd("block 2 add face all in surface all")\n'
        )
        findings = _run(check_ambiguous_face_block, code)
        assert len(findings) == 1
        assert findings[0]['rule'] == 'ambiguous-face-block'

    def test_allows_explicit_quad_block(self):
        code = 'cubit.cmd("block 2 add quad all in surface all")\n'
        assert _run(check_ambiguous_face_block, code) == []

    def test_allows_explicit_tri_block(self):
        code = 'cubit.cmd("block 2 add tri all in surface all")\n'
        assert _run(check_ambiguous_face_block, code) == []

    def test_allows_documented_mixed_face_block(self):
        code = (
            'cubit.cmd("block 3 add face all in surface all")  '
            '# mixed tri/quad boundary\n'
        )
        assert _run(check_ambiguous_face_block, code) == []


class TestManualCurve:
    def test_detects_manual_curve_without_native_export_vol(self):
        code = (
            'mesh = Mesh("output.vol")\n'
            'mesh.Curve(3)\n'
        )
        findings = _run(check_manual_curve, code)
        assert [f["rule"] for f in findings] == ["curve-without-export-vol"], findings

    def test_allows_native_export_vol(self):
        code = (
            'cubit_to_netgen.build(order=3, refit=True).Save("output.vol")\n'
        )
        assert _run(check_manual_curve, code) == []

    def test_allows_occ_generate_mesh(self):
        code = (
            'mesh = geo.GenerateMesh(maxh=0.1)\n'
            'mesh.Curve(3)\n'
        )
        assert _run(check_manual_curve, code) == []

    def test_flags_mesh_curve_on_live_cubit_mesh(self):
        code = (
            'cubit_to_netgen.build(order=2).Save("output.vol")\n'
            'mesh = Mesh(vol_mesh.mesh_from_cubit(2))\n'
            'mesh.Curve(3)\n'
        )
        findings = _run(check_manual_curve, code)
        assert [(f["rule"], f["severity"], f["line"]) for f in findings] == [
            ("curve-on-live-cubit-mesh", "HIGH", 3)], findings

    def test_flags_curve_through_a_mesh_wrapper(self):
        code = (
            'live = vol_mesh.mesh_from_cubit(2)\n'
            'mesh = ngsolve.Mesh(live)\n'
            'mesh.Curve(3)\n'
        )
        findings = _run(check_manual_curve, code)
        assert [(f["rule"], f["line"]) for f in findings] == [
            ("curve-on-live-cubit-mesh", 3)], findings

    def test_another_mesh_in_the_same_file_is_not_live(self):
        code = (
            'live = vol_mesh.mesh_from_cubit(2)\n'
            'occ_mesh = Mesh(geo.GenerateMesh(maxh=0.1))\n'
            'occ_mesh.Curve(3)\n'
        )
        assert _run(check_manual_curve, code) == []

    def test_a_rebound_name_is_no_longer_live(self):
        code = (
            'mesh = vol_mesh.mesh_from_cubit(2)\n'
            'mesh = Mesh(geo.GenerateMesh(maxh=0.1))\n'
            'mesh.Curve(3)\n'
        )
        assert _run(check_manual_curve, code) == []

    def test_a_value_derived_from_the_live_mesh_is_not_live(self):
        code = (
            'x = describe(vol_mesh.mesh_from_cubit(2))\n'
            'x.Curve(3)\n'
        )
        assert _run(check_manual_curve, code) == []

    def test_an_attribute_with_a_live_name_is_not_live(self):
        code = (
            'mesh = vol_mesh.mesh_from_cubit(2)\n'
            'other.mesh.Curve(3)\n'
        )
        assert _run(check_manual_curve, code) == []

    def test_curve_before_the_rebinding_is_flagged(self):
        code = (
            'mesh = Mesh(vol_mesh.mesh_from_cubit(2))\n'
            'mesh.Curve(3)\n'
            'mesh = Mesh(geo.GenerateMesh(maxh=0.1))\n'
        )
        findings = _run(check_manual_curve, code)
        assert [(f["rule"], f["line"]) for f in findings] == [
            ("curve-on-live-cubit-mesh", 2)], findings

    def test_annotated_rebinding_ends_live_mesh_tracking(self):
        """Guards: a typed reassignment replaces the earlier live binding."""
        code = (
            'mesh = vol_mesh.mesh_from_cubit(2)\n'
            'mesh: ngsolve.Mesh = Mesh(geo.GenerateMesh(maxh=0.1))\n'
            'mesh.Curve(3)\n'
        )
        assert _run(check_manual_curve, code) == []

    def test_live_mesh_binding_is_local_to_the_function(self):
        """Guards: a same-named parameter in another function is independent."""
        code = (
            'def first():\n'
            '    mesh = vol_mesh.mesh_from_cubit(2)\n'
            'def second(mesh):\n'
            '    mesh.Curve(3)\n'
        )
        assert _run(check_manual_curve, code) == []

    def test_trailing_comment_preserves_live_mesh_binding(self):
        """Guards: the comment does not affect the factory call."""
        code = (
            'def example():\n'
            '    mesh = vol_mesh.mesh_from_cubit(2)  # CAD mesh\n'
            '    mesh.Curve(3)\n'
        )
        findings = _run(check_manual_curve, code)
        assert [(f["rule"], f["line"]) for f in findings] == [
            ("curve-on-live-cubit-mesh", 3)], findings

    def test_allows_vol_mesh_curve(self):
        code = (
            'mesh = Mesh(vol_mesh.mesh_from_cubit(2))\n'
            'vol_mesh.curve(mesh, 3)\n'
        )
        assert _run(check_manual_curve, code) == []

    def test_loop_with_and_comprehension_targets_end_the_live_binding(self):
        """Guards: for, with-as, except and comprehension targets rebind the name."""
        code = (
            'mesh = vol_mesh.mesh_from_cubit(2)\n'
            'for mesh in occ_meshes:\n'
            '    mesh.Curve(3)\n'
            'mesh = vol_mesh.mesh_from_cubit(2)\n'
            'with open_mesh() as mesh:\n'
            '    mesh.Curve(3)\n'
            'mesh = vol_mesh.mesh_from_cubit(2)\n'
            'curved = [mesh.Curve(3) for mesh in occ_meshes]\n'
        )
        assert _run(check_manual_curve, code) == []

    def test_detects_curve_after_walrus_binding(self):
        """Guards: an assignment expression binds the live mesh too."""
        code = (
            'if (mesh := vol_mesh.mesh_from_cubit(2)):\n'
            '    mesh.Curve(3)\n'
        )
        findings = _run(check_manual_curve, code)
        assert [(f["rule"], f["line"]) for f in findings] == [
            ("curve-on-live-cubit-mesh", 2)], findings

    @pytest.mark.parametrize(
        "code, line",
        [
            ("mesh = vol_mesh.mesh_from_cubit(2)\n"
             "for mesh in ():\n    pass\nmesh.Curve(3)", 4),
            ("mesh = vol_mesh.mesh_from_cubit(2)\n"
             "try:\n    pass\nexcept ValueError as mesh:\n    pass\nmesh.Curve(3)", 6),
            ("(mesh := vol_mesh.mesh_from_cubit(2)).Curve(3)", 1),
            ("[(mesh := vol_mesh.mesh_from_cubit(2)) for _ in (0,)]\n"
             "mesh.Curve(3)", 2),
        ],
        ids=["zero-iterations", "no-exception", "walrus-receiver", "comprehension-walrus"],
    )
    def test_preserves_live_binding_on_execution_paths(self, code, line):
        """Guards: live mesh bindings remain visible on the paths that preserve them."""
        findings = _run(check_manual_curve, code)
        assert [(f["rule"], f["line"]) for f in findings] == [
            ("curve-on-live-cubit-mesh", line)], findings


class TestMissingBlockNames:
    def test_detects_unnamed_blocks(self):
        code = (
            'cubit.cmd("block 1 add tet all")\n'
            'cubit_to_netgen.build(order=2).Save("output.vol")\n'
        )
        findings = _run(check_missing_block_names, code)
        assert len(findings) == 1
        assert findings[0]['severity'] == 'LOW'

    def test_allows_named_blocks(self):
        code = (
            'cubit.cmd("block 1 add tet all")\n'
            'cubit.cmd("block 1 name \\"domain\\"")\n'
            'cubit_to_netgen.build(order=2).Save("output.vol")\n'
        )
        assert _run(check_missing_block_names, code) == []


class TestNoPyQt5Imports:
    def test_detects_pyqt5_import(self):
        code = (
            'from PyQt5.QtWidgets import QDialog\n'
            'dlg = QDialog()\n'
        )
        findings = _run(check_no_pyqt5_imports, code)
        assert len(findings) == 1
        assert findings[0]['rule'] == 'pyqt5-import-forbidden'

    def test_allows_pyside6_import(self):
        code = (
            'from PySide6.QtWidgets import QDialog\n'
            'dlg = QDialog()\n'
        )
        assert _run(check_no_pyqt5_imports, code) == []


# ============================================================
# Meta-tests
# ============================================================

class TestAllRulesList:
    def test_all_rules_count(self):
        assert len(ALL_RULES) == 19, len(ALL_RULES)

    def test_all_rules_callable(self):
        for rule in ALL_RULES:
            assert callable(rule)

    def test_clean_code_no_findings(self):
        """Clean code should produce zero findings across all rules."""
        clean = (
            'import numpy as np\n'
            'x = np.linspace(0, 1, 100)\n'
        )
        lines = clean.splitlines()
        for rule in ALL_RULES:
            findings = rule("clean.py", lines)
            assert findings == [], f"{rule.__name__} fired on clean code"


class TestRefitChoice:
    @pytest.mark.parametrize("call", [
        'cubit_to_netgen.build(order=3).Save("f.vol")',
        'cubit_to_netgen.build(4)',
        'vol_mesh.mesh_from_cubit(order=5)',
        'vol_mesh.curve(mesh, 3)',
        'cubit_export_vol(journal, "f.vol", order=3)',
        'cubit_export_vol(journal, "f.vol", 3)',
    ])
    def test_high_order_without_refit_is_critical(self, call):
        findings = _run(check_refit_choice, call + "\n")
        assert [(f["rule"], f["severity"]) for f in findings] == [("refit-not-chosen", "CRITICAL")], findings

    @pytest.mark.parametrize("call", [
        'cubit_to_netgen.build(order=3, refit=True).Save("f.vol")',
        'vol_mesh.curve(mesh, 4, refit=False)',
        'cubit_export_vol(journal, "f.vol", order=2)',
        'vol_mesh.mesh_from_cubit(order=1)',
        'mesh.curve(3)',
        'cubit_export_vol(journal, "f.vol", order=p, refit=p >= 3)',
    ])
    def test_chosen_or_low_order_passes(self, call):
        assert _run(check_refit_choice, call + "\n") == []

    def test_refit_true_at_order_two_is_critical(self):
        findings = _run(check_refit_choice, 'cubit_export_vol(journal, "f.vol", order=2, refit=True)\n')
        assert [f["rule"] for f in findings] == ["refit-at-low-order"], findings

    def test_computed_order_without_refit_is_moderate(self):
        findings = _run(check_refit_choice, 'vol_mesh.curve(mesh, p)\n')
        assert [(f["rule"], f["severity"]) for f in findings] == [("refit-not-chosen", "MODERATE")], findings
