"""Fast structural checks for the public, result-bearing notebook corpus."""

from __future__ import annotations

import json
import subprocess
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def test_docs_notebooks_are_parseable_and_free_of_replacement_glyphs():
    notebooks = sorted((ROOT / "docs").rglob("*.ipynb"))
    assert notebooks

    for path in notebooks:
        data = json.loads(path.read_text(encoding="utf-8"))
        assert data.get("nbformat", 0) >= 4, path
        assert data.get("cells"), path
        assert "\ufffd" not in json.dumps(data, ensure_ascii=False), path


def test_public_example_notebooks_keep_their_saved_scene_contract():
    for path in sorted((ROOT / "docs").rglob("*.ipynb")):
        data = json.loads(path.read_text(encoding="utf-8"))
        radia = data.get("metadata", {}).get("radia", {})
        if radia.get("notebook_role") != "example":
            continue

        assert radia.get("webgui_required") is True, path
        if radia.get("webgui_field_required"):
            assert radia.get("webgui_required") is True, path
        assert any(
            cell.get("outputs")
            for cell in data.get("cells", [])
            if cell.get("cell_type") == "code"
        ), path


def test_docs_do_not_own_validation_or_benchmark_json():
    offenders = [
        path.relative_to(ROOT)
        for path in (ROOT / "docs").rglob("*.json")
        if "validation" in path.name.lower() or "benchmark" in path.name.lower()
    ]
    assert not offenders, (
        "Move validation and benchmark JSON records to validation_test/: "
        + ", ".join(map(str, offenders))
    )


def test_urn_docs_use_the_packaged_implementation():
    urn_docs = ROOT / "docs" / "universal_relaxation_network"
    duplicate_modules = {
        urn_docs / "relaxation_basis_library.py",
        urn_docs / "universal_relaxation_network.py",
    }
    assert not any(path.exists() for path in duplicate_modules)

    stale_imports = (
        "from universal_relaxation_network import",
        "from relaxation_basis_library import",
    )
    offenders = [
        path.relative_to(ROOT)
        for path in urn_docs.rglob("*.py")
        if any(token in path.read_text(encoding="utf-8") for token in stale_imports)
    ]
    assert not offenders, (
        "URN docs must import the canonical radia.urn package: "
        + ", ".join(map(str, offenders))
    )


def test_urn_docs_do_not_own_generated_validation_artifacts():
    urn_docs = ROOT / "docs" / "universal_relaxation_network"
    offenders = [
        path.relative_to(ROOT)
        for directory in (urn_docs / "results", urn_docs / "validation_output")
        if directory.exists()
        for path in directory.rglob("*")
        if path.is_file()
    ]
    assert not offenders, (
        "URN runtime and validation artifacts belong under validation_test/: "
        + ", ".join(map(str, offenders))
    )


def test_docs_do_not_track_notebook_checksum_sidecars():
    offenders = []
    tracked = subprocess.check_output(
        ["git", "-c", f"safe.directory={ROOT.as_posix()}",
         "ls-files", "-z", "--", "docs/*_result.json"], cwd=ROOT).decode("utf-8")
    for name in filter(None, tracked.split("\0")):
        path = ROOT / name
        try:
            payload = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            continue
        if payload.get("schema") == "radia.notebook_result.v1":
            offenders.append(path.relative_to(ROOT))
    assert not offenders, (
        "Executed notebooks own their saved outputs; remove checksum sidecars: "
        + ", ".join(map(str, offenders))
    )


def test_docs_indexes_use_demo_or_workflow_names():
    offenders = sorted(
        path.relative_to(ROOT)
        for name in ("examples.md", "EXAMPLES.md")
        for path in (ROOT / "docs").rglob(name)
    )
    assert not offenders, (
        "The examples tier is retired; name public indexes demos or workflows: "
        + ", ".join(map(str, offenders))
    )


def test_docs_do_not_restore_completed_migration_ledgers():
    retired = {
        ROOT / "docs" / "clebsch_hodograph": {
            "examples_catalog",
            "examples_migration",
        },
        ROOT / "docs" / "induction_heating": {
            "induction_heating_examples_catalog",
            "public_demo",
        },
        ROOT / "docs" / "kelvin": {
            "kelvin_classic_demos",
            "kelvin_examples_migration",
        },
        ROOT / "docs" / "peec_integration": {
            "cleanup_routing",
            "examples_catalog",
            "post_examples_migration",
            "public_demo",
            "verification_migration",
        },
        ROOT / "docs" / "stream_function": {
            "demo_gallery",
            "examples_catalog",
        },
    }
    offenders = [
        path.relative_to(ROOT)
        for directory, retired_stems in retired.items()
        for path in directory.iterdir()
        if path.is_file()
        and path.suffix.lower() in {".ipynb", ".json"}
        and path.stem.removesuffix("_results") in retired_stems
    ]
    assert not offenders, (
        "Git history owns completed migration bookkeeping; remove docs ledgers: "
        + ", ".join(map(str, offenders))
    )


def test_docs_do_not_restore_retired_result_bookkeeping():
    retired = {
        ROOT / "docs" / "axifem" / "axifem_element_evidence.json",
        ROOT / "docs" / "cubit_export" / "cubit_export_showcase_results.json",
        ROOT / "docs" / "cubit_export" / "netgen" / "p_convergence_demo_results.json",
        ROOT / "docs" / "electric_machine" / "cogging_skew_demo_results.json",
        ROOT / "docs" / "clebsch_hodograph" / "excitation_invariant_field.json",
        ROOT / "docs" / "clebsch_hodograph" / "hodograph_bending_sy.json",
        ROOT / "docs" / "clebsch_hodograph" / "hodograph_feasibility_2d.json",
        ROOT / "docs" / "clebsch_hodograph" / "edge_focusing_tracking.json",
        ROOT / "docs" / "clebsch_hodograph" / "edge_focusing_fem_results.json",
        ROOT / "docs" / "gmsh_post" / "em_fieldlines_results.json",
        ROOT / "docs" / "gmsh_post" / "em_particle_orbits_results.json",
        ROOT / "docs" / "gmsh_post" / "em_post_gallery_results.json",
        ROOT / "docs" / "nodal_force" / "nodal_force_results.json",
        *(ROOT / "docs" / "mesh_fusion" / f"results_phase{i}.json" for i in range(1, 6)),
        ROOT / "docs" / "gmsh_animation" / "gmsh_animation_export_results.json",
        ROOT / "docs" / "gmsh_animation" / "gmsh_animation_results.json",
        ROOT / "docs" / "kelvin" / "kelvin_exterior_source_and_aphi_results.json",
        ROOT / "docs" / "hdiv_vim" / "compare_curved_vs_radia_field.json",
        ROOT / "docs" / "hdiv_vim" / "hdiv_curved_nonlinear_field.json",
        ROOT / "docs" / "hdiv_vim" / "hdiv_demag_curved.json",
        ROOT / "docs" / "hdiv_vim" / "c_type_three_formulation_mixed_omega_iron.vol-check.json",
        ROOT / "docs" / "section_optics" / "section_optics_design_results.json",
        ROOT / "docs" / "section_optics" / "stamp_notebook_hash.py",
        ROOT / "docs" / "universal_relaxation_network" / "cq_urn_bridge_results.json",
        ROOT / "docs" / "universal_relaxation_network" / "urn_vs_vf_comparison.json",
    }
    retired.update((ROOT / "docs" / "clebsch_hodograph" / "demos").glob("*.json"))
    retired.update((ROOT / "docs" / "maglev" / "demos").rglob("*.json"))
    offenders = sorted(path.relative_to(ROOT) for path in retired if path.exists())
    assert not offenders, (
        "Docs notebooks embed display results; validation_test owns checked evidence: "
        + ", ".join(map(str, offenders))
    )


def test_urn_validation_drivers_stay_out_of_docs():
    docs_dir = ROOT / "docs" / "universal_relaxation_network"
    validation_only = {
        "ablation_study.py",
        "benchmark_urn_vs_skrf_vf.py",
        "run_spicesim_verification.py",
        "urn_benchmark_improved.py",
        "urn_benchmark_suite.py",
        "urn_vs_vf_comparison.py",
        "urn_vs_vf_quick.py",
        "validate_all_datasets.py",
        "validate_real_data.py",
        "validate_real_world.py",
        "validate_tdk_ferrite.py",
        "validate_urn_vs_vf.py",
        "verify_timedomain_stability.py",
        "vf_benchmark_same_data.py",
    }
    offenders = sorted(path.name for path in docs_dir.iterdir() if path.name in validation_only)
    assert not offenders, (
        "Move URN validation and benchmark drivers to validation_test: "
        + ", ".join(offenders)
    )


def test_stream_function_docs_use_installed_radia_package():
    docs_dir = ROOT / "docs" / "stream_function"
    offenders = []
    for path in docs_dir.glob("*.py"):
        source = path.read_text(encoding="utf-8", errors="replace")
        if "sys.path.insert" in source and (
            '"src"' in source or '"src", "radia"' in source
        ):
            offenders.append(path.name)
    assert not offenders, (
        "Stream-function docs must import installed/editable radia: "
        + ", ".join(sorted(offenders))
    )


def test_peec_wpt_docs_use_installed_radia_package():
    docs_dir = ROOT / "docs" / "peec_integration" / "demos" / "wpt"
    offenders = []
    for path in docs_dir.glob("*.py"):
        source = path.read_text(encoding="utf-8", errors="replace")
        if "build-msvc" in source or "src/radia" in source:
            offenders.append(path.name)
    assert not offenders, (
        "PEEC WPT docs must not inject repository build/source paths: "
        + ", ".join(sorted(offenders))
    )

    quickstart = docs_dir.parent / "QUICKSTART_WPT.md"
    source = quickstart.read_text(encoding="utf-8", errors="replace").replace("\\", "/")
    assert "sys.path.insert" not in source
    assert "from peec_matrices import" not in source


def test_basic_peec_docs_use_installed_radia_package():
    docs_dir = ROOT / "docs" / "peec_integration" / "demos" / "basic_peec"
    forbidden = (
        "build-msvc",
        "src/radia",
        '_repo / "src"',
        "from analysis import",
        "from peec_matrices import",
    )
    offenders = []
    for path in docs_dir.glob("*.py"):
        source = path.read_text(encoding="utf-8", errors="replace").replace("\\", "/")
        if any(token in source for token in forbidden):
            offenders.append(path.name)
    assert not offenders, (
        "Basic PEEC docs must import installed/editable radia: "
        + ", ".join(sorted(offenders))
    )


def test_peec_application_docs_use_installed_radia_package():
    docs_dir = ROOT / "docs" / "peec_integration" / "demos" / "applications"
    forbidden = ("build-msvc", "src/radia", "from dielectric_solver import")
    offenders = []
    for path in docs_dir.glob("*.py"):
        source = path.read_text(encoding="utf-8", errors="replace").replace("\\", "/")
        if any(token in source for token in forbidden):
            offenders.append(path.name)
    assert not offenders, (
        "PEEC application docs must import installed/editable radia: "
        + ", ".join(sorted(offenders))
    )


def test_peec_filament_docs_use_installed_radia_package():
    docs_dir = ROOT / "docs" / "peec_integration" / "demos" / "filament_coil"
    forbidden = (
        "src/radia",
        "SRC_RADIA",
        "from coil_builder import",
        "from peec_bundle import",
    )
    offenders = []
    for path in docs_dir.glob("*.py"):
        source = path.read_text(encoding="utf-8", errors="replace").replace("\\", "/")
        if any(token in source for token in forbidden):
            offenders.append(path.name)
    assert not offenders, (
        "PEEC filament docs must import installed/editable radia: "
        + ", ".join(sorted(offenders))
    )


def test_peec_gmsh_docs_use_installed_radia_package():
    docs_dir = ROOT / "docs" / "peec_integration" / "demos" / "gmsh_models"
    forbidden = ('_repo / "src"', "src/radia", "from install_panels import")
    offenders = []
    for path in docs_dir.glob("*.py"):
        source = path.read_text(encoding="utf-8", errors="replace").replace("\\", "/")
        if any(token in source for token in forbidden):
            offenders.append(path.name)
    assert not offenders, (
        "PEEC GMSH docs must import installed/editable radia: "
        + ", ".join(sorted(offenders))
    )


def test_peec_spice_docs_use_installed_radia_package():
    docs_dir = ROOT / "docs" / "peec_integration" / "demos" / "spice"
    forbidden = (
        "src/radia",
        # Internal lab research trees under private-runtime-path must never be imported.
        "W:/30_",
        "from peec_matrices import",
        "from lanczos_reduction import",
        "from veriloga_generator import",
    )
    offenders = []
    for path in docs_dir.glob("*.py"):
        source = path.read_text(encoding="utf-8", errors="replace").replace("\\", "/")
        if any(token in source for token in forbidden):
            offenders.append(path.name)
    assert not offenders, (
        "PEEC SPICE docs must import installed/editable radia: "
        + ", ".join(sorted(offenders))
    )


def test_peec_spiral_docs_use_installed_radia_package():
    docs_dir = ROOT / "docs" / "peec_integration" / "demos" / "spiral_inductor"
    forbidden = (
        "S:/Radia/01_GitHub",
        "src/radia",
        "from install_panels import",
        "from peec_matrices import",
        "from peec_topology import",
    )
    offenders = []
    for path in docs_dir.glob("*.py"):
        source = path.read_text(encoding="utf-8", errors="replace").replace("\\", "/")
        if any(token in source for token in forbidden):
            offenders.append(path.name)
    assert not offenders, (
        "PEEC spiral docs must import installed/editable radia: "
        + ", ".join(sorted(offenders))
    )


def test_ngbem_docs_do_not_duplicate_validation_drivers():
    docs_dir = ROOT / "docs" / "peec_integration" / "demos" / "ngbem"
    scripts = sorted(path.name for path in docs_dir.glob("*.py"))
    assert not scripts, (
        "Keep ngbem numerical drivers in validation_test and publish results "
        "through the PEEC notebooks: " + ", ".join(scripts)
    )


def test_reduced_model_and_axifem_docs_do_not_publish_lab_drive_paths():
    paths = [
        ROOT / "docs" / "solver" / "REDUCED_EDDY_MODELS.md",
        ROOT / "docs" / "axifem" / "AXIFEM.md",
    ]
    offenders = []
    for path in paths:
        source = path.read_text(encoding="utf-8", errors="replace").replace("\\", "/")
        if "W:/" in source or "S:/" in source:
            offenders.append(path.relative_to(ROOT).as_posix())
    assert not offenders, "Use tracked validation paths in public docs: " + ", ".join(offenders)


def test_migrated_docs_use_installed_dependencies():
    paths = [
        ROOT / "docs" / "electric_machine" / "cogging_skew_demo.py",
        ROOT / "docs" / "gmsh_animation" / "moving_body_demo.py",
        ROOT / "docs" / "kelvin" / "dtn_spectrum_coarse_mesh_demo.py",
        ROOT / "docs" / "kelvin" / "Supplement" / "experiment_cg_smoother_equilibration.py",
    ]
    forbidden = ("build-msvc", "install_ngsolve", "packages/radia-mcp/src", "src/radia")
    offenders = []
    for path in paths:
        source = "\n".join(
            line
            for line in path.read_text(encoding="utf-8", errors="replace").splitlines()
            if not line.lstrip().startswith("#")
        ).replace("\\", "/")
        if any(token in source for token in forbidden):
            offenders.append(path.relative_to(ROOT).as_posix())
    assert not offenders, "Docs must resolve installed dependencies: " + ", ".join(offenders)


def test_clebsch_docs_do_not_inject_radia_source():
    docs_dir = ROOT / "docs" / "clebsch_hodograph" / "demos"
    offenders = []
    for path in docs_dir.glob("*.py"):
        source = path.read_text(encoding="utf-8", errors="replace").replace("\\", "/")
        if "src/radia" in source and "sys.path" in source:
            offenders.append(path.name)
    assert not offenders, (
        "Clebsch docs must import installed/editable radia: "
        + ", ".join(sorted(offenders))
    )


_REPO_TOP = {"validation_test", "validation_records", "docs", "src", "packages", "tests", "tools"}


def _path_parts(node):
    """String parts of a ``root / 'a' / 'b/c'`` chain or a single literal, else None."""
    import ast

    if isinstance(node, ast.Constant) and isinstance(node.value, str):
        return [node.value]
    if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Div):
        left = _path_parts(node.left)
        right = _path_parts(node.right)
        if right is None:
            return None
        return (left or []) + right
    return None


def _repo_json_reads(source):
    """Repository-relative ``.json`` paths spelled in one notebook code cell."""
    import ast

    lines = [line for line in source.splitlines() if not line.lstrip().startswith(("%", "!"))]
    try:
        tree = ast.parse("\n".join(lines))
    except SyntaxError:
        return []
    found = set()
    for node in ast.walk(tree):
        parts = _path_parts(node)
        if not parts:
            continue
        rel = "/".join(p.strip("/") for p in parts).replace("\\", "/")
        if rel.split("/", 1)[0] in _REPO_TOP and rel.endswith(".json"):
            found.add(rel)
    return sorted(found)


def test_repo_json_reads_follow_path_joins():
    cell = ("results_path = repo / 'validation_test' / 'cubit_mesh_export' / 'r.json'\n"
            "other = 'validation_test/showcase/results/motor.json'\n"
            "%matplotlib inline\n")
    assert _repo_json_reads(cell) == ["validation_test/cubit_mesh_export/r.json",
                                      "validation_test/showcase/results/motor.json"]


def _unreadable_json(rels, tracked, root):
    """Paths that are not both tracked by Git and present in the working tree."""
    bad = []
    for rel in rels:
        if rel not in tracked:
            bad.append(f"{rel} (not tracked)")
        elif not (root / rel).is_file():
            bad.append(f"{rel} (tracked but missing)")
    return bad


def test_unreadable_json_needs_tracked_and_present(tmp_path):
    (tmp_path / "validation_test").mkdir()
    (tmp_path / "validation_test" / "ok.json").write_text("{}", encoding="utf-8")
    (tmp_path / "validation_test" / "untracked.json").write_text("{}", encoding="utf-8")
    tracked = {"validation_test/ok.json", "validation_test/gone.json"}
    rels = ["validation_test/ok.json", "validation_test/gone.json",
            "validation_test/untracked.json"]
    assert _unreadable_json(rels, tracked, tmp_path) == [
        "validation_test/gone.json (tracked but missing)",
        "validation_test/untracked.json (not tracked)"]


def test_docs_notebooks_read_tracked_result_json_that_exists():
    tracked = set(subprocess.check_output(
        ["git", "ls-files", "-z"], cwd=ROOT).decode("utf-8").split("\0"))
    missing = []
    for path in sorted((ROOT / "docs").rglob("*.ipynb")):
        data = json.loads(path.read_text(encoding="utf-8"))
        for cell in data["cells"]:
            if cell.get("cell_type") != "code":
                continue
            rels = _repo_json_reads("".join(cell.get("source", "")))
            for bad in _unreadable_json(rels, tracked, ROOT):
                missing.append(f"{path.relative_to(ROOT).as_posix()}: {bad}")
    assert not missing, "notebook code reads JSON it cannot open: " + "; ".join(missing)
