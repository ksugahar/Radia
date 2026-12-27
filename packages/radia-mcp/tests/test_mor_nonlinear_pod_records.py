"""Check the records in validation/energy_pod_nonlinear without a field solver.

Guards: record structure and stated bounds, report tables against their JSON,
an independent slab solve, and the element-sampled Newton solver.
Assumes: the recorded values themselves came from the runs named in the README.
"""
import importlib.util
import json
from math import isclose, isfinite
from pathlib import Path

import pytest

np = pytest.importorskip("numpy")

STUDY = Path(__file__).resolve().parents[1] / "validation/energy_pod_nonlinear"


def load(name):
    spec = importlib.util.spec_from_file_location(name, STUDY / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_secant_report_matches_its_record():
    data = json.loads((STUDY / "esrf_kh.json").read_text(encoding="utf-8"))
    assert load("render_kh").render(data) == (STUDY / "esrf_kh.md").read_text(encoding="utf-8")


def test_greedy_report_matches_its_record():
    record = json.loads((STUDY / "greedy_report/comparison.json").read_text(encoding="utf-8"))
    report = (STUDY / "greedy_report/greedy.md").read_text(encoding="utf-8")
    for method, rows in record["methods"].items():
        errors = " | ".join(f"{rows[-1][key]:.3%}" for key in ("total_field", "reaction_field", "m_energy"))
        assert report.count(f"| {method} | {rows[-1]['rank']} | {errors} |") == 1
        times = " | ".join(f"{sum(row[key] for row in rows):.2f}" for key in (
            "full_seconds", "tangent_seconds", "sweep_seconds", "holdout_seconds"))
        assert report.count(f"| {method} | {times} |") == 1


@pytest.mark.parametrize("weight,load_value,state", [(1., 3., 1.), (2., 5., 1.), (1., 12., 2.)])
def test_sampled_newton_solves_a_hand_checked_equilibrium(weight, load_value, state):
    """weight * (x + x**3) + x = load, with the linear term not sampled."""
    class CubicLaw:
        def evaluate(self, magnitude):
            square = magnitude**2
            return np.column_stack((magnitude * (1 + square), 1 + square, 1 + 3 * square,
                                    square / 2 + square**2 / 4))

    found, diagnostic = load("reduced_ecsw").solve(
        np.array([[[1.], [0.], [0.]]]), np.array([weight]), CubicLaw(), np.ones((1, 1)),
        np.array([load_value]), np.array([0.9]))
    assert diagnostic["converged"], diagnostic["failure"]
    np.testing.assert_allclose(found, [state], rtol=1e-6)
    np.testing.assert_allclose(diagnostic["tangent_min_eigenvalues"][-1],
                               weight * (1 + 3 * state**2) + 1, rtol=1e-6)


def test_served_topic_links_to_these_records():
    from radia_mcp.mor.server import mor_systematic

    link = "https://github.com/ksugahar/Radia/tree/main/packages/radia-mcp/validation/energy_pod_nonlinear"
    assert mor_systematic("nonlinear_magnetostatics_pod").count(link) == 1


def test_hdiv_greedy_record():
    record = json.loads((STUDY / "greedy_report/comparison.json").read_text(encoding="utf-8"))
    assert len(bytes.fromhex(record["radia_sha"])) == 20
    for key in ("wheel_sha256", "mesh_sha256"):
        assert len(bytes.fromhex(record[key])) == 32
    assert record["holdout_count"] == 30
    assert record["dofs"] > 0
    budget = record["budget"]
    assert isinstance(budget, int) and 1 <= budget <= 25
    assert set(record["methods"]) == set("ABCD")
    for method, rows in record["methods"].items():
        assert [row["full_solves"] for row in rows] == list(range(1, budget + 1))
        ranks = [row["rank"] for row in rows]
        assert 0 < min(ranks) and ranks == sorted(ranks)
        for row in rows:
            assert "point" not in row and "candidate_index" not in row
            added_per_solve = 3 if method == "D" else 1
            assert row["rank"] <= 1 + added_per_solve * row["full_solves"]
            assert 1 <= row["solver_threads"] <= 8
            assert 0 <= row["riesz_solves"] <= 200
            assert (row["riesz_solves"] > 0) == (method in ("C", "D"))
            for metric in ("total_field", "reaction_field", "m_energy"):
                assert 0 <= row[metric] < float("inf")
            assert row["full_seconds"] > 0
            assert row["sweep_seconds"] >= 0
            assert row["holdout_seconds"] > 0
            assert (row["tangent_seconds"] > 0) == (method == "D")


def test_slab_record_covers_all_metrics_and_ranks():
    data = json.loads((STUDY / "slab/results.json").read_text(encoding="utf-8"))
    assert data["schema"] == 2
    assert 15 <= data["snapshot_rank"] <= data["elements"]
    assert set(data["metrics"]) == {
        "euclidean", "k0", "fixed_tangent", "mean_tangent",
        "conductivity_mass", "shifted",
    }
    for metric in data["metrics"].values():
        assert len(metric["all_modes_transient_state_relative"]) == 2
        assert max(metric["all_modes_transient_state_relative"]) < 1e-7
        assert metric["all_modes_static_state_relative"] < 1e-7
        assert [row["rank"] for row in metric["rows"]] == list(range(1, 16))
        for row in metric["rows"]:
            assert row["static_min_hessian_eigenvalue"] > 0
            assert row["static_max_linear_relative_residual"] <= 1e-6
            assert len(row["transient"]) == 2
            for result in row["transient"]:
                assert result["min_hessian_eigenvalue"] > 0
                assert result["max_linear_relative_residual"] <= 1e-6
                assert result["max_balance_residual"] <= 1e-8
                assert result["reference_cycle_loss"] > 0
                for quantity in ("field", "port", "loss"):
                    assert 0 <= result[f"{quantity}_relative"] < np.inf


def test_scipy_recomputes_slab_rank_three_transient_and_nonconvex_control():
    root = pytest.importorskip("scipy.optimize").root
    data = json.loads((STUDY / "slab/results.json").read_text(encoding="utf-8"))
    case = data["cross_check"]
    basis = np.asarray(case["basis"])
    n = data["elements"]
    assert basis.shape == (n, 3)
    d = n * np.diff(np.vstack([np.zeros(3), basis]), axis=0)
    # Assemble the consistent mass by integrating the P1 endpoint pairs.
    left = np.vstack([np.zeros(3), basis[:-1]])
    mass = (2 * (left.T @ left + basis.T @ basis)
            + left.T @ basis + basis.T @ left) / (6 * n)
    shift = data["sigma"] / data["dt"] * mass

    def residual(q, old_q, drive):
        b = d @ q
        magnetic = d.T @ (9 * b - 8 * np.arctan(b)) / n
        return magnetic + shift @ (q - old_q) - drive * basis[-1]

    def hessian(q):
        b = d @ q
        curvature = 1 + 8 * b**2 / (1 + b**2)
        return d.T @ (curvature[:, None] * d) / n + shift

    def storage(q):
        b = d @ q
        return np.mean(4.5 * b**2 - 8 * b * np.arctan(b) + 4 * np.log1p(b**2))

    drives = case["drives"]
    assert len(drives) == len(case["states"]) == len(case["balance_residuals"]) == 6
    assert len(drives) == len(case["mutated_states"]) == len(case["mutated_balance_residuals"])
    old_q = np.zeros(3)
    mutated_old = np.zeros(3)
    gamma = case["mutation_gamma"]
    mutation_matrix = shift - gamma * np.eye(3)
    for index, drive in enumerate(drives):
        result = root(residual, old_q, args=(old_q, drive),
                      jac=lambda q, *_: hessian(q), tol=1e-11)
        assert result.success, result.message
        assert np.linalg.norm(residual(result.x, old_q, drive)) < 1e-10
        q = result.x
        np.testing.assert_allclose(basis @ q, case["states"][index], atol=1e-9, rtol=1e-8)
        delta = q - old_q
        balance = storage(q) - storage(old_q) + delta @ shift @ delta - drive * (basis[-1] @ delta)
        assert balance <= 0
        np.testing.assert_allclose(balance, case["balance_residuals"][index], atol=1e-10)
        old_q = q

        mutated = np.linalg.solve(mutation_matrix, shift @ mutated_old + drive * basis[-1])
        np.testing.assert_allclose(basis @ mutated, case["mutated_states"][index], atol=1e-9)
        delta = mutated - mutated_old
        stored_change = -gamma * (mutated @ mutated - mutated_old @ mutated_old) / 2
        balance = stored_change + delta @ shift @ delta - drive * (basis[-1] @ delta)
        assert balance > 0
        np.testing.assert_allclose(balance, case["mutated_balance_residuals"][index], atol=1e-10)
        mutated_old = mutated


def test_esrf_ecsw_record():
    path = STUDY / "esrf_ecsw.json"
    data = json.loads(path.read_text(encoding="utf-8"))
    assert data["joint_threshold_ranks"] == []
    check_variant(data, len(data["training"]))
    extended = data["extended_training"]
    drives = extended["training_drives"]
    original = [data["drives"][index] for index in data["training"]]
    assert len(set(drives)) == len(drives) == 10
    assert drives[:len(original)] == original
    assert all(abs(drive / data["drives"][index] - 1) > 0.01
               for drive in drives for index in data["holdouts"])
    assert extended["basis_sha256"] == data["basis_sha256"]
    for key in ("runtime", "elements", "dofs", "holdouts", "drives", "ranks", "training",
                "reference_residuals", "newton_tolerance", "rank_threshold", "budget_fractions",
                "tolerances"):
        assert extended[key] == data[key]
    extra_residuals = extended["extra_reference_residuals"]
    assert set(map(float, extra_residuals)) == set(drives) - set(original)
    assert all(0 <= residual <= 1e-6 for residual in extra_residuals.values())
    assert len(data["baselines"]) == len(extended["baselines"])
    for old, new in zip(data["baselines"], extended["baselines"]):
        assert (old["index"], old["rank"]) == (new["index"], new["rank"])
        assert old["vs_fom"].keys() == new["vs_fom"].keys()
        for key, value in old["vs_fom"].items():
            assert isclose(new["vs_fom"][key], value, rel_tol=1e-8, abs_tol=1e-12)
    check_variant(extended, len(drives))
    for historical, measured, expected_drives in zip(
            (data, extended), data["rom_training"], (original, drives), strict=True):
        assert measured["drives"] == expected_drives
        assert set(measured["variants"]) == {"rom", "full_plus_rom"}
        expected_matches = []
        for name, groups in measured["variants"].items():
            rows_per_state = 1 if name == "rom" else 2
            check_variant({**historical, **measured, "sweep": groups},
                          rows_per_state * len(expected_drives))
            for full, variant in zip(historical["sweep"], groups, strict=True):
                assert full["rank"] == variant["rank"]
                assert variant["stop_reason"] in {
                    "candidate_budget_exhausted", "no_positive_correlation",
                    "roundoff_residual_after_tolerances",
                }
                assert all(item["refit"] in {"nnls", "bvls"} for item in variant["sets"])
                for i, row in enumerate(full["sets"]):
                    match = min(enumerate(variant["sets"]), key=lambda pair: (
                        abs(pair[1]["sample_count"] - row["sample_count"]),
                        pair[1]["nnls_residual"], pair[0]))
                    expected_matches.append(dict(variant=name, rank=full["rank"],
                                                 full_index=i, variant_index=match[0]))
        assert measured["matched_support"] == expected_matches

    ten_drive_r = data["rom_training"][1]["variants"]["rom"]
    for full, lifted in zip(extended["sweep"], ten_drive_r, strict=True):
        assert full["rank"] == lifted["rank"]
        f, r = full["sets"][-1], lifted["sets"][-1]
        assert r["sample_count"] == f["sample_count"]
        assert max(row["vs_unsampled"]["M_energy"] for row in r["holdouts"].values()) < max(
            row["vs_unsampled"]["M_energy"] for row in f["holdouts"].values()
        )

    levels = data["refined_meshes"]
    historical_labels = {"0.02", "0.025"}
    assert historical_labels <= levels.keys()
    wider_labels = levels.keys() - historical_labels
    assert wider_labels == {"0.006", "0.007"}
    document = path.with_suffix(".md").read_text(encoding="utf-8")
    table = document.split("## Mesh refinement at fixed rank and training drives", 1)[1]
    table = table.split("## ACA tolerance", 1)[0]
    for label in {"0.08", *historical_labels}:
        level = data if label == "0.08" else levels[label]
        assert table.count(f"| {label} | {level['elements']} | {level['dofs']} |") == 4
    wider_table = document.split("## Wider mesh refinement", 1)[1]
    for label in {"0.08", *levels}:
        level = data if label == "0.08" else levels[label]
        assert wider_table.count(f"| {label} | {level['elements']} | {level['dofs']} |") == 4
        if label in wider_labels:
            assert 4 * data["elements"] <= level["elements"]
            assert level["dofs"] <= 215000
    hashes = {data["runtime"]["mesh_sha256"]}
    for label, level in sorted(levels.items(), reverse=True):
        assert level["runtime"]["maxh"] == float(label)
        assert level["elements"] > data["elements"]
        assert level["dofs"] > data["dofs"]
        assert level["runtime"]["mesh_sha256"] not in hashes
        hashes.add(level["runtime"]["mesh_sha256"])
        assert level["training_drives"] == drives
        assert level["holdouts"] == data["holdouts"]
        assert level["ranks"] == data["ranks"]
        assert level["tolerances"] == data["tolerances"]
        assert level["budget_fractions"] == data["budget_fractions"]
        assert level["reference_residuals"].keys() == data["reference_residuals"].keys()
        assert level["extra_reference_residuals"].keys() == extra_residuals.keys()
        for residuals in ("reference_residuals", "extra_reference_residuals"):
            assert all(0 <= value <= 1e-6 for value in level[residuals].values())
        assert set(level["variants"]) == {"full", "rom"}
        for sweep in level["variants"].values():
            check_variant({**level, "sweep": sweep}, len(drives))
            assert all(group["stop_reason"] and all(item["refit"] in {"nnls", "bvls"}
                                                   for item in group["sets"])
                       for group in sweep)

    aca = data["aca_tolerance"]
    runs = aca["runs"]
    assert {run["eps"] for run in runs if run["backend"] == "hmat"} >= {1e-4, 1e-6, 1e-8, 1e-10}
    assert sum(run["backend"] == "exact-dense" or run["eps"] == 1e-12 for run in runs) == 1
    baseline = next(run for run in runs if run["eps"] == aca["eps_baseline"])
    for group in baseline["ranks"]:
        rows = group["online"]["unsampled"].values()
        for key, budget in aca["budget_by_rank"][str(group["rank"])].items():
            assert isclose(budget, aca["pod_error_fraction"] *
                           max(row["vs_fom"][key] for row in rows))
    for run in runs:
        assert run["stored_over_dense"] > 0
        assert [group["rank"] for group in run["ranks"]] == [4, 5]
        accepted = True
        for group in run["ranks"]:
            assert isfinite(group["projected_error"]) and group["projected_error"] >= 0
            eigenvalues = (group["demag_min_eigenvalue"], group["metric_min_eigenvalue"])
            assert all(isfinite(value) for value in eigenvalues)
            assert group["negative_eigenvalue"] is (min(eigenvalues) < 0)
            assert set(group["online"]) == {"unsampled", "ecsw_r"}
            budgets = aca["budget_by_rank"][str(group["rank"])]
            for rows in group["online"].values():
                assert set(rows) == {str(i) for i in data["holdouts"]}
                accepted &= all(row["converged"] and
                                all(row["vs_eps_1e_10"][key] <= bound
                                    for key, bound in budgets.items())
                                for row in rows.values())
        assert run["below_pod_error_budget"] is accepted


def test_cubit_ecsw_levels():
    path = STUDY / "esrf_ecsw.json"
    data = json.loads(path.read_text(encoding="utf-8"))
    document = path.with_suffix(".md").read_text(encoding="utf-8")
    levels = data["cubit_meshes"]
    assert len(levels) == 2
    assert len({level["runtime"]["mesh_sha256"] for level in levels.values()}) == 2
    for size, level in levels.items():
        assert document.count(f"| {level['elements']:,} | {level['dofs']:,} |") == 4
        runtime = level["runtime"]
        assert runtime["mesher"] == "Cubit"
        assert runtime["size_m"] == float(size)
        quality = runtime["vol_check"]
        assert quality["passed"] is True
        assert quality["tetrahedron_count"] == level["elements"]
        assert quality["minimum_scaled_jacobian"] > 0
        drives = data["extended_training"]["training_drives"]
        assert level["training_drives"] == drives
        assert level["holdouts"] == data["holdouts"]
        residuals = [value for key in ("reference_residuals", "extra_reference_residuals")
                     for value in level[key].values()]
        assert len(residuals) == 13
        assert all(0 <= residual <= 1e-6 for residual in residuals)
        assert set(level["variants"]) == {"full", "rom"}
        for sweep in level["variants"].values():
            check_variant({**level, "sweep": sweep}, len(drives))
            assert all(group["stop_reason"] for group in sweep)


def check_variant(data, training_count):
    assert data["schema"] == 1
    holdouts = {str(index) for index in data["holdouts"]}
    baselines = {(row["index"], row["rank"]): row for row in data["baselines"]}
    threshold = data["rank_threshold"]
    qualifying = [
        rank for rank in sorted({rank for _, rank in baselines})
        if all(baselines[i, rank]["converged"] and
               max(baselines[i, rank]["vs_fom"].values()) <= threshold
               for i in data["holdouts"])
    ]
    assert qualifying == data["joint_threshold_ranks"]
    assert data["ranks"] == [4, 5]
    assert [group["rank"] for group in data["sweep"]] == data["ranks"]

    for group in data["sweep"]:
        assert len({item["sample_count"] for item in group["sets"]}) >= 2
        for item in group["sets"]:
            assert item["sample_count"] <= group["rank"] * training_count
            elements, weights = item["elements"], item["weights"]
            assert item["sample_count"] == len(set(elements)) == len(weights)
            assert all(0 <= element < data["elements"] for element in elements)
            assert all(isfinite(weight) and weight > 0 for weight in weights)
            assert all(item["nnls_residual"] <= tolerance for tolerance in item["tolerances"])
            assert set(item["holdouts"]) == holdouts
            for row in item["holdouts"].values():
                if row["converged"]:
                    assert row["failure"] is None
                    assert row["residual"] <= data["newton_tolerance"]
                    assert len(row["tangent_min_eigenvalues"]) == row["iterations"] + 1
                    assert min(row["tangent_min_eigenvalues"]) > 0
                    assert set(row["vs_fom"]) == {"total_field", "reaction_field", "M_energy"}
                    assert set(row["vs_unsampled"]) == set(row["vs_fom"])
                else:
                    assert row["failure"]
