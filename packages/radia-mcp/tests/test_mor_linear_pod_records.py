"""Check the records in validation/energy_pod_linear without a field solver.

Guards: reports against their JSON, an independent NumPy projection of every
recorded snapshot choice, and the cylinder surface snapshots.
Assumes: the exported matrices came from the finite-element models named in the reports.
"""
import importlib.util
import json
from pathlib import Path

import pytest

np = pytest.importorskip("numpy")

STUDY = Path(__file__).resolve().parents[1] / "validation/energy_pod_linear"
LABELS = {"energy_rbf": "Energy RBF", "energy_matern": "Energy Matérn 5/2",
          "euclidean_rbf": "Euclidean RBF", "euclidean_matern": "Euclidean Matérn 5/2",
          "uniform": "Uniform", "log_uniform": "Log-uniform",
          "krylov": "Zero-shift Krylov", "greedy": "Residual greedy"}


def load(name):
    spec = importlib.util.spec_from_file_location(name, STUDY / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def read(name):
    text = (STUDY / name).read_text(encoding="utf-8")
    return json.loads(text) if name.endswith(".json") else text


def test_surface_report_matches_its_record(tmp_path):
    load("render_surface").render(read("surface.json"), tmp_path / "surface.md")
    assert (tmp_path / "surface.md").read_text(encoding="utf-8") == read("surface.md")


def test_skin_band_report_and_method():
    pytest.importorskip("scipy")
    study = load("skin_band")
    assert "\n".join(study.documentation(read("skin_band.json"))) + "\n" == read("skin_band.md")
    result = study.demonstrate((1.0,), cells=12, count=31)
    surface = next(row for row in result["surface"] if row["total"] == 2)
    assert surface["max_admittance_error"] < .02 < result["budgets"][0]["zero"]["max_admittance_error"]
    assert surface["bulk_projection_defect"] < 1e-10
    assert surface["min_admittance_real"] > 0


@pytest.fixture(scope="module")
def problems():
    """Energy coordinates: x solves (1 + s a) x = b, with a square root of the stiffness."""
    from fractions import Fraction
    data = read("pencils.json")
    exact = lambda rows: np.array([[float(Fraction(value)) for value in row] for row in rows])
    k, m = exact(data["slab"]["K"]), exact(data["slab"]["M"])
    b = exact([data["slab"]["b"]])[0]
    lower = np.linalg.cholesky(k)
    a = np.linalg.solve(lower, np.linalg.solve(lower, m).T)
    a, modes = np.linalg.eigh((a + a.T) / 2)
    ring = data["cylinder"]
    stiffness = np.array(ring["stiffness"])
    return {"slab": (a / a.max(), modes.T @ np.linalg.solve(lower, b), modes.T @ lower.T, None),
            "cylinder": (1 / stiffness, np.array(ring["port"]), np.diag(np.sqrt(stiffness)), ring["volume"])}


def impedance_error(problem, basis, s):
    a, b, _, volume = problem
    basis = np.linalg.qr(basis)[0]
    states = np.array([basis @ np.linalg.solve(np.eye(basis.shape[1]) + z * (basis.T * a) @ basis,
                                               basis.T @ b) for z in s])
    full = b / (1 + s[:, None] * a)
    output = lambda x: x @ b if volume is None else 1 - s * (x @ b) / volume
    residual = np.linalg.norm(b - (1 + s[:, None] * a) * states, axis=1)
    return np.max(np.abs(output(full) / output(states) - 1)), residual


@pytest.mark.parametrize("case", ["slab", "cylinder"])
@pytest.mark.parametrize("method", LABELS)
def test_recorded_choice_gives_the_recorded_error(problems, case, method):
    record = read("snapshot_choice.json")["cases"][case]
    a, b, root, _ = problem = problems[case]
    s = 1j * np.array(record["omega"])
    rows = record["methods"][method]["rows"]
    assert [row["budget"] for row in rows] == list(range(2, 11))
    for index, row in enumerate(rows):
        if method == "krylov":
            basis = b[:, None] / np.linalg.norm(b)
            while basis.shape[1] < row["budget"]:
                vector = a * basis[:, -1]
                for _ in range(2):
                    vector = vector - basis @ (basis.T @ vector)
                basis = np.column_stack((basis, vector / np.linalg.norm(vector)))
        else:
            chosen = np.array(row["indices"]) - 1
            assert len(set(chosen)) == row["budget"]
            samples = b / (1 + s[chosen, None] * a)
            snapshots = np.vstack((samples.real, samples.imag)).T
            euclidean = method.startswith("euclidean")
            u, values, _ = np.linalg.svd(np.linalg.solve(root, snapshots) if euclidean else snapshots,
                                         full_matrices=False)
            basis = u[:, values > 1e-12 * values[0]]
            basis = root @ basis if euclidean else basis
        assert basis.shape[1] == row["rank"], (row, basis.shape)
        error, residual = impedance_error(problem, basis, s)
        np.testing.assert_allclose(error, row["error"], rtol=1e-4, atol=2e-9)
        if method == "greedy" and index + 1 < len(rows) and row["error"] > 1e-7:
            residual[chosen] = 0
            assert np.argmax(residual) + 1 == rows[index + 1]["indices"][-1]


def test_snapshot_choice_table_matches_its_record():
    record, report = read("snapshot_choice.json"), read("snapshot_choice.md")
    for method, label in LABELS.items():
        cells = []
        for case in ("slab", "cylinder"):
            data = record["cases"][case]["methods"][method]
            targets = [next((row["budget"] for row in data["rows"] if row["error"] <= limit), None)
                       for limit in record["tolerances"]]
            assert targets == data["targets"], (case, method, targets)
            cells += ["—" if value is None else str(value) for value in targets]
        assert report.count(f"| {label} | {' | '.join(cells)} |") == 1, (label, cells)


def test_cylinder_surface_snapshots_match_both_programs(problems):
    a, b, _, volume = problems["cylinder"]
    data = read("pencils.json")["cylinder"]
    omega = np.array(data["omega"])
    bulk = np.linalg.qr(np.column_stack((b, a * b)))[0]
    answers = {"adapted": [], "removed": []}
    for frequency, pairs in zip(omega, data["layers"]):
        layer = np.array(pairs) @ np.array([1, 1j])
        for name, trial in (("adapted", np.column_stack((bulk, layer))), ("removed", bulk)):
            trial = trial / np.linalg.norm(trial, axis=0)
            pencil = (trial.T * (1 + 1j * frequency * a)) @ trial
            state = trial @ np.linalg.solve(pencil, trial.T @ b)
            answers[name].append(1 - 1j * frequency * (b @ state) / volume)
    full = 1 - 1j * omega * ((b**2 / (1 + 1j * omega[:, None] * a)).sum(axis=1)) / volume
    record, report = read("snapshot_choice.json")["cylinder_surface"], read("snapshot_choice.md")
    slopes = {name: np.polyfit(np.log(omega), np.log(np.abs(value)), 1)[0] for name, value in answers.items()}
    errors = {name: np.max(np.abs(full / np.array(value) - 1)) for name, value in answers.items()}
    for program in ("wolfram", "python"):
        for name in answers:
            np.testing.assert_allclose(slopes[name], record[program][name]["slope"], atol=1e-10)
            np.testing.assert_allclose(errors[name], record[program][name]["impedance_error"], rtol=1e-9)
    assert f"| {slopes['adapted']:.6f} | {slopes['removed']:.2e} |".replace("e-05", "e-5") in report
    assert f"| {errors['adapted']:.6f} | {errors['removed']:.6f} |" in report


def test_served_table_matches_the_surface_record():
    from radia_mcp.mor.server import mor_systematic

    page = mor_systematic("conductor_surface_snapshots")
    for case, data in read("surface.json")["cases"].items():
        rows = data["rows"]
        error = lambda method, count: 100 * rows[method][str(count)]["error"]
        counts = [int(n) for n, row in rows["bulk + greedy"].items() if row["error"] <= .01]
        surface = [f"{error('bulk + surface', n):.{2 if case == 'L-shape' else 3}f}" for n in (2, 4)]
        name = case if case == "L-shape" else case.capitalize()
        line = (f"| {name} | {error('bulk CLN', 4):.0f} | {surface[0]} | {surface[1]} | "
                f"{error('bulk + greedy', 4):.1f} | {min(counts, default='not reached')} |")
        assert page.count(line) == 1, line


def test_served_topic_links_to_these_records():
    from radia_mcp.mor.server import mor_systematic

    link = "https://github.com/ksugahar/Radia/tree/main/packages/radia-mcp/validation/energy_pod_linear"
    assert mor_systematic("conductor_surface_snapshots").count(link) == 1
