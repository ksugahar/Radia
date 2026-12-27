"""Render the compact comparison record and figures from completed sweeps."""

import argparse
import json
import math
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator, NullFormatter, StrMethodFormatter


METRICS = {
    "total_field": "Total field",
    "reaction_field": "Reaction field",
    "m_energy": "Magnetization energy norm",
}
THRESHOLDS = (0.05, 0.02, 0.01)


def validate_rows(rows, budget):
    if len(rows) != budget:
        raise ValueError("Comparison stopped before the full-solve budget")
    if [row["full_solves"] for row in rows] != list(range(1, budget + 1)):
        raise ValueError("Invalid full-solve sequence")
    if len({row["candidate_index"] for row in rows}) != budget:
        raise ValueError("A candidate was selected twice")
    ranks = [row["rank"] for row in rows]
    if ranks != sorted(ranks) or min(ranks) < 1:
        raise ValueError("Invalid basis ranks")
    for row in rows:
        for key in (*METRICS, "full_seconds", "tangent_seconds", "sweep_seconds", "holdout_seconds"):
            if not math.isfinite(row[key]) or row[key] < 0:
                raise ValueError(f"Invalid value for {key}")


def minimum_rank(rows, metric, threshold):
    return min(((row["rank"], row["full_solves"]) for row in rows if row[metric] <= threshold),
               default=None)


def render(scratch, output, budget):
    methods = {}
    identities = []
    identity_keys = ("radia_sha", "wheel_sha256", "mesh_sha256", "dofs", "holdout", "candidates")
    for method in "ABCD":
        record = json.loads((scratch / f"m3-{method}.json").read_text(encoding="utf-8"))
        if record["method"] != method:
            raise ValueError("Method identity does not match the file name")
        identities.append({key: record[key] for key in identity_keys})
        methods[method] = record["rows"]
        validate_rows(methods[method], budget)
    if any(identity != identities[0] for identity in identities[1:]):
        raise ValueError("Comparison inputs differ across methods")
    compact = dict(radia_sha=record["radia_sha"], wheel_sha256=record["wheel_sha256"],
                   mesh_sha256=record["mesh_sha256"], budget=budget,
                   dofs=record["dofs"], holdout_count=len(record["holdout"]),
                   methods={method: [dict({"solver_threads": 6},
                                         **{key: value for key, value in row.items()
                                            if key not in ("point", "candidate_index")})
                                     for row in rows] for method, rows in methods.items()})
    output.mkdir(exist_ok=True)
    (output / "comparison.json").write_text(json.dumps(compact, indent=2) + "\n",
                                           encoding="utf-8", newline="\n")
    lines = [
        "# Snapshot selection for nonlinear HDiv-MMM",
        "",
        f"Example 6 uses {compact['dofs']:,} HDiv degrees of freedom and "
        f"{compact['holdout_count']} held-out solutions. Each method has a budget of "
        f"{budget} nonlinear training solves. Reported errors are holdout maxima.",
        "The bound check and full holdout solutions are shared setup for the comparison.",
        "",
        "A adds points in a fixed order from one Latin hypercube. B uses posterior GP variance in energy POD "
        "coordinates. C selects the largest unsampled residual bound. D also adds "
        "linearized sensitivity snapshots. [BayPOD prototype](https://github.com/ksugahar/CLN-mcp/blob/82a5b058eda278c1f33c38293940c63f0d415428/research/energy_pod_wls/bayesian.wl)",
        "The residual estimator covered all 30 combinations of tested holdout and rank. "
        "[Bound derivation and verification](../greedy_bound.md)",
        "Drive scales both coil packs over 0.5–32 on a logarithmic axis. "
        "An independent factor from 0.8 to 1.2 scales the inner pack.",
        "A dash marks a threshold outside the measured rank series.",
        "",
        "| Method | Error metric | Rank (solves) at 5% | Rank (solves) at 2% | Rank (solves) at 1% |",
        "|---|---|---:|---:|---:|",
    ]
    for method, rows in methods.items():
        for metric, label in METRICS.items():
            ranks = [minimum_rank(rows, metric, target) for target in THRESHOLDS]
            entries = " | ".join("–" if rank is None else f"{rank[0]} ({rank[1]})" for rank in ranks)
            lines.append(f"| {method} | {label} | {entries} |")
    lines.extend((
        "",
        "| Method | Final rank | Total field error | Reaction field error | Magnetization energy error |",
        "|---|---:|---:|---:|---:|",
    ))
    for method, rows in methods.items():
        row = rows[-1]
        errors = " | ".join(f"{row[key]:.3%}" for key in METRICS)
        lines.append(f"| {method} | {row['rank']} | {errors} |")
    lines.extend((
        "",
        "| Method | Full solves (s) | Tangent solves (s) | Candidate sweeps (s) | Holdout evaluation (s) |",
        "|---|---:|---:|---:|---:|",
    ))
    for method, rows in methods.items():
        keys = ("full_seconds", "tangent_seconds", "sweep_seconds", "holdout_seconds")
        durations = " | ".join(f"{sum(row[key] for row in rows):.2f}" for key in keys)
        lines.append(f"| {method} | {durations} |")
    lines.extend(("", "Full-solve times use the original checkpoint duration when methods share a candidate."))
    if any(row.get("field_evaluation") == "projected" for rows in methods.values() for row in rows):
        lines.append("Holdout timing includes either direct field evaluation or construction "
                     "and application of the projected field map, as recorded for each row.")
    if any(row.get("solver_threads", 6) != 6 for rows in methods.values() for row in rows):
        lines.append("The JSON records the worker count used for each holdout evaluation. "
                     "A checkpointed candidate sweep can span stages.")
    for key, label, file in (
        ("rank", "Basis rank", "rank-error.png"),
        ("full_solves", "Nonlinear training solves", "solves-error.png"),
    ):
        fig, axes = plt.subplots(1, 3, figsize=(11, 3.5), layout="constrained")
        for ax, (metric, title) in zip(axes, METRICS.items()):
            for method, rows in methods.items():
                ax.semilogy([row[key] for row in rows],
                            [100 * row[metric] for row in rows], marker="o", markersize=3,
                            label=method)
            ax.set(title=title, xlabel=label, ylabel="Maximum relative error (%)")
            ax.yaxis.set_major_locator(LogLocator(base=10, subs=(1, 2, 5)))
            ax.yaxis.set_major_formatter(StrMethodFormatter("{x:g}"))
            ax.yaxis.set_minor_formatter(NullFormatter())
            ax.grid(alpha=0.25)
        axes[-1].legend()
        fig.savefig(output / file, dpi=160)
        plt.close(fig)
        lines.extend(("", f"![Holdout errors versus {label.lower()}]({file})"))
    (output / "greedy.md").write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scratch", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--budget", type=int, default=25)
    args = parser.parse_args()
    render(args.scratch, args.output, args.budget)
