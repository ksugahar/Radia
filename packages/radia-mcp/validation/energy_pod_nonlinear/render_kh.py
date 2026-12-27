"""Render the measured Example 6 results from their JSON receipt."""
import argparse
import json
from pathlib import Path


def render(data):
    lines = [
        "# Energy POD from six H-form secant steps", "",
        "ESRF Example 6 uses an order-1 HDiv magnetostatic volume integral",
        "discretization. Netgen builds the iron mesh from Radia's public CAD.",
        "The charge Gram operator uses hierarchical compression. The eight coil",
        "pack currents are scaled together. The observation points lie in the",
        "gap and their coordinates are recorded in the data receipt.", "",
        f'The mesh has {data["elements"]:,} elements and {data["dofs"]:,} DOFs.',
        f'Maximum element size input was {data["maxh"]:g} m.',
        f'Nominal pack currents in amperes were {data["nominal_currents_A"]}.', "",
        "The exact initial linear response is the first basis vector in each",
        "family. kH6 starts from that response scaled to the training current.",
        "At each quadrature point it computes H = |M|/χ and refreshes χ = M(H)/H.",
        "Each step solves the linear problem with reluctivity 1/χ. Six steps",
        "at each of five drives provide 30 increment snapshots. The energy",
        "metric is the demagnetizing operator plus the mass matrix weighted",
        "by the initial material reluctivity. Two prefix projection passes and",
        "Cholesky reorthonormalization enforce basis orthogonality. The POD",
        "uses unit-energy snapshots after removing the linear prefix.", "",
        "The h6 control uses H polarization with a fixed susceptibility and",
        "six linear solves per drive. Family c uses five full nonlinear Newton",
        "solutions. Family a uses the linear response alone. Every online",
        "model solves the projected nonlinear equations with Newton and an",
        "energy line search and reuse of the next smaller rank as a starting",
        "point. Full references use Radia's production Newton.", "",
        "The training drives are g0, g2, g4, g6 and g8. The held-out",
        "drives are g3, g5 and g7. The extrapolation row has a drive 1.5",
        "times g8. Total and reaction field errors use separate denominators.",
        "Projection error is the best achievable relative M energy error in",
        "each subspace. Any gap above that floor includes the effect of the",
        "reduced solve. The extrapolation result applies to the measured drive.", "",
        "## Training costs", "",
        "| Family | Training solves | Solve seconds | Basis seconds |",
        "|---|---:|---:|---:|",
    ]
    for family, cost in data["costs"].items():
        lines.append(f'| {family} | {cost["solves"]} | {cost["seconds"]:.2f} | '
                     f'{cost["basis_seconds"]:.2f} |')
    lines += [
        "", f'The common linear setup took {data["shared_linear_solve_seconds"]:.2f} s.',
        "Reference timings include evaluation of the full residual and reaction",
        "field. Training timings include residual checks. Times are wall-clock",
        "measurements on the same CPU thread budget.", "",
        "## Minimum ranks and full-rank errors", "",
        "Each rank triple corresponds to 5%, 2% and 1%. A dash marks an",
        "unreached threshold. Full-rank errors are percentages. A failed",
        "full-rank reduced solve is marked explicitly.", "",
        "| Drive multiplier | Family | Total ranks | Reaction ranks | M energy ranks | Total % | Reaction % | M energy % | Projection % |",
        "|---:|---|---|---|---|---:|---:|---:|---:|",
    ]
    metrics = ("total_field", "reaction_field", "M_energy")
    for row in data["rows"]:
        last = row["ranks"][-1]
        triples = [" / ".join(str(value) if value is not None else "—"
                              for value in row["thresholds"][key].values()) for key in metrics]
        errors = [f"{100*last[key]:.3g}" if key in last else "failed" for key in metrics]
        values = " | ".join(triples + errors)
        lines.append(f'| {data["drives"][row["level"]]:.4g} | {row["family"]} | '
                     f'{values} | {100*last["projection_energy"]:.3g} |')
    totals = {family: sum(cost[key] for key in ("seconds", "basis_seconds"))
              for family, cost in data["costs"].items()}
    fastest = "lower" if totals["kH6"] < totals["c"] else "at least as high as"
    indexed = {(row["level"], row["family"]): row["ranks"][-1] for row in data["rows"]}
    better = sum(indexed[i, "kH6"].get("total_field", float("inf")) <
                 indexed[i, "a"].get("total_field", float("inf")) for i in data["held_out"])
    beats_h6 = sum(indexed[i, "kH6"].get("total_field", float("inf")) <
                   indexed[i, "h6"].get("total_field", float("inf")) for i in data["held_out"])
    failures = sum(not item["converged"] for row in data["rows"] for item in row["ranks"])
    held_out_ranks = {(row["level"], row["family"]): {
        item["rank"]: item["total_field"] for item in row["ranks"]
        if item["converged"] and "total_field" in item}
        for row in data["rows"] if row["level"] in data["held_out"]}
    comparisons = {}
    for level in data["held_out"]:
        kh, c = (held_out_ranks[level, family] for family in ("kH6", "c"))
        for rank in sorted(kh.keys() & c.keys()):
            comparisons.setdefault(rank, []).append(kh[rank] < c[rank])
    rank_summary = ", ".join(f"rank {rank} {sum(wins)}/{len(wins)}"
                             for rank, wins in sorted(comparisons.items()))
    lines += [
        "", f'kH6 used {totals["kH6"]:.2f} s for training and basis construction, '
        f'{fastest} {"than " if fastest == "lower" else ""}the {totals["c"]:.2f} s for family c.',
        f'Its full-rank total-field error was lower than family a on {better} of '
        f'{len(data["held_out"])} held-out drives and lower than h6 on '
        f'{beats_h6} held-out drives.',
        f'At matched converged ranks, kH6 had lower total-field error than family c on the following fractions of held-out drives ({rank_summary}).',
        f'The rank sweep records {failures} failed reduced Newton solves.', "",
        "## Reproduce", "",
        f'The run used Radia {data["radia"]} and NGSolve {data["ngsolve"]}.',
        "Set the OMP and MKL limits to the NGSolve thread count. The run used",
        "one OpenBLAS thread for the online sweep.",
        "Use a fresh scratch directory for a changed mesh or runtime.",
        "The report stage restores completed checkpoints and runs missing stages.", "",
        "```text",
        "python esrf_kh_pod.py report --scratch scratch/esrf "
        f'--maxh {data["maxh"]} --threads {data["threads"]} '
        f'--radia-source-sha {data["radia_source_sha"]}',
        "python render_kh.py",
        "```", "",
        "The full rank-by-rank measurements, residuals and mesh identity are in",
        "[the JSON receipt](esrf_kh.json).",
    ]
    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=Path(__file__).with_name("esrf_kh.json"))
    parser.add_argument("--docs", type=Path, default=Path(__file__).with_name("esrf_kh.md"))
    args = parser.parse_args()
    data = json.loads(args.input.read_text(encoding="utf-8"))
    args.docs.write_text(render(data), encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
