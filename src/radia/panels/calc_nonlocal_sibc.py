"""Command-line solver for swept sections with nonlocal surface impedance."""

import numpy as np

from radia.bem.nonlocal_sibc import SolveSweptSurface


def main(argv=None):
    """Run the swept-section coil solver and emit a JSON result."""
    import argparse
    import json

    from ngsolve import SetNumThreads, TaskManager

    parser = argparse.ArgumentParser(description=main.__doc__)
    parser.add_argument("surface", help="Netgen .vol with a matching .vol.json station map")
    parser.add_argument("--frequency", type=float, required=True, help="frequency in Hz")
    parser.add_argument("--conductivity", type=float, required=True, help="conductivity in S/m")
    parser.add_argument("--threads", type=int, default=1, help="NGSolve CPU thread count")
    parser.add_argument("--aca-eps", type=float, help="HACApK relative assembly tolerance")
    parser.add_argument("--validation-rows", type=lambda value: value if value == "all" else int(value), help="direct rows in compressed mode: default 1024; use all for full validation")
    parser.add_argument("--return-source", required=True,
                        help="NPZ with unit-current quadrature points, strengths and self_L")
    args = parser.parse_args(argv)
    if args.threads < 1:
        parser.error("--threads must be positive")
    with np.load(args.return_source, allow_pickle=False) as source:
        impressed = (source["points"], source["strengths"], float(source["self_L"]))
    SetNumThreads(args.threads)
    with TaskManager():
        result = SolveSweptSurface(
            args.surface, 2*np.pi*args.frequency, args.conductivity, aca_eps=args.aca_eps,
            corrected_trace=True, return_source=impressed, validation_rows=args.validation_rows,
        )
    port = result["port_impedance"]
    print(json.dumps(dict(R_ohm=result["R"], L_H=result["L"], cap_R_ohm=result["cap_R"],
                          transverse_R_ohm=result["transverse_R"], port_R_ohm=port.real,
                          port_X_ohm=port.imag, relative_residual=result["relative_residual"],
                          validation=result["validation"],
                          validation_rows_checked=result["validation_rows_checked"],
                          validation_rows_total=result["validation_rows_total"],
                          validation_seed=result["validation_seed"],
                          sampled_residual_estimate=result["sampled_residual_estimate"],
                          compressed_residual=result["compressed_residual"]),
                     indent=2))


if __name__ == "__main__":
    main()
