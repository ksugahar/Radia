"""Build the canonical Cubit curved-HEX BDM2 validation mesh.

The generated order-2 Netgen ``.vol`` is temporary input for
``validate_curved_hex_bdm2_cubit.py``.  Cubit/ACIS owns the cylinder geometry
and ``radia.cubit_to_netgen`` owns the high-order node placement.  No mesh artifact
is tracked in Git.
"""

from __future__ import annotations

import argparse
from pathlib import Path

from cubit_helpers import init_cubit

DEFAULT_OUTPUT = Path(r"C:\temp\radia_hex_bdm2\curved_cylinder_hex_q2.vol")


def build(output: Path) -> Path:
    cubit = init_cubit()
    output = output.resolve()
    output.parent.mkdir(parents=True, exist_ok=True)
    for command in (
        "reset",
        "cylinder height 0.04 radius 0.02",
        "volume 1 size 0.02",
        "mesh volume 1",
        "block 1 add volume 1",
        'block 1 name "iron"',
    ):
        cubit.cmd(command)
    if int(cubit.get_hex_count()) != 4:
        raise RuntimeError(
            "canonical curved-cylinder mesh must contain exactly 4 HEX cells "
            f"(got {cubit.get_hex_count()})"
        )
    from radia import cubit_to_netgen
    cubit_to_netgen.Build(order=2).Save(str(output))
    if not output.is_file():
        raise RuntimeError(f"Cubit did not create {output}")
    return output


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    print(build(args.output), flush=True)


if __name__ == "__main__":
    main()
