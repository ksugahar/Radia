"""Exchange one open-circuit cogging table, independent of the motor SDK."""
import argparse
import json
from pathlib import Path

import h5py
import numpy as np

SCHEMA = "radia.motor.angle_periodic.v1"


def validate(angles, torque, period):
    if (
        angles.ndim != 1 or len(angles) < 2 or angles.shape != torque.shape
        or not np.isfinite(angles).all() or not np.isfinite(torque).all()
        or not np.isfinite(period) or period <= 0
        or np.any(np.diff(angles) <= 0)
        or not np.isclose(angles[-1] - angles[0], period, rtol=0, atol=1e-12)
    ):
        raise ValueError("Expected finite paired samples over one mechanical period")


def write_table(path, angles_rad, torque_nm, period_rad):
    angles = np.asarray(angles_rad, dtype="<f8")
    torque = np.asarray(torque_nm, dtype="<f8")
    validate(angles, torque, period_rad)
    with h5py.File(path, "x") as table:
        table.attrs.update(schema=SCHEMA, content="cogging_only")
        cogging = table.create_group("cogging")
        cogging.attrs.update(period_rad=period_rad, current_A=0.0)
        cogging.create_dataset("angle", data=angles).attrs["unit"] = "rad"
        cogging.create_dataset("torque", data=torque).attrs["unit"] = "N*m"


def read_table(path):
    with h5py.File(path, "r") as table:
        if table.attrs["schema"] != SCHEMA:
            raise ValueError("Unexpected motor ROM schema")
        cogging = table["cogging"]
        if cogging.attrs["current_A"] != 0:
            raise ValueError("Expected a versioned open-circuit cogging table")
        for key, unit in (("angle", "rad"), ("torque", "N*m")):
            if cogging[key].attrs["unit"] != unit or cogging[key].dtype != np.dtype("<f8"):
                raise ValueError(f"Unexpected {key} unit or dtype")
        angles, torque = cogging["angle"][:], cogging["torque"][:]
        period = float(cogging.attrs["period_rad"])
    validate(angles, torque, period)
    return angles, torque, period


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fom_json", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    inputs = json.loads(args.fom_json.read_text(encoding="utf-8"))
    if inputs["current_A"] != 0:
        raise ValueError("Expected open-circuit FOM samples")
    angles = np.deg2rad(inputs["angle_deg"])
    torque = np.asarray(inputs["torque_Nm"])
    period = angles[-1] - angles[0]
    write_table(args.output, angles, torque, period)
    restored_angles, restored_torque, restored_period = read_table(args.output)
    np.testing.assert_array_equal(restored_angles, angles)
    np.testing.assert_array_equal(restored_torque, torque)
    if restored_period != period:
        raise ValueError("Period changed on round trip")
    print(f"Exact round trip for {len(angles)} open-circuit samples")


if __name__ == "__main__":
    main()
