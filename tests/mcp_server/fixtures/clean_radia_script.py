"""Clean Radia script -- should produce zero lint findings.

Used by --selftest to verify no false positives.
"""
import sys
import os
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '../../src/radia'))
import radia


def main():
    radia._test_reset_registry()

    # Create magnet (meters, A/m)
    pm = radia.magnet_box([0, 0, 0], [0.01, 0.01, 0.01], [0, 0, 954930])

    # Background field with callable
    bkg = radia.BackgroundField(lambda p: [0, 0, 0.1])

    # Compute field
    B = radia.Field(pm, "b", [0.02, 0, 0])
    print(f"B = {B}")

    radia._test_reset_registry()


if __name__ == "__main__":
    main()
