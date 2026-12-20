"""Intentionally bad Radia script for lint testing.

This script contains one violation per Radia-specific rule.
Used by --selftest when examples/ directory is not available.

Expected findings: 8 (one per Radia rule that can fire on a standalone file)
"""
import sys
import os
import radia

# Rule: hardcoded-absolute-path (HIGH)
sys.path.insert(0, r'C:\example\src')

# Rule: removed-fldunits (HIGH)
radia.FldUnits("mm")

# Rule: removed-fldbatch (HIGH)
result = radia.FldBatch(mag, pts)

# Rule: removed-solver-api (HIGH)
radia.SetHACApKParams(1e-4, 10, 2.0)

# Rule: build-release-path (LOW)
sys.path.insert(0, 'build/Release')

# Rule: objbckg-needs-callable (CRITICAL)
bkg = radia.BackgroundField([0, 0, 0.1])

if __name__ == "__main__":
    pm = radia.MagnetBox([0, 0, 0], [0.01, 0.01, 0.01], [0, 0, 954930])
    B = radia.Field(pm, "b", [0.02, 0, 0])
    print(B)
    # Rule: manual-registry-cleanup (HIGH)
    radia.UtiDelAll()
