import subprocess
import sys

import pytest

pytest.importorskip("pxr")


@pytest.mark.parametrize("early", [False, True])
def test_schema_registration_in_fresh_process(early):
    """Guards: validators require registered APIs even on legacy stages.

    Assumes: the USD registry retains its schema definitions once initialized.
    """
    code = r"""
import sys
from pxr import Sdf, Usd
from radia_mcp.modelir.laws import validate_laws
from radia_mcp.modelir.acoustic_laws import validate_acoustic_laws
from radia_mcp.modelir.names import require_known_names

early = sys.argv[1] == "True"
if not early:
    import radia_mcp.modelir.usd_io

stage = Usd.Stage.CreateInMemory()
prim = stage.DefinePrim("/Model", "Scope")
stage.SetDefaultPrim(prim)
prim.AddAppliedSchema("ModelNameAPI")
prim.CreateAttribute("model:irVersion", Sdf.ValueTypeNames.String).Set("1.0.0")
validators = (validate_laws, validate_acoustic_laws, require_known_names)

def check(candidate, reject):
    for validate in validators:
        try:
            validate(candidate)
        except ValueError as error:
            assert reject and "import radia_mcp.modelir.usd_io before opening usd" in str(error).lower()
        else:
            assert not reject, validate.__name__

if early:
    assert "ModelNameAPI" not in prim.GetAppliedSchemas()
check(stage, early)
if early:
    import radia_mcp.modelir.usd_io
    check(Usd.Stage.Open(stage.GetRootLayer()), True)
else:
    assert "ModelNameAPI" in prim.GetAppliedSchemas()
"""
    subprocess.run([sys.executable, "-B", "-c", code, str(early)], check=True, timeout=30)
