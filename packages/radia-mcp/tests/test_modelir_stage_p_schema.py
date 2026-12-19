"""Study controls survive USD serialization without creating defaults."""
import pytest

pytest.importorskip("pxr")

from radia_mcp.modelir import usd_io
from pxr import Usd


def test_structural_controls():
    stage = Usd.Stage.CreateInMemory()
    study = stage.DefinePrim("/Study")
    assert study.ApplyAPI("StudyAPI")
    for name in ("geometricNonlinearity suppressRigidBodyMotion excludeRigidBodyModes "
                 "automaticRelaxation secondIterationReference checkInelasticStrain "
                 "continueOnNonconvergence automaticStepAdjustment").split():
        prop = study.GetAttribute("study:" + name)
        assert prop and prop.Get() is None and prop.Set(False)
    for name in "loadStepCount nonlinearMaxIterations stepRetryLimit".split():
        assert study.GetAttribute("study:" + name).Set(3)
    for name in ("nonlinearRelaxation nonlinearRelativeTolerance "
                 "nonlinearAbsoluteTolerance stepReductionFactor").split():
        assert study.GetAttribute("study:" + name).Set(0.5)
    assert study.GetAttribute("study:loadStepDivisions").Set([1, 2])
    assert study.GetAttribute("study:loadStepTemperatures").Set([300., 330.])
    other = Usd.Stage.CreateInMemory()
    assert other.GetRootLayer().ImportFromString(stage.GetRootLayer().ExportToString())
    restored = other.GetPrimAtPath("/Study")
    assert restored.GetAttribute("study:geometricNonlinearity").Get() is False
    assert list(restored.GetAttribute("study:loadStepDivisions").Get()) == [1, 2]
