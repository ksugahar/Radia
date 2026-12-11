import numpy as np
import pytest
import radia


@pytest.mark.parametrize('coordinate', [np.nan,np.inf,-np.inf])
def test_invalid_arc_query_reports_error_and_preserves_model(coordinate):
    radia.SetLengthRandomization(False)
    try:
        obj=radia.ArcCurrent([0,0,0],[.01,.013],[0,2*np.pi],.003,4,'man','z',1e7)
        expected=np.asarray(radia.Field(obj,'b',[0,0,0]))
        with pytest.raises(RuntimeError,match='Field evaluation failed'):
            radia.Field(obj,'b',[coordinate,0,0])
        np.testing.assert_allclose(radia.Field(obj,'b',[0,0,0]),expected,rtol=0,atol=0)
    finally:
        radia.SetLengthRandomization(True)
