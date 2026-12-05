def checked_errors(value,expected,applied,rhs,free,residual_limit):
    """Reject invalid independent reference data before assessing tolerances."""
    import numpy as np
    value=np.asarray(value).ravel();expected=np.asarray(expected).ravel()
    applied=np.asarray(applied).ravel();rhs=np.asarray(rhs).ravel()
    if any(not np.all(np.isfinite(v)) for v in (value,expected,applied,rhs)):
        raise RuntimeError('Independent CPU parity/true residual contains nonfinite data')
    denominator=np.linalg.norm(rhs[free]);expected_norm=np.linalg.norm(expected)
    if not np.isfinite(denominator) or not np.isfinite(expected_norm):
        raise RuntimeError('Independent CPU parity/true residual contains nonfinite norm')
    true=float(np.linalg.norm((applied-rhs)[free])/max(denominator,1e-300))
    error=float(np.linalg.norm(value-expected)/max(expected_norm,1e-300))
    if not np.isfinite(error) or not np.isfinite(true) or error>1e-7 or true>residual_limit:
        raise RuntimeError(f'Independent CPU parity/true residual failed: {error}, {true}')
    return dict(solution_relative=error,true_relative_residual=true)
