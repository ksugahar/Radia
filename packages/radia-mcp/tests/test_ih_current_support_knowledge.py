from radia_mcp.induction_heating.ih_knowledge import get_induction_heating_documentation
from radia_mcp.induction_heating.esim_knowledge import ESIM_USAGE_OVERVIEW
from radia_mcp.induction_heating.peec_knowledge import get_ih_peec_documentation


def test_current_sibc_and_heat_contracts_are_explicit():
    text = get_induction_heating_documentation('all') + get_ih_peec_documentation('all')
    assert 'LumpedSurfaceP1' in text
    assert 'Unmapped points fail loudly' in text
    assert 'nonuniform arrays fail loudly' in text.lower()
    assert 'K_gamma' in text
    assert 'peak current squared' in text
    assert 'native thermal preview is linear' in text
    assert 'must not rotate the accepted temperature a second time' in text


def test_per_panel_support_and_simultaneous_nonlinear_gates_are_explicit():
    assert '--esim-per-panel' in ESIM_USAGE_OVERVIEW
    assert 'genus-0' in ESIM_USAGE_OVERVIEW
    assert 'PanelSurfaceImpedance' in ESIM_USAGE_OVERVIEW
    assert 'multiple handles remain unsupported' in ESIM_USAGE_OVERVIEW
    assert 'does not certify nonlinear B-H accuracy' in ESIM_USAGE_OVERVIEW
    assert 'Inner coupling tolerance <= esim_tol/10' in ESIM_USAGE_OVERVIEW
    assert 'secant quantities at the accepted current' in ESIM_USAGE_OVERVIEW
    assert 'direct ALL-panel cells' in ESIM_USAGE_OVERVIEW


def test_sibc_default_is_current_architecture_not_redirect_stub():
    from radia_mcp.induction_heating.sibc_knowledge import get_ih_sibc_documentation
    text = get_ih_sibc_documentation('peec_fem')
    assert 'BDDC_AMS_COARSE_CYCLES = 3' in text
    assert 'edge-only wirebasket' in text
    assert 'variable nodal Z_s' in text
    assert 'calc_peec.py' not in text
    assert 'v4.6.0' not in text
    assert text in get_ih_sibc_documentation()

def test_esim_is_not_described_as_unimplemented():
    from radia_mcp.induction_heating.esim_knowledge import get_ih_esim_documentation
    text = (get_induction_heating_documentation('all') + get_ih_peec_documentation('all')
            + get_ih_esim_documentation('all'))
    assert 'ESIM WIP' not in text
    assert 'ESIM-WIP' not in text
    assert '"esim_converged": false' in text

def test_3d_kelvin_reluctivity_factor_is_squared():
    text = get_induction_heating_documentation('all')
    assert "(r'/a)^4" not in text
    assert "nu' = nu0 * (r'/R)^2 in exterior sphere (3D HCurl A" in text


def test_ih_capacity_report_does_not_invent_factor_telemetry_or_expand_ams():
    text = get_induction_heating_documentation("memory")
    flat = " ".join(text.split())
    assert "explicit `ams` or `bddc_ams` requests fail" in flat
    assert "Scalar thermal H1" in text and "Compound A-V" in text
    assert "t_solve_s and t_total_s are aggregates, not isolated factor timings" in flat
    assert "ndof is total DOFs" in flat
    assert "Missing telemetry is unavailable, never zero" in flat
    assert "nonlinear and physical acceptance criteria unchanged" in flat
    assert "linear_solver_requested and linear_solver" in flat


def test_panel_esim_default_keeps_direct_certification_and_reference():
    text=get_induction_heating_documentation('all') + get_ih_peec_documentation('all')
    assert '--esim-panel-evaluator table' in text
    assert '--esim-panel-evaluator direct' in text
    assert 'all-panel direct final certification is unchanged' in text
    assert 'esim_panel_evaluation.mode' in text
