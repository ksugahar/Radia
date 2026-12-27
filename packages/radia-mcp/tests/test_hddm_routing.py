"""Exercise solver choices through the same topic functions that serve clients."""
import re

import pytest

from radia_mcp.induction_heating.server import (
    induction_heating, induction_heating_esim, induction_heating_peec, induction_heating_sibc,
)
from radia_mcp.matrix_solvers.server import (
    matrix_solvers_direct, matrix_solvers_overview, matrix_solvers_preconditioners, pick_a_solver,
)
from radia_mcp.motor.server import motor_onelab
from radia_mcp.radia_ngsolve.server import (
    ams, kelvin_transformation, ngsolve_solvers_reference, ngsolve_usage, radia_usage,
)


@pytest.mark.parametrize("tool,topic", [
    (matrix_solvers_overview, "lab_stack"),
    (matrix_solvers_overview, "decision_tree"),
    (matrix_solvers_direct, "overview"),
    (matrix_solvers_direct, "memory"),
    (matrix_solvers_preconditioners, "ams"),
    (matrix_solvers_preconditioners, "catalog"),
    (matrix_solvers_preconditioners, "shifted"),
    (pick_a_solver, "eddy_current_mqs"),
    (ams, "best_practices"),
    (ams, "ams"),
    (ams, "memory"),
    (ngsolve_usage, "preconditioners"),
    (ngsolve_usage, "solvers"),
    (ngsolve_usage, "memory"),
    (ngsolve_usage, "team7"),
    (ngsolve_usage, "decomposition"),
    (ngsolve_solvers_reference, None),
    (radia_usage, "fem_verification"),
    (induction_heating, "eddy_current"),
    (motor_onelab, "analysis_modes"),
])
def test_volume_choice(tool, topic):
    page = tool(topic) if topic else tool()
    assert "matrix_solvers_preconditioners('hddm')" in page
    assert re.search(r"radia\.hddm.?.?first", page, re.I)
    assert re.search(r"linear.{0,60}volume|volume.{0,60}linear", page, re.I)
    assert re.search(r"BDDC\s*\+\s*AMS", page)
    for line in page.splitlines():
        if re.search(r"(?:order|p=)\s*2(?:/3| or p=3).*BDDC", line, re.I):
            assert re.search(r"surface|periodic|real\b|memory|SIBC|nonlinear|measured", line, re.I), line


@pytest.mark.parametrize("tool,topic", [
    (matrix_solvers_overview, "decision_tree"),
    (matrix_solvers_preconditioners, "ams"),
    (ams, "best_practices"),
    (matrix_solvers_preconditioners, "hddm"),
])
def test_order_one_depends_on_gradient_space(tool, topic):
    page = tool(topic)
    assert re.search(r"1[–-]3.*radia\.hddm", page, re.I)
    assert re.search(r"nograds=True.*COCR", page)
    if topic != "decision_tree":
        assert any("1–3" in row and "radia.hddm" in row
                   for row in page.splitlines() if row.startswith("|"))


@pytest.mark.parametrize("tool,topic,reason", [
    (induction_heating, "memory", "surface impedance"),
    (induction_heating_esim, "fem_kelvin_cli", "surface impedance"),
    (induction_heating_sibc, "peec_fem", "surface impedance"),
    (induction_heating_peec, "bem_sibc", "surface impedance"),
    (ngsolve_usage, "maxwell", "real"),
    (pick_a_solver, "magnetostatic_hcurl", "real"),
    (ngsolve_usage, "darwin", "surface impedance"),
    (ngsolve_usage, "nonlinear", "nonlinear"),
    (kelvin_transformation, "verified_recipe", "periodic"),
])
def test_outside_volume_recipe(tool, topic, reason):
    page = tool(topic)
    assert re.search(r"BDDC\s*\+\s*AMS|BDDC with AMS coarse", page)
    assert any(reason in row.lower() and "HDDM" in row for row in page.splitlines())
    assert "matrix_solvers_preconditioners('hddm')" in page
