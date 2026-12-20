"""Guards: complete USDA records preserve solver inputs and design metadata."""

import pytest

pytest.importorskip("pxr")

from radia_mcp.modelir import (
    BoundaryCondition, BoundaryPhysics, CellBlock, CircuitBranch, CoordinateSystem,
    Coupling, DesignProblem, LinearizedResistivity, Material, MaterialOverride,
    Mesh, ModelIR, MotorProfile, OpenBoundary, Output, PolyphaseCurrent,
    PropertyTable, RegionPhysics, SettingObservation, Source, Study, Winding,
)
from radia_mcp.modelir.usd_io import read_model, write_model


def test_full_model_round_trip(tmp_path):
    point = [0.0, 0.0, 0.2]
    table = PropertyTable("H", "B", [[0.0, 0.0], [100.0, 0.01]])
    model = ModelIR(
        "Circular coil",
        sources=[Source("loop", "coil", "air", 2, 3, geometry={"radius": 0.1})],
        formulation="magnetostatic_A",
        length_unit="mm",
        physics=["magnetostatic_A"],
        geometry={"mesh": "case.vol"},
        materials=[
            Material("linear", "air", "linear", mu_r=1.1),
            Material("steel", "core", "nonlinear_BH", property_tables=[table],
                     linearized_resistivity=LinearizedResistivity(1e-7, 0.001, 300)),
        ],
        boundary_conditions=[BoundaryCondition("outer", "infinity", time_multiplier=table)],
        couplings=[Coupling("joule_heating", "electric_currents", "heat_transfer")],
        mesh=Mesh(symmetry_fraction=0.5, points=[[0, 0, 0], [1, 0, 0], [0, 1, 0]],
                  cell_blocks=[CellBlock("triangle", "air", [[0, 1, 2]])]),
        study=Study(nonlinear=True),
        provenance={"notes": "Synthetic input"},
        motor=MotorProfile(phase_count=3, Ld=0.02, Lq=0.03, lambda_pm=0.1,
                           windings=[Winding("w", "A", ["loop"])], load_torque=table),
        circuit_branches=[CircuitBranch("branch", "voltage", "A", "B", voltage=table)],
        polyphase_currents=[PolyphaseCurrent("drive", ["A", "B", "C"], 1.0, 50.0, 0.0)],
        settings=[SettingObservation("study", "solver", "steps", 3, "integer", "fixture")],
        boundary_physics=[BoundaryPhysics("outer", radiation_exchange="ambient")],
        region_physics=[RegionPhysics("air", "linear")],
        coordinate_systems={"frame": CoordinateSystem([0, 0, 0], [1, 0, 0], [0, 1, 0])},
        region_coordinate_systems={"air": "frame"},
        material_overrides=[MaterialOverride("magnetic", "mu_r", 1.2, "1", ["air"])],
        open_boundary=OpenBoundary("kelvin", (0, 0, 0), 1, air_region="/Model/Air"),
        design_problem=DesignProblem(
            {"kind": "plane"}, {"points": [[0.0, 0.0, 0.1]]},
            conductor_gap=0.001, jmax=1e4, evaluation_points=[point],
        ),
        outputs=[Output("field", "B_at_point", points=[point]), Output("energy", "energy")],
    )
    path = tmp_path / "case.usda"
    write_model(path, model)
    assert read_model(path) == model
