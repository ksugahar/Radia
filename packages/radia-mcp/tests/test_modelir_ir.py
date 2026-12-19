
import json

from radia_mcp.modelir import BoundaryCondition, CircuitBranch, Coupling, Material, ModelIR, MotorProfile, Output, PolyphaseCurrent, PropertyTable, Winding


def test_legacy_model_shape_loads():
    model = ModelIR.from_dict({"name": "legacy", "materials": [{"name": "air", "domain": "air"}]})
    assert model.motor is None
    assert model.materials[0].mu_r == 1
    assert model.materials[0].property_tables == []


def test_typed_groups_round_trip():
    model = ModelIR(
        "machine",
        materials=[Material("steel", "rotor", property_tables=[
            PropertyTable("magnetic_field_strength", "magnetic_flux_density", [[0, 0], [10, 0.1]], "linear", "linear")
        ])],
        boundary_conditions=[BoundaryCondition(
            "terminal", "electric_potential", 1.0,
            PropertyTable("time", "scale_factor", [[0, 0], [1, 1]]),
        )],
        couplings=[Coupling("lorentz_force", "magnetics", "mechanics", quantity="force_density",
                            direction="one_way", temporal_mode="transient")],
        motor=MotorProfile(rotating_regions=["rotor"], speed_rad_s=10,
                           sliding_coupling="linear_interpolation", gap_layer_count=4,
                           gap_cut_fraction=0.5, gap_node_pitch_rad=0.05,
                           inertia_kg_m2=0.02,
                           load_torque=PropertyTable("angular_speed", "torque", [[0, 0], [10, 1]]),
                           coulomb_friction_nm=0.01, cage_end_ring_resistance_ohm=0.002,
                           cage_end_ring_inductance_h=0.0001,
                           windings=[Winding("phase-a", "A", ["coil-a"])]),
    )
    model.circuit_branches = [CircuitBranch("bar", "cage_bar", "ring1", "ring2", region="bar1"),
                              CircuitBranch("supply", "voltage_source", "line", "ground",
                                            voltage=PropertyTable("time", "voltage", [[0, 0], [1, 12]], "linear"))]
    model.polyphase_currents = [PolyphaseCurrent("drive", ["a", "b", "c"], 4, 50, 0.5)]
    model.outputs = [Output(name="shaft", kind="torque", torque_method="arkkio")]
    assert ModelIR.from_dict(json.loads(json.dumps(model.to_dict()))) == model
