import json

from radia_mcp.modelir import BoundaryCondition, CellBlock, Mesh, ModelIR, Study


def test_thermal_mixed_mesh_json_round_trip():
    model = ModelIR(
        "mixed",
        formulation="heat_transfer",
        mesh=Mesh(points=[[0, 0], [1, 0], [0, 1], [1, 1], [2, 0], [2, 1]],
                  cell_blocks=[CellBlock("triangle", "a", [[0, 1, 2], [1, 3, 2]]),
                               CellBlock("quadrilateral", "b", [[1, 4, 5, 3]])],
                  boundary_facets={"left": [[0, 2]]}, thickness=0.05),
        boundary_conditions=[BoundaryCondition("left", "convection", 298.15,
                                              convection_coefficient=10)],
        study=Study("transient", time_samples_s=[0, 1], initial_temperatures={"a": 293.15}),
    )
    assert ModelIR.from_dict(json.loads(json.dumps(model.to_dict()))) == model
    assert ModelIR.from_dict({"name": "legacy", "mesh": {"element_order": 2}}).mesh == Mesh(2)
