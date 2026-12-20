"""ModelIR adapter for the public HDiv lattice topology APIs."""

import math


def solve_lattice_topology(model, directory):
    from ngsolve import TaskManager, ngsglobals
    from radia.vim import OptimizeLatticeShape, VerifyLatticeShape

    from ..solve import ModelIRNotConverged

    case = model.geometry["lattice_topology"]
    operation = case["operation"]
    with TaskManager():
        if operation == "design":
            domain, objective = case["design_domain"], case["objective"]
            try:
                result = OptimizeLatticeShape(
                    domain["occupancy"], Origin=domain["origin_m"], Pitch=domain["pitch_m"],
                    TargetCells=domain["target_cells"], Probes=objective["probes_m"],
                    AppliedField=objective["applied_field_a_m"], BHTable=domain["bh_table"],
                    TargetInducedField=objective["target_induced_field_t"],
                    Backend="cpu", ByteLimit=domain["byte_limit"],
                )
            except RuntimeError as error:
                if "true residual bound" in str(error):
                    raise ModelIRNotConverged(str(error)) from error
                raise
            if any(not math.isfinite(row["squared_probe_misfit_t2"]) for row in result["history"]):
                raise ModelIRNotConverged("Lattice topology returned a nonfinite objective")
        elif operation == "verify":
            result = VerifyLatticeShape(
                case["design"], directory / model.geometry["mesh"],
                LabelContract=case["label_contract"], ShapeSHA256=case["shape_sha256"],
            )
        else:
            raise ValueError("Lattice topology operation must be design or verify")
    return {"operation": operation, "result": result}, ngsglobals.numthreads
