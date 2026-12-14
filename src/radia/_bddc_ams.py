"""NGSolve BDDC with the sparsesolv wirebasket AMS preconditioner."""

# V-cycles of the AMS wirebasket solve per BDDC application (the native
# default is 1).  Measured on the IH FEM-SIBC system at 150 kHz, p=2/3, two
# shapes and two meshes (validation_test/induction_heating/results/
# bddc_ams_coarse_ih_2607.json): with the edge-only wirebasket below the
# iterations stop falling at 3; wall time is the fastest of all 10 settings
# or within 3.4 % of it, except 6.5 % on the smallest (15 s) case.
BDDC_AMS_COARSE_CYCLES = 3


def _edge_only_wirebasket(fes, mesh):
    """Keep only lowest-order edge DOFs in the BDDC wirebasket.

    The AMS coarse solver is built for the lowest-order edge space, but
    HCurl puts the face DOFs of badly shaped faces into the wirebasket (on
    the IH tube mesh: all four faces of one air tetrahedron at the coil ring
    surface, 8 of 164222 DOFs), where AMS only smooths them.  They raised the
    COCR iterations by up to 4x; they are returned to INTERFACE, as
    src/ext/sparsesolv/README.md recommends.  Returns how many DOFs changed.
    """
    from ngsolve import COUPLING_TYPE

    if fes.type not in ("hcurlho", "Periodichcurlho"):
        raise ValueError(f"BDDC with AMS requires HCurl, got {fes.type!r}")
    # The native coarse solver indexes the physical lowest-order edge block.
    # Query the space to validate each physical edge and collect its active
    # representative in a periodic space. Higher edge modes follow the first.
    lowest_order = set()
    for edge in mesh.edges:
        dofs = fes.GetDofNrs(edge)
        if not dofs or not 0 <= dofs[0] < mesh.nedge:
            raise ValueError("Cannot identify the lowest-order HCurl edge DOFs")
        if fes.type == "hcurlho" and dofs[0] != edge.nr:
            raise ValueError("Unsupported HCurl edge numbering for BDDC with AMS")
        lowest_order.add(dofs[0])
    changed = 0
    for dof in range(fes.ndof):
        if (dof not in lowest_order
                and fes.CouplingType(dof) == COUPLING_TYPE.WIREBASKET_DOF):
            fes.SetCouplingType(dof, COUPLING_TYPE.INTERFACE_DOF)
            changed += 1
    return changed


def BDDCWithAMSCoarse(form, fes, mesh, *, edge_only=True,
                      cycles=BDDC_AMS_COARSE_CYCLES, coarse_shift=0.0, **flags):
    """Register BDDC before assembly and return it and the demotion count.

    The native coarse callback supports setup during assembly in TaskManager.
    """
    from ngsolve import Preconditioner
    from radia import sparsesolv_ngsolve  # Registers the coarse solver.

    changed = _edge_only_wirebasket(fes, mesh) if edge_only else 0
    pre = Preconditioner(form, "bddc", coarsetype="sparsesolv_ams",
                         coarseflags={"cycles": cycles, "eps": coarse_shift}, **flags)
    return pre, changed


def CheckBDDCAMSApplication(pre, rhs, free_dofs):
    """Require a finite positive response on a fixed free-DOF probe."""
    import numpy as np

    if not np.any(free_dofs):
        return
    probe = rhs.CreateVector()
    probe.FV().NumPy()[:] = free_dofs
    result = rhs.CreateVector()
    result.data = pre * probe
    values = result.FV().NumPy()
    inner_product = values[free_dofs].sum()
    if not np.all(np.isfinite(values)) or not np.isfinite(inner_product):
        raise RuntimeError("BDDC with AMS returned a non-finite probe response")
    if inner_product <= 0:
        raise RuntimeError("BDDC with AMS returned a non-positive probe inner product")
