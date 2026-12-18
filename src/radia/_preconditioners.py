"""Internal NGSolve registration for Radia's HYPRE-free AMG.

Importing radia registers ``radia_amg`` in each Python process. This is not
NGSolve's ``h1amg`` or the external ``hypre`` backend. HCurl AMS needs a
discrete gradient, coordinates and (for complex problems) a real auxiliary
matrix; use the factories in ``radia.ams`` for that contract.
"""

from ngsolve.comp import RegisterPreconditioner


def _make_radia_amg(mat, freedofs, flags):
    # Load on use: registration must not depend on an earlier manual import
    # of this native module, and a broken native install must fail explicitly.
    from .ams import AMGPreconditioner

    options = flags.ToDict()
    parameters = {
        name: options[name]
        for name in ("theta", "max_levels", "min_coarse", "num_smooth", "print_level")
        if name in options
    }
    for name in ("max_levels", "min_coarse", "num_smooth", "print_level"):
        if name in parameters:
            value = parameters[name]
            if int(value) != value:
                raise ValueError(f"radia_amg {name} must be an integer")
            parameters[name] = int(value)
    return AMGPreconditioner(mat, freedofs=freedofs, **parameters)


# Python imports are process-local and cached: this runs once per process,
# including fresh sessions after a wheel installation or editable relocation.
# Do not alias 'hypre': its external backend has different semantics.
RegisterPreconditioner("radia_amg", _make_radia_amg)
