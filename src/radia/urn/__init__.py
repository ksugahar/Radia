"""Universal Relaxation Network public API."""

try:
    from .universal_relaxation_network import (
        URNConfig,
        UniversalRelaxationNetwork,
        GenerateSimulationProgramWithIntegratedCircuitEmphasisNetlist,
        TrainURN,
    )
    from .reduction import reduce_y_admittance_urn, redundant_y_bases
    from .y_admittance_urn import (
        StackedYURN,
        YAdmittanceURN,
        YAdmittanceURNActiveBasis,
        YAdmittanceURNConfig,
        ActiveBasisRefitConfiguration,
        RefitActiveAdmittanceBases,
        s_domain_rmse,
        TrainStackedAdmittanceURN,
        TrainAdmittanceURN,
    )
except ModuleNotFoundError as exc:
    if exc.name == "torch":
        raise ModuleNotFoundError(
            "radia.urn requires PyTorch. Install it with `pip install radia[urn]`."
        ) from exc
    raise

__all__ = [
    "URNConfig",
    "StackedYURN",
    "UniversalRelaxationNetwork",
    "YAdmittanceURN",
    "YAdmittanceURNActiveBasis",
    "YAdmittanceURNConfig",
    "ActiveBasisRefitConfiguration",
    "GenerateSimulationProgramWithIntegratedCircuitEmphasisNetlist",
    "RefitActiveAdmittanceBases",
    "reduce_y_admittance_urn",
    "redundant_y_bases",
    "s_domain_rmse",
    "TrainStackedAdmittanceURN",
    "TrainURN",
    "TrainAdmittanceURN",
]
