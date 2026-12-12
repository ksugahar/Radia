"""Universal Relaxation Network public API."""

try:
    from .universal_relaxation_network import (
        URNConfig,
        UniversalRelaxationNetwork,
        GenerateSimulationProgramWithIntegratedCircuitEmphasisNetlist,
        TrainURN,
    )
    from .reduction import ReduceAdmittanceURN, RedundantAdmittanceBases
    from .y_admittance_urn import (
        StackedYURN,
        YAdmittanceURN,
        YAdmittanceURNActiveBasis,
        YAdmittanceURNConfig,
        ActiveBasisRefitConfiguration,
        RefitActiveAdmittanceBases,
        ScatteringParameterRootMeanSquareError,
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
    "ReduceAdmittanceURN",
    "RedundantAdmittanceBases",
    "ScatteringParameterRootMeanSquareError",
    "TrainStackedAdmittanceURN",
    "TrainURN",
    "TrainAdmittanceURN",
]
