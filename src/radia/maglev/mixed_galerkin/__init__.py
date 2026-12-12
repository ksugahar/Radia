"""Foster + SIBC models and polarizability helpers.

``mixed_galerkin`` and ``BoxMixedGalerkin`` are legacy compatibility names,
not a claim that the scalar enriched-space model is a mixed FE formulation.
The production bulk uses Foster eigenmodes, not a Krylov basis.
"""

from .alpha import (
    BulkFosterViaEigen,
    BulkFosterMatrixViaEigen,
    WedgeFunction,
    ComputePolyhedralLeadingCoefficient,
    ComputeTotalLeadingSIBCCoefficient,
    ComputeMixedAdmittance,
    ComputePolarizabilityFromAdmittance,
    SurfaceMomentMatrix,
    ComputeLeadingSIBCCoefficientMatrix,
    ComputeMixedAdmittanceMatrix,
    ComputePolarizabilityMatrixFromAdmittance,
    MeasureTotalArea,
    MeasureTotalAreaAndEdges,
)
from .cad_edges import (
    ComputerAidedDesignTopologyEdges,
    ComputerAidedDesignTopologyFaces,
    ComputerAidedDesignTopologyTotalArea,
    ComputeComputerAidedDesignTopologyLeadingCoefficient,
    EdgeMomentMatrix,
)
from .vector_bulk import BulkFosterVectorViaEigen
from .schur import BoxMixedGalerkin, BoxLayerOneDimensional, GradedAxisRule
from .rom_fit import (
    FosterROM,
    PassiveFosterFit,
    DiagonalTensorStateSpace,
)
from .references import (
    ComputeCylinderSIBCCoefficient,
    ComputeSphereSIBCCoefficient,
    ComputeCylinderDirectCurrentConductance,
    ComputeSphereDirectCurrentAdmittance,
    ReferenceCylinderAdmittance,
    ComputeSphereAdmittance,
)

__all__ = [
    "BulkFosterViaEigen",
    "BulkFosterMatrixViaEigen",
    "WedgeFunction",
    "ComputePolyhedralLeadingCoefficient",
    "ComputeTotalLeadingSIBCCoefficient",
    "ComputeMixedAdmittance",
    "ComputePolarizabilityFromAdmittance",
    "SurfaceMomentMatrix",
    "ComputeLeadingSIBCCoefficientMatrix",
    "ComputeMixedAdmittanceMatrix",
    "ComputePolarizabilityMatrixFromAdmittance",
    "MeasureTotalArea",
    "MeasureTotalAreaAndEdges",
    "ComputerAidedDesignTopologyEdges",
    "ComputerAidedDesignTopologyFaces",
    "ComputerAidedDesignTopologyTotalArea",
    "ComputeComputerAidedDesignTopologyLeadingCoefficient",
    "EdgeMomentMatrix",
    "BulkFosterVectorViaEigen",
    "BoxMixedGalerkin",
    "BoxLayerOneDimensional",
    "GradedAxisRule",
    "FosterROM",
    "PassiveFosterFit",
    "DiagonalTensorStateSpace",
    "ComputeCylinderSIBCCoefficient",
    "ComputeSphereSIBCCoefficient",
    "ComputeCylinderDirectCurrentConductance",
    "ComputeSphereDirectCurrentAdmittance",
    "ReferenceCylinderAdmittance",
    "ComputeSphereAdmittance",
]
