"""Experimental solver for complex HCurl eddy-current forms."""

from ngsolve import BaseVector, BilinearForm

class HDDM:
    def __init__(
        self,
        Form: BilinearForm,
        Tolerance: float = 1e-8,
        EdgesPerSubdomain: int = 1000,
    ) -> None: ...
    def Solve(self, rhs: BaseVector, /) -> BaseVector: ...
    @property
    def Report(self) -> dict[str, object]: ...
    @property
    def Iterations(self) -> int: ...
    @property
    def TrueResidual(self) -> float | None: ...
    @property
    def SourceDivergence(self) -> float | None: ...
