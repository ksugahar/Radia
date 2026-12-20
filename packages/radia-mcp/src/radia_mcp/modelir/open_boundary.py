"""Open boundaries, including the spherical shell transformation of Henrotte et al. (1999)."""
from dataclasses import dataclass
from math import dist, isfinite


@dataclass(frozen=True)
class OpenBoundary:
    method: str
    center: tuple[float, float, float]
    inner_radius: float
    outer_radius: float | None = None
    air_region: str | None = None
    shell_region: str | None = None
    outer_boundary: str | None = None

    def __post_init__(self):
        object.__setattr__(self, "center", tuple(self.center))
        if self.method not in {"kelvin", "shell_transform"}:
            raise ValueError("Unknown open boundary method")
        if len(self.center) != 3 or not all(map(isfinite, self.center)):
            raise ValueError("Open boundary center must have three finite coordinates")
        if not isfinite(self.inner_radius) or self.inner_radius <= 0:
            raise ValueError("Open boundary inner radius must be finite and positive")
        if self.outer_radius is not None and (
            not isfinite(self.outer_radius) or self.outer_radius <= self.inner_radius
        ):
            raise ValueError("Open boundary outer radius must exceed its inner radius")
        if self.method == "shell_transform" and self.outer_radius is None:
            raise ValueError("Spherical shell transformation requires an outer radius")
        if self.air_region is not None and self.air_region == self.shell_region:
            raise ValueError("Open boundary air and shell regions must be distinct")

    def validate_enclosure(self, non_air_points):
        """Check non-air geometry samples, expressed in metres like the radii."""
        for point in non_air_points:
            distance = dist(point, self.center)
            if not isfinite(distance) or distance >= self.inner_radius:
                raise ValueError("The inner sphere must strictly enclose all non-air points")
