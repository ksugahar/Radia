"""Neutral intermediate representation (IR) for CAE-tool <-> NGSolve conversion.

CAE-solver <-> IR <-> NGSolve. The IR is solver-agnostic: each side maps only
to/from this hub, avoiding brittle N x M direct pairings. v1 scope =
low-frequency magnetics (magnetostatic A-formulation, B = curl A), which
covers the lab-core TEAM problems (6 linear / 13 nonlinear / 20 force).

Design notes
------------
* The IR carries *physics intent*, not solver syntax: a domain has a
  material (linear mu_r / nonlinear B-H / permanent magnet), a source is a
  coil (N, I) or a current density, a boundary condition is named by its
  physical meaning (magnetic insulation, PMC, symmetry, infinity).
* ``mesh.symmetry_fraction`` is first-class on purpose: the single biggest
  symmetry trip-wire is that a
  1/8 model needs the post-processed force/flux scaled by 8. Translators must
  carry this explicitly so the two solver sides agree.
* ``provenance`` records where the IR came from (round-trip auditing).
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field, asdict
from typing import Any, Optional

from .core_loss import CoreLossTable

IR_VERSION = "1.2.0"

# Formulations the IR models.  v1 was magnetostatics only; v2 adds the
# standard multiphysics couplings (validated in radia-ngsolve by the
# engineering campaign): electric currents, heat transfer,
# electrostatics, solid mechanics, and their pairwise couplings.
FORMULATIONS = (
    "piezoelectricity",                           # coupled elastic and electric fields
    "magnetostatic_A",      # B = curl A magnetics (HCurl / planar A_z)
    "magnetodynamic_A",     # eddy-current diffusion lap(A) = j*omega*mu0*sigma*A (frequency domain)
    "electric_currents",    # -div(sigma grad V) = 0  (DC conduction)
    "electrostatic",        # -div(eps grad V) = rho
    "heat_transfer",        # -div(k grad T) = q
    "solid_mechanics",      # linear elasticity, div(stress) + f = 0
    "electro_thermal",      # electric currents -> Joule -> heat (one/two-way)
    "thermo_mechanical",    # heat -> thermal expansion -> stress
    "electro_mechanical",   # electrostatic/Maxwell pressure -> deflection (MEMS)
    "magneto_mechanical",   # Lorentz/Maxwell body force -> deflection
    "electromagnetic_waves",# wave eigenmodes: transverse Helmholtz -nabla_t^2 psi = k_c^2 psi (cutoff)
    "magnetic_scalar",      # current-free magnetics (mfnc): -div(mu grad phi_m)=0, H=-grad phi_m
)

# Boundary-condition vocabulary (physical meaning, solver-agnostic).
BC_KINDS = (
    "unspecified",                # identified support with no qualified condition kind
    # --- magnetics ---
    "magnetic_insulation",        # n x A = 0  (NGSolve Dirichlet on A_t)
    "perfect_magnetic_conductor", # n x (H - H0) = 0 with applied H0 in stationary/frequency studies
    "perfect_electric_conductor", # n x E = 0  (waveguide TE=Neumann/TM=Dirichlet)
    "symmetry_normalB0",          # B.n = 0 symmetry plane
    "symmetry_tangentialH0",      # H x n = 0 symmetry plane
    "infinity",                   # far-field decay (infinite element / NGSolve Kelvin)
    "continuity",                 # interior interface
    # --- magnetic scalar potential (current-free, mfnc): value = magnetomotive potential [A] ---
    "magnetic_scalar_potential",  # phi_m = value (Magnetic Scalar Potential / MMF terminal)
    "magnetic_scalar_zero",       # phi_m = 0   (scalar-potential reference)
    # --- electric (currents / electrostatics): BoundaryCondition.value = volts ---
    "electric_potential",         # V = value  (Electric Potential / Terminal)
    "ground",                     # V = 0      (Ground)
    "floating_conductor",        # one unknown equipotential on a face set, zero net charge
    "terminal_current",           # one unknown equipotential; value is total current entering the field [A]
    "electric_insulation",        # n.J = 0 / n.D = 0 (natural)
    # --- thermal: value = temperature [K] or flux [W/m^2] ---
    "fixed_temperature",          # T = value  (Temperature)
    "thermal_insulation",         # n.q = 0    (natural / adiabatic)
    "heat_flux",                  # n.q = value
    "convection",                 # n.q = h(T - value)
    "surface_radiation",          # n.q = eps sigma_SB (T^4 - Ta^4), black ambient
    # --- structural: value unused / scalar pressure ---
    "fixed_displacement",         # u = 0  (Fixed Constraint)
    "roller",                     # u.n = 0 (Roller / symmetry)
    "applied_traction",           # t = value (pressure/traction)
    "free",                       # natural (do nothing)
)
MATERIAL_KINDS = ("air", "linear", "nonlinear_BH", "permanent_magnet")
SOURCE_KINDS = ("coil", "current_density", "heat_source", "body_force")
OUTPUT_KINDS = (
    "B_at_point", "flux", "force_maxwell", "energy", "torque",         # magnetics
    "temperature", "potential", "displacement", "stress",             # MP fields
    "capacitance", "resistance", "heat_rate", "inductance",           # lumped
    "permeance", "reluctance", "back_emf", "iron_loss",                                        # magnetic-circuit lumped (P'=2W/F^2)
)

# Coupling vocabulary -- the load one physics imposes on another.
COUPLING_KINDS = (
    "joule_heating",                # q = sigma|grad V|^2 (electric currents -> heat)
    "electromagnetic_heating",      # q = |J|^2/sigma from eddy/induction -> heat
    "resistive_feedback_sigma_of_T",# sigma(T) = sigma0/(1+alpha T): heat -> conduction (2-way)
    "thermal_expansion",            # eps_thermal = alpha (T - Tref): heat -> stress
    "lorentz_force",                # f = J x B (magnetics -> structural)
    "electrostatic_force",          # Maxwell pressure 1/2 eps0 E^2 (electrostatic -> structural)
)


from .open_boundary import OpenBoundary


@dataclass
class PropertyTable:
    """Tabulated constitutive data with SI axes and explicit interpolation."""

    independent_quantity: str
    dependent_quantity: str
    samples: list[list[float]]
    interpolation: Optional[str] = None
    extrapolation: Optional[str] = None


@dataclass
class LinearizedResistivity:
    reference_resistivity: float
    temperature_coefficient: float
    reference_temperature: float


@dataclass
class CoordinateSystem:
    origin: list[float]
    x_axis: list[float]
    y_axis: list[float]

    def __post_init__(self):
        from .materials import valid_material_axes

        if len(self.origin) != 3 or not valid_material_axes(self.x_axis, self.y_axis):
            raise ValueError("Expected a 3D origin and two orthonormal axes")


@dataclass
class MaterialOverride:
    field: str
    property: str
    value: float | list[list[float]]
    unit: str
    regions: Optional[list[str]] = None


@dataclass
class Material:
    name: str
    domain: str                                  # geometry region this applies to
    kind: str = "air"                            # see MATERIAL_KINDS
    mu_r: float = 1.0                            # linear relative permeability
    bh_curve: Optional[str] = None               # name/ref of a B-H table (nonlinear iron)
    conductivity: float = 0.0                    # electrical sigma [S/m] (0 = non-conducting)
    br: float = 0.0                              # PM remanence [T]
    magnetization_dir: Optional[list[float]] = None  # PM easy axis (unit vector)
    # --- multiphysics properties (optional; default 0 = inactive) ---
    eps_r: float = 1.0                           # relative permittivity (electrostatics)
    k_thermal: float = 0.0                       # thermal conductivity [W/m/K]
    density: float = 0.0                         # [kg/m^3]
    cp: float = 0.0                              # specific heat [J/kg/K]
    youngs_E: float = 0.0                        # Young's modulus [Pa]
    poisson_nu: float = 0.0                      # Poisson ratio
    cte_alpha: float = 0.0                       # thermal-expansion coeff [1/K]
    sigma_alpha: float = 0.0                     # temp-coeff of resistivity: sigma(T)=conductivity/(1+sigma_alpha*T)

    property_tables: list[PropertyTable] = field(default_factory=list)
    resistivity: Optional[float] = None
    recoil_relative_permeability: Optional[float] = None
    linearized_resistivity: Optional[LinearizedResistivity] = None
    dynamic_viscosity: Optional[float] = None
    sound_speed: Optional[float] = None
    loss_factor: Optional[float] = None
    damping: Optional[float] = None  # Legacy unqualified value.
    mass_proportional_damping: Optional[float] = None  # s^-1
    stiffness_proportional_damping: Optional[float] = None  # s
    core_loss_table: Optional[CoreLossTable] = None

    def __post_init__(self):
        if self.resistivity is not None and self.conductivity != 0:
            raise ValueError("A material may specify conductivity or resistivity")


@dataclass
class Source:
    name: str
    kind: str                                    # see SOURCE_KINDS
    domain: str
    n_turns: float = 1.0
    current: float = 0.0                         # per-turn current [A] (total NI = n_turns*current)
    j_density: Optional[list[float]] = None      # [Jx,Jy,Jz] A/m^2 for current_density
    direction: Optional[list[float]] = None      # coil winding direction (unit vector)
    magnitude: float = 0.0                        # scalar load: heat_source [W/m^3] / body_force comp
    geometry: dict[str, Any] = field(default_factory=dict)  # Coil path or geometry reference.
    phase_rad: Optional[float] = None
    time_multiplier: Optional[PropertyTable] = None
    amplitude_envelope: Optional[PropertyTable] = None


@dataclass
class BoundaryCondition:
    boundary: str
    kind: str                                    # see BC_KINDS
    value: Optional[float] = None                # V [V] / T [K] / flux / pressure -- per kind
    time_multiplier: Optional[PropertyTable] = None
    convection_coefficient: Optional[float] = None  # W/(m² K)
    spatial_samples: list[list[float]] = field(default_factory=list)  # coordinates followed by value
    surface_emissivity: Optional[float] = None
    radiation_ambient_temperature: Optional[float] = None

    def __post_init__(self):
        self.validate_electric_boundary()

    def validate_electric_boundary(self) -> None:
        """Validate the scalar input for the electrical boundary record."""
        if self.kind == "floating_conductor" and self.value is not None:
            raise ValueError("floating_conductor forbids value")
        if self.kind == "terminal_current":
            from .._shared.numbers import real_number

            real_number(self.value, "terminal_current value")

    def validate_surface_radiation(self) -> None:
        """Check fields reserved for the scalar surface radiation law."""
        from .thermal_laws import validate_surface_radiation_parameters

        if self.kind != "surface_radiation":
            if self.surface_emissivity is not None or self.radiation_ambient_temperature is not None:
                raise ValueError("surface_emissivity and radiation_ambient_temperature require surface_radiation")
            return
        if (self.value is not None or self.convection_coefficient is not None
                or self.time_multiplier is not None or self.spatial_samples):
            raise ValueError("surface_radiation forbids value, convection_coefficient, time_multiplier and spatial_samples")
        validate_surface_radiation_parameters(self.surface_emissivity, self.radiation_ambient_temperature)


@dataclass
class Coupling:
    """A load one physics imposes on another (the multiphysics glue)."""
    kind: str                                    # see COUPLING_KINDS
    source: str                                  # physics producing the load (e.g. "electric_currents")
    target: str                                  # physics receiving it (e.g. "heat_transfer")
    note: str = ""                               # transfer expression, e.g. "q = sigma|grad V|^2"

    quantity: Optional[str] = None
    direction: Optional[str] = None          # one_way or two_way
    temporal_mode: Optional[str] = None      # stationary or transient


@dataclass
class Output:
    name: str
    kind: str                                    # see OUTPUT_KINDS
    target: Optional[str] = None                 # body / boundary / point identifier
    point: Optional[list[float]] = None          # [x,y,z] for B_at_point
    torque_method: Optional[str] = None
    points: list[list[float]] = field(default_factory=list)


@dataclass
class Study:
    kind: str = "stationary"                     # "stationary" | "frequency" | "eigenfrequency" | "transient"
    frequency: float = 0.0
    nonlinear: bool = False

    time_samples_s: list[float] = field(default_factory=list)
    mechanical_constant_temperature: Optional[bool] = None
    default_temperature: Optional[float] = None
    initial_temperatures: dict[str, float] = field(default_factory=dict)  # Region temperatures in K.

    phasor_amplitude: Optional[str] = None


@dataclass
class SettingObservation:
    """An explicitly observed setting, with its entity and representation."""
    scope: str
    subject: str
    quantity: str
    value: Any
    representation: str
    source: str


@dataclass
class CellBlock:
    # Cells of one topology and region, using zero-based point indices.

    topology: str
    region: str
    connectivity: list[list[int]]

    def __post_init__(self):
        widths = {"triangle": 3, "quadrilateral": 4, "tetrahedron": 4, "prism": 6, "hexahedron": 8}
        if self.topology not in widths or any(len(cell) != widths[self.topology] for cell in self.connectivity):
            raise ValueError(f"Invalid connectivity for {self.topology}")


@dataclass
class Mesh:
    element_order: int = 1
    max_size: Optional[float] = None
    symmetry_fraction: float = 1.0               # 0.125 = 1/8 model -> scale outputs by 8 (lab tip)
    fluid_middle_nodes: Optional[bool] = None  # Mesher option for fluid domains.
    points: list[list[float]] = field(default_factory=list)
    cell_blocks: list[CellBlock] = field(default_factory=list)
    boundary_facets: dict[str, list[list[int]]] = field(default_factory=dict)
    thickness: Optional[float] = None  # In ModelIR.length_unit.


@dataclass
class Winding:
    """Machine connection referencing core coil sources."""

    name: str
    phase: str
    sources: list[str] = field(default_factory=list)
    circuit_terminals: list[str] = field(default_factory=list)


@dataclass
class CircuitBranch:
    name: str
    kind: str
    positive_node: str
    negative_node: str
    region: Optional[str] = None
    source: Optional[str] = None
    resistance_ohm: Optional[float] = None
    inductance_h: Optional[float] = None
    voltage: Optional[PropertyTable] = None


@dataclass
class PolyphaseCurrent:
    """Prescribed balanced sinusoidal currents on ordered phase nodes."""

    name: str
    nodes: list[str]
    amplitude_a: float
    frequency_hz: float
    first_phase_rad: float


@dataclass
class MotorProfile:
    """Machine interpretation of named core objects and outputs."""

    rotating_regions: list[str] = field(default_factory=list)
    rotation_axis: Optional[list[float]] = None
    speed_rad_s: Optional[float] = None
    air_gap_regions: list[str] = field(default_factory=list)
    sliding_boundaries: list[str] = field(default_factory=list)
    pole_count: Optional[int] = None
    slot_count: Optional[int] = None
    sector_angle_rad: Optional[float] = None
    sector_periodicity: Optional[str] = None  # periodic or antiperiodic
    phase_connection: Optional[str] = None
    windings: list[Winding] = field(default_factory=list)
    skew_rad: Optional[float] = None
    output_names: list[str] = field(default_factory=list)
    sliding_coupling: Optional[str] = None
    gap_layer_count: Optional[int] = None
    gap_cut_fraction: Optional[float] = None
    gap_node_pitch_rad: Optional[float] = None
    inertia_kg_m2: Optional[float] = None
    load_torque: Optional[PropertyTable] = None
    coulomb_friction_nm: Optional[float] = None
    cage_end_ring_resistance_ohm: Optional[float] = None
    cage_end_ring_inductance_h: Optional[float] = None
    phase_count: Optional[int] = None
    Ld: Optional[float] = None  # H
    Lq: Optional[float] = None  # H
    lambda_pm: Optional[float] = None  # Wb


@dataclass
class BoundaryPhysics:
    support: str
    pressure_flow_interpolation: Optional[str] = None
    radiation_exchange: Optional[str] = None
    radiation_target: Optional[str] = None
    radiation_temperature_source: Optional[str] = None


@dataclass
class RegionPhysics:
    region: str
    pressure_flow_interpolation: str


@dataclass
class DesignProblem:
    """Winding surface, field targets and manufacturing inputs in SI units."""

    winding_surface: dict[str, Any]
    target_field: dict[str, Any]
    conductor_gap: float  # m
    jmax: float  # A/m for surface current density
    bend_radius: Optional[float] = None  # m
    leads: list[list[list[float]]] = field(default_factory=list)
    evaluation_points: list[list[float]] = field(default_factory=list)
    requested_outputs: list[str] = field(default_factory=list)


@dataclass
class AxisymmetricCircuitStudy:
    """Transient or harmonic field/circuit study on a meridional VOL domain."""

    domain: dict[str, Any]
    materials: dict[str, Any]
    circuit: dict[str, Any]


@dataclass
class ModelIR:
    name: str
    formulation: str = "magnetostatic_A"
    length_unit: str = "m"
    physics: list[str] = field(default_factory=list)         # active physics interfaces (multiphysics)
    geometry: dict[str, Any] = field(default_factory=dict)   # OCC/Netgen spec or source-native ref
    materials: list[Material] = field(default_factory=list)
    sources: list[Source] = field(default_factory=list)
    boundary_conditions: list[BoundaryCondition] = field(default_factory=list)
    couplings: list[Coupling] = field(default_factory=list)  # physics-to-physics loads (multiphysics)
    mesh: Mesh = field(default_factory=Mesh)
    study: Study = field(default_factory=Study)
    outputs: list[Output] = field(default_factory=list)
    provenance: dict[str, Any] = field(default_factory=dict)  # {source_tool, source_file, notes}

    motor: Optional[MotorProfile] = None
    circuit_branches: list[CircuitBranch] = field(default_factory=list)
    polyphase_currents: list[PolyphaseCurrent] = field(default_factory=list)
    settings: list[SettingObservation] = field(default_factory=list)
    boundary_physics: list[BoundaryPhysics] = field(default_factory=list)
    region_physics: list[RegionPhysics] = field(default_factory=list)
    coordinate_systems: dict[str, CoordinateSystem] = field(default_factory=dict)
    region_coordinate_systems: dict[str, str] = field(default_factory=dict)
    material_overrides: list[MaterialOverride] = field(default_factory=list)

    open_boundary: Optional[OpenBoundary] = None
    design_problem: Optional[DesignProblem] = None
    axisymmetric_circuit: Optional[AxisymmetricCircuitStudy] = None

    def to_dict(self) -> dict:
        record = asdict(self)
        for source in record["sources"]:
            for name in ("phase_rad", "time_multiplier", "amplitude_envelope"):
                if source[name] is None:
                    del source[name]
        for boundary in self.boundary_conditions:
            boundary.validate_electric_boundary()
        for boundary in record["boundary_conditions"]:
            for name in ("surface_emissivity", "radiation_ambient_temperature"):
                if boundary[name] is None:
                    del boundary[name]
        if record["study"]["phasor_amplitude"] is None:
            del record["study"]["phasor_amplitude"]
        return record

    def validate_source_time_tables(self) -> None:
        """Check source time laws against the record's study."""
        from .time_tables import validate_time_table

        for source in self.sources:
            if (source.kind not in ("coil", "current_density")
                    and (source.time_multiplier is not None or source.amplitude_envelope is not None)):
                raise ValueError("time_multiplier and amplitude_envelope scale the current of a coil or current_density source")
            if source.time_multiplier is not None:
                if source.amplitude_envelope is not None or source.phase_rad is not None:
                    raise ValueError("time_multiplier cannot be combined with amplitude_envelope or phase_rad")
                if self.study.kind != "transient":
                    raise ValueError("time_multiplier requires a transient study")
                validate_time_table(source.time_multiplier)
            if source.amplitude_envelope is not None:
                if self.study.kind != "frequency":
                    raise ValueError("amplitude_envelope requires a frequency study")
                validate_time_table(source.amplitude_envelope, nonnegative=True)

    def _validate_phasors(self, *, require_amplitude: bool) -> None:
        frequency = self.study.kind == "frequency"
        amplitude = self.study.phasor_amplitude
        if amplitude is not None and (not frequency or amplitude not in ("peak", "rms")):
            raise ValueError("phasor_amplitude must be peak or rms and requires a frequency study")
        for source in self.sources:
            phase = source.phase_rad
            if phase is not None and (
                not frequency or type(phase) not in (int, float) or not math.isfinite(phase)
            ):
                raise ValueError("phase_rad must be finite and requires a frequency study")
        if require_amplitude and frequency and amplitude is None and any(
            source.current != 0 or source.j_density is not None for source in self.sources
        ):
            raise ValueError("Current excitation in a frequency study requires phasor_amplitude")

    @staticmethod
    def from_dict(d: dict) -> "ModelIR":
        motor_data = d.get("motor")
        motor = None
        if motor_data is not None:
            motor = MotorProfile(**{
                **motor_data,
                "load_torque": PropertyTable(**motor_data["load_torque"])
                if motor_data.get("load_torque") is not None else None,
                "windings": [Winding(**winding) for winding in motor_data.get("windings", [])],
            })
        return ModelIR(
            name=d["name"],
            open_boundary=OpenBoundary(**d["open_boundary"]) if d.get("open_boundary") else None,
            design_problem=DesignProblem(**d["design_problem"]) if d.get("design_problem") else None,
            axisymmetric_circuit=AxisymmetricCircuitStudy(**d["axisymmetric_circuit"])
            if d.get("axisymmetric_circuit") is not None else None,
            formulation=d.get("formulation", "magnetostatic_A"),
            length_unit=d.get("length_unit", "m"),
            physics=d.get("physics", []),
            geometry=d.get("geometry", {}),
            materials=[
                Material(**{
                    **material,
                    "core_loss_table": (CoreLossTable(**material["core_loss_table"])
                                        if material.get("core_loss_table") is not None else None),
                    "property_tables": [PropertyTable(**table) for table in material.get("property_tables", [])],
                    "linearized_resistivity": LinearizedResistivity(**material["linearized_resistivity"])
                    if material.get("linearized_resistivity") is not None else None,
                })
                for material in d.get("materials", [])
            ],
            sources=[
                Source(**{**source, **{
                    name: PropertyTable(**source[name])
                    for name in ("time_multiplier", "amplitude_envelope")
                    if source.get(name) is not None
                }})
                for source in d.get("sources", [])
            ],
            boundary_conditions=[
                BoundaryCondition(**{**record, "time_multiplier": PropertyTable(**record["time_multiplier"])
                                     if record.get("time_multiplier") is not None else None})
                for record in d.get("boundary_conditions", [])
            ],
            couplings=[Coupling(**c) for c in d.get("couplings", [])],
            mesh=Mesh(**{**d["mesh"], "cell_blocks": [CellBlock(**block)
                       for block in d["mesh"].get("cell_blocks", [])]}) if d.get("mesh") else Mesh(),
            study=Study(**d["study"]) if d.get("study") else Study(),
            outputs=[Output(**o) for o in d.get("outputs", [])],
            provenance=d.get("provenance", {}),
            motor=motor,
            polyphase_currents=[PolyphaseCurrent(**drive) for drive in d.get("polyphase_currents", [])],
            circuit_branches=[
                CircuitBranch(**{**branch, "voltage": PropertyTable(**branch["voltage"])
                                 if branch.get("voltage") is not None else None})
                for branch in d.get("circuit_branches", [])
            ],
            settings=[SettingObservation(**item) for item in d.get('settings', [])],
            boundary_physics=[BoundaryPhysics(**item) for item in d.get("boundary_physics", [])],
            region_physics=[RegionPhysics(**item) for item in d.get("region_physics", [])],
            coordinate_systems={name: CoordinateSystem(**item)
                                for name, item in d.get("coordinate_systems", {}).items()},
            region_coordinate_systems=d.get("region_coordinate_systems", {}),
            material_overrides=[MaterialOverride(**item) for item in d.get("material_overrides", [])],
        )
