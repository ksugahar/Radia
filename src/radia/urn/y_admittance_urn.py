"""Y-domain Universal Relaxation Network variant.

This module implements the admittance-domain formulation used in the
SA/RM-2026 URN manuscript draft: physical basis functions are summed in
admittance space, fitted through S-domain or log-component loss, and pruned by
output ablation. The current research route starts from 34 bases and reduces
against caller-supplied measurement uncertainty. The older 22-basis and
``UniversalRelaxationNetwork`` APIs remain available for compatibility.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

import numpy as np
import torch
from torch import nn, optim


_EPS = 1.0e-30


@dataclass
class YAdmittanceURNConfig:
    """Configuration for the SA/RM-2026 Y-base URN.

    The defaults reproduce the 22-basis dictionary described in the research
    meeting draft:

    Debye 5, magnetic Debye 5, Cole-Cole 3, magnetic Cole-Cole 3,
    inductive CPE 2, capacitive CPE 2, and series-RLC resonance 2.
    """

    n_debye: int = 5
    n_magnetic_debye: int = 5
    n_cole_cole: int = 3
    n_magnetic_cole_cole: int = 3
    n_inductive_cpe: int = 2
    n_capacitive_cpe: int = 2
    n_series_rlc: int = 2
    # Anti-resonance extensions (0 by default = the paper 22-basis dictionary).
    # parallel_rlc: R||L||C, Y*R = 1 + jQ(x - 1/x)  (damped anti-resonance)
    # coil_antiresonance: C||(R+L), Y*R = jx/Q + 1/(1+jQx)  (self-resonant coil)
    n_parallel_rlc: int = 0
    n_coil_antiresonance: int = 0
    # Ideal reactances (parameter-free; the gate carries the scale).  The CPE
    # exponents are bounded at beta_max < 1, so a pure jwL / 1/(jwC) branch is
    # otherwise unreachable.  Lossless: Re(Y) = 0 (marginally passive).
    n_ideal_inductor: int = 0
    n_ideal_capacitor: int = 0

    # Training loss. "s_domain" is the manuscript scattering-residual loss.
    # "log_components" fits log(Re Z) and arcsinh(Im Z / x0) independently:
    # both components are matched in RELATIVE terms over their full dynamic
    # range (the S loss is nearly blind to Re Z wherever |Z| is reactance
    # dominated).  Re Z is positive for passive data and models, so its log
    # is direct; Im Z changes sign, so the sign-preserving arcsinh (symlog)
    # is used.  x0 = floor = median|Z| * log_loss_floor_relative.
    loss_mode: str = "s_domain"
    log_loss_floor_relative: float = 1.0e-3

    # Analytic strict-passivity floor: a constant conductance
    # ``G_min = y_ref * conductance_floor`` added to the admittance sum.
    # Every basis is a positive-real function (Re B(s) >= 0 on Re s >= 0) and
    # the gates are nonnegative, so with a positive floor
    #     Re Y(s) >= G_min > 0   on Re s >= 0.
    # Y then has no zeros in the closed right half plane, hence Z = 1/Y has no
    # unstable or j-axis poles anywhere -- an analytic guarantee strictly
    # stronger than any sampled dense-grid audit.  0 keeps the legacy model.
    conductance_floor: float = 0.0

    sparsity_weight: float = 1.0e-4
    lr: float = 1.0e-3
    n_epochs: int = 5000
    n_restarts: int = 1
    seed: int = 7

    huber_delta: float = 1.0e-2
    active_threshold: float = 1.0e-3
    gate_init: float = 0.05
    alpha_min: float = 0.001
    alpha_max: float = 0.95
    beta_min: float = 0.1
    beta_max: float = 0.95
    q_min: float = 0.05
    q_max: float = 20.0
    tau_min: float | None = None
    tau_max: float | None = None
    omega_ref: float | None = None
    z0: float | None = None
    y_ref: float | None = None

    @property
    def total_basis_functions(self) -> int:
        return (
            self.n_debye
            + self.n_magnetic_debye
            + self.n_cole_cole
            + self.n_magnetic_cole_cole
            + self.n_inductive_cpe
            + self.n_capacitive_cpe
            + self.n_series_rlc
            + self.n_parallel_rlc
            + self.n_coil_antiresonance
            + self.n_ideal_inductor
            + self.n_ideal_capacitor
        )

    @classmethod
    def Research34Basis(cls, **overrides: Any) -> "YAdmittanceURNConfig":
        """Single-layer expanded dictionary; basis count is not mechanism count."""
        values = dict(n_series_rlc=6, n_parallel_rlc=4, n_coil_antiresonance=4,
                      loss_mode="log_components", conductance_floor=1e-6,
                      sparsity_weight=1e-6, n_epochs=16_000, n_restarts=3,
                      seed=77)
        values.update(overrides)
        return cls.Paper22Basis(**values)

    @classmethod
    def Paper22Basis(cls, **overrides: Any) -> "YAdmittanceURNConfig":
        """Return the research-meeting 22-basis attention-free configuration."""

        values = {
            "sparsity_weight": 1.0e-4,
            "lr": 5.0e-3,
            "n_epochs": 50_000,
            "n_restarts": 1,
            "gate_init": 1.0,
            "active_threshold": 1.0e-3,
        }
        values.update(overrides)
        return cls(**values)


@dataclass(frozen=True)
class YAdmittanceURNActiveBasis:
    """Output-ablation summary for one active Y-base URN basis."""

    basis_index: int
    basis_type: str
    local_index: int
    importance: float
    gate: float
    parameters: dict[str, float] = field(default_factory=dict)


def _as_1d_float64(values: np.ndarray | list[float], name: str) -> np.ndarray:
    arr = np.asarray(values, dtype=np.float64).reshape(-1)
    if arr.size == 0:
        raise ValueError(f"{name} must not be empty")
    if not np.all(np.isfinite(arr)):
        raise ValueError(f"{name} contains non-finite values")
    return arr


def _as_1d_complex128(values: np.ndarray | list[complex], name: str) -> np.ndarray:
    arr = np.asarray(values, dtype=np.complex128).reshape(-1)
    if arr.size == 0:
        raise ValueError(f"{name} must not be empty")
    if not np.all(np.isfinite(arr.real)) or not np.all(np.isfinite(arr.imag)):
        raise ValueError(f"{name} contains non-finite values")
    return arr


def _inv_sigmoid(x: np.ndarray | float) -> np.ndarray:
    x_arr = np.asarray(x, dtype=np.float64)
    x_arr = np.clip(x_arr, 1.0e-6, 1.0 - 1.0e-6)
    return np.log(x_arr / (1.0 - x_arr))


def _bounded_from_raw(raw: torch.Tensor, lo: float, hi: float) -> torch.Tensor:
    return lo + (hi - lo) * torch.sigmoid(raw)


def _positive_range_from_raw(raw: torch.Tensor, lo: float, hi: float) -> torch.Tensor:
    log_lo = torch.as_tensor(np.log(lo), dtype=torch.float64, device=raw.device)
    log_hi = torch.as_tensor(np.log(hi), dtype=torch.float64, device=raw.device)
    return torch.exp(log_lo + (log_hi - log_lo) * torch.sigmoid(raw))


def _initial_raw_log_grid(n: int, lo: float, hi: float) -> torch.Tensor:
    if n <= 0:
        return torch.empty(0, dtype=torch.float64)
    if n == 1:
        fractions = np.array([0.5], dtype=np.float64)
    else:
        # Stay away from the exact bounds so optimization can move both ways.
        fractions = np.linspace(0.1, 0.9, n, dtype=np.float64)
    return torch.tensor(_inv_sigmoid(fractions), dtype=torch.float64)


def _initial_raw_constant(value: float, lo: float, hi: float, n: int) -> torch.Tensor:
    if n <= 0:
        return torch.empty(0, dtype=torch.float64)
    frac = (value - lo) / (hi - lo)
    return torch.full((n,), float(_inv_sigmoid(frac)), dtype=torch.float64)


def _raw_for_positive_value(value: float, lo: float, hi: float) -> float:
    value = float(np.clip(value, lo * (1.0 + 1.0e-9), hi * (1.0 - 1.0e-9)))
    frac = (np.log(value) - np.log(lo)) / (np.log(hi) - np.log(lo))
    return float(_inv_sigmoid(frac))


def _raw_for_bounded_value(value: float, lo: float, hi: float) -> float:
    frac = (float(value) - lo) / (hi - lo)
    return float(_inv_sigmoid(frac))


def _raw_for_gate(value: float) -> float:
    gate = max(float(value), 1.0e-9)
    if gate > 30.0:
        # log(expm1(g)) = g + log1p(-exp(-g)); the direct form overflows.
        return float(gate + np.log1p(-np.exp(-gate)))
    return float(np.log(np.expm1(gate)))


def ScatteringTransform(z: torch.Tensor, z0: float) -> torch.Tensor:
    """Map impedance to a bounded S-like response using a real reference z0."""

    z0_t = torch.as_tensor(float(z0), dtype=torch.float64, device=z.device)
    return (z - z0_t) / (z + z0_t + _EPS)


def ScatteringParameterRootMeanSquareError(
    z_fit: np.ndarray | list[complex],
    z_target: np.ndarray | list[complex],
    *,
    z0: float | None = None,
) -> float:
    """Return the S-domain RMSE used by the SA/RM-2026 URN manuscript."""

    fit = _as_1d_complex128(z_fit, "z_fit")
    target = _as_1d_complex128(z_target, "z_target")
    if fit.shape != target.shape:
        raise ValueError("z_fit and z_target must have the same length")
    z0_value = float(np.median(np.abs(target))) if z0 is None else float(z0)
    z0_value = max(z0_value, _EPS)
    s_fit = (fit - z0_value) / (fit + z0_value + _EPS)
    s_target = (target - z0_value) / (target + z0_value + _EPS)
    return float(np.sqrt(np.mean(np.abs(s_fit - s_target) ** 2)))


def LogComponentResidual(
    z_fit: torch.Tensor,
    z_target: torch.Tensor,
    floor: float,
) -> torch.Tensor:
    """Relative-scale residual of Re and Im fitted independently.

    Returns ``dlog(Re) + j * d(arcsinh(Im/floor))`` so the two per-component
    relative errors can be fed to :func:`ComputeComplexSmoothL1Norm` unchanged.
    """

    floor_t = torch.as_tensor(float(floor), dtype=torch.float64, device=z_fit.device)
    d_re = torch.log(z_fit.real.clamp_min(floor_t)) - torch.log(
        z_target.real.clamp_min(floor_t)
    )
    d_im = torch.arcsinh(z_fit.imag / floor_t) - torch.arcsinh(
        z_target.imag / floor_t
    )
    return d_re + 1j * d_im


def LogComponentRootMeanSquareError(
    z_fit: np.ndarray | list[complex],
    z_target: np.ndarray | list[complex],
    *,
    floor: float | None = None,
) -> float:
    """RMS of the independent log-Re / arcsinh-Im component errors."""

    fit = _as_1d_complex128(z_fit, "z_fit")
    target = _as_1d_complex128(z_target, "z_target")
    if fit.shape != target.shape:
        raise ValueError("z_fit and z_target must have the same length")
    floor_value = (
        float(np.median(np.abs(target))) * 1.0e-3 if floor is None else float(floor)
    )
    floor_value = max(floor_value, _EPS)
    d_re = np.log(np.maximum(fit.real, floor_value)) - np.log(
        np.maximum(target.real, floor_value)
    )
    d_im = np.arcsinh(fit.imag / floor_value) - np.arcsinh(target.imag / floor_value)
    return float(np.sqrt(np.mean(d_re**2 + d_im**2)))


def ComputeComplexSmoothL1Norm(
    residual: torch.Tensor,
    beta: float,
    weight: torch.Tensor | None = None,
) -> torch.Tensor:
    """Smooth-L1 loss on real and imaginary residual components.

    ``weight`` optionally supplies nonnegative per-sample weights; the result
    is then the weighted mean ``sum(w * l) / sum(w)``.
    """

    def one_part(x: torch.Tensor) -> torch.Tensor:
        ax = torch.abs(x)
        beta_t = torch.as_tensor(float(beta), dtype=torch.float64, device=x.device)
        return torch.where(ax < beta_t, 0.5 * ax * ax / beta_t, ax - 0.5 * beta_t)

    per_point = one_part(residual.real) + one_part(residual.imag)
    if weight is None:
        return torch.mean(per_point)
    w = weight.to(dtype=per_point.dtype, device=per_point.device)
    return torch.sum(w * per_point) / torch.sum(w).clamp_min(_EPS)


_BASIS_COUNT_FIELDS = {
    "debye": "n_debye",
    "magnetic_debye": "n_magnetic_debye",
    "cole_cole": "n_cole_cole",
    "magnetic_cole_cole": "n_magnetic_cole_cole",
    "inductive_cpe": "n_inductive_cpe",
    "capacitive_cpe": "n_capacitive_cpe",
    "series_rlc": "n_series_rlc",
    "parallel_rlc": "n_parallel_rlc",
    "coil_antiresonance": "n_coil_antiresonance",
    "ideal_inductor": "n_ideal_inductor",
    "ideal_capacitor": "n_ideal_capacitor",
}


def ActiveBasisRefitConfiguration(
    active_bases: list[YAdmittanceURNActiveBasis],
    base_config: YAdmittanceURNConfig | None = None,
    **overrides: Any,
) -> YAdmittanceURNConfig:
    """Build an attention-free config containing only selected active bases."""

    active = list(active_bases)
    if not active:
        raise ValueError("active_bases must not be empty")

    counts = dict.fromkeys(_BASIS_COUNT_FIELDS.values(), 0)
    for basis in active:
        if basis.basis_type not in _BASIS_COUNT_FIELDS:
            raise ValueError(f"unsupported active basis type: {basis.basis_type!r}")
        counts[_BASIS_COUNT_FIELDS[basis.basis_type]] += 1

    base = base_config or YAdmittanceURNConfig.Paper22Basis()
    values = {
        field_name: getattr(base, field_name)
        for field_name in YAdmittanceURNConfig.__dataclass_fields__
    }
    values.update(counts)
    values.update(
        {
            "sparsity_weight": 0.0,
            "gate_init": 1.0,
        }
    )
    values.update(overrides)
    return YAdmittanceURNConfig(**values)


class YAdmittanceURN(nn.Module):
    """Admittance-domain URN with nonnegative frequency-independent gates."""

    def __init__(
        self,
        freqs_hz: np.ndarray | list[float],
        config: YAdmittanceURNConfig | None = None,
        *,
        z_data: np.ndarray | list[complex] | None = None,
    ) -> None:
        super().__init__()
        self.config = config or YAdmittanceURNConfig()
        if self.config.total_basis_functions <= 0:
            raise ValueError("at least one basis function is required")

        freqs = _as_1d_float64(freqs_hz, "freqs_hz")
        if np.any(freqs <= 0.0):
            raise ValueError("all frequencies must be positive")

        self.freqs_hz = freqs
        self.omega = 2.0 * np.pi * freqs
        self.omega_min = float(np.min(self.omega))
        self.omega_max = float(np.max(self.omega))
        self.omega_ref = float(
            self.config.omega_ref or np.sqrt(self.omega_min * self.omega_max)
        )

        tau_min = self.config.tau_min or (0.1 / self.omega_max)
        tau_max = self.config.tau_max or (10.0 / self.omega_min)
        if tau_min <= 0.0 or tau_max <= tau_min:
            raise ValueError("tau_min/tau_max must be positive and ordered")
        self.tau_min = float(tau_min)
        self.tau_max = float(tau_max)

        if z_data is not None:
            z_arr = _as_1d_complex128(z_data, "z_data")
            if z_arr.shape != freqs.shape:
                raise ValueError("freqs_hz and z_data must have the same length")
            y_arr = 1.0 / z_arr
            if not np.all(np.isfinite(y_arr.real)) or not np.all(np.isfinite(y_arr.imag)):
                raise ValueError("z_data contains zero or singular impedance values")
            z0 = self.config.z0 or float(np.median(np.abs(z_arr)))
            y_ref = self.config.y_ref or float(np.mean(np.abs(y_arr)))
        else:
            z0 = self.config.z0 or 1.0
            y_ref = self.config.y_ref or 1.0
        self.z0 = float(max(z0, _EPS))
        self.y_ref = float(max(y_ref, _EPS))

        self.basis_labels = self._build_basis_labels()
        n_basis = len(self.basis_labels)
        self.gate_raw = nn.Parameter(
            torch.full(
                (n_basis,),
                _raw_for_gate(float(self.config.gate_init)),
                dtype=torch.float64,
            )
        )

        self._init_parameters()

        self.training_history: list[dict[str, float]] = []
        self.restart_summaries: list[dict[str, float]] = []

    def _build_basis_labels(self) -> list[tuple[str, int]]:
        labels: list[tuple[str, int]] = []
        for name, count in (
            ("debye", self.config.n_debye),
            ("magnetic_debye", self.config.n_magnetic_debye),
            ("cole_cole", self.config.n_cole_cole),
            ("magnetic_cole_cole", self.config.n_magnetic_cole_cole),
            ("inductive_cpe", self.config.n_inductive_cpe),
            ("capacitive_cpe", self.config.n_capacitive_cpe),
            ("series_rlc", self.config.n_series_rlc),
            ("parallel_rlc", self.config.n_parallel_rlc),
            ("coil_antiresonance", self.config.n_coil_antiresonance),
            ("ideal_inductor", self.config.n_ideal_inductor),
            ("ideal_capacitor", self.config.n_ideal_capacitor),
        ):
            labels.extend((name, i) for i in range(count))
        return labels

    def _init_parameters(self) -> None:
        c = self.config
        self.debye_tau_raw = nn.Parameter(_initial_raw_log_grid(c.n_debye, self.tau_min, self.tau_max))
        self.mag_debye_tau_raw = nn.Parameter(
            _initial_raw_log_grid(c.n_magnetic_debye, self.tau_min, self.tau_max)
        )
        self.cc_tau_raw = nn.Parameter(_initial_raw_log_grid(c.n_cole_cole, self.tau_min, self.tau_max))
        self.cc_alpha_raw = nn.Parameter(
            _initial_raw_constant(0.75, c.alpha_min, c.alpha_max, c.n_cole_cole)
        )
        self.mag_cc_tau_raw = nn.Parameter(
            _initial_raw_log_grid(c.n_magnetic_cole_cole, self.tau_min, self.tau_max)
        )
        self.mag_cc_alpha_raw = nn.Parameter(
            _initial_raw_constant(0.75, c.alpha_min, c.alpha_max, c.n_magnetic_cole_cole)
        )
        self.ind_cpe_beta_raw = nn.Parameter(
            _initial_raw_constant(0.9, c.beta_min, c.beta_max, c.n_inductive_cpe)
        )
        self.cap_cpe_beta_raw = nn.Parameter(
            _initial_raw_constant(0.9, c.beta_min, c.beta_max, c.n_capacitive_cpe)
        )
        self.rlc_omega0_raw = nn.Parameter(
            _initial_raw_log_grid(c.n_series_rlc, self.omega_min, self.omega_max)
        )
        self.rlc_q_raw = nn.Parameter(_initial_raw_constant(0.7, c.q_min, c.q_max, c.n_series_rlc))
        self.prlc_omega0_raw = nn.Parameter(
            _initial_raw_log_grid(c.n_parallel_rlc, self.omega_min, self.omega_max)
        )
        self.prlc_q_raw = nn.Parameter(
            _initial_raw_constant(0.7, c.q_min, c.q_max, c.n_parallel_rlc)
        )
        self.coil_omega0_raw = nn.Parameter(
            _initial_raw_log_grid(c.n_coil_antiresonance, self.omega_min, self.omega_max)
        )
        self.coil_q_raw = nn.Parameter(
            _initial_raw_constant(2.0, c.q_min, c.q_max, c.n_coil_antiresonance)
        )

    def _initialize_from_active_bases(
        self, active_bases: list[YAdmittanceURNActiveBasis]
    ) -> None:
        """Initialize this attention-free model from selected active bases."""

        active = list(active_bases)
        if len(active) != len(self.basis_labels):
            raise ValueError(
                "active_bases count must match this model's basis count; "
                f"got {len(active)} for {len(self.basis_labels)} bases"
            )

        by_type: dict[str, list[YAdmittanceURNActiveBasis]] = {
            name: [] for name in _BASIS_COUNT_FIELDS
        }
        for basis in active:
            if basis.basis_type not in by_type:
                raise ValueError(f"unsupported active basis type: {basis.basis_type!r}")
            by_type[basis.basis_type].append(basis)
        for basis_type, config_field in _BASIS_COUNT_FIELDS.items():
            expected = getattr(self.config, config_field)
            if len(by_type[basis_type]) != expected:
                raise ValueError(
                    f"{basis_type!r} active basis count {len(by_type[basis_type])} "
                    f"does not match config count {expected}"
                )

        def require(basis: YAdmittanceURNActiveBasis, key: str) -> float:
            if key not in basis.parameters:
                raise ValueError(f"{basis.basis_type} active basis is missing parameter {key!r}")
            return float(basis.parameters[key])

        def tau_raw(items: list[YAdmittanceURNActiveBasis]) -> torch.Tensor:
            return torch.tensor(
                [
                    _raw_for_positive_value(require(item, "tau"), self.tau_min, self.tau_max)
                    for item in items
                ],
                dtype=torch.float64,
            )

        def bounded_raw(
            items: list[YAdmittanceURNActiveBasis], key: str, lo: float, hi: float
        ) -> torch.Tensor:
            return torch.tensor(
                [_raw_for_bounded_value(require(item, key), lo, hi) for item in items],
                dtype=torch.float64,
            )

        with torch.no_grad():
            ordered = [by_type[basis_type][local_index] for basis_type, local_index in self.basis_labels]
            self.gate_raw.copy_(
                torch.tensor([_raw_for_gate(item.gate) for item in ordered], dtype=torch.float64)
            )
            self.debye_tau_raw.copy_(tau_raw(by_type["debye"]))
            self.mag_debye_tau_raw.copy_(tau_raw(by_type["magnetic_debye"]))
            self.cc_tau_raw.copy_(tau_raw(by_type["cole_cole"]))
            self.cc_alpha_raw.copy_(
                bounded_raw(
                    by_type["cole_cole"],
                    "alpha",
                    self.config.alpha_min,
                    self.config.alpha_max,
                )
            )
            self.mag_cc_tau_raw.copy_(tau_raw(by_type["magnetic_cole_cole"]))
            self.mag_cc_alpha_raw.copy_(
                bounded_raw(
                    by_type["magnetic_cole_cole"],
                    "alpha",
                    self.config.alpha_min,
                    self.config.alpha_max,
                )
            )
            self.ind_cpe_beta_raw.copy_(
                bounded_raw(
                    by_type["inductive_cpe"],
                    "beta",
                    self.config.beta_min,
                    self.config.beta_max,
                )
            )
            self.cap_cpe_beta_raw.copy_(
                bounded_raw(
                    by_type["capacitive_cpe"],
                    "beta",
                    self.config.beta_min,
                    self.config.beta_max,
                )
            )
            def omega0_raw(basis_type: str) -> torch.Tensor:
                omega0_values = []
                for item in by_type[basis_type]:
                    if "omega0" in item.parameters:
                        omega0_values.append(float(item.parameters["omega0"]))
                    elif "f0" in item.parameters:
                        omega0_values.append(2.0 * np.pi * float(item.parameters["f0"]))
                    else:
                        raise ValueError(
                            f"{basis_type} active basis is missing 'omega0' or 'f0'"
                        )
                return torch.tensor(
                    [
                        _raw_for_positive_value(value, self.omega_min, self.omega_max)
                        for value in omega0_values
                    ],
                    dtype=torch.float64,
                )

            self.rlc_omega0_raw.copy_(omega0_raw("series_rlc"))
            self.rlc_q_raw.copy_(
                bounded_raw(by_type["series_rlc"], "q", self.config.q_min, self.config.q_max)
            )
            self.prlc_omega0_raw.copy_(omega0_raw("parallel_rlc"))
            self.prlc_q_raw.copy_(
                bounded_raw(by_type["parallel_rlc"], "q", self.config.q_min, self.config.q_max)
            )
            self.coil_omega0_raw.copy_(omega0_raw("coil_antiresonance"))
            self.coil_q_raw.copy_(
                bounded_raw(
                    by_type["coil_antiresonance"], "q", self.config.q_min, self.config.q_max
                )
            )

    def _initialize_from_model(
        self,
        source: "YAdmittanceURN",
        *,
        extra_gate: float = 1.0e-8,
    ) -> None:
        """Embed a smaller fitted dictionary into this model.

        Matching basis labels keep their fitted gates and physical parameters.
        Bases that exist only in this model are initialized with a nearly-zero
        gate, so a larger dictionary starts from the smaller model's response.
        """

        if self.freqs_hz.shape != source.freqs_hz.shape or not np.allclose(
            self.freqs_hz, source.freqs_hz
        ):
            raise ValueError("source model must use the same frequency grid")

        source_label_to_index = {label: i for i, label in enumerate(source.basis_labels)}
        source_gates = source.Gates().detach().cpu().numpy()
        with torch.no_grad():
            self.gate_raw.fill_(_raw_for_gate(extra_gate))
            for target_index, label in enumerate(self.basis_labels):
                source_index = source_label_to_index.get(label)
                if source_index is None:
                    continue
                self.gate_raw[target_index] = _raw_for_gate(source_gates[source_index])

            def copy_prefix(target: torch.Tensor, src: torch.Tensor) -> None:
                n = min(target.numel(), src.numel())
                if n:
                    target[:n].copy_(src[:n])

            copy_prefix(self.debye_tau_raw, source.debye_tau_raw)
            copy_prefix(self.mag_debye_tau_raw, source.mag_debye_tau_raw)
            copy_prefix(self.cc_tau_raw, source.cc_tau_raw)
            copy_prefix(self.cc_alpha_raw, source.cc_alpha_raw)
            copy_prefix(self.mag_cc_tau_raw, source.mag_cc_tau_raw)
            copy_prefix(self.mag_cc_alpha_raw, source.mag_cc_alpha_raw)
            copy_prefix(self.ind_cpe_beta_raw, source.ind_cpe_beta_raw)
            copy_prefix(self.cap_cpe_beta_raw, source.cap_cpe_beta_raw)
            copy_prefix(self.rlc_omega0_raw, source.rlc_omega0_raw)
            copy_prefix(self.rlc_q_raw, source.rlc_q_raw)
            copy_prefix(self.prlc_omega0_raw, source.prlc_omega0_raw)
            copy_prefix(self.prlc_q_raw, source.prlc_q_raw)
            copy_prefix(self.coil_omega0_raw, source.coil_omega0_raw)
            copy_prefix(self.coil_q_raw, source.coil_q_raw)

    def _tau(self, raw: torch.Tensor) -> torch.Tensor:
        return _positive_range_from_raw(raw, self.tau_min, self.tau_max)

    def _omega0(self, raw: torch.Tensor) -> torch.Tensor:
        return _positive_range_from_raw(raw, self.omega_min, self.omega_max)

    def Gates(self) -> torch.Tensor:
        """Return nonnegative dimensionless gates."""

        return torch.nn.functional.softplus(self.gate_raw)

    def BasisMatrix(self, omega: torch.Tensor, *, normalize: bool = True) -> torch.Tensor:
        """Return basis responses in admittance space with shape ``(N, M)``.

        The RMS normalisation is always computed on the training grid, so the
        same gates describe the same circuit at every evaluation frequency:
        interpolation and extrapolation audits evaluate the trained model, not
        a re-normalised variant of it.
        """

        omega = omega.to(dtype=torch.float64).reshape(-1)
        columns = self._raw_basis_matrix(omega)
        if not normalize:
            return columns
        train_omega = torch.as_tensor(
            self.omega, dtype=torch.float64, device=omega.device
        )
        if omega.shape == train_omega.shape and bool(torch.equal(omega, train_omega)):
            train_columns = columns
        else:
            train_columns = self._raw_basis_matrix(train_omega)
        rms = torch.sqrt(
            torch.mean(torch.abs(train_columns) ** 2, dim=0)
        ).clamp_min(1.0e-24)
        return columns / rms[None, :]

    def _raw_basis_matrix(self, omega: torch.Tensor) -> torch.Tensor:
        """Un-normalised basis columns at ``omega``."""

        jw = 1j * omega
        w_norm = omega / self.omega_ref
        jw_norm = 1j * w_norm
        cols: list[torch.Tensor] = []

        if self.config.n_debye:
            tau = self._tau(self.debye_tau_raw)
            x = jw[:, None] * tau[None, :]
            cols.append(1.0 / (1.0 + x))

        if self.config.n_magnetic_debye:
            tau = self._tau(self.mag_debye_tau_raw)
            x = jw[:, None] * tau[None, :]
            cols.append(x / (1.0 + x))

        if self.config.n_cole_cole:
            tau = self._tau(self.cc_tau_raw)
            alpha = _bounded_from_raw(
                self.cc_alpha_raw, self.config.alpha_min, self.config.alpha_max
            )
            x = (jw[:, None] * tau[None, :]) ** alpha[None, :]
            cols.append(1.0 / (1.0 + x))

        if self.config.n_magnetic_cole_cole:
            tau = self._tau(self.mag_cc_tau_raw)
            alpha = _bounded_from_raw(
                self.mag_cc_alpha_raw, self.config.alpha_min, self.config.alpha_max
            )
            x_linear = jw[:, None] * tau[None, :]
            x_frac = x_linear ** alpha[None, :]
            cols.append(x_linear / (1.0 + x_frac))

        if self.config.n_inductive_cpe:
            beta = _bounded_from_raw(
                self.ind_cpe_beta_raw, self.config.beta_min, self.config.beta_max
            )
            cols.append(jw_norm[:, None] ** (-beta[None, :]))

        if self.config.n_capacitive_cpe:
            beta = _bounded_from_raw(
                self.cap_cpe_beta_raw, self.config.beta_min, self.config.beta_max
            )
            cols.append(jw_norm[:, None] ** beta[None, :])

        if self.config.n_series_rlc:
            omega0 = self._omega0(self.rlc_omega0_raw)
            q = _bounded_from_raw(self.rlc_q_raw, self.config.q_min, self.config.q_max)
            ratio = omega[:, None] / omega0[None, :]
            cols.append(1.0 / (1.0 + 1j * q[None, :] * (ratio - 1.0 / ratio)))

        if self.config.n_parallel_rlc:
            # R||L||C: Y*R = 1 + jQ(x - 1/x); Re(Y)*R = 1 > 0 (damped
            # anti-resonance -- admittance valley / impedance peak at x=1).
            omega0 = self._omega0(self.prlc_omega0_raw)
            q = _bounded_from_raw(self.prlc_q_raw, self.config.q_min, self.config.q_max)
            ratio = omega[:, None] / omega0[None, :]
            cols.append(
                (1.0 + 1j * q[None, :] * (ratio - 1.0 / ratio)).to(torch.complex128)
            )

        if self.config.n_coil_antiresonance:
            # C||(R+L) self-resonant coil: Y*R = jx/Q + 1/(1 + jQx);
            # Re(Y)*R = 1/(1+Q^2 x^2) > 0 (damped anti-resonance near x=1).
            omega0 = self._omega0(self.coil_omega0_raw)
            q = _bounded_from_raw(self.coil_q_raw, self.config.q_min, self.config.q_max)
            ratio = omega[:, None] / omega0[None, :]
            cols.append(
                1j * ratio / q[None, :] + 1.0 / (1.0 + 1j * q[None, :] * ratio)
            )

        if self.config.n_ideal_inductor:
            cols.append(
                (1.0 / jw_norm)[:, None].expand(-1, self.config.n_ideal_inductor)
            )

        if self.config.n_ideal_capacitor:
            cols.append(
                jw_norm[:, None].expand(-1, self.config.n_ideal_capacitor)
            )

        if not cols:
            raise RuntimeError("basis dictionary is empty")

        return torch.cat(cols, dim=1).to(torch.complex128)

    def ForwardAdmittance(self, omega: torch.Tensor, mask: torch.Tensor | None = None) -> torch.Tensor:
        """Evaluate the fitted admittance ``Y(omega)``."""

        basis = self.BasisMatrix(omega, normalize=True)
        weights = self.Gates()[None, :]
        if mask is not None:
            weights = weights * mask.to(dtype=torch.float64, device=weights.device)[None, :]
        total = torch.sum(weights.to(torch.complex128) * basis, dim=1)
        floor = float(self.config.conductance_floor)
        if floor > 0.0:
            total = total + torch.as_tensor(
                floor, dtype=torch.complex128, device=total.device
            )
        return self.y_ref * total

    def forward(self, omega: torch.Tensor, mask: torch.Tensor | None = None) -> torch.Tensor:
        """Evaluate the fitted impedance ``Z(omega)=1/Y(omega)``."""

        y = self.ForwardAdmittance(omega, mask=mask)
        y_floor = torch.as_tensor(self.y_ref * 1.0e-24, dtype=torch.float64, device=y.device)
        return 1.0 / (y + y_floor)

    def Loss(self, omega: torch.Tensor, z_target: torch.Tensor) -> tuple[torch.Tensor, dict[str, float]]:
        z_pred = self(omega)
        if self.config.loss_mode == "log_components":
            residual = LogComponentResidual(
                z_pred,
                z_target,
                self.z0 * float(self.config.log_loss_floor_relative),
            )
        elif self.config.loss_mode == "s_domain":
            residual = ScatteringTransform(z_pred, self.z0) - ScatteringTransform(
                z_target, self.z0
            )
        else:
            raise ValueError("loss_mode must be 's_domain' or 'log_components'")
        loss_fit = ComputeComplexSmoothL1Norm(residual, self.config.huber_delta)
        loss_sparse = self.config.sparsity_weight * torch.mean(self.Gates())
        loss = loss_fit + loss_sparse
        return loss, {
            "loss": float(loss.detach().cpu()),
            "loss_fit": float(loss_fit.detach().cpu()),
            "loss_sparse": float(loss_sparse.detach().cpu()),
            "mean_gate": float(torch.mean(self.Gates()).detach().cpu()),
        }

    def Predict(self, freqs_hz: np.ndarray | list[float]) -> np.ndarray:
        freqs = _as_1d_float64(freqs_hz, "freqs_hz")
        omega = torch.tensor(2.0 * np.pi * freqs, dtype=torch.float64)
        with torch.no_grad():
            return self(omega).detach().cpu().numpy()

    def _output_ablation_importance(
        self, freqs_hz: np.ndarray | list[float] | None = None
    ) -> np.ndarray:
        """Return output-ablation importance ``I_i`` for every basis."""

        freqs = self.freqs_hz if freqs_hz is None else _as_1d_float64(freqs_hz, "freqs_hz")
        omega = torch.tensor(2.0 * np.pi * freqs, dtype=torch.float64)
        n_basis = len(self.basis_labels)
        with torch.no_grad():
            z_all = self(omega)
            denom = torch.sqrt(torch.mean(torch.abs(z_all) ** 2)).clamp_min(1.0e-24)
            out = []
            for i in range(n_basis):
                mask = torch.ones(n_basis, dtype=torch.float64)
                mask[i] = 0.0
                z_without = self(omega, mask=mask)
                importance = torch.sqrt(torch.mean(torch.abs(z_all - z_without) ** 2)) / denom
                out.append(float(importance.detach().cpu()))
        return np.asarray(out, dtype=np.float64)

    def ParameterSummary(self) -> list[dict[str, float | int | str]]:
        """Return current physical parameters in basis order."""

        summaries: list[dict[str, float | int | str]] = []
        gates = self.Gates().detach().cpu().numpy()
        param_iters = self._parameter_values_by_type()
        for basis_index, (basis_type, local_index) in enumerate(self.basis_labels):
            params = dict(param_iters[basis_type][local_index])
            summaries.append(
                {
                    "basis_index": basis_index,
                    "basis_type": basis_type,
                    "local_index": local_index,
                    "gate": float(gates[basis_index]),
                    **params,
                }
            )
        return summaries

    def ActiveBases(
        self,
        freqs_hz: np.ndarray | list[float] | None = None,
        *,
        threshold: float | None = None,
    ) -> list[YAdmittanceURNActiveBasis]:
        """Return bases selected by output ablation."""

        cutoff = self.config.active_threshold if threshold is None else float(threshold)
        importance = self._output_ablation_importance(freqs_hz)
        summaries = self.ParameterSummary()
        active: list[YAdmittanceURNActiveBasis] = []
        for item, imp in zip(summaries, importance, strict=True):
            if imp < cutoff:
                continue
            params = {
                k: float(v)
                for k, v in item.items()
                if k not in {"basis_index", "basis_type", "local_index", "gate"}
            }
            active.append(
                YAdmittanceURNActiveBasis(
                    basis_index=int(item["basis_index"]),
                    basis_type=str(item["basis_type"]),
                    local_index=int(item["local_index"]),
                    importance=float(imp),
                    gate=float(item["gate"]),
                    parameters=params,
                )
            )
        active.sort(key=lambda x: x.importance, reverse=True)
        return active

    def _parameter_values_by_type(self) -> dict[str, list[dict[str, float]]]:
        with torch.no_grad():
            out: dict[str, list[dict[str, float]]] = {
                "debye": [{"tau": float(x)} for x in self._tau(self.debye_tau_raw).cpu().numpy()],
                "magnetic_debye": [
                    {"tau": float(x)} for x in self._tau(self.mag_debye_tau_raw).cpu().numpy()
                ],
                "cole_cole": [],
                "magnetic_cole_cole": [],
                "inductive_cpe": [],
                "capacitive_cpe": [],
                "series_rlc": [],
                "parallel_rlc": [],
                "coil_antiresonance": [],
                "ideal_inductor": [
                    {} for _ in range(self.config.n_ideal_inductor)
                ],
                "ideal_capacitor": [
                    {} for _ in range(self.config.n_ideal_capacitor)
                ],
            }
            cc_tau = self._tau(self.cc_tau_raw).cpu().numpy()
            cc_alpha = _bounded_from_raw(
                self.cc_alpha_raw, self.config.alpha_min, self.config.alpha_max
            ).cpu().numpy()
            out["cole_cole"] = [
                {"tau": float(t), "alpha": float(a)} for t, a in zip(cc_tau, cc_alpha, strict=True)
            ]
            mag_cc_tau = self._tau(self.mag_cc_tau_raw).cpu().numpy()
            mag_cc_alpha = _bounded_from_raw(
                self.mag_cc_alpha_raw, self.config.alpha_min, self.config.alpha_max
            ).cpu().numpy()
            out["magnetic_cole_cole"] = [
                {"tau": float(t), "alpha": float(a)}
                for t, a in zip(mag_cc_tau, mag_cc_alpha, strict=True)
            ]
            out["inductive_cpe"] = [
                {"beta": float(x)}
                for x in _bounded_from_raw(
                    self.ind_cpe_beta_raw, self.config.beta_min, self.config.beta_max
                ).cpu().numpy()
            ]
            out["capacitive_cpe"] = [
                {"beta": float(x)}
                for x in _bounded_from_raw(
                    self.cap_cpe_beta_raw, self.config.beta_min, self.config.beta_max
                ).cpu().numpy()
            ]
            omega0 = self._omega0(self.rlc_omega0_raw).cpu().numpy()
            q = _bounded_from_raw(self.rlc_q_raw, self.config.q_min, self.config.q_max).cpu().numpy()
            out["series_rlc"] = [
                {"omega0": float(w0), "f0": float(w0 / (2.0 * np.pi)), "q": float(q_i)}
                for w0, q_i in zip(omega0, q, strict=True)
            ]
            prlc_omega0 = self._omega0(self.prlc_omega0_raw).cpu().numpy()
            prlc_q = _bounded_from_raw(
                self.prlc_q_raw, self.config.q_min, self.config.q_max
            ).cpu().numpy()
            out["parallel_rlc"] = [
                {"omega0": float(w0), "f0": float(w0 / (2.0 * np.pi)), "q": float(q_i)}
                for w0, q_i in zip(prlc_omega0, prlc_q, strict=True)
            ]
            coil_omega0 = self._omega0(self.coil_omega0_raw).cpu().numpy()
            coil_q = _bounded_from_raw(
                self.coil_q_raw, self.config.q_min, self.config.q_max
            ).cpu().numpy()
            out["coil_antiresonance"] = [
                {"omega0": float(w0), "f0": float(w0 / (2.0 * np.pi)), "q": float(q_i)}
                for w0, q_i in zip(coil_omega0, coil_q, strict=True)
            ]
        return out


def TrainAdmittanceURN(
    freqs_hz: np.ndarray | list[float],
    z_data: np.ndarray | list[complex],
    config: YAdmittanceURNConfig | None = None,
    *,
    warm_start_model: YAdmittanceURN | None = None,
    keep_best_epoch: bool = True,
    best_check_interval: int = 1,
    verbose: bool = True,
) -> YAdmittanceURN:
    """Train the SA/RM-2026 Y-domain URN and return the best model."""

    freqs = _as_1d_float64(freqs_hz, "freqs_hz")
    z_arr = _as_1d_complex128(z_data, "z_data")
    if freqs.shape != z_arr.shape:
        raise ValueError("freqs_hz and z_data must have the same length")
    cfg = config or YAdmittanceURNConfig()
    omega = torch.tensor(2.0 * np.pi * freqs, dtype=torch.float64)
    z_target = torch.tensor(z_arr, dtype=torch.complex128)

    best_model: YAdmittanceURN | None = None
    best_loss = float("inf")
    best_history: list[dict[str, float]] = []
    restart_summaries: list[dict[str, float]] = []
    check_interval = max(int(best_check_interval), 1)
    for restart in range(cfg.n_restarts):
        torch.manual_seed(int(cfg.seed) + 7919 * restart)
        model = YAdmittanceURN(freqs, cfg, z_data=z_arr)
        if warm_start_model is not None:
            model._initialize_from_model(warm_start_model)
        elif restart > 0:
            # The dictionary initialisation is deterministic (log-grid tau,
            # constant gates), so without a perturbation every restart would
            # repeat the identical run.  Jitter the raw parameters to make
            # restarts an actual multi-start search (reproducible via the
            # per-restart manual_seed above).
            with torch.no_grad():
                for parameter in model.parameters():
                    parameter.add_(0.3 * torch.randn_like(parameter))
        optimizer = optim.Adam(model.parameters(), lr=cfg.lr)
        history: list[dict[str, float]] = []
        best_epoch_loss = float("inf")
        best_epoch_state: dict[str, torch.Tensor] | None = None

        def remember_if_best(epoch_number: int) -> None:
            nonlocal best_epoch_loss, best_epoch_state
            current_loss, current_parts = model.Loss(omega, z_target)
            current_value = float(current_loss.detach().cpu())
            if current_value < best_epoch_loss:
                best_epoch_loss = current_value
                best_epoch_state = {
                    key: value.detach().clone()
                    for key, value in model.state_dict().items()
                }
            if epoch_number == 0 or epoch_number == cfg.n_epochs:
                parts = dict(current_parts)
                parts["epoch"] = float(epoch_number)
                history.append(parts)

        remember_if_best(0)
        for epoch in range(cfg.n_epochs):
            optimizer.zero_grad()
            loss, parts = model.Loss(omega, z_target)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), max_norm=10.0)
            optimizer.step()
            if (
                (keep_best_epoch and (epoch + 1) % check_interval == 0)
                or epoch == cfg.n_epochs - 1
            ):
                remember_if_best(epoch + 1)

        if keep_best_epoch and best_epoch_state is not None:
            model.load_state_dict(best_epoch_state)

        final_loss, final_parts = model.Loss(omega, z_target)
        final_value = float(final_loss.detach().cpu())
        active_count = len(model.ActiveBases(freqs))
        restart_summaries.append(
            {
                "restart": float(restart + 1),
                "seed": float(int(cfg.seed) + 7919 * restart),
                "loss": final_value,
                "loss_fit": float(final_parts["loss_fit"]),
                "active_count": float(active_count),
            }
        )
        if verbose:
            print(
                f"  Y-URN restart {restart + 1}/{cfg.n_restarts}: "
                f"loss={final_value:.6e}, fit={final_parts['loss_fit']:.6e}, "
                f"active={active_count}"
            )
        if final_value < best_loss:
            best_loss = final_value
            best_model = YAdmittanceURN(freqs, cfg, z_data=z_arr)
            best_model.load_state_dict(model.state_dict())
            best_history = history

    if best_model is None:
        raise RuntimeError("Y-admittance URN training did not produce a model")
    best_model.training_history = best_history
    best_model.restart_summaries = restart_summaries
    return best_model


@dataclass
class StackedYURN:
    """Frozen series/parallel stack of Y-URN sections.

    Section ``k`` was trained with all earlier sections frozen, against the
    raw measured response through the composition (never against a peeled
    residual):

    - ``composition="series"``:   ``Z = sum_k 1/Y_k``
    - ``composition="parallel"``: ``Y = sum_k Y_k``

    Sums of positive-real section impedances/admittances stay positive-real,
    so the stack inherits the structural passivity of its sections.
    """

    freqs_hz: np.ndarray
    composition: str
    sections: list[YAdmittanceURN] = field(default_factory=list)
    training_log: list[dict[str, float]] = field(default_factory=list)

    def Predict(self, freqs_hz: np.ndarray | list[float]) -> np.ndarray:
        freqs = _as_1d_float64(freqs_hz, "freqs_hz")
        if not self.sections:
            raise RuntimeError("stack has no sections")
        if self.composition == "series":
            total = np.zeros(freqs.shape, dtype=np.complex128)
            for section in self.sections:
                total = total + section.Predict(freqs)
            return total
        if self.composition == "parallel":
            total_y = np.zeros(freqs.shape, dtype=np.complex128)
            for section in self.sections:
                total_y = total_y + 1.0 / section.Predict(freqs)
            return 1.0 / total_y
        raise ValueError("composition must be 'series' or 'parallel'")


def TrainStackedAdmittanceURN(
    freqs_hz: np.ndarray | list[float],
    z_data: np.ndarray | list[complex],
    config: YAdmittanceURNConfig | None = None,
    *,
    n_sections: int = 2,
    composition: str = "series",
    verbose: bool = True,
) -> StackedYURN:
    """Grow a frozen stack of Y-URN sections against the measured response.

    Every section is trained on the raw measurement through the frozen
    composition (gradients reach the new section only), so the target is
    always positive-real and adding a section can never degrade the training
    fit: the new section starts at a negligible contribution (series: near
    short; parallel: near open), which reproduces the previous stack exactly.
    """

    if composition not in ("series", "parallel"):
        raise ValueError("composition must be 'series' or 'parallel'")
    freqs = _as_1d_float64(freqs_hz, "freqs_hz")
    z_arr = _as_1d_complex128(z_data, "z_data")
    if freqs.shape != z_arr.shape:
        raise ValueError("freqs_hz and z_data must have the same length")
    if n_sections <= 0:
        raise ValueError("n_sections must be positive")
    cfg = config or YAdmittanceURNConfig()

    omega = torch.tensor(2.0 * np.pi * freqs, dtype=torch.float64)
    z_target = torch.tensor(z_arr, dtype=torch.complex128)
    z0_value = float(max(np.median(np.abs(z_arr)), _EPS))
    stack = StackedYURN(freqs_hz=freqs, composition=composition)

    frozen = torch.zeros(freqs.size, dtype=torch.complex128)
    for section_index in range(n_sections):
        section_cfg_kwargs = {
            field_name: getattr(cfg, field_name)
            for field_name in YAdmittanceURNConfig.__dataclass_fields__
        }
        if section_index > 0:
            # Negligible initial contribution: the stack starts at the
            # previous solution exactly and can only improve from there.
            section_cfg_kwargs["gate_init"] = (
                1.0e4 if composition == "series" else 1.0e-8
            )
        section_cfg = YAdmittanceURNConfig(**section_cfg_kwargs)

        best_loss = float("inf")
        best_state: dict[str, torch.Tensor] | None = None
        best_model: YAdmittanceURN | None = None
        for restart in range(cfg.n_restarts):
            torch.manual_seed(int(cfg.seed) + 104_729 * section_index + 7919 * restart)
            section = YAdmittanceURN(freqs, section_cfg, z_data=z_arr)
            if restart > 0:
                with torch.no_grad():
                    for parameter in section.parameters():
                        parameter.add_(0.3 * torch.randn_like(parameter))
            optimizer = optim.Adam(section.parameters(), lr=cfg.lr)
            for _epoch in range(cfg.n_epochs):
                optimizer.zero_grad()
                y_section = section.ForwardAdmittance(omega)
                if composition == "series":
                    prediction = frozen + 1.0 / (y_section + _EPS)
                else:
                    prediction = 1.0 / (frozen + y_section + _EPS)
                residual = ScatteringTransform(prediction, z0_value) - ScatteringTransform(
                    z_target, z0_value
                )
                loss = ComputeComplexSmoothL1Norm(residual, cfg.huber_delta)
                loss = loss + cfg.sparsity_weight * torch.mean(section.Gates())
                loss.backward()
                torch.nn.utils.clip_grad_norm_(section.parameters(), max_norm=10.0)
                optimizer.step()
            with torch.no_grad():
                y_section = section.ForwardAdmittance(omega)
                if composition == "series":
                    prediction = frozen + 1.0 / (y_section + _EPS)
                else:
                    prediction = 1.0 / (frozen + y_section + _EPS)
                residual = ScatteringTransform(prediction, z0_value) - ScatteringTransform(
                    z_target, z0_value
                )
                final = float(ComputeComplexSmoothL1Norm(residual, cfg.huber_delta).cpu())
            if final < best_loss:
                best_loss = final
                best_model = section
                best_state = {
                    key: value.detach().clone()
                    for key, value in section.state_dict().items()
                }

        if best_model is None or best_state is None:
            raise RuntimeError("stacked Y-URN training did not produce a section")
        best_model.load_state_dict(best_state)
        stack.sections.append(best_model)
        with torch.no_grad():
            y_section = best_model.ForwardAdmittance(omega)
            if composition == "series":
                frozen = frozen + 1.0 / (y_section + _EPS)
            else:
                frozen = frozen + y_section
        stack_rmse = ScatteringParameterRootMeanSquareError(stack.Predict(freqs), z_arr)
        stack.training_log.append(
            {
                "section": float(section_index),
                "loss": best_loss,
                "stack_s_rmse": stack_rmse,
            }
        )
        if verbose:
            print(
                f"  stacked Y-URN section {section_index + 1}/{n_sections} "
                f"({composition}): loss={best_loss:.6e}, stack_rmse={stack_rmse:.6e}"
            )

    return stack


def RefitActiveAdmittanceBases(
    freqs_hz: np.ndarray | list[float],
    z_data: np.ndarray | list[complex],
    active_bases: list[YAdmittanceURNActiveBasis],
    config: YAdmittanceURNConfig | None = None,
    *,
    verbose: bool = True,
) -> YAdmittanceURN:
    """Refit only selected active bases with frequency-independent gates."""

    freqs = _as_1d_float64(freqs_hz, "freqs_hz")
    z_arr = _as_1d_complex128(z_data, "z_data")
    active = list(active_bases)
    if freqs.shape != z_arr.shape:
        raise ValueError("freqs_hz and z_data must have the same length")

    cfg = ActiveBasisRefitConfiguration(active, config)
    tau_values = [
        float(item.parameters["tau"])
        for item in active
        if "tau" in item.parameters and float(item.parameters["tau"]) > 0.0
    ]
    if tau_values:
        omega_min = 2.0 * np.pi * float(np.min(freqs))
        omega_max = 2.0 * np.pi * float(np.max(freqs))
        auto_tau_min = cfg.tau_min or (0.1 / omega_max)
        auto_tau_max = cfg.tau_max or (10.0 / omega_min)
        cfg.tau_min = min(auto_tau_min, min(tau_values) * 0.25)
        cfg.tau_max = max(auto_tau_max, max(tau_values) * 4.0)

    omega = torch.tensor(2.0 * np.pi * freqs, dtype=torch.float64)
    z_target = torch.tensor(z_arr, dtype=torch.complex128)
    best_model: YAdmittanceURN | None = None
    best_loss = float("inf")
    best_history: list[dict[str, float]] = []
    for restart in range(cfg.n_restarts):
        torch.manual_seed(int(cfg.seed) + 7919 * restart)
        model = YAdmittanceURN(freqs, cfg, z_data=z_arr)
        model._initialize_from_active_bases(active)
        optimizer = optim.Adam(model.parameters(), lr=cfg.lr)
        history: list[dict[str, float]] = []
        for epoch in range(cfg.n_epochs):
            optimizer.zero_grad()
            loss, parts = model.Loss(omega, z_target)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), max_norm=10.0)
            optimizer.step()
            if epoch == 0 or epoch == cfg.n_epochs - 1:
                parts = dict(parts)
                parts["epoch"] = float(epoch + 1)
                history.append(parts)

        final_loss, final_parts = model.Loss(omega, z_target)
        final_value = float(final_loss.detach().cpu())
        if verbose:
            print(
                f"  Y-URN active refit {restart + 1}/{cfg.n_restarts}: "
                f"loss={final_value:.6e}, fit={final_parts['loss_fit']:.6e}, "
                f"bases={cfg.total_basis_functions}"
            )
        if final_value < best_loss:
            best_loss = final_value
            best_model = YAdmittanceURN(freqs, cfg, z_data=z_arr)
            best_model._initialize_from_active_bases(active)
            best_model.load_state_dict(model.state_dict())
            best_history = history

    if best_model is None:
        raise RuntimeError("Y-admittance active-basis refit did not produce a model")
    best_model.training_history = best_history
    return best_model


__all__ = [
    "StackedYURN",
    "YAdmittanceURN",
    "YAdmittanceURNActiveBasis",
    "YAdmittanceURNConfig",
    "ActiveBasisRefitConfiguration",
    "ComputeComplexSmoothL1Norm",
    "LogComponentResidual",
    "LogComponentRootMeanSquareError",
    "RefitActiveAdmittanceBases",
    "ScatteringParameterRootMeanSquareError",
    "ScatteringTransform",
    "TrainStackedAdmittanceURN",
    "TrainAdmittanceURN",
]
