"""Configuration schema and YAML loader for circadian-clock experiments."""

from __future__ import annotations

import hashlib
import json
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

import yaml


@dataclass
class PerTimParams:
    """Leloup & Goldbeter (1998) 10D PER-TIM symmetric baseline parameters (Fig. 2)."""

    v_sp: float = 1.0
    v_st: float = 1.0
    v_mp: float = 0.7
    v_mt: float = 0.7
    K_mp: float = 0.2
    K_mt: float = 0.2
    K_Ip: float = 1.0
    K_It: float = 1.0
    n: float = 4.0
    k_sp: float = 0.9
    k_st: float = 0.9
    V_1p: float = 8.0
    V_2p: float = 1.0
    V_3p: float = 8.0
    V_4p: float = 1.0
    V_1t: float = 8.0
    V_2t: float = 1.0
    V_3t: float = 8.0
    V_4t: float = 1.0
    K_1p: float = 2.0
    K_2p: float = 2.0
    K_3p: float = 2.0
    K_4p: float = 2.0
    K_1t: float = 2.0
    K_2t: float = 2.0
    K_3t: float = 2.0
    K_4t: float = 2.0
    v_dp: float = 2.0
    v_dt: float = 2.0
    K_dp: float = 0.2
    K_dt: float = 0.2
    k_3: float = 1.2
    k_4: float = 0.6
    k_in: float = 0.6
    k_out: float = 0.2
    k_d: float = 0.01
    k_dc: float = 0.01
    k_dn: float = 0.01
    chi_L: float = 1.0


@dataclass
class ActivityParams:
    """Bicycle RMP, firing-rate envelope, and slow calcium messenger parameters."""

    K_g: float = 1.2
    m: float = 4.0
    g0_Na: float = 0.20
    dg_Na: float = 0.10
    g0_K: float = 1.00
    dg_K: float = 0.54
    E_Na: float = 50.0
    E_K: float = -80.0
    V_th: float = -57.5
    dV: float = 3.0
    tau_a: float = 0.15
    tau_u: float = 0.50
    beta_A_M: float = 0.0
    beta_A_E: float = 0.0
    K_u: float = 0.50
    g_kir_M: float = 0.0
    g_kir_E: float = 0.0


@dataclass
class PdfParams:
    """Extracellular PDF dynamics and Dual PDF signaling parameters."""

    k_rel_M: float = 1.0
    beta_pdf: float = 0.5
    K_q: float = 0.5
    E_MM: float = 1.0
    E_EM: float = 1.0
    kappa_PKA_M: float = 0.0
    kappa_PKA_E: float = 0.0
    gamma_elec_M: float = 0.0
    gamma_elec_E: float = 0.0
    pdf_clock_target: str = "tim_deg"  # "tim_deg" (v0 default) | "nuclear_import" | "per_deg"


@dataclass
class SynapticParams:
    """Classical fast synaptic current weights (pA)."""

    W_MM: float = 0.0
    W_EE: float = 0.0
    W_ME: float = 0.0
    W_EM: float = 0.0


@dataclass
class HeterogeneityParams:
    """Cell-to-cell intrinsic period heterogeneity specification."""

    mode: str = "none"  # "none" | "kinetic" | "timescale"
    params: list[str] = field(default_factory=lambda: ["v_dp", "v_dt"])
    cv: float = 0.0
    coupled_draw: bool = True  # if True, scale listed params together per cell
    clip_sigma: float = 2.5
    M_scale: float = 1.0
    E_scale: float = 1.0


@dataclass
class LightProtocolConfig:
    """Light-dark and constant-darkness protocol configuration."""

    mode: str = "LD_to_DD"  # "DD" | "LD" | "LL" | "LD_to_DD"
    ld_days: float = 6.0
    dd_days: float = 6.0
    period_hours: float = 24.0
    light_hours: float = 12.0
    warmup_days: float = 0.0


@dataclass
class NetworkConfig:
    """Network size, cell types, and initial-condition seeding."""

    n_M: int = 4
    n_E: int = 6
    seed: int = 42
    init_jitter: float = 0.25


@dataclass
class SolverConfig:
    """ODE solver settings."""

    method: str = "RK45"
    rtol: float = 1e-7
    atol: float = 1e-9
    dt_out: float = 0.1
    max_step: float = 0.25


@dataclass
class NoiseConfig:
    """Multiplicative molecular noise (SDE) settings inspired by Diambra & Malta (2012)."""

    mode: str = "none"  # "none" | "multiplicative"
    sigma_mult: float = 0.0  # Itô multiplicative intensity in h^{-1/2}: dx = f dt + sigma_mult * x * dW
    dt_sde: float = 0.01  # fixed SDE sub-step size in hours (0.01 h = 0.6 min)
    method: str = "milstein"  # "milstein" | "euler_maruyama"
    targets: str = "clock"  # "clock" (10D PER-TIM) | "all"
    seed: int | None = None  # None -> deterministically derived from network.seed


@dataclass
class AnalysisConfig:
    """Steady-state diagnostic window settings."""

    ld_analysis_days: float = 4.0
    dd_analysis_days: float = 5.0
    min_peak_distance_hours: float = 12.0
    min_peak_prominence: float = 0.05


@dataclass
class ExperimentConfig:
    """Top-level resolved configuration for a circadian-clock run."""

    name: str = "baseline"
    description: str = ""
    network: NetworkConfig = field(default_factory=NetworkConfig)
    clock: PerTimParams = field(default_factory=PerTimParams)
    activity: ActivityParams = field(default_factory=ActivityParams)
    pdf: PdfParams = field(default_factory=PdfParams)
    synaptic: SynapticParams = field(default_factory=SynapticParams)
    heterogeneity: HeterogeneityParams = field(default_factory=HeterogeneityParams)
    light: LightProtocolConfig = field(default_factory=LightProtocolConfig)
    solver: SolverConfig = field(default_factory=SolverConfig)
    noise: NoiseConfig = field(default_factory=NoiseConfig)
    analysis: AnalysisConfig = field(default_factory=AnalysisConfig)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)

    def fingerprint(self, length: int = 8) -> str:
        payload = json.dumps(self.to_dict(), sort_keys=True, separators=(",", ":"))
        return hashlib.sha256(payload.encode("utf-8")).hexdigest()[:length]

    @classmethod
    def from_dict(cls, raw: dict[str, Any]) -> ExperimentConfig:
        return cls(
            name=raw.get("name", "baseline"),
            description=raw.get("description", ""),
            network=NetworkConfig(**raw.get("network", {})),
            clock=PerTimParams(**raw.get("clock", {})),
            activity=ActivityParams(**raw.get("activity", {})),
            pdf=PdfParams(**raw.get("pdf", {})),
            synaptic=SynapticParams(**raw.get("synaptic", {})),
            heterogeneity=HeterogeneityParams(**raw.get("heterogeneity", {})),
            light=LightProtocolConfig(**raw.get("light", {})),
            solver=SolverConfig(**raw.get("solver", {})),
            noise=NoiseConfig(**raw.get("noise", {})),
            analysis=AnalysisConfig(**raw.get("analysis", {})),
        )

    @classmethod
    def from_yaml(cls, path: str | Path) -> ExperimentConfig:
        merged = _load_yaml_recursive(Path(path))
        return cls.from_dict(merged)

    def save_yaml(self, path: str | Path) -> None:
        with Path(path).open("w", encoding="utf-8") as f:
            yaml.safe_dump(self.to_dict(), f, sort_keys=False, allow_unicode=True)


def _load_yaml_recursive(path: Path, _seen: set[Path] | None = None) -> dict[str, Any]:
    resolved = path.resolve()
    seen = set() if _seen is None else set(_seen)
    if resolved in seen:
        raise ValueError(f"Cyclic YAML extends detected involving {resolved}")
    seen.add(resolved)
    with resolved.open("r", encoding="utf-8") as f:
        raw = yaml.safe_load(f) or {}
    if "extends" in raw:
        base_path = (resolved.parent / raw["extends"]).resolve()
        base_raw = _load_yaml_recursive(base_path, _seen=seen)
        return _deep_merge(base_raw, {k: v for k, v in raw.items() if k != "extends"})
    return raw


def _deep_merge(base: dict[str, Any], override: dict[str, Any]) -> dict[str, Any]:
    out = dict(base)
    for k, v in override.items():
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k] = _deep_merge(out[k], v)
        else:
            out[k] = v
    return out
