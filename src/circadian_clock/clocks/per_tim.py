"""10D Leloup & Goldbeter (1998) PER-TIM molecular clock core.

Implements Section 2 of llm/Model.md with vectorized per-neuron parameter arrays.
State order per neuron: (m^p, p^(0), p^(1), p^(2), m^t, t^(0), t^(1), t^(2), c, c^(N)).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

PER_TIM_STATE_NAMES: tuple[str, ...] = (
    "m_p",
    "p_0",
    "p_1",
    "p_2",
    "m_t",
    "t_0",
    "t_1",
    "t_2",
    "c",
    "c_N",
)


@dataclass
class PerTimArrays:
    """Vectorized per-neuron biochemical parameters for N cells."""

    v_sp: np.ndarray
    v_st: np.ndarray
    v_mp: np.ndarray
    v_mt: np.ndarray
    K_mp: np.ndarray
    K_mt: np.ndarray
    K_Ip: np.ndarray
    K_It: np.ndarray
    n: float
    k_sp: np.ndarray
    k_st: np.ndarray
    V_1p: np.ndarray
    V_2p: np.ndarray
    V_3p: np.ndarray
    V_4p: np.ndarray
    V_1t: np.ndarray
    V_2t: np.ndarray
    V_3t: np.ndarray
    V_4t: np.ndarray
    K_1p: np.ndarray
    K_2p: np.ndarray
    K_3p: np.ndarray
    K_4p: np.ndarray
    K_1t: np.ndarray
    K_2t: np.ndarray
    K_3t: np.ndarray
    K_4t: np.ndarray
    v_dp: np.ndarray
    v_dt: np.ndarray
    K_dp: np.ndarray
    K_dt: np.ndarray
    k_3: np.ndarray
    k_4: np.ndarray
    k_in: np.ndarray
    k_out: np.ndarray
    k_d: np.ndarray
    k_dc: np.ndarray
    k_dn: np.ndarray
    chi_L: np.ndarray
    timescale: np.ndarray  # Gonze-style s_i (1.0 unless heterogeneity.mode == "timescale")


def compute_effective_rates(
    params: PerTimArrays,
    light: float,
    u: np.ndarray,
    beta_A: np.ndarray,
    K_u: float,
    r_pdf: np.ndarray,
    kappa_PKA: np.ndarray,
    pdf_clock_target: str = "tim_deg",
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Compute effective transcription, degradation, and nuclear import rates (Model.md Sec. 2.2)."""
    theta_u = u / (K_u + u)
    tx_gain = 1.0 + beta_A * theta_u
    v_sp_eff = params.v_sp * tx_gain
    v_st_eff = params.v_st * tx_gain

    v_dp_eff = params.v_dp
    v_dt_eff = params.v_dt * (1.0 + params.chi_L * light)
    k_in_eff = params.k_in

    if pdf_clock_target == "tim_deg":
        v_dt_eff = v_dt_eff / (1.0 + kappa_PKA * r_pdf)
    elif pdf_clock_target == "per_deg":
        v_dp_eff = v_dp_eff / (1.0 + kappa_PKA * r_pdf)
    elif pdf_clock_target == "nuclear_import":
        k_in_eff = k_in_eff * (1.0 + kappa_PKA * r_pdf)
    else:
        raise ValueError(f"Unknown pdf_clock_target: {pdf_clock_target!r}")

    return v_sp_eff, v_st_eff, v_dp_eff, v_dt_eff, k_in_eff


def per_tim_rhs(
    x: np.ndarray,
    params: PerTimArrays,
    v_sp_eff: np.ndarray,
    v_st_eff: np.ndarray,
    v_dp_eff: np.ndarray,
    v_dt_eff: np.ndarray,
    k_in_eff: np.ndarray,
) -> np.ndarray:
    """Evaluate d(x)/dt for x shaped (10, N) matching Leloup & Goldbeter (1998) Eqs. (1a)-(1j)."""
    # Guard nonnegative states inside Hill/MM denominators against tiny solver undershoots
    m_p = np.maximum(x[0], 0.0)
    p_0 = np.maximum(x[1], 0.0)
    p_1 = np.maximum(x[2], 0.0)
    p_2 = np.maximum(x[3], 0.0)
    m_t = np.maximum(x[4], 0.0)
    t_0 = np.maximum(x[5], 0.0)
    t_1 = np.maximum(x[6], 0.0)
    t_2 = np.maximum(x[7], 0.0)
    c = np.maximum(x[8], 0.0)
    c_N = np.maximum(x[9], 0.0)

    c_N_n = c_N**params.n
    rep_p = 1.0 / (1.0 + c_N_n / (params.K_Ip**params.n))
    rep_t = 1.0 / (1.0 + c_N_n / (params.K_It**params.n))

    # Phosphorylation/dephosphorylation fluxes for PER
    ph_p01 = params.V_1p * p_0 / (params.K_1p + p_0)
    de_p10 = params.V_2p * p_1 / (params.K_2p + p_1)
    ph_p12 = params.V_3p * p_1 / (params.K_3p + p_1)
    de_p21 = params.V_4p * p_2 / (params.K_4p + p_2)

    # Phosphorylation/dephosphorylation fluxes for TIM
    ph_t01 = params.V_1t * t_0 / (params.K_1t + t_0)
    de_t10 = params.V_2t * t_1 / (params.K_2t + t_1)
    ph_t12 = params.V_3t * t_1 / (params.K_3t + t_1)
    de_t21 = params.V_4t * t_2 / (params.K_4t + t_2)

    # Complex association/dissociation and nuclear transport
    assoc = params.k_3 * p_2 * t_2 - params.k_4 * c
    nuc_flux = k_in_eff * c - params.k_out * c_N

    dx = np.empty_like(x)
    dx[0] = v_sp_eff * rep_p - params.v_mp * m_p / (params.K_mp + m_p) - params.k_d * m_p
    dx[1] = params.k_sp * m_p - ph_p01 + de_p10 - params.k_d * p_0
    dx[2] = ph_p01 - de_p10 - ph_p12 + de_p21 - params.k_d * p_1
    dx[3] = ph_p12 - de_p21 - assoc - v_dp_eff * p_2 / (params.K_dp + p_2) - params.k_d * p_2

    dx[4] = v_st_eff * rep_t - params.v_mt * m_t / (params.K_mt + m_t) - params.k_d * m_t
    dx[5] = params.k_st * m_t - ph_t01 + de_t10 - params.k_d * t_0
    dx[6] = ph_t01 - de_t10 - ph_t12 + de_t21 - params.k_d * t_1
    dx[7] = ph_t12 - de_t21 - assoc - v_dt_eff * t_2 / (params.K_dt + t_2) - params.k_d * t_2

    dx[8] = assoc - nuc_flux - params.k_dc * c
    dx[9] = nuc_flux - params.k_dn * c_N

    return dx / params.timescale
