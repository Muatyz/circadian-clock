"""Bicycle membrane model, rate envelope, and slow calcium messenger (Model.md Sec. 3-4)."""

from __future__ import annotations

import numpy as np


def clock_conductances(
    c_N: np.ndarray,
    is_morning: np.ndarray,
    K_g: float,
    m: float,
    g0_Na: float,
    dg_Na: float,
    g0_K: float,
    dg_K: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute M/E antiphase resting Na+ and K+ leak conductances (nS)."""
    c_N_pos = np.maximum(c_N, 0.0)
    f_plus = (c_N_pos**m) / (K_g**m + c_N_pos**m)
    f_minus = 1.0 - f_plus

    G_Na = np.where(is_morning, f_plus, f_minus)
    G_K = np.where(is_morning, f_minus, f_plus)

    g_Na = g0_Na + dg_Na * G_Na
    g_K = g0_K + dg_K * G_K
    return g_Na, g_K


def resting_membrane_potential(
    g_Na: np.ndarray,
    g_K: np.ndarray,
    E_Na: float,
    E_K: float,
    I_syn: np.ndarray,
    I_pdf: np.ndarray,
    g_kir: np.ndarray | float = 0.0,
) -> np.ndarray:
    """Quasi-steady-state resting membrane potential V_i in mV (pA / nS = mV)."""
    g_K_tot = g_K + g_kir
    return (g_Na * E_Na + g_K_tot * E_K + I_syn + I_pdf) / (g_Na + g_K_tot)


def sigmoid(z: np.ndarray) -> np.ndarray:
    z_clip = np.clip(z, -60.0, 60.0)
    return 1.0 / (1.0 + np.exp(-z_clip))


def firing_rate_rhs(
    a: np.ndarray,
    V: np.ndarray,
    V_th: np.ndarray,
    dV: float,
    tau_a: float,
) -> np.ndarray:
    """Slow-envelope normalized firing rate ODE: tau^a da/dt = -a + Phi((V - V_th) / dV)."""
    target = sigmoid((V - V_th) / dV)
    return (target - a) / tau_a


def calcium_messenger_rhs(u: np.ndarray, a: np.ndarray, tau_u: float) -> np.ndarray:
    """Slow intracellular Ca2+ messenger ODE: tau^u du/dt = a - u."""
    return (a - u) / tau_u
