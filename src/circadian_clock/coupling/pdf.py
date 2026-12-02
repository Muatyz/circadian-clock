"""Extracellular PDF concentration, N_M-normalized exposure, and Dual PDF activation (Model.md Sec. 5)."""

from __future__ import annotations

import numpy as np


def build_pdf_exposure_matrix(
    is_morning: np.ndarray,
    E_MM: float,
    E_EM: float,
) -> np.ndarray:
    """Construct N_M-normalized paracrine exposure matrix E^{PDF} of shape (N, N_M)."""
    n_total = is_morning.size
    n_M = int(np.sum(is_morning))
    if n_M == 0:
        return np.zeros((n_total, 0), dtype=float)
    E_tilde = np.where(is_morning[:, None], E_MM, E_EM) * np.ones((n_total, n_M), dtype=float)
    return E_tilde / float(n_M)


def build_synaptic_matrix(
    is_morning: np.ndarray,
    W_MM: float,
    W_EE: float,
    W_ME: float,
    W_EM: float,
) -> np.ndarray:
    """Construct N x N classical fast synaptic weight matrix W^{syn} (pA), zero diagonal."""
    n_total = is_morning.size
    n_M = max(int(np.sum(is_morning)), 1)
    n_E = max(n_total - int(np.sum(is_morning)), 1)
    W = np.zeros((n_total, n_total), dtype=float)
    for i in range(n_total):
        for j in range(n_total):
            if i == j:
                continue
            if is_morning[i] and is_morning[j]:
                W[i, j] = W_MM / max(n_M - 1, 1)
            elif (not is_morning[i]) and (not is_morning[j]):
                W[i, j] = W_EE / max(n_E - 1, 1)
            elif is_morning[i] and (not is_morning[j]):
                W[i, j] = W_ME / n_E
            else:
                W[i, j] = W_EM / n_M
    return W


def pdf_release_flux(a_M: np.ndarray, k_rel_M: np.ndarray) -> np.ndarray:
    """v0 baseline linear secretion flux R_j^{(0)}(a_j) = k_j^{rel} * a_j."""
    return k_rel_M * np.maximum(a_M, 0.0)


def pdf_rhs(p_pdf_M: np.ndarray, release_M: np.ndarray, beta_pdf: float) -> np.ndarray:
    """Extracellular PDF concentration ODE for M neurons."""
    return release_M - beta_pdf * np.maximum(p_pdf_M, 0.0)


def pdf_receptor_activation(
    p_pdf_M: np.ndarray,
    E_pdf: np.ndarray,
    K_q: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute local PDF exposure ell_i and normalized PDFR activation r_i^{PDF}."""
    if p_pdf_M.size == 0:
        zeros = np.zeros(E_pdf.shape[0], dtype=float)
        return zeros, zeros
    ell = E_pdf @ np.maximum(p_pdf_M, 0.0)
    r_pdf = ell / (K_q + ell)
    return ell, r_pdf
