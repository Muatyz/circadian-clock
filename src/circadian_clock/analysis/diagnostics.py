"""Quantitative diagnostics implementing llm/Model.md Section 7."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np
from scipy.signal import find_peaks

from circadian_clock.config import ExperimentConfig
from circadian_clock.protocols.light import build_light_schedule


def detect_peaks_refined(
    t: np.ndarray,
    y: np.ndarray,
    min_distance_hours: float = 12.0,
    min_prominence: float = 0.05,
) -> np.ndarray:
    """Detect local maxima with quadratic 3-point interpolation for sub-step peak times."""
    if t.size < 5:
        return np.empty(0, dtype=float)
    dt = float(np.median(np.diff(t)))
    min_dist_pts = max(1, int(round(min_distance_hours / dt)))
    idx, _ = find_peaks(y, distance=min_dist_pts, prominence=min_prominence)
    if idx.size == 0:
        return np.empty(0, dtype=float)

    peaks_t = np.empty(idx.size, dtype=float)
    for k, i in enumerate(idx):
        if 0 < i < t.size - 1:
            y0, y1, y2 = y[i - 1], y[i], y[i + 1]
            denom = y0 - 2.0 * y1 + y2
            if abs(denom) > 1e-14:
                delta = 0.5 * (y0 - y2) / denom
                delta = float(np.clip(delta, -0.5, 0.5))
                peaks_t[k] = t[i] + delta * dt
            else:
                peaks_t[k] = t[i]
        else:
            peaks_t[k] = t[i]
    return peaks_t


def peak_interpolated_phase(t_grid: np.ndarray, peak_times: np.ndarray) -> np.ndarray:
    """Linearly interpolate instantaneous phase theta_i(t) in [0, 2*pi) between peaks."""
    theta = np.full(t_grid.size, np.nan, dtype=float)
    if peak_times.size < 2:
        return theta
    for k in range(peak_times.size - 1):
        t0 = peak_times[k]
        t1 = peak_times[k + 1]
        if t1 <= t0:
            continue
        mask = (t_grid >= t0) & (t_grid < t1)
        theta[mask] = 2.0 * np.pi * (t_grid[mask] - t0) / (t1 - t0)
    # Include the exact final peak
    theta[np.isclose(t_grid, peak_times[-1], atol=1e-9)] = 0.0
    return theta


def variance_ratio_sync(series: np.ndarray) -> float:
    """Diambra (2012) / Gonze (2005) variance-ratio synchronization index R_var."""
    if series.shape[0] == 0:
        return float("nan")
    mean_trace = np.mean(series, axis=0)
    var_mean = float(np.var(mean_trace))
    mean_var = float(np.mean(np.var(series, axis=1)))
    if mean_var <= 1e-15:
        return float("nan")
    return var_mean / mean_var


def _wrap_pi(angle: np.ndarray | float) -> np.ndarray | float:
    return (angle + np.pi) % (2.0 * np.pi) - np.pi


def _subgroup_kuramoto(theta_mat: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Compute Kuramoto order parameter R(t) and mean phase bar_theta(t) for shape (N_g, T)."""
    n_t = theta_mat.shape[1]
    if theta_mat.shape[0] == 0:
        nan_arr = np.full(n_t, np.nan, dtype=float)
        return nan_arr, nan_arr
    valid = np.all(np.isfinite(theta_mat), axis=0)
    R = np.full(n_t, np.nan, dtype=float)
    mean_phase = np.full(n_t, np.nan, dtype=float)
    if np.any(valid):
        z = np.mean(np.exp(1j * theta_mat[:, valid]), axis=0)
        R[valid] = np.abs(z)
        mean_phase[valid] = np.angle(z)
    return R, mean_phase


def analyze_window(
    t: np.ndarray,
    c_N: np.ndarray,
    V: np.ndarray,
    a: np.ndarray,
    is_morning: np.ndarray,
    t_start: float,
    t_end: float,
    min_peak_distance_hours: float = 12.0,
    min_peak_prominence: float = 0.05,
    t_ref_zt0: float = 0.0,
    V_th: float = -57.5,
) -> tuple[dict[str, Any], dict[str, np.ndarray]]:
    """Compute per-neuron and subgroup diagnostics over [t_start, t_end]."""
    mask = (t >= t_start - 1e-9) & (t <= t_end + 1e-9)
    t_w = t[mask]
    c_w = c_N[:, mask]
    V_w = V[:, mask]
    a_w = a[:, mask]
    n_cells = c_N.shape[0]

    # Use full-trajectory peak detection for phase interpolation, then slice window
    all_clock_peaks = [
        detect_peaks_refined(t, c_N[i], min_peak_distance_hours, min_peak_prominence)
        for i in range(n_cells)
    ]
    all_volt_peaks = [
        detect_peaks_refined(t, V[i], min_peak_distance_hours, min_prominence=0.5)
        for i in range(n_cells)
    ]

    theta_clock_full = np.vstack([peak_interpolated_phase(t, p) for p in all_clock_peaks])
    theta_volt_full = np.vstack([peak_interpolated_phase(t, p) for p in all_volt_peaks])
    theta_clock_w = theta_clock_full[:, mask]
    theta_volt_w = theta_volt_full[:, mask]

    periods_mean = np.full(n_cells, np.nan, dtype=float)
    periods_std = np.full(n_cells, np.nan, dtype=float)
    clock_amp = np.empty(n_cells, dtype=float)
    elec_amp = np.empty(n_cells, dtype=float)
    V_min = np.empty(n_cells, dtype=float)
    V_max = np.empty(n_cells, dtype=float)
    peak_zt_clock = np.full(n_cells, np.nan, dtype=float)
    peak_zt_V = np.full(n_cells, np.nan, dtype=float)

    for i in range(n_cells):
        clock_amp[i] = 0.5 * (float(np.max(c_w[i])) - float(np.min(c_w[i])))
        elec_amp[i] = 0.5 * (float(np.max(a_w[i])) - float(np.min(a_w[i])))
        V_min[i] = float(np.min(V_w[i]))
        V_max[i] = float(np.max(V_w[i]))

        p_in = all_clock_peaks[i][
            (all_clock_peaks[i] >= t_start - 1e-9) & (all_clock_peaks[i] <= t_end + 1e-9)
        ]
        if p_in.size >= 2:
            diffs = np.diff(p_in)
            periods_mean[i] = float(np.mean(diffs))
            periods_std[i] = float(np.std(diffs))
        if p_in.size >= 1:
            zts = (p_in - t_ref_zt0) % 24.0
            angles = 2.0 * np.pi * zts / 24.0
            peak_zt_clock[i] = float((np.angle(np.mean(np.exp(1j * angles))) % (2.0 * np.pi)) * 24.0 / (2.0 * np.pi))

        vp_in = all_volt_peaks[i][
            (all_volt_peaks[i] >= t_start - 1e-9) & (all_volt_peaks[i] <= t_end + 1e-9)
        ]
        if vp_in.size >= 1:
            zts_v = (vp_in - t_ref_zt0) % 24.0
            angles_v = 2.0 * np.pi * zts_v / 24.0
            peak_zt_V[i] = float((np.angle(np.mean(np.exp(1j * angles_v))) % (2.0 * np.pi)) * 24.0 / (2.0 * np.pi))

    m_mask = is_morning.astype(bool)
    e_mask = ~m_mask

    R_M, phi_M = _subgroup_kuramoto(theta_clock_w[m_mask])
    R_E, phi_E = _subgroup_kuramoto(theta_clock_w[e_mask])
    delta_ME = _wrap_pi(phi_E - phi_M)

    R_M_elec, phi_M_elec = _subgroup_kuramoto(theta_volt_w[m_mask])
    R_E_elec, phi_E_elec = _subgroup_kuramoto(theta_volt_w[e_mask])
    delta_ME_elec = _wrap_pi(phi_E_elec - phi_M_elec)

    def _safe_mean(arr: np.ndarray) -> float | None:
        valid = arr[np.isfinite(arr)]
        return float(np.mean(valid)) if valid.size else None

    def _safe_std(arr: np.ndarray) -> float | None:
        valid = arr[np.isfinite(arr)]
        return float(np.std(valid)) if valid.size else None

    def _safe_circ_mean_rad(arr: np.ndarray) -> float | None:
        valid = arr[np.isfinite(arr)]
        if valid.size == 0:
            return None
        return float(np.angle(np.mean(np.exp(1j * valid))))

    def _safe_circ_resultant(arr: np.ndarray) -> float | None:
        valid = arr[np.isfinite(arr)]
        if valid.size == 0:
            return None
        return float(np.abs(np.mean(np.exp(1j * valid))))

    def _safe_circ_mean_zt(arr_h: np.ndarray) -> float | None:
        valid = arr_h[np.isfinite(arr_h)]
        if valid.size == 0:
            return None
        ang = 2.0 * np.pi * valid / 24.0
        return float((np.angle(np.mean(np.exp(1j * ang))) % (2.0 * np.pi)) * 24.0 / (2.0 * np.pi))

    delta_elec_rad = _safe_circ_mean_rad(delta_ME_elec)
    delta_elec_h = None if delta_elec_rad is None else float(delta_elec_rad * 12.0 / np.pi)

    V_M_mean_ts = np.mean(V_w[m_mask], axis=0) if np.any(m_mask) else np.array([])
    V_E_mean_ts = np.mean(V_w[e_mask], axis=0) if np.any(e_mask) else np.array([])
    a_M_mean_ts = np.mean(a_w[m_mask], axis=0) if np.any(m_mask) else np.array([])
    a_E_mean_ts = np.mean(a_w[e_mask], axis=0) if np.any(e_mask) else np.array([])

    metrics: dict[str, Any] = {
        "window_hours": [float(t_start), float(t_end)],
        "periods_mean_h": _to_json_list(periods_mean),
        "periods_std_h": _to_json_list(periods_std),
        "period_all_mean_h": _safe_mean(periods_mean),
        "period_all_std_h": _safe_std(periods_mean),
        "period_M_mean_h": _safe_mean(periods_mean[m_mask]),
        "period_M_std_h": _safe_std(periods_mean[m_mask]),
        "period_E_mean_h": _safe_mean(periods_mean[e_mask]),
        "period_E_std_h": _safe_std(periods_mean[e_mask]),
        "clock_amplitude_nM": _to_json_list(clock_amp),
        "clock_amplitude_mean_nM": float(np.mean(clock_amp)),
        "elec_amplitude": _to_json_list(elec_amp),
        "elec_amplitude_mean": float(np.mean(elec_amp)),
        "V_min_mV": _to_json_list(V_min),
        "V_max_mV": _to_json_list(V_max),
        "V_M_mean_range_mV": [float(np.min(V_M_mean_ts)), float(np.max(V_M_mean_ts))] if V_M_mean_ts.size else None,
        "V_E_mean_range_mV": [float(np.min(V_E_mean_ts)), float(np.max(V_E_mean_ts))] if V_E_mean_ts.size else None,
        "a_M_mean_range": [float(np.min(a_M_mean_ts)), float(np.max(a_M_mean_ts))] if a_M_mean_ts.size else None,
        "a_E_mean_range": [float(np.min(a_E_mean_ts)), float(np.max(a_E_mean_ts))] if a_E_mean_ts.size else None,
        "supra_threshold_frac_M": float(np.mean(V_w[m_mask] > V_th)) if np.any(m_mask) else None,
        "supra_threshold_frac_E": float(np.mean(V_w[e_mask] > V_th)) if np.any(e_mask) else None,
        "peak_zt_clock_h": _to_json_list(peak_zt_clock),
        "peak_zt_V_h": _to_json_list(peak_zt_V),
        "V_M_peak_zt_h": _safe_circ_mean_zt(peak_zt_V[m_mask]),
        "V_E_peak_zt_h": _safe_circ_mean_zt(peak_zt_V[e_mask]),
        "R_M_mean": _safe_mean(R_M),
        "R_E_mean": _safe_mean(R_E),
        "R_var_all": _finite_or_none(variance_ratio_sync(c_w)),
        "R_var_M": _finite_or_none(variance_ratio_sync(c_w[m_mask])) if np.any(m_mask) else None,
        "R_var_E": _finite_or_none(variance_ratio_sync(c_w[e_mask])) if np.any(e_mask) else None,
        "delta_ME_clock_mean_rad": _safe_circ_mean_rad(delta_ME),
        "delta_ME_clock_locking_R": _safe_circ_resultant(delta_ME),
        "delta_ME_elec_mean_rad": delta_elec_rad,
        "delta_ME_elec_mean_h": delta_elec_h,
        "delta_ME_elec_locking_R": _safe_circ_resultant(delta_ME_elec),
    }

    series = {
        "t": t_w,
        "R_M": R_M,
        "R_E": R_E,
        "delta_ME_clock": delta_ME,
        "delta_ME_elec": delta_ME_elec,
    }
    return metrics, series


def analyze_trajectory(
    aux: dict[str, np.ndarray],
    config: ExperimentConfig,
) -> tuple[dict[str, Any], dict[str, np.ndarray]]:
    """Run full-trajectory phase tracking plus LD and DD window diagnostics."""
    t = aux["t"]
    c_N = aux["c_N"]
    V = aux["V"]
    a = aux["a"]
    is_morning = aux["is_morning"].astype(bool)
    ls = build_light_schedule(config.light)
    ac = config.analysis

    n_cells = c_N.shape[0]
    m_mask = is_morning
    e_mask = ~m_mask

    # Full-time phase coherence curves for plotting
    clock_peaks = [
        detect_peaks_refined(t, c_N[i], ac.min_peak_distance_hours, ac.min_peak_prominence)
        for i in range(n_cells)
    ]
    volt_peaks = [
        detect_peaks_refined(t, V[i], ac.min_peak_distance_hours, min_prominence=0.5)
        for i in range(n_cells)
    ]
    theta_clock = np.vstack([peak_interpolated_phase(t, p) for p in clock_peaks])
    theta_volt = np.vstack([peak_interpolated_phase(t, p) for p in volt_peaks])

    R_M_full, phi_M_full = _subgroup_kuramoto(theta_clock[m_mask])
    R_E_full, phi_E_full = _subgroup_kuramoto(theta_clock[e_mask])
    delta_ME_clock_full = _wrap_pi(phi_E_full - phi_M_full)

    _, phi_M_v = _subgroup_kuramoto(theta_volt[m_mask])
    _, phi_E_v = _subgroup_kuramoto(theta_volt[e_mask])
    delta_ME_elec_full = _wrap_pi(phi_E_v - phi_M_v)

    v_th = float(config.activity.V_th)
    windows: dict[str, Any] = {}
    if ls.mode in ("LD", "LD_to_DD") and ls.t_dd_start > ls.t_ld_start:
        t_ld_end = ls.t_dd_start
        t_ld_win_start = max(ls.t_ld_start, t_ld_end - ac.ld_analysis_days * 24.0)
        ld_metrics, _ = analyze_window(
            t,
            c_N,
            V,
            a,
            is_morning,
            t_ld_win_start,
            t_ld_end,
            ac.min_peak_distance_hours,
            ac.min_peak_prominence,
            t_ref_zt0=ls.t_ld_start,
            V_th=v_th,
        )
        windows["LD"] = ld_metrics

    if ls.mode in ("DD", "LD_to_DD") and ls.t_end > ls.t_dd_start:
        t_dd_end = ls.t_end
        t_dd_win_start = max(ls.t_dd_start, t_dd_end - ac.dd_analysis_days * 24.0)
        dd_metrics, _ = analyze_window(
            t,
            c_N,
            V,
            a,
            is_morning,
            t_dd_win_start,
            t_dd_end,
            ac.min_peak_distance_hours,
            ac.min_peak_prominence,
            t_ref_zt0=ls.t_ld_start,
            V_th=v_th,
        )
        windows["DD"] = dd_metrics

    if ls.mode == "LL":
        t_ll_win_start = max(0.0, ls.t_end - ac.dd_analysis_days * 24.0)
        ll_metrics, _ = analyze_window(
            t,
            c_N,
            V,
            a,
            is_morning,
            t_ll_win_start,
            ls.t_end,
            ac.min_peak_distance_hours,
            ac.min_peak_prominence,
            t_ref_zt0=0.0,
            V_th=v_th,
        )
        windows["LL"] = ll_metrics

    metrics_out: dict[str, Any] = {
        "experiment": config.name,
        "fingerprint": config.fingerprint(),
        "n_total": int(n_cells),
        "n_M": int(np.sum(m_mask)),
        "n_E": int(np.sum(e_mask)),
        "light_mode": ls.mode,
        "t_ld_start_h": ls.t_ld_start,
        "t_dd_start_h": ls.t_dd_start,
        "t_end_h": ls.t_end,
        "windows": windows,
    }

    analysis_arrays = {
        "t": t,
        "theta_clock": theta_clock,
        "theta_volt": theta_volt,
        "R_M": R_M_full,
        "R_E": R_E_full,
        "delta_ME_clock": delta_ME_clock_full,
        "delta_ME_elec": delta_ME_elec_full,
    }
    return metrics_out, analysis_arrays


def save_analysis(
    run_dir: str | Path,
    metrics: dict[str, Any],
    analysis_arrays: dict[str, np.ndarray],
) -> None:
    out_dir = Path(run_dir)
    with (out_dir / "metrics.json").open("w", encoding="utf-8") as f:
        json.dump(metrics, f, indent=2, ensure_ascii=False)
    np.savez_compressed(out_dir / "analysis.npz", **analysis_arrays)


def _to_json_list(arr: np.ndarray) -> list[float | None]:
    return [float(v) if np.isfinite(v) else None for v in arr]


def _finite_or_none(val: float) -> float | None:
    return float(val) if np.isfinite(val) else None
