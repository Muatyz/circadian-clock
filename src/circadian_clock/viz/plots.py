"""Pure plotting utilities reading arrays.npz, analysis.npz, metrics.json, and resolved_config.yaml."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np

from circadian_clock.config import ExperimentConfig
from circadian_clock.protocols.light import build_light_schedule

M_COLOR = "#D95F02"  # Morning cells (s-LNv): warm vermilion/orange
E_COLOR = "#1F78B4"  # Evening cells (LNd): steel blue
LIGHT_SHADE = "#FFF5CC"
DARK_SHADE = "#EFEFF4"


def _apply_style() -> None:
    plt.rcParams.update(
        {
            "font.size": 10,
            "axes.titlesize": 11,
            "axes.labelsize": 10,
            "legend.fontsize": 8.5,
            "xtick.labelsize": 9,
            "ytick.labelsize": 9,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "figure.dpi": 150,
            "savefig.dpi": 200,
        }
    )


def _shade_light_dark(ax: plt.Axes, cfg: ExperimentConfig) -> None:
    ls = build_light_schedule(cfg.light)
    ax.axvspan(0.0, ls.t_end, color=DARK_SHADE, alpha=0.55, zorder=0)
    for t_on, t_off in ls.light_intervals:
        ax.axvspan(t_on, t_off, color=LIGHT_SHADE, alpha=0.85, zorder=0)
    if ls.mode == "LD_to_DD" and 0.0 < ls.t_dd_start < ls.t_end:
        ax.axvline(ls.t_dd_start, color="#333333", linestyle="--", linewidth=1.2, zorder=3)


def _load_run(run_dir: Path) -> tuple[ExperimentConfig, dict[str, np.ndarray], dict[str, np.ndarray], dict[str, Any]]:
    cfg = ExperimentConfig.from_yaml(run_dir / "resolved_config.yaml")
    arrays = dict(np.load(run_dir / "arrays.npz", allow_pickle=False))
    analysis = dict(np.load(run_dir / "analysis.npz", allow_pickle=False))
    with (run_dir / "metrics.json").open("r", encoding="utf-8") as f:
        metrics = json.load(f)
    return cfg, arrays, analysis, metrics


def _select_trace_indices(is_m: np.ndarray, max_traces: int = 12) -> tuple[np.ndarray, np.ndarray, bool]:
    """Select representative M and E trace indices so large-N plots remain uncluttered."""
    m_all = np.where(is_m)[0]
    e_all = np.where(~is_m)[0]
    n_tot = is_m.size
    if n_tot <= max_traces:
        return m_all, e_all, False

    if m_all.size > 0 and e_all.size > 0:
        n_m_show = max(1, min(m_all.size, round(max_traces * m_all.size / n_tot)))
        n_e_show = max(1, min(e_all.size, max_traces - n_m_show))
    elif m_all.size > 0:
        n_m_show, n_e_show = min(m_all.size, max_traces), 0
    else:
        n_m_show, n_e_show = 0, min(e_all.size, max_traces)

    m_sel = m_all[np.linspace(0, m_all.size - 1, n_m_show, dtype=int)] if n_m_show > 0 else np.array([], dtype=int)
    e_sel = e_all[np.linspace(0, e_all.size - 1, n_e_show, dtype=int)] if n_e_show > 0 else np.array([], dtype=int)
    return m_sel, e_sel, True


def _hist_bins(p_lo: float, p_hi: float, n_samples: int) -> np.ndarray:
    """Choose clean bin edges scaling smoothly from small N (~10) to large N (50-500+)."""
    n_bins = min(max(18, int(np.sqrt(max(n_samples, 1)) * 2.8)), 34)
    return np.linspace(p_lo, p_hi, n_bins + 1)


def plot_clock_trajectories(
    cfg: ExperimentConfig,
    arrays: dict[str, np.ndarray],
    metrics: dict[str, Any],
    out_path: Path,
) -> None:
    """Plot LD -> DD molecular clock (c_N) and membrane potential (V) trajectories (Diambra Fig. 2/6 style)."""
    _apply_style()
    t = arrays["t"]
    c_N = arrays["c_N"]
    V = arrays["V"]
    is_m = arrays["is_morning"].astype(bool)
    is_e = ~is_m
    ls = build_light_schedule(cfg.light)
    m_sel, e_sel, subsampled = _select_trace_indices(is_m, max_traces=10)

    fig, axes = plt.subplots(2, 1, figsize=(11.5, 6.4), sharex=True)

    # Top panel: nuclear PER-TIM complex c_i^(N)
    ax0 = axes[0]
    _shade_light_dark(ax0, cfg)
    for idx in m_sel:
        ax0.plot(t, c_N[idx], color=M_COLOR, alpha=0.45, linewidth=0.95)
    for idx in e_sel:
        ax0.plot(t, c_N[idx], color=E_COLOR, alpha=0.45, linewidth=0.95)
    if np.any(is_m):
        ax0.plot(t, np.mean(c_N[is_m], axis=0), color=M_COLOR, linewidth=2.2, label=f"M mean (n={int(np.sum(is_m))})")
    if np.any(is_e):
        ax0.plot(t, np.mean(c_N[is_e], axis=0), color=E_COLOR, linewidth=2.2, label=f"E mean (n={int(np.sum(is_e))})")
    ax0.plot(t, np.mean(c_N, axis=0), color="#111111", linestyle=":", linewidth=1.8, label="All mean")

    dd_info = metrics["windows"].get("DD", {})
    r_m = dd_info.get("R_M_mean")
    r_e = dd_info.get("R_E_mean")
    r_var = dd_info.get("R_var_all")
    stat_parts = []
    if r_m is not None:
        stat_parts.append(f"R_M={r_m:.3f}")
    if r_e is not None:
        stat_parts.append(f"R_E={r_e:.3f}")
    if r_var is not None:
        stat_parts.append(f"R_var={r_var:.3f}")
    if subsampled:
        stat_parts.append(f"{m_sel.size + e_sel.size}/{is_m.size} traces")
    stat_str = " | ".join(stat_parts)
    ax0.set_ylabel(r"Nuclear PER-TIM $c_i^{(N)}$ (nM)")
    ax0.set_title(f"{cfg.name}: Molecular Clock & Membrane Potential ({ls.mode})" + (f"  [{stat_str}]" if stat_str else ""))
    y0_lo, y0_hi = ax0.get_ylim()
    ax0.set_ylim(y0_lo, y0_hi * 1.16)
    ax0.legend(loc="upper right", frameon=True, framealpha=0.88, ncol=3)

    if ls.mode == "LD_to_DD" and 0.0 < ls.t_dd_start < ls.t_end:
        y_top = ax0.get_ylim()[1]
        ax0.text(0.5 * ls.t_dd_start, y_top * 0.96, "LD (12:12)", ha="center", va="top", fontsize=9, fontweight="bold", color="#665500")
        ax0.text(
            ls.t_dd_start + 0.18 * (ls.t_end - ls.t_dd_start),
            y_top * 0.96,
            "DD (Constant Darkness)",
            ha="center",
            va="top",
            fontsize=9,
            fontweight="bold",
            color="#333344",
        )

    # Bottom panel: Resting membrane potential V_i (mV)
    ax1 = axes[1]
    _shade_light_dark(ax1, cfg)
    for idx in m_sel:
        ax1.plot(t, V[idx], color=M_COLOR, alpha=0.45, linewidth=0.95)
    for idx in e_sel:
        ax1.plot(t, V[idx], color=E_COLOR, alpha=0.45, linewidth=0.95)
    if np.any(is_m):
        ax1.plot(t, np.mean(V[is_m], axis=0), color=M_COLOR, linewidth=2.0, label="M mean RMP")
    if np.any(is_e):
        ax1.plot(t, np.mean(V[is_e], axis=0), color=E_COLOR, linewidth=2.0, label="E mean RMP")
    ax1.axhline(cfg.activity.V_th, color="#555555", linestyle=":", linewidth=1.1, label=f"V_th ({cfg.activity.V_th:.1f} mV)")
    y1_lo, y1_hi = ax1.get_ylim()
    ax1.set_ylim(y1_lo, y1_hi + 2.2)
    ax1.set_ylabel(r"Membrane Potential $V_i$ (mV)")
    ax1.set_xlabel("Time (h)")
    ax1.set_xlim(0.0, ls.t_end)
    ax1.set_xticks(np.arange(0.0, ls.t_end + 1.0, 24.0))
    ax1.legend(loc="upper right", frameon=True, framealpha=0.88, ncol=3)

    fig.tight_layout()
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)


def plot_period_histogram(
    cfg: ExperimentConfig,
    arrays: dict[str, np.ndarray],
    metrics: dict[str, Any],
    out_path: Path,
    xlim: tuple[float, float] | None = None,
) -> None:
    """Plot DD free-running period distribution histogram (Gonze Fig. 1A/C style)."""
    _apply_style()
    win_key = "DD" if "DD" in metrics["windows"] else next(iter(metrics["windows"]))
    w = metrics["windows"][win_key]
    periods = np.array([np.nan if v is None else float(v) for v in w["periods_mean_h"]], dtype=float)
    is_m = arrays["is_morning"].astype(bool)

    p_m = periods[is_m & np.isfinite(periods)]
    p_e = periods[(~is_m) & np.isfinite(periods)]
    p_all = periods[np.isfinite(periods)]

    fig, ax = plt.subplots(figsize=(6.8, 4.4))
    if p_all.size > 0:
        lo = xlim[0] if xlim is not None else min(float(np.min(p_all)) - 0.6, 21.5)
        hi = xlim[1] if xlim is not None else max(float(np.max(p_all)) + 0.6, 27.5)
        bins = _hist_bins(lo, hi, p_all.size)
        data_groups = []
        colors = []
        labels = []
        if p_m.size > 0:
            data_groups.append(p_m)
            colors.append(M_COLOR)
            labels.append(f"M cells (n={p_m.size}, mean={np.mean(p_m):.2f} +/- {np.std(p_m):.2f} h)")
        if p_e.size > 0:
            data_groups.append(p_e)
            colors.append(E_COLOR)
            labels.append(f"E cells (n={p_e.size}, mean={np.mean(p_e):.2f} +/- {np.std(p_e):.2f} h)")
        ax.hist(data_groups, bins=bins, stacked=True, color=colors, edgecolor="#222222", alpha=0.82, label=labels)
        ax.axvline(float(np.mean(p_all)), color="#111111", linestyle="--", linewidth=1.6, label=f"All mean = {np.mean(p_all):.2f} +/- {np.std(p_all):.2f} h")
        # Rug ticks only for small N so large populations stay visually clean
        if p_all.size <= 30:
            y_rug = -0.18
            if p_m.size > 0:
                ax.scatter(p_m, np.full_like(p_m, y_rug), color=M_COLOR, marker="^", s=45, zorder=4, clip_on=False)
            if p_e.size > 0:
                ax.scatter(p_e, np.full_like(p_e, y_rug), color=E_COLOR, marker="o", s=40, zorder=4, clip_on=False)
            y_bottom = -0.35
        else:
            y_bottom = 0.0
        ax.set_xlim(lo, hi)
        _, y_hi = ax.get_ylim()
        ax.set_ylim(bottom=y_bottom, top=max(y_hi * 1.38, 2.5))
        ax.yaxis.set_major_locator(MaxNLocator(integer=True))
        leg_loc = "upper left" if float(np.mean(p_all)) > 0.5 * (lo + hi) else "upper right"
    else:
        leg_loc = "upper right"

    ax.set_xlabel(f"{win_key} Free-Running Period T_i (h)")
    ax.set_ylabel("Neuron Count")
    ax.set_title(f"{cfg.name}: {win_key} Period Distribution (N={p_all.size})")
    ax.legend(loc=leg_loc, frameon=True, framealpha=0.9)
    fig.tight_layout()
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)


def plot_coherence_and_phase(
    cfg: ExperimentConfig,
    analysis: dict[str, np.ndarray],
    out_path: Path,
) -> None:
    """Plot subgroup Kuramoto coherence R^M(t), R^E(t) and inter-group phase difference Delta^{ME}(t)."""
    _apply_style()
    t = analysis["t"]
    R_M = analysis["R_M"]
    R_E = analysis["R_E"]
    d_clk = analysis["delta_ME_clock"] * 12.0 / np.pi  # convert rad to circadian hours (-12, 12]
    d_elec = analysis["delta_ME_elec"] * 12.0 / np.pi
    ls = build_light_schedule(cfg.light)

    fig, axes = plt.subplots(2, 1, figsize=(10.5, 5.6), sharex=True)

    ax0 = axes[0]
    _shade_light_dark(ax0, cfg)
    if np.any(np.isfinite(R_M)):
        ax0.plot(t, R_M, color=M_COLOR, linewidth=2.0, label=r"$R^{\mathrm{M}}(t)$ (M subgroup)")
    if np.any(np.isfinite(R_E)):
        ax0.plot(t, R_E, color=E_COLOR, linewidth=2.0, label=r"$R^{\mathrm{E}}(t)$ (E subgroup)")
    ax0.set_ylim(-0.05, 1.08)
    ax0.set_ylabel("Kuramoto Coherence R(t)")
    ax0.set_title(f"{cfg.name}: Subgroup Synchronization & M-E Phase Difference")
    ax0.legend(loc="lower left", frameon=True, framealpha=0.9)

    ax1 = axes[1]
    _shade_light_dark(ax1, cfg)
    if np.any(np.isfinite(d_clk)):
        ax1.plot(t, d_clk, color="#222222", linewidth=1.8, label=r"$\Delta^{\mathrm{ME}}$ (Clock $c^{(N)}$)")
    if np.any(np.isfinite(d_elec)):
        ax1.plot(t, d_elec, color="#6A3D9A", linestyle="--", linewidth=1.6, label=r"$\Delta^{\mathrm{ME,elec}}$ (RMP $V$)")
    ax1.axhline(0.0, color="#888888", linestyle=":", linewidth=1.0)
    ax1.set_ylim(-12.5, 12.5)
    ax1.set_yticks([-12, -6, 0, 6, 12])
    ax1.set_ylabel("Phase Lag E - M (h)")
    ax1.set_xlabel("Time (h)")
    ax1.set_xlim(0.0, ls.t_end)
    ax1.set_xticks(np.arange(0.0, ls.t_end + 1.0, 24.0))
    ax1.legend(loc="upper right", frameon=True, framealpha=0.9)

    fig.tight_layout()
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)


def plot_electrophysiology(
    cfg: ExperimentConfig,
    arrays: dict[str, np.ndarray],
    metrics: dict[str, Any],
    out_path: Path,
) -> None:
    """Plot membrane potential V_i(t), supra-threshold active windows, firing-rate envelope a_i(t), and 48h zoom."""
    _apply_style()
    t = arrays["t"]
    V = arrays["V"]
    a = arrays["a"]
    u = arrays["u"]
    r_pdf = arrays["r_pdf"]
    is_m = arrays["is_morning"].astype(bool)
    is_e = ~is_m
    ls = build_light_schedule(cfg.light)
    v_th = float(cfg.activity.V_th)
    m_sel, e_sel, subsampled = _select_trace_indices(is_m, max_traces=10)

    has_m = bool(np.any(is_m))
    has_e = bool(np.any(is_e))
    V_m_mean = np.mean(V[is_m], axis=0) if has_m else None
    V_e_mean = np.mean(V[is_e], axis=0) if has_e else None
    a_m_mean = np.mean(a[is_m], axis=0) if has_m else None
    a_e_mean = np.mean(a[is_e], axis=0) if has_e else None
    u_m_mean = np.mean(u[is_m], axis=0) if has_m else None
    u_e_mean = np.mean(u[is_e], axis=0) if has_e else None

    fig, axes = plt.subplots(3, 1, figsize=(11.8, 8.6))

    # Panel 1: Full-time RMP V_i(t) with supra-threshold shading
    ax0 = axes[0]
    _shade_light_dark(ax0, cfg)
    for idx in m_sel:
        ax0.plot(t, V[idx], color=M_COLOR, alpha=0.35, linewidth=0.85)
    for idx in e_sel:
        ax0.plot(t, V[idx], color=E_COLOR, alpha=0.35, linewidth=0.85)
    if V_m_mean is not None:
        ax0.plot(t, V_m_mean, color=M_COLOR, linewidth=2.1, label=f"M mean RMP (n={int(np.sum(is_m))})")
        ax0.fill_between(t, v_th, V_m_mean, where=(V_m_mean > v_th), color=M_COLOR, alpha=0.16)
    if V_e_mean is not None:
        ax0.plot(t, V_e_mean, color=E_COLOR, linewidth=2.1, label=f"E mean RMP (n={int(np.sum(is_e))})")
        ax0.fill_between(t, v_th, V_e_mean, where=(V_e_mean > v_th), color=E_COLOR, alpha=0.16)
    ax0.axhline(v_th, color="#222222", linestyle="--", linewidth=1.2, label=f"Threshold $V^{{\\mathrm{{th}}}}={v_th:.1f}$ mV")

    dd_w = metrics["windows"].get("DD") or next(iter(metrics["windows"].values()))
    stat_bits = []
    if dd_w.get("supra_threshold_frac_M") is not None:
        stat_bits.append(f"M active={100.0 * dd_w['supra_threshold_frac_M']:.0f}%")
    if dd_w.get("supra_threshold_frac_E") is not None:
        stat_bits.append(f"E active={100.0 * dd_w['supra_threshold_frac_E']:.0f}%")
    if dd_w.get("delta_ME_elec_mean_h") is not None:
        stat_bits.append(f"$\\Delta^{{\\mathrm{{ME,elec}}}}={dd_w['delta_ME_elec_mean_h']:+.1f}$ h")
    if subsampled:
        stat_bits.append(f"{m_sel.size + e_sel.size}/{is_m.size} traces")
    ax0.set_title(f"{cfg.name}: Resting Membrane Potential $V_i(t)$ & Supra-Threshold Firing Windows  [{' | '.join(stat_bits)}]")
    ax0.set_ylabel("RMP $V_i$ (mV)")
    ax0.set_xlim(0.0, ls.t_end)
    ax0.set_xticks(np.arange(0.0, ls.t_end + 1.0, 24.0))
    y0_lo, y0_hi = ax0.get_ylim()
    ax0.set_ylim(y0_lo, y0_hi + 2.6)
    ax0.legend(loc="upper right", frameon=True, framealpha=0.9, ncol=3)
    if ls.mode == "LD_to_DD" and 0.0 < ls.t_dd_start < ls.t_end:
        y_top = ax0.get_ylim()[1]
        ax0.text(0.5 * ls.t_dd_start, y_top - 0.5, "LD (12:12)", ha="center", va="top", fontsize=8.5, fontweight="bold", color="#665500")
        ax0.text(ls.t_dd_start + 5.0, y_top - 0.5, "DD", ha="left", va="top", fontsize=8.5, fontweight="bold", color="#333344")

    # Panel 2: Firing-rate envelope a_i(t) (proxy for spike density) + slow Ca2+ u_i(t) + PDFR r_pdf
    ax1 = axes[1]
    _shade_light_dark(ax1, cfg)
    for idx in m_sel:
        ax1.plot(t, a[idx], color=M_COLOR, alpha=0.28, linewidth=0.8)
    for idx in e_sel:
        ax1.plot(t, a[idx], color=E_COLOR, alpha=0.28, linewidth=0.8)
    if a_m_mean is not None:
        ax1.plot(t, a_m_mean, color=M_COLOR, linewidth=2.1, label=r"M firing rate $a_{\mathrm{M}}(t)$")
    if a_e_mean is not None:
        ax1.plot(t, a_e_mean, color=E_COLOR, linewidth=2.1, label=r"E firing rate $a_{\mathrm{E}}(t)$")
    if u_m_mean is not None:
        ax1.plot(t, u_m_mean, color=M_COLOR, linestyle="--", linewidth=1.3, alpha=0.85, label=r"M slow $\mathrm{Ca}^{2+}$ $u_{\mathrm{M}}$")
    if u_e_mean is not None:
        ax1.plot(t, u_e_mean, color=E_COLOR, linestyle="--", linewidth=1.3, alpha=0.85, label=r"E slow $\mathrm{Ca}^{2+}$ $u_{\mathrm{E}}$")
    if r_pdf.size > 0 and float(np.max(r_pdf)) > 1e-4:
        ax1.plot(t, np.mean(r_pdf, axis=0), color="#7C3AED", linestyle=":", linewidth=1.8, label=r"Mean PDFR $r^{\mathrm{PDF}}(t)$")
    ax1.set_ylabel("Normalized Activity [0, 1]")
    ax1.set_xlabel("Time (h)")
    ax1.set_xlim(0.0, ls.t_end)
    ax1.set_xticks(np.arange(0.0, ls.t_end + 1.0, 24.0))
    ax1.set_ylim(-0.04, 1.24)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.9, ncol=3)

    # Panel 3: Zoomed 48-hour cycle around LD->DD transition (or final 48 h) showing dawn/dusk antiphase detail
    ax2 = axes[2]
    if ls.mode == "LD_to_DD" and ls.t_dd_start >= 24.0 and ls.t_end - ls.t_dd_start >= 24.0:
        z_start = ls.t_dd_start - 24.0
        z_end = ls.t_dd_start + 24.0
        zoom_title = f"48 h Zoom around LD -> DD Transition ({z_start:.0f}-{z_end:.0f} h): M Dawn Active vs E Dusk Active"
    else:
        z_end = float(ls.t_end)
        z_start = max(0.0, z_end - 48.0)
        zoom_title = f"48 h Zoom ({z_start:.0f}-{z_end:.0f} h): M vs E Antiphase RMP & Firing-Rate Envelope"

    zmask = (t >= z_start - 1e-9) & (t <= z_end + 1e-9)
    tz = t[zmask]
    _shade_light_dark(ax2, cfg)
    if V_m_mean is not None:
        ax2.plot(tz, V_m_mean[zmask], color=M_COLOR, linewidth=2.3, label=r"M mean $V_{\mathrm{M}}$ (mV)")
        ax2.fill_between(tz, v_th, V_m_mean[zmask], where=(V_m_mean[zmask] > v_th), color=M_COLOR, alpha=0.20, label="M supra-threshold (tonic spike window)")
    if V_e_mean is not None:
        ax2.plot(tz, V_e_mean[zmask], color=E_COLOR, linewidth=2.3, label=r"E mean $V_{\mathrm{E}}$ (mV)")
        ax2.fill_between(tz, v_th, V_e_mean[zmask], where=(V_e_mean[zmask] > v_th), color=E_COLOR, alpha=0.20, label="E supra-threshold (tonic spike window)")
    ax2.axhline(v_th, color="#222222", linestyle="--", linewidth=1.2)
    ax2.set_xlim(z_start, z_end)
    ax2.set_xticks(np.arange(z_start, z_end + 0.1, 6.0))
    z_lo, z_hi = ax2.get_ylim()
    ax2.set_ylim(z_lo, z_hi + 2.8)
    ax2.set_ylabel("RMP $V_i$ (mV)")
    ax2.set_xlabel("Time (h)  [ticks every 6 h; dawn at multiples of 24 h, dusk at +12 h]")
    ax2.set_title(zoom_title)

    # Secondary axis for firing-rate envelope a(t) on zoomed panel
    ax2_r = ax2.twinx()
    ax2_r.spines["top"].set_visible(False)
    if a_m_mean is not None:
        ax2_r.plot(tz, a_m_mean[zmask], color=M_COLOR, linestyle=":", linewidth=1.8, label=r"$a_{\mathrm{M}}$ (rate)")
    if a_e_mean is not None:
        ax2_r.plot(tz, a_e_mean[zmask], color=E_COLOR, linestyle=":", linewidth=1.8, label=r"$a_{\mathrm{E}}$ (rate)")
    ax2_r.set_ylabel("Firing Rate Envelope $a_i(t)$")
    ax2_r.set_ylim(-0.05, 1.25)

    h1, l1 = ax2.get_legend_handles_labels()
    h2, l2 = ax2_r.get_legend_handles_labels()
    ax2.legend(h1 + h2, l1 + l2, loc="upper right", frameon=True, framealpha=0.9, ncol=3, fontsize=8.0)

    fig.tight_layout()
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)


def plot_run(run_dir: str | Path) -> list[Path]:
    """Generate all standard figures for a completed run directory."""
    rdir = Path(run_dir)
    fig_dir = rdir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    cfg, arrays, analysis, metrics = _load_run(rdir)

    outputs: list[Path] = []
    p1 = fig_dir / "clock_trajectories_ld_dd.png"
    plot_clock_trajectories(cfg, arrays, metrics, p1)
    outputs.append(p1)

    p2 = fig_dir / "period_histogram.png"
    plot_period_histogram(cfg, arrays, metrics, p2)
    outputs.append(p2)

    p3 = fig_dir / "coherence_and_phase.png"
    plot_coherence_and_phase(cfg, analysis, p3)
    outputs.append(p3)

    p4 = fig_dir / "electrophysiology_rmp_activity.png"
    plot_electrophysiology(cfg, arrays, metrics, p4)
    outputs.append(p4)
    return outputs


def plot_comparison(
    uncoupled_dir: str | Path,
    coupled_dir: str | Path,
    out_dir: str | Path,
) -> Path:
    """Create a 2x2 side-by-side comparison figure for Uncoupled vs Coupled (Diambra + Gonze style)."""
    _apply_style()
    u_cfg, u_arr, _, u_met = _load_run(Path(uncoupled_dir))
    c_cfg, c_arr, _, c_met = _load_run(Path(coupled_dir))

    # Shared period histogram x-limits across uncoupled and coupled
    u_per = np.array([np.nan if v is None else float(v) for v in u_met["windows"]["DD"]["periods_mean_h"]])
    c_per = np.array([np.nan if v is None else float(v) for v in c_met["windows"]["DD"]["periods_mean_h"]])
    both_p = np.concatenate([u_per[np.isfinite(u_per)], c_per[np.isfinite(c_per)]])
    p_lo = min(float(np.min(both_p)) - 0.8, 21.5)
    p_hi = max(float(np.max(both_p)) + 0.8, 27.5)
    bins = _hist_bins(p_lo, p_hi, max(int(np.sum(np.isfinite(u_per))), int(np.sum(np.isfinite(c_per)))))

    fig, axes = plt.subplots(2, 2, figsize=(13.5, 7.6), gridspec_kw={"width_ratios": [1.85, 1.0]})

    u_m = int(np.sum(u_arr["is_morning"].astype(bool)))
    u_e = int(np.sum(~u_arr["is_morning"].astype(bool)))
    c_m = int(np.sum(c_arr["is_morning"].astype(bool)))
    c_e = int(np.sum(~c_arr["is_morning"].astype(bool)))
    c_target = c_cfg.pdf.pdf_clock_target
    u_noise = f", SDE $\\sigma={u_cfg.noise.sigma_mult:g}$" if u_cfg.noise.mode == "multiplicative" and u_cfg.noise.sigma_mult > 0 else ""
    c_noise = f", SDE $\\sigma={c_cfg.noise.sigma_mult:g}$" if c_cfg.noise.mode == "multiplicative" and c_cfg.noise.sigma_mult > 0 else ""
    rows = [
        (f"Uncoupled ({u_m + u_e} Neurons: {u_m}M + {u_e}E{u_noise})", u_cfg, u_arr, u_met, u_per),
        (f"Coupled [{c_target}] ({c_m + c_e} Neurons: {c_m}M + {c_e}E{c_noise})", c_cfg, c_arr, c_met, c_per),
    ]

    for row_idx, (title, cfg, arr, met, per) in enumerate(rows):
        t = arr["t"]
        c_N = arr["c_N"]
        is_m = arr["is_morning"].astype(bool)
        is_e = ~is_m
        ls = build_light_schedule(cfg.light)
        m_sel, e_sel, subsampled = _select_trace_indices(is_m, max_traces=10)

        # Left column: LD -> DD trajectories
        ax_tr = axes[row_idx, 0]
        _shade_light_dark(ax_tr, cfg)
        for idx in m_sel:
            ax_tr.plot(t, c_N[idx], color=M_COLOR, alpha=0.45, linewidth=0.95)
        for idx in e_sel:
            ax_tr.plot(t, c_N[idx], color=E_COLOR, alpha=0.45, linewidth=0.95)
        ax_tr.plot(t, np.mean(c_N[is_m], axis=0), color=M_COLOR, linewidth=2.1, label="M mean")
        ax_tr.plot(t, np.mean(c_N[is_e], axis=0), color=E_COLOR, linewidth=2.1, label="E mean")
        if subsampled:
            ax_tr.plot([], [], color="#666666", alpha=0.5, linewidth=1.0, label=f"{m_sel.size + e_sel.size}/{is_m.size} traces")
        dd = met["windows"]["DD"]
        ax_tr.set_title(
            f"{title}  |  DD: $R^{{\\mathrm{{M}}}}={dd['R_M_mean']:.3f}$, "
            f"$R^{{\\mathrm{{E}}}}={dd['R_E_mean']:.3f}$, $R_{{\\mathrm{{var}}}}={dd['R_var_all']:.3f}$"
        )
        ax_tr.set_ylabel(r"Nuclear PER-TIM $c_i^{(N)}$ (nM)")
        ax_tr.set_xlim(0.0, ls.t_end)
        ax_tr.set_xticks(np.arange(0.0, ls.t_end + 1.0, 24.0))
        y_lo, y_hi = ax_tr.get_ylim()
        ax_tr.set_ylim(y_lo, y_hi * 1.16)
        if row_idx == 0 and ls.mode == "LD_to_DD" and 0.0 < ls.t_dd_start < ls.t_end:
            y_top = ax_tr.get_ylim()[1]
            ax_tr.text(0.5 * ls.t_dd_start, y_top * 0.96, "LD (12:12)", ha="center", va="top", fontsize=8.5, fontweight="bold", color="#665500")
            ax_tr.text(ls.t_dd_start + 0.18 * (ls.t_end - ls.t_dd_start), y_top * 0.96, "DD", ha="center", va="top", fontsize=8.5, fontweight="bold", color="#333344")
        if row_idx == 1:
            ax_tr.set_xlabel("Time (h)")
        ax_tr.legend(loc="upper right", frameon=True, framealpha=0.88, ncol=3 if subsampled else 2)

        # Right column: DD period histogram
        ax_h = axes[row_idx, 1]
        p_m = per[is_m & np.isfinite(per)]
        p_e = per[is_e & np.isfinite(per)]
        ax_h.hist(
            [p_m, p_e],
            bins=bins,
            stacked=True,
            color=[M_COLOR, E_COLOR],
            edgecolor="#222222",
            alpha=0.84,
            label=[
                f"M: {np.mean(p_m):.2f} +/- {np.std(p_m):.2f} h",
                f"E: {np.mean(p_e):.2f} +/- {np.std(p_e):.2f} h",
            ],
        )
        p_valid = per[np.isfinite(per)]
        ax_h.axvline(float(np.mean(p_valid)), color="#111111", linestyle="--", linewidth=1.5)
        ax_h.set_xlim(p_lo, p_hi)
        _, yh_hi = ax_h.get_ylim()
        ax_h.set_ylim(0.0, max(yh_hi * 1.38, 2.5))
        ax_h.yaxis.set_major_locator(MaxNLocator(integer=True))
        ax_h.set_ylabel("Neuron Count")
        ax_h.set_title(f"DD Period Histogram (mean={np.mean(p_valid):.2f} +/- {np.std(p_valid):.2f} h)")
        if row_idx == 1:
            ax_h.set_xlabel("DD Free-Running Period (h)")
        h_leg_loc = "upper left" if float(np.mean(p_valid)) > 0.5 * (p_lo + p_hi) else "upper right"
        ax_h.legend(loc=h_leg_loc, frameon=True, framealpha=0.9)

    out_path = Path(out_dir) / "uncoupled_vs_coupled_comparison.png"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)
    return out_path
