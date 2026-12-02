"""Experiment runner managing non-overwriting result directories, manifests, and decoupled stages."""

from __future__ import annotations

import datetime as dt
import json
import platform
import sys
from pathlib import Path
from typing import Any

import numpy as np

from circadian_clock import __version__
from circadian_clock.analysis.diagnostics import analyze_trajectory, save_analysis
from circadian_clock.config import ExperimentConfig
from circadian_clock.model.network import CircadianNetwork
from circadian_clock.solvers.ode import simulate_network
from circadian_clock.viz.plots import plot_run


def create_run_dir(
    config: ExperimentConfig,
    results_root: str | Path = "results",
    tag: str | None = None,
) -> Path:
    """Create a unique, non-overwriting directory results/<experiment>/<date>[_<tag>]--cfg-<hash>."""
    date_str = dt.datetime.now().strftime("%Y%m%d")
    fp = config.fingerprint()
    prefix = f"{date_str}_{tag}" if tag else date_str
    base = Path(results_root) / config.name / f"{prefix}--cfg-{fp}"
    if not base.exists():
        base.mkdir(parents=True, exist_ok=False)
        return base
    # Never silently overwrite an existing run directory
    suffix = 2
    while True:
        cand = Path(results_root) / config.name / f"{prefix}--cfg-{fp}_r{suffix}"
        if not cand.exists():
            cand.mkdir(parents=True, exist_ok=False)
            return cand
        suffix += 1


def run_simulation_stage(
    config: ExperimentConfig,
    results_root: str | Path = "results",
    tag: str | None = None,
    show_progress: bool = False,
) -> Path:
    """Run ODE/SDE simulation and save resolved_config.yaml, arrays.npz, and manifest.json."""
    run_dir = create_run_dir(config, results_root=results_root, tag=tag)
    config.save_yaml(run_dir / "resolved_config.yaml")

    network = CircadianNetwork(config)
    sim = simulate_network(network, show_progress=show_progress)

    manifest: dict[str, Any] = {
        "package_version": __version__,
        "created_at": dt.datetime.now().isoformat(timespec="seconds"),
        "python_version": sys.version.split()[0],
        "platform": platform.platform(),
        "experiment": config.name,
        "fingerprint": config.fingerprint(),
        "state_dim": network.layout.dim,
        "solver_success": sim.success,
        "solver_message": sim.message,
        "elapsed_seconds": round(sim.elapsed_seconds, 4),
        "total_nfev": sim.total_nfev,
        "min_state_value": sim.min_state_value,
        "clamp_count": sim.clamp_count,
        "heterogeneity_recorded": {
            k: [float(x) for x in v] for k, v in network.heterogeneity_factors.items()
        },
    }
    with (run_dir / "manifest.json").open("w", encoding="utf-8") as f:
        json.dump(manifest, f, indent=2, ensure_ascii=False)

    if not sim.success:
        raise RuntimeError(f"Simulation failed: {sim.message}")

    np.savez_compressed(run_dir / "arrays.npz", **sim.aux)
    return run_dir


def run_analysis_stage(run_dir: str | Path) -> dict[str, Any]:
    """Read arrays.npz + resolved_config.yaml and save structured metrics.json + analysis.npz."""
    rdir = Path(run_dir)
    cfg = ExperimentConfig.from_yaml(rdir / "resolved_config.yaml")
    aux = dict(np.load(rdir / "arrays.npz", allow_pickle=False))
    metrics, analysis_arrays = analyze_trajectory(aux, cfg)
    save_analysis(rdir, metrics, analysis_arrays)
    return metrics


def run_full_experiment(
    config: ExperimentConfig,
    results_root: str | Path = "results",
    tag: str | None = None,
    show_progress: bool = False,
) -> tuple[Path, dict[str, Any], list[Path]]:
    """Execute simulate -> analyze -> plot as decoupled stages."""
    run_dir = run_simulation_stage(
        config, results_root=results_root, tag=tag, show_progress=show_progress
    )
    metrics = run_analysis_stage(run_dir)
    figs = plot_run(run_dir)
    return run_dir, metrics, figs
