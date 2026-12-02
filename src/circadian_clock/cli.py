"""Command-line interface for circadian-clock."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from circadian_clock.config import ExperimentConfig
from circadian_clock.runner import run_analysis_stage, run_full_experiment, run_simulation_stage
from circadian_clock.viz.plots import plot_comparison, plot_run


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="circadian-clock",
        description="Multiscale Drosophila circadian clock network simulator.",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_run = sub.add_parser("run", help="Run simulate -> analyze -> plot from a YAML config.")
    p_run.add_argument("--config", required=True, help="Path to experiment YAML config.")
    p_run.add_argument("--results-root", default="results", help="Base results directory.")
    p_run.add_argument("--tag", default=None, help="Optional human-readable run tag.")
    p_run.add_argument("--no-progress", action="store_true", help="Disable progress bar and ETA output.")

    p_sim = sub.add_parser("simulate", help="Run ODE/SDE simulation only.")
    p_sim.add_argument("--config", required=True, help="Path to experiment YAML config.")
    p_sim.add_argument("--results-root", default="results", help="Base results directory.")
    p_sim.add_argument("--tag", default=None, help="Optional human-readable run tag.")
    p_sim.add_argument("--no-progress", action="store_true", help="Disable progress bar and ETA output.")

    p_ana = sub.add_parser("analyze", help="Compute diagnostics from a simulated run directory.")
    p_ana.add_argument("--run", required=True, help="Path to existing run directory.")

    p_plt = sub.add_parser("plot", help="Render figures from an analyzed run directory.")
    p_plt.add_argument("--run", required=True, help="Path to existing run directory.")

    p_cmp = sub.add_parser("compare", help="Plot side-by-side uncoupled vs coupled comparison.")
    p_cmp.add_argument("--uncoupled", required=True, help="Uncoupled run directory.")
    p_cmp.add_argument("--coupled", required=True, help="Coupled run directory.")
    p_cmp.add_argument("--out", required=True, help="Output directory for comparison figure.")

    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    if args.command == "run":
        cfg = ExperimentConfig.from_yaml(args.config)
        run_dir, metrics, figs = run_full_experiment(
            cfg,
            results_root=args.results_root,
            tag=args.tag,
            show_progress=not args.no_progress,
        )
        print(f"Run completed: {run_dir}")
        for key, win in metrics["windows"].items():
            t_mean = win["period_all_mean_h"]
            t_std = win["period_all_std_h"]
            t_str = f"{t_mean:.3f} +/- {t_std:.3f} h" if t_mean is not None and t_std is not None else "N/A"
            print(
                f"  [{key}] T_all={t_str} | "
                f"R_M={win['R_M_mean']} | R_E={win['R_E_mean']} | R_var={win['R_var_all']}"
            )
        for fp in figs:
            print(f"  Figure: {fp}")
        return 0

    if args.command == "simulate":
        cfg = ExperimentConfig.from_yaml(args.config)
        run_dir = run_simulation_stage(
            cfg,
            results_root=args.results_root,
            tag=args.tag,
            show_progress=not args.no_progress,
        )
        print(f"Simulation saved: {run_dir}")
        return 0

    if args.command == "analyze":
        metrics = run_analysis_stage(Path(args.run))
        print(json.dumps(metrics["windows"], indent=2))
        return 0

    if args.command == "plot":
        figs = plot_run(Path(args.run))
        for fp in figs:
            print(f"Figure: {fp}")
        return 0

    if args.command == "compare":
        out_fig = plot_comparison(args.uncoupled, args.coupled, args.out)
        print(f"Comparison figure: {out_fig}")
        return 0

    parser.error(f"Unknown command: {args.command}")
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
