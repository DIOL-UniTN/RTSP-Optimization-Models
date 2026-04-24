"""Stable command-line interface for the RTSP paper repository."""

from __future__ import annotations

import argparse
import random

from .config import ExperimentConfig
from .constants import OBJECTIVE_WEIGHTS
from .io import save_csv, save_pickle, trace_peak_memory
from .registry import list_public_solvers, resolve_solver


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Run RTSP optimization experiments from the paper repository."
    )
    parser.add_argument(
        "-g",
        "--generation-code",
        dest="gen",
        type=str,
        default="16_2",
        help="Dataset code in the form <lambda>_<windows>, e.g. 16_2.",
    )
    parser.add_argument(
        "-i",
        "--instance",
        dest="instance",
        type=int,
        default=0,
        help="Instance number.",
    )
    parser.add_argument(
        "-p",
        "--period",
        dest="period",
        type=str,
        default="monthly",
        help="Planning period.",
    )
    parser.add_argument(
        "-d",
        "--dataset-folder",
        dest="dataset_folder",
        type=str,
        default="frimodig_instances",
        help="Folder containing the benchmark instances.",
    )
    parser.add_argument(
        "--all",
        dest="all_instances",
        action=argparse.BooleanOptionalAction,
        default=False,
        help="Run all 20 instances for the selected generation code.",
    )
    parser.add_argument(
        "-o",
        "--objective",
        dest="obj",
        type=int,
        default=1,
        choices=sorted(OBJECTIVE_WEIGHTS),
        help="Objective-weight configuration.",
    )
    parser.add_argument(
        "-t",
        "--time-limit",
        dest="time_limit",
        type=int,
        default=3600000,
        help="Time limit passed to the selected solver.",
    )
    parser.add_argument(
        "-s",
        "--seed",
        dest="seed",
        type=int,
        default=198743,
        help="Random seed.",
    )
    parser.add_argument(
        "-f",
        "--solver",
        dest="func",
        type=str,
        default="ortools_CPLEX",
        choices=list_public_solvers(),
        help="Solver or heuristic to run.",
    )
    parser.add_argument(
        "-filename",
        "--instance-file",
        dest="instance_file",
        type=str,
        default="",
        help="Explicit path to a pickle instance file.",
    )
    parser.add_argument(
        "-he",
        "--heuristic",
        dest="heuristic",
        type=str,
        default="FirstFit",
        help="Constructive heuristic used by SA variants.",
    )
    parser.add_argument("-temp", "--temperature", dest="temperature", type=int, default=50)
    parser.add_argument("-a", "--alpha", dest="alpha", type=float, default=0.99)
    parser.add_argument("-k", "--k-max", dest="kMax", type=int, default=150000)
    parser.add_argument("-tdm", "--tw-days", dest="twDays", type=int, default=1)
    parser.add_argument("-tsm", "--tw-shift", dest="twShift", type=int, default=1)
    parser.add_argument("-mdm", "--machine-days", dest="machineDays", type=int, default=1)
    parser.add_argument("-msm", "--machine-shift", dest="machineShift", type=int, default=1)
    parser.add_argument("-sht", "--shift-tw-prob", dest="shiftTwProb", type=float, default=1 / 5)
    parser.add_argument(
        "-shm",
        "--shift-machine-prob",
        dest="shiftMachineProb",
        type=float,
        default=1 / 5,
    )
    parser.add_argument("-swt", "--swap-tw-prob", dest="swapTwProb", type=float, default=1 / 5)
    parser.add_argument(
        "-swm",
        "--swap-machine-prob",
        dest="swapMachineProb",
        type=float,
        default=1 / 5,
    )
    parser.add_argument(
        "-shd",
        "--shift-days-prob",
        dest="shiftDaysProb",
        type=float,
        default=1 / 5,
    )
    parser.add_argument(
        "--results-dir",
        dest="results_dir",
        type=str,
        default="solutions",
        help="Directory where CSV summaries and pickled solutions are written.",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    namespace = parser.parse_args(argv)
    config = ExperimentConfig.from_namespace(namespace)

    if config.all_instances:
        for instance in range(20):
            run_single(config.with_instance(instance).with_default_instance_file())
        return 0

    run_single(config.with_default_instance_file())
    return 0


def run_single(config: ExperimentConfig) -> None:
    random.seed(config.seed)
    try:
        import numpy as np
    except ModuleNotFoundError:
        np = None

    if np is not None:
        np.random.seed(config.seed)

    runner = resolve_solver(config.func)
    result = trace_peak_memory(runner, config, OBJECTIVE_WEIGHTS)

    results_dir = config.results_path()
    csv_path = results_dir / f"{config.func}.csv"
    pickle_path = results_dir / f"{config.func}.pickle"

    save_csv(result["csv"], csv_path, config.instance_file)
    save_pickle(result["pickle"], pickle_path, config.instance_file, config.seed)

    print(f"Stored results in {csv_path}")
    print(f"Stored solutions in {pickle_path}")


if __name__ == "__main__":
    raise SystemExit(main())
