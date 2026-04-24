"""Registry of stable public solver names for the paper repository."""

from __future__ import annotations

from importlib import import_module


def list_public_solvers() -> list[str]:
    return sorted(SOLVER_REGISTRY)


def resolve_solver(name: str):
    if name not in SOLVER_REGISTRY:
        available = ", ".join(list_public_solvers())
        raise ValueError(f"Unknown solver '{name}'. Available solvers: {available}")

    module_name, attribute = SOLVER_REGISTRY[name]
    module = import_module(module_name)
    return getattr(module, attribute)


SOLVER_REGISTRY = {
    "batch_CG_CPLEX": ("batch_CG_CPLEX", "solve"),
    "batch_ortools_CPLEX": ("batch_IP_solver", "solveCPLEX"),
    "batch_ortools_SAT": ("batch_IP_solver", "solveSAT"),
    "batch_python_CPLEX": ("batch_IP_solver_CPLEX", "solve"),
    "heuristic_BF": ("Heuristic", "BestFit"),
    "heuristic_FF": ("Heuristic", "FirstFit"),
    "ortools_CG": ("CG_solver", "solve"),
    "ortools_CPLEX": ("IP_solver", "solve"),
    "python_CPLEX": ("IP_solver_CPLEX", "solve"),
    "python_CPLEX_CG": ("CG_solver_CPLEX", "solve"),
    "simulatedAnnealing": ("SimulatedAnnealing.main", "benchmarkSA"),
    "simulatedAnnealingAblation": ("SimulatedAnnealing.main", "benchmarkSA"),
    "simulatedAnnealingDaily": ("Heuristic_daily_SA", "benchmark_daily_SA"),
    "simulatedAnnealingReal": ("SimulatedAnnealing.main", "benchmarkSA"),
    "simulatedAnnealingReheat": ("SimulatedAnnealing.main_reheating", "benchmarkSA"),
    "simulatedAnnealingWeekly": ("SimulatedAnnealing.main", "benchmarkSA"),
    "statistics_SA": ("SimulatedAnnealing.statistics_SA", "statisticsSA"),
}
