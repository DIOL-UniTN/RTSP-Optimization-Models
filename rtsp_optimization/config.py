"""Experiment configuration helpers for the paper-facing CLI."""

from __future__ import annotations

from dataclasses import dataclass, replace
from pathlib import Path


@dataclass(frozen=True)
class ExperimentConfig:
    gen: str = "16_2"
    instance: int = 0
    period: str = "monthly"
    dataset_folder: str = "frimodig_instances"
    all_instances: bool = False
    obj: int = 1
    time_limit: int = 3600000
    seed: int = 198743
    func: str = "ortools_CPLEX"
    instance_file: str = ""
    heuristic: str = "FirstFit"
    temperature: int = 50
    alpha: float = 0.99
    kMax: int = 150000
    twDays: int = 1
    twShift: int = 1
    machineDays: int = 1
    machineShift: int = 1
    shiftTwProb: float = 1 / 5
    shiftMachineProb: float = 1 / 5
    swapTwProb: float = 1 / 5
    swapMachineProb: float = 1 / 5
    shiftDaysProb: float = 1 / 5
    results_dir: str = "solutions"

    @classmethod
    def from_namespace(cls, args) -> "ExperimentConfig":
        return cls(**vars(args))

    def with_instance(self, instance: int) -> "ExperimentConfig":
        updated = replace(self, instance=instance)
        if not self.instance_file:
            return replace(updated, instance_file=updated.default_instance_file())
        return updated

    def with_default_instance_file(self) -> "ExperimentConfig":
        if self.instance_file:
            return self
        return replace(self, instance_file=self.default_instance_file())

    def default_instance_file(self) -> str:
        return (
            f"pickle_data/{self.period}/{self.dataset_folder}/{self.gen}/{self.instance}.pk"
        )

    def results_path(self) -> Path:
        return Path(self.results_dir)
