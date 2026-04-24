"""Result persistence helpers for repository-friendly experiment outputs."""

from __future__ import annotations

import csv
import pickle
import resource
from pathlib import Path

from .constants import DEFAULT_RESULT_FIELDS


def get_peak_memory_mb() -> float:
    """Return the peak memory usage of the process tree in MB."""
    peak_self = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    peak_children = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    peak_total = peak_self + peak_children
    return peak_total / 1024 / 1024


def trace_peak_memory(func, *args, **kwargs):
    """Run a solver and annotate its CSV payload with peak memory usage."""
    mem_before = get_peak_memory_mb()
    result = func(*args, **kwargs)
    mem_after = get_peak_memory_mb()
    result["csv"]["memory used"] = max(mem_before, mem_after)
    return result


def save_csv(row: dict, csv_filename: Path, instance_file: str) -> None:
    csv_filename.parent.mkdir(parents=True, exist_ok=True)
    row_to_write = dict(row)
    row_to_write["fileName"] = instance_file

    if csv_filename.exists():
        with csv_filename.open("r", newline="") as csvfile:
            reader = csv.reader(csvfile)
            try:
                fieldnames = next(reader)
            except StopIteration:
                fieldnames = build_fieldnames(row_to_write)
    else:
        fieldnames = build_fieldnames(row_to_write)

    with csv_filename.open("a", newline="") as csvfile:
        writer = csv.DictWriter(csvfile, fieldnames=fieldnames, extrasaction="ignore")
        if csv_filename.stat().st_size == 0:
            writer.writeheader()
        writer.writerow({field: row_to_write.get(field, "") for field in fieldnames})


def save_pickle(payload, filename: Path, instance_file: str, seed: int) -> None:
    filename.parent.mkdir(parents=True, exist_ok=True)
    results = {}
    if filename.exists() and filename.stat().st_size > 0:
        with filename.open("rb") as handle:
            try:
                print(filename)
                results = pickle.load(handle)
            except (EOFError, pickle.UnpicklingError, ValueError):
                results = {}

    results[(instance_file, seed)] = payload

    tmp_filename = filename.with_suffix(f"{filename.suffix}.tmp")
    with tmp_filename.open("wb") as handle:
        pickle.dump(results, handle, protocol=pickle.HIGHEST_PROTOCOL)
    tmp_filename.replace(filename)


def build_fieldnames(row: dict) -> list[str]:
    extras = [key for key in row if key not in DEFAULT_RESULT_FIELDS]
    return DEFAULT_RESULT_FIELDS + sorted(extras)
