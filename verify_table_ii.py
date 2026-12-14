"""Compute Table II metrics from the published whole-month holdout pairs."""

from pathlib import Path

import numpy as np
import pandas as pd


DATA = Path(__file__).resolve().parent / "benchmark" / "table_ii.csv"
KEY = ["pixel_id", "year", "month"]
METHODS = ["LBR-Fuse", "WM", "LI", "SG", "WH", "FPH", "TSIRF-SWA", "STMS", "SSLI"]


def load_pairs():
    pairs = pd.read_csv(DATA)
    if list(pairs.columns) != KEY + ["reference"] + METHODS:
        raise ValueError("Unexpected Table II column names or order.")
    if len(pairs) != 970 or pairs["pixel_id"].nunique() != 30 or pairs.duplicated(KEY).any():
        raise ValueError("Expected 970 distinct pixel-months from 30 pixels.")
    if not np.isfinite(pairs.to_numpy(dtype=float)).all():
        raise ValueError("The paired evaluation requires finite observations and estimates.")
    if not pairs.year.isin([2019, 2020, 2021]).all() or not pairs.month.isin(range(1, 13)).all():
        raise ValueError("Invalid year or month in the benchmark.")
    return pairs


def compute_metrics(pairs):
    reference = pairs["reference"]
    estimates = pairs[METHODS]
    error = estimates.sub(reference, axis="index")
    return pd.DataFrame({
        "RMSE": np.sqrt(error.pow(2).mean()),
        "MAE": error.abs().mean(),
        "Bias": error.mean(),
        "CORR": estimates.corrwith(reference),
    })


if __name__ == "__main__":
    data = load_pairs()
    print(f"{len(data)} pixel-months from {data.pixel_id.nunique()} pixels")
    print(compute_metrics(data).to_string(float_format="{:.4f}".format))
