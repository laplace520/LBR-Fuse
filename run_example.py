
"""Run LBR-Fuse on the packaged public-data example or a matching input directory."""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

from lbr_fuse import load_cached_timeseries, reconstruct


def run_example(folder: Path) -> tuple[int, int, float]:
    settings = json.loads((folder / "context.json").read_text(encoding="utf-8"))
    landsat = load_cached_timeseries(folder / "landsat.csv", ["red", "nir"])
    sentinel = load_cached_timeseries(folder / "sentinel.csv", ["s2_ndvi"])
    annual_fit = settings["annual_fit"]
    ndvi = reconstruct(
        landsat,
        sentinel,
        settings["year"],
        settings["month"],
        settings["stage_start"],
        settings["stage_end"],
        annual_fit if annual_fit is not None else math.nan,
    )
    if not math.isfinite(ndvi):
        raise RuntimeError("The selected pixel and month have no valid LBR-Fuse estimate.")
    expected = settings.get("expected_ndvi")
    if expected is not None and not math.isclose(ndvi, expected, rel_tol=0, abs_tol=1e-10):
        raise RuntimeError(f"Example result differs from the recorded value ({ndvi} vs. {expected}).")
    return settings["year"], settings["month"], ndvi


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input-dir",
        type=Path,
        default=Path(__file__).resolve().parent / "examples" / "public_pixel",
        help="Directory containing landsat.csv, sentinel.csv and context.json.",
    )
    args = parser.parse_args()
    year, month, ndvi = run_example(args.input_dir)
    print(f"{year:04d}-{month:02d} monthly NDVI = {ndvi:.10f}")


if __name__ == "__main__":
    main()
