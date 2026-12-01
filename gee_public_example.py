
"""Collect public satellite inputs for the single-pixel tutorial in August 2021."""

from __future__ import annotations

import argparse
import csv
from datetime import datetime, timedelta, timezone
import json
import math
from pathlib import Path

import ee
import pandas as pd

from landtrendr_context import context_image, mask_landsat_l2

# The original evaluation uses this fixed Landsat grid. The tutorial selects
# its own pixel at these public geographic coordinates.
GRID = {
    "crs": "EPSG:32649",
    "transform": [30, 0, 305085, 0, -30, 4424715],
}
LONGITUDE = 110.22
LATITUDE = 39.36
YEAR, MONTH = 2021, 8
START = datetime(YEAR, MONTH, 1, tzinfo=timezone.utc)
END = datetime(YEAR, MONTH + 1, 1, tzinfo=timezone.utc)
CONTEXT_BANDS = ["lt_seg_start", "lt_seg_end", "ndvi_lt_annual_fit"]


def reflectance_landsat(image, bands):
    return (
        mask_landsat_l2(image)
        .select(bands, ["red", "nir"])
        .multiply(0.0000275)
        .add(-0.2)
        .copyProperties(image, ["system:time_start"])
    )


def landsat_collection(pixel):
    table = {
        "LT05": ["SR_B3", "SR_B4"],
        "LE07": ["SR_B3", "SR_B4"],
        "LC08": ["SR_B4", "SR_B5"],
        "LC09": ["SR_B4", "SR_B5"],
    }
    merged = ee.ImageCollection([])
    for sensor, bands in table.items():
        prepared = (
            ee.ImageCollection(f"LANDSAT/{sensor}/C02/T1_L2")
            .filterBounds(pixel)
            .filterDate("2000-01-01", "2025-01-01")
            .map(lambda image: reflectance_landsat(image, bands))
        )
        merged = merged.merge(prepared)
    return merged


def aggregate_to_grid(image):
    return image.reduceResolution(
        reducer=ee.Reducer.mean(), maxPixels=64
    ).reproject(crs=GRID["crs"], crsTransform=GRID["transform"])


def prepare_sentinel(image):
    scl = image.select("SCL")
    qa60 = image.select("QA60")
    clear = scl.remap([0, 1, 3, 6, 8, 9, 10, 11], [0] * 8, 1)
    clear = clear.And(qa60.bitwiseAnd((1 << 10) | (1 << 11)).eq(0))
    refl = (
        image.select(["B4", "B8"], ["red", "nir"])
        .multiply(0.0001)
        .updateMask(clear)
    )
    clear_fraction = aggregate_to_grid(
        refl.mask().reduce(ee.Reducer.min())
        .unmask(0, False)
        .setDefaultProjection(image.select("B4").projection())
    )
    averaged = aggregate_to_grid(refl)
    return (
        averaged.normalizedDifference(["nir", "red"])
        .rename("s2_ndvi")
        .updateMask(clear_fraction.gte(0.5 - 1e-7))
        .copyProperties(image, ["system:time_start"])
    )


def sample_images(collection, pixel, columns):
    def sample(image):
        values = image.reduceRegion(
            reducer=ee.Reducer.first(),
            geometry=pixel,
            crs=GRID["crs"],
            crsTransform=GRID["transform"],
            maxPixels=4,
        )
        return ee.Feature(None, values).set("timestamp_ms", image.date().millis())

    fields = ["timestamp_ms", *columns]
    features = ee.FeatureCollection(collection.map(sample)).filter(
        ee.Filter.notNull(fields)
    ).select(fields)
    rows = [f["properties"] for f in features.getInfo()["features"]]
    if not rows:
        raise RuntimeError(f"No quality-screened observations found for {', '.join(columns)}.")
    return pd.DataFrame(rows, columns=fields).sort_values("timestamp_ms")


def local_sentinel(pixel):
    start = (START - timedelta(days=46)).date().isoformat()
    end = (END + timedelta(days=46)).date().isoformat()
    s2 = (
        ee.ImageCollection("COPERNICUS/S2_SR_HARMONIZED")
        .filterBounds(pixel)
        .filterDate(start, end)
        .filter(ee.Filter.lte("CLOUDY_PIXEL_PERCENTAGE", 70))
        .map(prepare_sentinel)
    )
    observations = sample_images(s2, pixel, ["s2_ndvi"])
    observations["utc_day"] = pd.to_datetime(
        observations["timestamp_ms"], unit="ms", utc=True
    ).dt.floor("D")
    return observations.groupby("utc_day", as_index=False, sort=True).agg(
        timestamp_ms=("timestamp_ms", "min"),
        s2_ndvi=("s2_ndvi", "median"),
    )


def write_csv(frame, columns, output):
    with output.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["date_dt", *columns])
        for props in frame[["timestamp_ms", *columns]].itertuples(index=False, name=None):
            timestamp = datetime.fromtimestamp(props[0] / 1000, tz=timezone.utc)
            writer.writerow([timestamp.isoformat(timespec="milliseconds"), *props[1:]])


def collect(project, out):
    ee.Initialize(project=project)
    ee.data.setDeadline(180_000)
    pixel = ee.Geometry.Point([LONGITUDE, LATITUDE])
    points = ee.FeatureCollection([ee.Feature(pixel)])
    details = context_image(points, {"target_projection": GRID}, YEAR, MONTH)
    context = details.select(CONTEXT_BANDS).reduceRegion(
        ee.Reducer.first(), pixel,
        crs=GRID["crs"], crsTransform=GRID["transform"], maxPixels=4,
    ).getInfo()
    start, end, annual_fit = [context.get(k) for k in CONTEXT_BANDS]
    if (
        not all(isinstance(v, (int, float)) and math.isfinite(v) for v in (start, end))
        or start >= end
        or not start < YEAR + 0.5 <= end
    ):
        raise RuntimeError("LandTrendr did not return a valid stage for the example pixel.")
    print(f"LandTrendr stage obtained for {YEAR}-{MONTH:02d}.", flush=True)

    landsat = sample_images(landsat_collection(pixel), pixel, ["red", "nir"])
    print(f"Landsat observations: {len(landsat)}", flush=True)
    sentinel = local_sentinel(pixel)
    print(f"Sentinel-2 observation dates: {len(sentinel)}", flush=True)

    out.mkdir(parents=True, exist_ok=False)
    write_csv(landsat, ["red", "nir"], out / "landsat.csv")
    write_csv(sentinel, ["s2_ndvi"], out / "sentinel.csv")
    config = {
        "year": YEAR,
        "month": MONTH,
        "longitude": LONGITUDE,
        "latitude": LATITUDE,
        "crs": GRID["crs"],
        "transform": GRID["transform"],
        "stage_start": start,
        "stage_end": end,
        "annual_fit": annual_fit,
        "landsat_rows": len(landsat),
        "sentinel_dates": len(sentinel),
        "landtrendr_stage_excludes_target_month": True,
    }
    (out / "context.json").write_text(
        json.dumps(config, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    print(f"Input files saved to {out}.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", required=True, help="An authorized Earth Engine Cloud project.")
    parser.add_argument("--output-dir", required=True, type=Path, help="A new local directory.")
    args = parser.parse_args()
    if args.output_dir.exists():
        parser.error("Choose a new output directory.")
    collect(args.project, args.output_dir)


if __name__ == "__main__":
    main()
