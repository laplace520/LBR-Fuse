"""Per-pixel computation for the Halagou monthly strict-holdout evaluation."""
from __future__ import annotations
import argparse
import math
from dataclasses import dataclass
from datetime import datetime, timedelta, timezone
from pathlib import Path
from typing import Any
import numpy as np
import pandas as pd


def clamp01_scalar(value: float) -> float:
    if not np.isfinite(value):
        return np.nan
    return float(max(0.0, min(1.0, value)))


def compute_adaptive_v4_choice(
    weighted_median: float,
    weighted_median_count: int,
    linear_interp: float,
    linear_interp_count: int,
    linear_interp_gap_days: float,
    window_obs_count: int,
    lt_harmonic_v2: float,
    neighbor_count: int,
    uncertainty_base: float,
    residual_correction: float,
    ccdc_active_flag: float,
    lt_stage_ok: float,
    weighted_median_scale: float,
    window_obs_scale: float,
    linear_gap_scale_days: float,
    neighbor_scale: float,
    uncertainty_scale: float,
    residual_scale: float,
) -> dict[str, float]:
    q_med = np.nan
    if np.isfinite(weighted_median):
        q_med = clamp01_scalar(weighted_median_count / weighted_median_scale) * clamp01_scalar(window_obs_count / window_obs_scale)

    q_lin = np.nan
    if np.isfinite(linear_interp):
        gap = linear_interp_gap_days if np.isfinite(linear_interp_gap_days) else np.nan
        gap_factor = np.exp(-gap / linear_gap_scale_days) if np.isfinite(gap) else 0.0
        q_lin = clamp01_scalar(linear_interp_count / 2.0) * float(gap_factor)

    q_obs = 0.0
    if np.isfinite(q_med):
        q_obs += q_med
    if np.isfinite(q_lin):
        q_obs += q_lin
    q_obs = clamp01_scalar(q_obs if np.isfinite(q_obs) else 0.0)

    ndvi_obs_proxy = np.nan
    if np.isfinite(weighted_median) and np.isfinite(linear_interp) and (q_med + q_lin) > 0:
        ndvi_obs_proxy = float((q_med * weighted_median + q_lin * linear_interp) / (q_med + q_lin))
    elif np.isfinite(weighted_median):
        ndvi_obs_proxy = float(weighted_median)
    elif np.isfinite(linear_interp):
        ndvi_obs_proxy = float(linear_interp)

    q_func = np.nan
    if np.isfinite(lt_harmonic_v2):
        q_func = clamp01_scalar(neighbor_count / neighbor_scale)
        q_func *= float(np.exp(-(uncertainty_base if np.isfinite(uncertainty_base) else np.inf) / uncertainty_scale))
        q_func *= float(np.exp(-(abs(residual_correction) if np.isfinite(residual_correction) else np.inf) / residual_scale))
        q_func *= 1.0 if float(ccdc_active_flag) > 0.5 else 0.0
        q_func *= 1.0 if float(lt_stage_ok) > 0.5 else 0.0

    if np.isfinite(ndvi_obs_proxy) and np.isfinite(lt_harmonic_v2):
        denom = (q_obs if np.isfinite(q_obs) else 0.0) + (q_func if np.isfinite(q_func) else 0.0)
        if denom > 0:
            obs_weight = float((q_obs if np.isfinite(q_obs) else 0.0) / denom)
            function_weight = float((q_func if np.isfinite(q_func) else 0.0) / denom)
            ndvi_v4 = float(np.clip(obs_weight * ndvi_obs_proxy + function_weight * lt_harmonic_v2, -1.0, 1.0))
        else:
            obs_weight = np.nan
            function_weight = np.nan
            ndvi_v4 = np.nan
    elif np.isfinite(ndvi_obs_proxy):
        obs_weight = 1.0
        function_weight = 0.0
        ndvi_v4 = float(np.clip(ndvi_obs_proxy, -1.0, 1.0))
    elif np.isfinite(lt_harmonic_v2):
        obs_weight = 0.0
        function_weight = 1.0
        ndvi_v4 = float(np.clip(lt_harmonic_v2, -1.0, 1.0))
    else:
        obs_weight = np.nan
        function_weight = np.nan
        ndvi_v4 = np.nan

    v4_obs_source_code = np.nan
    if np.isfinite(ndvi_obs_proxy):
        if np.isfinite(q_med) and np.isfinite(q_lin):
            v4_obs_source_code = 1.0 if q_med >= q_lin else 2.0
        elif np.isfinite(q_med):
            v4_obs_source_code = 1.0
        elif np.isfinite(q_lin):
            v4_obs_source_code = 2.0
        else:
            v4_obs_source_code = 3.0

    return {
        "ndvi_loo_obs_proxy_v4": ndvi_obs_proxy,
        "ndvi_loo_v4": ndvi_v4,
        "obs_proxy_confidence_loo_v4": q_obs,
        "function_confidence_loo_v4": q_func,
        "obs_weight_loo_v4": obs_weight,
        "function_weight_loo_v4": function_weight,
        "v4_obs_source_code_loo": v4_obs_source_code,
        "weighted_median_confidence_loo": q_med,
        "linear_interp_confidence_loo": q_lin,
    }


def choose_harmonic_order(n_obs: int) -> int:
    if n_obs >= 14:
        return 3
    if n_obs >= 10:
        return 2
    if n_obs >= 6:
        return 1
    return 0


def build_design_matrix(frac_years: np.ndarray, order: int) -> tuple[np.ndarray, float]:
    center = float(np.mean(frac_years))
    trend = frac_years - center
    frac = frac_years - np.floor(frac_years)
    cols = [np.ones_like(frac_years), trend]
    for harmonic in range(1, order + 1):
        omega = 2 * math.pi * harmonic * frac
        cols.append(np.cos(omega))
        cols.append(np.sin(omega))
    return np.column_stack(cols), center


def fit_harmonic_channel(frac_years: np.ndarray, values: np.ndarray) -> dict[str, Any] | None:
    valid = np.isfinite(frac_years) & np.isfinite(values)
    frac_years = frac_years[valid]
    values = values[valid]
    n_obs = int(len(values))
    if n_obs < 2:
        return None

    order = choose_harmonic_order(n_obs)
    design, center = build_design_matrix(frac_years, order)
    coef, *_ = np.linalg.lstsq(design, values, rcond=None)
    return {"coef": coef.astype(np.float64), "center": center, "order": order, "n_obs": n_obs}


def predict_harmonic_channel(model: dict[str, Any], frac_year: float) -> float:
    order = int(model["order"])
    frac = frac_year - math.floor(frac_year)
    values = [1.0, frac_year - float(model["center"])]
    for harmonic in range(1, order + 1):
        omega = 2 * math.pi * harmonic * frac
        values.extend([math.cos(omega), math.sin(omega)])
    return float(np.dot(np.asarray(values, dtype=np.float64), np.asarray(model["coef"], dtype=np.float64)))


def predict_ndvi_from_models(red_model: dict[str, Any], nir_model: dict[str, Any], frac_year: float) -> float:
    pred_red = predict_harmonic_channel(red_model, frac_year)
    pred_nir = predict_harmonic_channel(nir_model, frac_year)
    denom = pred_nir + pred_red
    if abs(denom) < 1e-6:
        return np.nan
    return float(np.clip((pred_nir - pred_red) / denom, -1.0, 1.0))


def compute_leave_one_out_residual_prediction(
    target_date: datetime,
    base_target: float,
    s2_window: pd.DataFrame,
    red_model: dict[str, Any],
    nir_model: dict[str, Any],
    neighbor_window_days: int,
    neighbor_sigma_days: float,
    min_neighbor_obs: int,
) -> tuple[float, int, float]:
    if not np.isfinite(base_target):
        return np.nan, 0, np.nan

    candidates = s2_window[s2_window["date_dt"] != target_date].copy()
    if candidates.empty:
        return base_target, 0, 0.0

    candidates["delta_days"] = candidates["date_dt"].apply(lambda dt: abs((dt - target_date).days))
    candidates = candidates[candidates["delta_days"] <= neighbor_window_days].copy()
    if candidates.empty:
        return base_target, 0, 0.0

    candidates["base_pred"] = candidates["frac_year"].apply(
        lambda value: predict_ndvi_from_models(red_model, nir_model, float(value))
    )
    candidates = candidates[np.isfinite(candidates["base_pred"])].copy()
    if candidates.empty:
        return base_target, 0, 0.0

    candidates["residual"] = candidates["s2_ndvi"] - candidates["base_pred"]
    candidates["weight"] = np.exp(-0.5 * (candidates["delta_days"] / neighbor_sigma_days) ** 2)
    candidates = candidates[candidates["weight"] > 0].copy()

    neighbor_count = int(len(candidates))
    if neighbor_count < min_neighbor_obs:
        return base_target, neighbor_count, 0.0

    weighted_residual = float(np.sum(candidates["residual"] * candidates["weight"]) / np.sum(candidates["weight"]))
    corrected = float(np.clip(base_target + weighted_residual, -1.0, 1.0))
    return corrected, neighbor_count, weighted_residual


def compute_channel_fit_rmse(model: dict[str, Any], frac_years: np.ndarray, values: np.ndarray) -> float:
    valid = np.isfinite(frac_years) & np.isfinite(values)
    frac_years = frac_years[valid]
    values = values[valid]
    if len(values) == 0:
        return np.nan
    preds = np.asarray([predict_harmonic_channel(model, float(frac_year)) for frac_year in frac_years], dtype=np.float64)
    diff = preds - values
    return float(np.sqrt(np.mean(diff**2))) if len(diff) else np.nan


def select_neighbors(
    ref_window: pd.DataFrame,
    target_date: datetime,
    neighbor_window_days: int,
) -> pd.DataFrame:
    candidates = ref_window[ref_window["date_dt"] != target_date].copy()
    if candidates.empty:
        return candidates
    candidates["delta_days"] = candidates["date_dt"].apply(lambda dt: abs((dt - target_date).days))
    return candidates[candidates["delta_days"] <= neighbor_window_days].copy().sort_values("date_dt").reset_index(drop=True)


def compute_neighbor_median(neighbors: pd.DataFrame) -> tuple[float, int]:
    if neighbors.empty:
        return np.nan, 0
    return float(np.median(neighbors["s2_ndvi"])), int(len(neighbors))


def compute_weighted_median(neighbors: pd.DataFrame, sigma_days: float) -> tuple[float, int]:
    if neighbors.empty:
        return np.nan, 0
    values = neighbors["s2_ndvi"].to_numpy(np.float64)
    weights = np.exp(-0.5 * (neighbors["delta_days"].to_numpy(np.float64) / sigma_days) ** 2)
    if np.sum(weights) <= 0:
        return np.nan, 0
    order = np.argsort(values)
    values = values[order]
    weights = weights[order]
    cumulative = np.cumsum(weights)
    cutoff = 0.5 * float(np.sum(weights))
    idx = int(np.searchsorted(cumulative, cutoff, side="left"))
    idx = max(0, min(idx, len(values) - 1))
    return float(values[idx]), int(len(neighbors))


def compute_linear_interpolation(neighbors: pd.DataFrame, target_date: datetime) -> tuple[float, int]:
    if neighbors.empty:
        return np.nan, 0
    prev_obs = neighbors[neighbors["date_dt"] < target_date].tail(1)
    next_obs = neighbors[neighbors["date_dt"] > target_date].head(1)
    if not prev_obs.empty and not next_obs.empty:
        prev_row = prev_obs.iloc[0]
        next_row = next_obs.iloc[0]
        total = (next_row["date_dt"] - prev_row["date_dt"]).days
        if total <= 0:
            return float(prev_row["s2_ndvi"]), 2
        alpha = (target_date - prev_row["date_dt"]).days / total
        pred = float(prev_row["s2_ndvi"] + alpha * (next_row["s2_ndvi"] - prev_row["s2_ndvi"]))
        return pred, 2
    if not prev_obs.empty:
        return float(prev_obs.iloc[0]["s2_ndvi"]), 1
    if not next_obs.empty:
        return float(next_obs.iloc[0]["s2_ndvi"]), 1
    return np.nan, 0


def compute_linear_interp_gap_days(neighbors: pd.DataFrame, target_date: datetime) -> float:
    if neighbors.empty:
        return np.nan
    prev_obs = neighbors[neighbors["date_dt"] < target_date].tail(1)
    next_obs = neighbors[neighbors["date_dt"] > target_date].head(1)
    if not prev_obs.empty and not next_obs.empty:
        return float((next_obs.iloc[0]["date_dt"] - prev_obs.iloc[0]["date_dt"]).days)
    if not prev_obs.empty:
        return float(2 * abs((target_date - prev_obs.iloc[0]["date_dt"]).days))
    if not next_obs.empty:
        return float(2 * abs((next_obs.iloc[0]["date_dt"] - target_date).days))
    return np.nan


def month_start(year: int, month: int) -> datetime:
    return datetime(year, month, 1, tzinfo=timezone.utc)


def month_end(year: int, month: int) -> datetime:
    if month == 12:
        return datetime(year + 1, 1, 1, tzinfo=timezone.utc)
    return datetime(year, month + 1, 1, tzinfo=timezone.utc)


@dataclass(frozen=True)
class PointModels:
    full_red: dict[str, Any]
    full_nir: dict[str, Any]
    stage_red: dict[str, Any]
    stage_nir: dict[str, Any]
    stage_uncertainty: float


def fit_point_models(landsat_ts: pd.DataFrame, lt_seg_start: float, lt_seg_end: float, args: argparse.Namespace) -> PointModels | None:
    if len(landsat_ts) < args.min_landsat_obs:
        return None
    full_red = fit_harmonic_channel(landsat_ts["frac_year"].to_numpy(np.float64), landsat_ts["red"].to_numpy(np.float64))
    full_nir = fit_harmonic_channel(landsat_ts["frac_year"].to_numpy(np.float64), landsat_ts["nir"].to_numpy(np.float64))
    if full_red is None or full_nir is None:
        return None

    start_year = int(np.floor(lt_seg_start))
    end_year = int(np.ceil(lt_seg_end))
    stage_mask = landsat_ts["date_dt"].apply(lambda dt: start_year <= dt.year <= end_year)
    stage_ts = landsat_ts[stage_mask].copy()
    if len(stage_ts) < args.min_landsat_obs:
        return None
    stage_red = fit_harmonic_channel(stage_ts["frac_year"].to_numpy(np.float64), stage_ts["red"].to_numpy(np.float64))
    stage_nir = fit_harmonic_channel(stage_ts["frac_year"].to_numpy(np.float64), stage_ts["nir"].to_numpy(np.float64))
    if stage_red is None or stage_nir is None:
        return None

    red_rmse = compute_channel_fit_rmse(stage_red, stage_ts["frac_year"].to_numpy(np.float64), stage_ts["red"].to_numpy(np.float64))
    nir_rmse = compute_channel_fit_rmse(stage_nir, stage_ts["frac_year"].to_numpy(np.float64), stage_ts["nir"].to_numpy(np.float64))
    return PointModels(
        full_red=full_red,
        full_nir=full_nir,
        stage_red=stage_red,
        stage_nir=stage_nir,
        stage_uncertainty=float(np.nanmean([red_rmse, nir_rmse])),
    )


def fractional_year_py(dt: datetime) -> float:
    year_start = datetime(dt.year, 1, 1, tzinfo=timezone.utc)
    next_year = datetime(dt.year + 1, 1, 1, tzinfo=timezone.utc)
    return dt.year + (dt - year_start).total_seconds() / (next_year - year_start).total_seconds()


def date_range_days(start_dt: datetime, end_dt: datetime) -> list[datetime]:
    days = []
    current = start_dt
    while current < end_dt:
        days.append(current)
        current += timedelta(days=1)
    return days


def exclude_target_month(df: pd.DataFrame, year: int, month: int) -> pd.DataFrame:
    if df.empty:
        return df.copy()
    return df[df["date_dt"].apply(lambda dt: not (int(dt.year) == int(year) and int(dt.month) == int(month)))].copy()


def load_cached_timeseries(path: Path, value_columns: list[str]) -> pd.DataFrame:
    if not path.exists() or path.stat().st_size == 0:
        raise FileNotFoundError(path)
    df = pd.read_csv(path)
    if df.empty:
        return pd.DataFrame(columns=["date", "date_dt", "frac_year", *value_columns])
    missing = set(value_columns).difference(df.columns)
    if missing:
        raise ValueError(f"Missing cached value columns in {path}: {sorted(missing)}")
    df["date_dt"] = (
        pd.to_datetime(df["date_dt"], utc=True, format="mixed")
        .map(lambda value: value.to_pydatetime())
        .to_numpy()
    )
    if "date" not in df.columns:
        df["date"] = [value.strftime("%Y-%m-%d") for value in df["date_dt"]]
    if "frac_year" not in df.columns:
        df["frac_year"] = [fractional_year_py(value) for value in df["date_dt"]]
    return df


def finite_median(values: list[float]) -> float:
    arr = np.asarray(values, dtype=np.float64)
    arr = arr[np.isfinite(arr)]
    return float(np.nanmedian(arr)) if arr.size else np.nan


def combo_seed(year: int, sample_id: int, retention_rate: float, seed: int, sensor_offset: int) -> int:
    rate_code = int(round(retention_rate * 100))
    return int(year * 10_000_000 + sample_id * 10_000 + rate_code * 10 + seed + sensor_offset)


def thin_observations(frame: pd.DataFrame, retention_rate: float, seed: int) -> pd.DataFrame:
    if retention_rate >= 1.0 or frame.empty:
        return frame.copy()
    rng = np.random.default_rng(seed)
    keep = rng.random(len(frame)) < retention_rate
    return frame.loc[keep].copy().reset_index(drop=True)


def daily_estimate(day, sentinel, models, annual_fit):
    base = predict_ndvi_from_models(models.stage_red, models.stage_nir, fractional_year_py(day))
    neighbors = select_neighbors(sentinel, day, 45)
    median, n_median = compute_weighted_median(neighbors, 18)
    interp, n_interp = compute_linear_interpolation(neighbors, day)
    gap = compute_linear_interp_gap_days(neighbors, day)
    corrected, count, correction = compute_leave_one_out_residual_prediction(
        day, base, sentinel, models.stage_red, models.stage_nir, 45, 18, 2
    )
    fused = compute_adaptive_v4_choice(
        weighted_median=median, weighted_median_count=n_median,
        linear_interp=interp, linear_interp_count=n_interp, linear_interp_gap_days=gap,
        window_obs_count=len(neighbors), lt_harmonic_v2=corrected, neighbor_count=count,
        uncertainty_base=models.stage_uncertainty, residual_correction=correction,
        ccdc_active_flag=1., lt_stage_ok=1., weighted_median_scale=6., window_obs_scale=8.,
        linear_gap_scale_days=32., neighbor_scale=6., uncertainty_scale=.04, residual_scale=.12,
    )["ndvi_loo_v4"]
    if np.isfinite(fused):
        return fused
    local_median, _ = compute_neighbor_median(neighbors)
    return local_median if np.isfinite(local_median) else annual_fit


def reconstruct(landsat, sentinel, year, month, stage_start, stage_end, annual_fit):
    """Return the monthly estimate using a month-excluded LandTrendr stage."""
    training = exclude_target_month(landsat, year, month)
    nearby = exclude_target_month(sentinel, year, month)
    if not np.isfinite(stage_start) or not np.isfinite(stage_end):
        return np.nan
    models = fit_point_models(training, stage_start, stage_end, argparse.Namespace(min_landsat_obs=6))
    if models is None:
        return np.nan
    days = date_range_days(month_start(year, month), month_end(year, month))
    return finite_median([daily_estimate(day, nearby, models, annual_fit) for day in days])


def main():
    p = argparse.ArgumentParser(description="Reconstruct a withheld month for one 30-m pixel.")
    p.add_argument("--landsat", required=True, type=Path)
    p.add_argument("--sentinel", required=True, type=Path)
    p.add_argument("--year", required=True, type=int)
    p.add_argument("--month", required=True, type=int, choices=range(1, 13))
    p.add_argument("--stage-start", required=True, type=float)
    p.add_argument("--stage-end", required=True, type=float)
    p.add_argument("--annual-fit", required=True, type=float)
    args = p.parse_args()
    landsat = load_cached_timeseries(args.landsat, ["red", "nir"])
    sentinel = load_cached_timeseries(args.sentinel, ["s2_ndvi"])
    result = reconstruct(landsat, sentinel, args.year, args.month, args.stage_start,
                         args.stage_end, args.annual_fit)
    print(result)


if __name__ == "__main__":
    main()
