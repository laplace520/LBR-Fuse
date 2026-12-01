# LBR-Fuse

LBR-Fuse reconstructs 30 m monthly NDVI from Landsat and Sentinel-2 observations. This repository accompanies *Stage-Aware Reconstruction of 30-m Monthly NDVI for Monitoring Intra-Annual Vegetation Dynamics in Mining Areas*. It contains the per-pixel implementation used in the whole-month holdout evaluation, the Earth Engine LandTrendr context routine, and a runnable example built from public observations.

## Quick start

From a clone or downloaded copy of this repository, open a terminal in the repository folder. Use Python 3.12. The example was verified in a fresh Python 3.12 environment and runs offline after installation.

**Windows PowerShell**

    python -m venv .venv
    .\.venv\Scripts\python.exe -m pip install -r requirements.txt
    .\.venv\Scripts\python.exe run_example.py

**macOS or Linux**

    python -m venv .venv
    .venv/bin/python -m pip install -r requirements.txt
    .venv/bin/python run_example.py

The bundled run prints **2021-08 monthly NDVI = 0.2623584682** and checks it against the recorded result. It uses an August 2021 demonstration pixel and retains the original UTC observation dates. The input preparation and data credits are documented in [the example folder](examples/public_pixel/).

## How the example works

1. Load the provided LandTrendr stage. It was calculated from growing-season Landsat P75 NDVI after excluding the target month.
2. Fit red and near-infrared reflectance within the selected stage. Form background NDVI for each day in the target month.
3. Correct the background with nearby Sentinel-2 residuals, fuse with the local estimate, and take the median of the valid daily estimates.

## Run with your own observations

The input directory contains three files. Use one fixed 30 m pixel throughout.

| File | Required fields |
| --- | --- |
| landsat.csv | UTC acquisition timestamps in date_dt and quality-screened Landsat Collection 2 Level-2 surface reflectance in red and nir |
| sentinel.csv | UTC acquisition timestamps in date_dt and the same-day median s2_ndvi after aggregation to the 30 m grid |
| context.json | year, month, stage_start, stage_end, and annual_fit for the target month |

The study computes the annual LandTrendr series for 1986–2024 and uses Landsat reflectance from 2000–2024 for the background fits. Keep the observations in chronological order. The reader accepts optional frac_year values to retain the precision of a supplied decimal-year representation. Set annual_fit to null when the annual fallback is unavailable. Use the stage and annual fallback derived from observations outside the target month.

    python run_example.py --input-dir path/to/your/inputs
    python lbr_fuse.py --help

The release focuses on the single-pixel reconstruction in the evaluation. The example covers the model steps, and the paper reports the aggregate benchmark and spatial analyses.

## Refresh the public example through Earth Engine

Install the Earth Engine dependency and authenticate using a registered Cloud project. Replace YOUR_PROJECT_ID with the ID of your project. See the [Earth Engine setup instructions](https://developers.google.com/earth-engine/guides/auth).

**Windows PowerShell**

    .\.venv\Scripts\python.exe -m pip install -r requirements-earthengine.txt
    .\.venv\Scripts\python.exe -c "import ee; ee.Authenticate()"
    .\.venv\Scripts\python.exe gee_public_example.py --project YOUR_PROJECT_ID --output-dir outputs/public_pixel
    .\.venv\Scripts\python.exe run_example.py --input-dir outputs/public_pixel

**macOS or Linux**

    .venv/bin/python -m pip install -r requirements-earthengine.txt
    .venv/bin/python -c "import ee; ee.Authenticate()"
    .venv/bin/python gee_public_example.py --project YOUR_PROJECT_ID --output-dir outputs/public_pixel
    .venv/bin/python run_example.py --input-dir outputs/public_pixel

The downloader uses the original stage-construction routine from landtrendr_context.py. It queries the public Landsat and Sentinel-2 catalogs and writes the three input files locally. The bundled offline example provides a fixed snapshot for checking the release.

## Citation and license

Use the repository's [citation metadata](CITATION.cff) to cite the software release. See [LICENSE](LICENSE) for the MIT terms on the software. The satellite input credits and terms are provided with the example.
