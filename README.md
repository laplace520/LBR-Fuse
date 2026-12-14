# LBR-Fuse

LBR-Fuse reconstructs monthly NDVI at 30 m from Landsat and Sentinel-2. This software accompanies *Stage-Aware Reconstruction of 30-m Monthly NDVI for Monitoring Intra-Annual Vegetation Dynamics in Mining Areas*.

[Download v1.0 (ZIP)](https://github.com/laplace520/LBR-Fuse/archive/refs/tags/v1.0.zip) · [Release notes](https://github.com/laplace520/LBR-Fuse/releases/tag/v1.0)

| Goal | Start here | Expected result |
| --- | --- | --- |
| Check the Table II scores | [Recompute Table II](#recompute-table-ii) | Four metrics for nine methods from 970 matched pixel-months |
| Try one pixel without an Earth Engine account | [Offline Python example](#run-the-offline-python-example) | August 2021 NDVI of 0.2623584682 |
| Display a monthly NDVI map | [Earth Engine example](#run-in-the-earth-engine-code-editor) | A small 30 m map and a pixel diagnostic |
| Map your own study area | [Draw a region and export a GeoTIFF](#map-your-own-study-area) | A monthly image aligned to a local Landsat grid |

## Choose the reconstruction mode

| Goal | Earth Engine setting | Observations in the target month |
| --- | --- | --- |
| Validate a missing month | `withholdTargetMonth: true` (default) | Excluded from both Landsat and Sentinel-2 inputs |
| Monitor vegetation | `withholdTargetMonth: false` | Retained after quality screening |

The Python evaluation script always withholds the target month. The Earth Engine script supports both modes. The sample pixel demonstrates the calculation. The 30-pixel benchmark tests accuracy across many months.

## Run the offline Python example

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

## Recompute Table II

Complete the [Python setup above](#run-the-offline-python-example), then run the command for your system:

**Windows PowerShell**

    .\.venv\Scripts\python.exe verify_table_ii.py

**macOS or Linux**

    .venv/bin/python verify_table_ii.py

For LBR-Fuse, expect **RMSE 0.0386, MAE 0.0286, Bias 0.0029 and Pearson correlation 0.9427**. The script reads [970 matched records](benchmark/table_ii.csv) from 30 pixels in 2019–2021. It recomputes the metrics from the saved predictions. See the [data dictionary and scoring rules](benchmark/README.md) for the scope of this check.

## Run in the Earth Engine Code Editor

1. Open the [Earth Engine Code Editor](https://code.earthengine.google.com/) with a registered Cloud project. Create a new script and paste the complete contents of [gee/lbr_fuse_monthly.js](gee/lbr_fuse_monthly.js). Use **Raw** to copy the file.
2. Click **Run** with the default settings. In **Layers**, look for **Monthly NDVI 2021-08**. In **Console**, expand the output dictionary.
3. Check the pixel at 110.22° E, 39.36° N. The expected result is approximately **0.26235849** for `monthly_ndvi` and **31** for `valid_daily_estimates`. The latter counts days with estimates, not satellite acquisitions. The fixed offline example uses a snapshot of the public catalog. For a quick check, the [original shared demonstration](https://code.earthengine.google.com/e45233bfcffde9857d22aa9b4d3faf06) runs the fixed example. Use the repository script for the polygon option.

## Map your own study area

1. In the Code Editor, draw a small polygon with the polygon tool. Keep its import name `geometry`. For an uploaded boundary imported as a FeatureCollection named `table`, add `var geometry = table.geometry();` before the settings block instead.
2. In the existing `settings` block, change the following values. This example retains observations for August 2021 and prepares a Google Drive export.

   ```javascript
   useDrawnRegion: true,
   longitude: 110.22,
   latitude: 39.36,
   year: 2021,
   month: 8,
   withholdTargetMonth: false,
   createDriveExportTask: true
   ```

3. Click **Run**. In polygon mode the script uses the drawn boundary and ignores the demonstration coordinates. Use **Inspector** to read `monthly_ndvi` within the polygon. Masked pixels indicate missing estimates.
4. In **Tasks**, click **Run** beside `LBR_Fuse_2021-08_monitoring`, select the Drive destination and confirm. The export contains one band, `monthly_ndvi`. For a year of maps, repeat with months 1 through 12 using the same boundary and year.

The script reads the projection of the first Landsat 8 scene by system index at the polygon centroid in 2021. This supplies only the [30 m grid and origin](https://developers.google.com/earth-engine/guides/exporting_images). The Console reports the CRS and affine transform. If the centroid lacks 2021 Landsat 8 coverage, select a local reference scene in the `referenceScene` block. Start with a small area and split large regions into tiles using the same reference grid.

**Time coverage.** The study uses growing-season Landsat NDVI from **1986–2024** for annual LandTrendr segmentation and red and near-infrared reflectance from **2000–2024** for the within-stage background fits. The paper examines vegetation dynamics in 2016–2024. The [harmonized Sentinel-2 surface reflectance collection](https://developers.google.com/earth-engine/datasets/catalog/COPERNICUS_S2_SR_HARMONIZED) starts in 2017. Its QA60 band is masked from 25 January 2022 through 28 February 2024. The code requires both SCL and QA60, so dates in that gap do not contribute valid Sentinel-2 observations. Estimates can depend on the Landsat background when local support is missing.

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

Keep the observations in chronological order. The reader accepts optional frac_year values to retain the precision of a supplied decimal-year representation. Set annual_fit to null when the annual fallback is unavailable. Use the stage and annual fallback derived from observations outside the target month.

When adapting the bundled files, remove `expected_ndvi` from your own `context.json`. This field checks the original example only. Recalculate the stage and annual fit for each new pixel and target month. Supply reflectance as scaled physical values, as in the [sample CSV](examples/public_pixel/landsat.csv).

**Windows PowerShell**

    .\.venv\Scripts\python.exe run_example.py --input-dir path/to/your/inputs
    .\.venv\Scripts\python.exe lbr_fuse.py --help

**macOS or Linux**

    .venv/bin/python run_example.py --input-dir path/to/your/inputs
    .venv/bin/python lbr_fuse.py --help

The Python example reconstructs one pixel for one month. The Table II check uses stored predictions. The full baseline training, additional-removal runs and mine-wide evaluation pipelines are outside this release.

## Refresh the public example through Earth Engine

Install the Earth Engine dependency and authenticate using a registered Cloud project. Replace YOUR_PROJECT_ID with the ID of your project. Choose a new output directory on each run. See the [Earth Engine setup instructions](https://developers.google.com/earth-engine/guides/auth).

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
