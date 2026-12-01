# Public satellite demonstration pixel

This example uses the 30 m pixel containing 110.22° E, 39.36° N and targets August 2021. The three input files were produced by the Earth Engine example in this repository. The stage was computed after excluding the target month. The offline script performs target-month exclusion on both observation files.

- landsat.csv contains quality-screened red and near-infrared surface reflectance from Landsat Collection 2 Level-2. Landsat data courtesy of the U.S. Geological Survey. [Source and data credits](https://www.usgs.gov/centers/eros/data-citation)
- sentinel.csv contains same-day Sentinel-2 NDVI medians after aggregating valid reflectance to the Landsat grid. Contains modified Copernicus Sentinel data (2021). [Copernicus Sentinel data terms](https://cds.climate.copernicus.eu/licences/ec-sentinel)
- context.json records the grid, target month, month-excluded LandTrendr stage and annual NDVI, observation counts, and expected demonstration result.

The demonstration coordinates identify a public satellite input example. The manuscript reports the separate benchmark evaluation.
