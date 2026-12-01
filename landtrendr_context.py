"""Month-excluded Google Earth Engine LandTrendr stage, for a supplied pixel collection."""
from __future__ import annotations
from collections.abc import Callable
import ee

ANALYSIS_START_YEAR = 1986
ANALYSIS_END_YEAR = 2024
ANNUAL_PERCENTILE = 75

def mask_landsat_l2(image: ee.Image) -> ee.Image:
    qa = image.select("QA_PIXEL")
    clear = (
        qa.bitwiseAnd(1 << 0).eq(0)
        .And(qa.bitwiseAnd(1 << 1).eq(0))
        .And(qa.bitwiseAnd(1 << 2).eq(0))
        .And(qa.bitwiseAnd(1 << 3).eq(0))
        .And(qa.bitwiseAnd(1 << 4).eq(0))
        .And(qa.bitwiseAnd(1 << 5).eq(0))
        .And(qa.bitwiseAnd(1 << 7).eq(0))
    )
    return image.updateMask(clear).updateMask(image.select("QA_RADSAT").eq(0))


def prep_l57(image: ee.Image, roi: ee.Geometry, point_mask: ee.Image) -> ee.Image:
    masked = mask_landsat_l2(image).clip(roi)
    reflectance = (
        masked.select(["SR_B3", "SR_B4"], ["red", "nir"])
        .multiply(0.0000275)
        .add(-0.2)
    )
    return (
        reflectance.normalizedDifference(["nir", "red"])
        .rename("NDVI")
        .updateMask(point_mask)
        .toFloat()
        .copyProperties(image, ["system:time_start"])
    )


def prep_l89(image: ee.Image, roi: ee.Geometry, point_mask: ee.Image) -> ee.Image:
    masked = mask_landsat_l2(image).clip(roi)
    reflectance = (
        masked.select(["SR_B4", "SR_B5"], ["red", "nir"])
        .multiply(0.0000275)
        .add(-0.2)
    )
    return (
        reflectance.normalizedDifference(["nir", "red"])
        .rename("NDVI")
        .updateMask(point_mask)
        .toFloat()
        .copyProperties(image, ["system:time_start"])
    )


def build_landsat_collection(
    roi: ee.Geometry,
    point_mask: ee.Image,
) -> ee.ImageCollection:
    start = f"{ANALYSIS_START_YEAR}-01-01"
    end = f"{ANALYSIS_END_YEAR + 1}-01-01"

    def collection(dataset: str, prep: Callable) -> ee.ImageCollection:
        return (
            ee.ImageCollection(dataset)
            .filterBounds(roi)
            .filterDate(start, end)
            .map(lambda image: prep(image, roi, point_mask))
            .select("NDVI")
        )

    return (
        collection("LANDSAT/LT05/C02/T1_L2", prep_l57)
        .merge(collection("LANDSAT/LE07/C02/T1_L2", prep_l57))
        .merge(collection("LANDSAT/LC08/C02/T1_L2", prep_l89))
        .merge(collection("LANDSAT/LC09/C02/T1_L2", prep_l89))
    )


def masked_float(name: str) -> ee.Image:
    return (
        ee.Image.constant(0)
        .rename(name)
        .updateMask(ee.Image.constant(0))
        .toFloat()
    )


def percentile_75(collection: ee.ImageCollection) -> ee.Image:
    return ee.Image(
        ee.Algorithms.If(
            collection.size().gt(0),
            collection.reduce(ee.Reducer.percentile([ANNUAL_PERCENTILE])).rename("NDVI"),
            masked_float("NDVI"),
        )
    ).toFloat()


def select_lt_scalar(array_image: ee.Image, mask_array: ee.Image, name: str) -> ee.Image:
    return (
        array_image.arrayPad([1, 1], 0)
        .arrayMask(mask_array.arrayPad([1, 1], 0))
        .arrayReduce(ee.Reducer.sum(), [1])
        .arrayPad([1, 1], 0)
        .arrayGet([0, 0])
        .rename(name)
        .toFloat()
    )


def context_image(points,meta,year,month):
    proj=meta['target_projection']
    roi=points.geometry().buffer(60)
    mask=ee.Image.constant(1).clip(roi).selfMask()
    all_ls=build_landsat_collection(roi,mask).map(
        lambda im:im.reproject(crs=proj['crs'],crsTransform=proj['transform']))
    start=ee.Date.fromYMD(year,month,1)
    end=start.advance(1,'month')
    excluded=all_ls.filterDate('1986-01-01',start).merge(all_ls.filterDate(end,'2025-01-01'))
    annual=[]
    for y in range(1986,2025):
        one=percentile_75(excluded.filterDate(f'{y}-05-01',f'{y}-10-01')).updateMask(mask)
        annual.append(one.multiply(-1).rename('LT_INDEX').addBands(one.rename('NDVI'))
                      .set('year',y).set('system:time_start',ee.Date(f'{y}-05-01').millis()))
    result=ee.Algorithms.TemporalSegmentation.LandTrendr(
        timeSeries=ee.ImageCollection.fromImages(annual),maxSegments=6,
        spikeThreshold=.9,vertexCountOvershoot=3,preventOneYearRecovery=True,
        recoveryThreshold=.25,pvalThreshold=.05,bestModelProportion=.75,minObservationsNeeded=6)
    arr=result.select('LandTrendr')
    vertices=arr.arrayMask(arr.arraySlice(0,3,4))
    starts=vertices.arraySlice(1,0,-1).arraySlice(0,0,1).toFloat()
    ends=vertices.arraySlice(1,1,None).arraySlice(0,0,1).toFloat()
    member=starts.lt(year+.5).And(ends.gte(year+.5))
    segstart=select_lt_scalar(starts,member,'lt_seg_start')
    segend=select_lt_scalar(ends,member,'lt_seg_end')
    fit=result.select('NDVI_fit').arrayGet([year-1986]).rename('ndvi_lt_annual_fit').toFloat()
    before=all_ls.filterDate(f'{year}-05-01',f'{year}-10-01').count().unmask(0).rename('annual_obs_count_before_exclusion')
    after=excluded.filterDate(f'{year}-05-01',f'{year}-10-01').count().unmask(0).rename('annual_obs_count_after_exclusion')
    removed=all_ls.filterDate(start,end).count().unmask(0).rename('target_month_obs_count_removed')
    return ee.Image.cat([segstart,segend,segend.subtract(segstart).add(1).rename('lt_stage_length'),fit,before,after,removed]).reproject(crs=proj['crs'],crsTransform=proj['transform'])


