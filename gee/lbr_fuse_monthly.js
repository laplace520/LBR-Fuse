// LBR-Fuse monthly NDVI for the Google Earth Engine Code Editor.
// Paste this entire script into the Code Editor and click Run.
// Landsat data courtesy of the U.S. Geological Survey.
// The example uses modified Copernicus Sentinel data (2021).
// SPDX-License-Identifier: MIT

var settings = {
  // For a new site, draw a polygon named geometry and enable useDrawnRegion.
  useDrawnRegion: false,
  longitude: 110.22,
  latitude: 39.36,
  year: 2021,
  month: 8,
  // true: test a withheld month. false: retain observations for monitoring.
  withholdTargetMonth: true,
  createDriveExportTask: false
};

// The demonstration uses the original fixed 30 m grid.
var crs = 'EPSG:32649';
var transform = [30, 0, 305085, 0, -30, 4424715];
var examplePoint = ee.Geometry.Point([settings.longitude, settings.latitude]);
var region = examplePoint.buffer(120, 1).bounds(1);
if (settings.useDrawnRegion) {
  if (typeof geometry === 'undefined') {
    throw new Error('Draw a polygon named geometry in the Code Editor first.');
  }
  region = geometry;
  // Obtain a stable 30 m grid for every target month at this site.
  var referenceScene = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
    .filterBounds(region.centroid(1))
    .filterDate('2021-01-01', '2022-01-01')
    .sort('system:index').first();
  var projection = ee.Image(referenceScene).select('SR_B4').projection().getInfo();
  crs = projection.crs;
  transform = projection.transform;
  print('Landsat grid for the selected region', projection);
}
var grid = ee.Projection(crs, transform);
var inputRegion = region.buffer(60, 1);
var firstYear = 1986;
var lastYear = 2024;
var dayMillis = 86400000;
var windowDays = 45;
var sigmaDays = 18;
var targetStart = ee.Date.fromYMD(settings.year, settings.month, 1);
var targetEnd = targetStart.advance(1, 'month');
var historyStart = ee.Date.fromYMD(firstYear, 1, 1);
var historyEnd = ee.Date.fromYMD(lastYear + 1, 1, 1);
var yearMonth = settings.year + '-' + ('0' + settings.month).slice(-2);

function applyHoldout(collection) {
  if (!settings.withholdTargetMonth) {
    return collection;
  }
  return collection.filter(ee.Filter.or(
    ee.Filter.lt('system:time_start', targetStart.millis()),
    ee.Filter.gte('system:time_start', targetEnd.millis())
  ));
}

function constant(value) {
  return ee.Image.constant(value).toDouble().setDefaultProjection(grid);
}

function emptyBand(name) {
  return constant(0).rename(name).selfMask();
}

function decimalYear(date) {
  var year = ee.Number(date.get('year'));
  var start = ee.Date.fromYMD(year, 1, 1);
  return year.add(date.millis().subtract(start.millis())
    .divide(start.advance(1, 'year').millis().subtract(start.millis())));
}

function landsatReflectance(image, bands) {
  // Remove fill, dilated cloud, cirrus, cloud, shadow, snow and water.
  var clear = image.select('QA_PIXEL').bitwiseAnd(191).eq(0)
    .and(image.select('QA_RADSAT').eq(0));
  return image.select(bands, ['red', 'nir']).multiply(0.0000275).add(-0.2)
    .updateMask(clear).clip(inputRegion)
    .copyProperties(image, ['system:time_start']);
}

var landsat = ee.ImageCollection([]);
[
  ['LT05', ['SR_B3', 'SR_B4']],
  ['LE07', ['SR_B3', 'SR_B4']],
  ['LC08', ['SR_B4', 'SR_B5']],
  ['LC09', ['SR_B4', 'SR_B5']]
].forEach(function(sensor) {
  var collection = ee.ImageCollection('LANDSAT/' + sensor[0] + '/C02/T1_L2')
    .filterBounds(inputRegion).filterDate(historyStart, historyEnd)
    .map(function(image) { return landsatReflectance(image, sensor[1]); });
  landsat = landsat.merge(collection);
});
landsat = applyHoldout(landsat);

// Derive the active LandTrendr stage from growing-season Landsat P75 NDVI.
function buildStageContext() {
  var ndviSeries = landsat.filter(ee.Filter.calendarRange(5, 9, 'month'))
    .map(function(image) {
      return image.normalizedDifference(['nir', 'red']).rename('NDVI').toFloat()
        .reproject(grid).copyProperties(image, ['system:time_start']);
    });
  var annual = ee.List.sequence(firstYear, lastYear).map(function(year) {
    var start = ee.Date.fromYMD(year, 5, 1);
    var season = ndviSeries.filterDate(start, start.advance(5, 'month'))
      .merge(ee.ImageCollection([emptyBand('NDVI').toFloat()]));
    var p75 = season.reduce(ee.Reducer.percentile([75])).rename('NDVI').toFloat();
    return p75.multiply(-1).rename('loss_index').addBands(p75)
      .set('system:time_start', start.millis());
  });
  var landTrendr = ee.Algorithms.TemporalSegmentation.LandTrendr({
    timeSeries: ee.ImageCollection.fromImages(annual),
    maxSegments: 6,
    spikeThreshold: 0.9,
    vertexCountOvershoot: 3,
    preventOneYearRecovery: true,
    recoveryThreshold: 0.25,
    pvalThreshold: 0.05,
    bestModelProportion: 0.75,
    minObservationsNeeded: 6
  });
  var series = landTrendr.select('LandTrendr');
  var vertices = series.arrayMask(series.arraySlice(0, 3, 4));
  var starts = vertices.arraySlice(1, 0, -1).arraySlice(0, 0, 1);
  var ends = vertices.arraySlice(1, 1).arraySlice(0, 0, 1);
  var midpoint = settings.year + 0.5;
  var member = starts.lt(midpoint).and(ends.gte(midpoint));

  function selectVertex(values, name) {
    return values.arrayMask(member).arrayReduce(ee.Reducer.sum(), [1])
      .arrayPad([1, 1], 0).arrayGet([0, 0]).rename(name);
  }

  var begin = selectVertex(starts, 'stage_start');
  var end = selectVertex(ends, 'stage_end');
  var yearIndex = settings.year - firstYear;
  var annualFit = landTrendr.select('NDVI_fit').arrayPad([yearIndex + 1], -9999)
    .arrayGet([yearIndex]).rename('annual_fit');
  return ee.Image.cat([begin, end, annualFit.updateMask(annualFit.neq(-9999))])
    .updateMask(end.gt(begin)).setDefaultProjection(grid);
}

var terms = ['constant', 'trend', 'cos1', 'sin1', 'cos2', 'sin2', 'cos3', 'sin3'];
var redNames = terms.map(function(term) { return term + '_red'; });
var nirNames = terms.map(function(term) { return term + '_nir'; });
var coefficientNames = redNames.concat(nirNames);

function design(year, center) {
  var fraction = year.subtract(year.floor());
  var columns = [constant(1), year.subtract(center)];
  for (var harmonic = 1; harmonic <= 3; harmonic++) {
    var angle = fraction.multiply(2 * Math.PI * harmonic);
    columns.push(angle.cos(), angle.sin());
  }
  return ee.Image.cat(columns).rename(terms);
}

// Fit both reflectance channels with centered time and pixel-specific harmonic order.
function fitBackground(context) {
  var stageLandsat = landsat.filterDate('2000-01-01', historyEnd).map(function(image) {
    var date = image.date();
    var year = constant(date.get('year'));
    var inStage = year.gte(context.select('stage_start'))
      .and(year.lte(context.select('stage_end')));
    var reflectance = image.select(['red', 'nir']).toDouble().updateMask(inStage)
      .reproject(grid);
    var time = constant(decimalYear(date)).rename('time')
      .updateMask(reflectance.mask().reduce(ee.Reducer.min()));
    return reflectance.addBands(time);
  }).merge(ee.ImageCollection([emptyBand('red')
    .addBands([emptyBand('nir'), emptyBand('time')])]));

  var center = stageLandsat.select('time').mean().rename('center');
  var count = stageLandsat.select('time').count().unmask(0).rename('stage_landsat_count');
  var rows = stageLandsat.map(function(image) {
    var time = image.select('time');
    return design(time, center).addBands(image.select(['red', 'nir']))
      .updateMask(time.mask());
  });
  var fits = [
    [4, count.gte(6).and(count.lt(10))],
    [6, count.gte(10).and(count.lt(14))],
    [8, count.gte(14)]
  ].map(function(option) {
    var usedTerms = terms.slice(0, option[0]);
    var fit = rows.select(usedTerms.concat(['red', 'nir']))
      .reduce(ee.Reducer.linearRegression(usedTerms.length, 2));
    var coefficients = fit.select('coefficients').arrayFlatten([usedTerms, ['red', 'nir']]);
    terms.slice(usedTerms.length).forEach(function(term) {
      coefficients = coefficients.addBands(constant([0, 0])
        .rename([term + '_red', term + '_nir']));
    });
    var errors = fit.select('residuals');
    var error = errors.arrayGet([0]).add(errors.arrayGet([1])).multiply(0.5)
      .rename('fit_rmse');
    return coefficients.select(coefficientNames).addBands(error).updateMask(option[1]);
  });
  return ee.ImageCollection.fromImages(fits).mosaic().setDefaultProjection(grid)
    .addBands([center, count]);
}

function predictBackground(model, time) {
  var x = design(time, model.select('center'));
  var red = model.select(redNames).multiply(x.rename(redNames)).reduce(ee.Reducer.sum());
  var nir = model.select(nirNames).multiply(x.rename(nirNames)).reduce(ee.Reducer.sum());
  var total = nir.add(red);
  return nir.subtract(red).divide(total).clamp(-1, 1)
    .updateMask(total.abs().gte(1e-6));
}

function aggregateToGrid(image) {
  return image.reduceResolution({reducer: ee.Reducer.mean(), maxPixels: 64})
    .reproject(grid);
}

function sentinelObservation(image) {
  var clearScl = image.select('SCL').remap([0, 1, 3, 6, 8, 9, 10, 11],
    [0, 0, 0, 0, 0, 0, 0, 0], 1);
  var clearQa = image.select('QA60').bitwiseAnd((1 << 10) | (1 << 11)).eq(0);
  var refl = image.select(['B4', 'B8'], ['red', 'nir'])
    .multiply(0.0001).updateMask(clearScl.and(clearQa));
  var clearFraction = aggregateToGrid(refl.mask().reduce(ee.Reducer.min())
    .unmask(0, false).setDefaultProjection(image.select('B4').projection()));
  var ndvi = aggregateToGrid(refl).normalizedDifference(['nir', 'red'])
    .rename('observed').updateMask(clearFraction.gte(0.5 - 1e-7)).clip(inputRegion);
  var date = image.date();
  return ndvi.addBands(constant(date.millis()).rename('timestamp').updateMask(ndvi.mask()))
    .set('day', date.format('yyyy-MM-dd'));
}

function vectorColumn(matrix, index) {
  return matrix.arraySlice(1, index, index + 1).arrayProject([0]);
}

function vectorReduce(vector, reducer) {
  return vector.arrayReduce(reducer, [0]).arrayPad([1], 0).arrayGet([0]);
}

function localObservations(model) {
  var sentinel = applyHoldout(ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
    .filterBounds(inputRegion).filterDate(targetStart.advance(-windowDays, 'day'),
      targetEnd.advance(windowDays, 'day'))
    .filter(ee.Filter.lte('CLOUDY_PIXEL_PERCENTAGE', 70))).map(sentinelObservation);

  // Combine scenes on one UTC date using the median and its earliest valid time.
  var dates = sentinel.aggregate_array('day').distinct();
  var packed = dates.map(function(day) {
    var sameDay = sentinel.filter(ee.Filter.eq('day', day));
    var observed = sameDay.select('observed').median();
    var stamp = sameDay.select('timestamp').min();
    var year = ee.Number(ee.Date(day).get('year'));
    var jan1 = ee.Date.fromYMD(year, 1, 1);
    var fraction = stamp.subtract(jan1.millis())
      .divide(jan1.advance(1, 'year').millis().subtract(jan1.millis())).add(year);
    var residual = observed.subtract(predictBackground(model, fraction)).rename('residual');
    return ee.Image.cat([
      observed, stamp, residual.unmask(0),
      residual.mask().unmask(0).rename('has_residual')
    ]).toDouble();
  });

  // One zero-weight row keeps arrays defined when a pixel has no clear observations.
  var names = ['observed', 'timestamp', 'residual', 'has_residual'];
  var dummy = constant([0, 0, 0, 0]).rename(names);
  var matrix = ee.ImageCollection.fromImages(packed.add(dummy)).select(names).toArray();
  var sorted = matrix.arraySort(matrix.arraySlice(1, 0, 1));
  return {
    ndvi: vectorColumn(sorted, 0),
    time: vectorColumn(sorted, 1),
    residual: vectorColumn(sorted, 2),
    hasResidual: vectorColumn(sorted, 3)
  };
}

function reconstructDay(targetDate, model, context, observations) {
  var targetTime = targetDate.millis();
  var signedDays = observations.time.subtract(targetTime).divide(dayMillis);
  var distance = signedDays.floor().abs();
  var valid = observations.time.gt(0).and(signedDays.neq(0)).and(distance.lte(windowDays));
  var weights = distance.divide(sigmaDays).pow(2).multiply(-0.5).exp().multiply(valid);
  var count = vectorReduce(valid, ee.Reducer.sum());
  var halfWeight = vectorReduce(weights, ee.Reducer.sum()).multiply(0.5);
  var passedHalf = weights.arrayAccum(0).gte(halfWeight).and(valid);
  var weightedMedian = vectorReduce(observations.ndvi.arrayMask(passedHalf),
    ee.Reducer.firstNonNull());

  var before = valid.and(signedDays.lt(0));
  var after = valid.and(signedDays.gt(0));
  var lastTime = vectorReduce(observations.time.multiply(before), ee.Reducer.max());
  var farFuture = 1e15;
  var nextTime = vectorReduce(observations.time.multiply(after)
    .add(after.not().multiply(farFuture)), ee.Reducer.min());
  var hasBefore = lastTime.gt(0);
  var hasAfter = nextTime.lt(farFuture);
  var lastNdvi = vectorReduce(observations.ndvi.multiply(
    before.and(observations.time.eq(lastTime))), ee.Reducer.sum());
  var nextNdvi = vectorReduce(observations.ndvi.multiply(
    after.and(observations.time.eq(nextTime))), ee.Reducer.sum());
  var gap = nextTime.subtract(lastTime).divide(dayMillis).floor();
  var daysBefore = constant(targetTime).subtract(lastTime).divide(dayMillis).floor();
  var daysAfter = nextTime.subtract(targetTime).divide(dayMillis).floor();
  var alpha = daysBefore.divide(gap.max(1)).where(gap.lte(0), 0);
  var both = hasBefore.and(hasAfter);
  var linear = lastNdvi.add(nextNdvi.subtract(lastNdvi).multiply(alpha))
    .where(both.not(), lastNdvi.add(nextNdvi));
  var linearGap = gap.where(both.not(), daysBefore.multiply(hasBefore)
    .add(daysAfter.multiply(hasAfter)).multiply(2));
  var qMedian = count.divide(6).clamp(0, 1).multiply(count.divide(8).clamp(0, 1));
  var qLinear = hasBefore.add(hasAfter).multiply(0.5)
    .multiply(linearGap.divide(-32).exp());
  var localWeight = qMedian.add(qLinear);
  var local = weightedMedian.multiply(qMedian).add(linear.multiply(qLinear))
    .divide(localWeight).updateMask(localWeight.gt(0));

  var base = predictBackground(model, constant(decimalYear(targetDate)));
  var residualWeights = weights.multiply(observations.hasResidual);
  var residualCount = vectorReduce(valid.multiply(observations.hasResidual), ee.Reducer.sum());
  var correction = vectorReduce(observations.residual.multiply(residualWeights), ee.Reducer.sum())
    .divide(vectorReduce(residualWeights, ee.Reducer.sum())).where(residualCount.lt(2), 0);
  var corrected = base.add(correction).clamp(-1, 1);
  var qLocal = localWeight.clamp(0, 1);
  var qBackground = residualCount.divide(6).clamp(0, 1)
    .multiply(model.select('fit_rmse').divide(-0.04).exp())
    .multiply(correction.abs().divide(-0.12).exp());

  var sumWeight = qLocal.add(qBackground);
  var fused = qLocal.multiply(local).add(qBackground.multiply(corrected))
    .divide(sumWeight).updateMask(sumWeight.gt(0))
    .unmask(local).unmask(corrected).clamp(-1, 1);
  var localFallback = vectorReduce(observations.ndvi.arrayMask(valid), ee.Reducer.median())
    .updateMask(count.gt(0));
  return fused.unmask(localFallback).unmask(context.select('annual_fit'))
    .updateMask(model.select('constant_red').mask()).rename('ndvi')
    .set('system:time_start', targetTime);
}

var context = buildStageContext();
var model = fitBackground(context);
var observations = localObservations(model);
var dates = ee.List.sequence(0, targetEnd.difference(targetStart, 'day').subtract(1));
var daily = ee.ImageCollection.fromImages(dates.map(function(offset) {
  return reconstructDay(targetStart.advance(offset, 'day'), model, context, observations);
}));
var monthlyNdvi = daily.median().rename('monthly_ndvi').toFloat()
  .setDefaultProjection(grid).clip(region)
  .set('system:time_start', targetStart.millis())
  .set('withhold_target_month', settings.withholdTargetMonth);

var mode = settings.withholdTargetMonth ? 'whole-month holdout' : 'monthly monitoring';
var diagnostic = monthlyNdvi.addBands(daily.count().rename('valid_daily_estimates'))
  .addBands(context.select(['stage_start', 'stage_end']))
  .addBands(model.select('stage_landsat_count'));
if (!settings.useDrawnRegion) {
  print('LBR-Fuse ' + yearMonth + ' | ' + mode, diagnostic.reduceRegion({
    reducer: ee.Reducer.first(),
    geometry: examplePoint,
    crs: crs,
    crsTransform: transform,
    maxPixels: 1000
  }));
} else {
  print('LBR-Fuse ' + yearMonth + ' | ' + mode + ' | Use Inspector to check pixels.');
}

Map.centerObject(region);
Map.addLayer(monthlyNdvi, {
  min: 0, max: 0.65, palette: ['f7f3df', 'bad67b', '51a463', '115947']
}, 'Monthly NDVI ' + yearMonth);
if (!settings.useDrawnRegion) {
  Map.addLayer(examplePoint, {color: '303030'}, 'Example pixel', false);
}

if (settings.createDriveExportTask) {
  Export.image.toDrive({
    image: monthlyNdvi,
    description: 'LBR_Fuse_' + yearMonth +
      (settings.withholdTargetMonth ? '_holdout' : '_monitoring'),
    region: region,
    crs: crs,
    crsTransform: transform,
    maxPixels: 1e8,
    fileFormat: 'GeoTIFF'
  });
}
