/* ESRI Map Gallery 2027: Heat without a Trace
Map competition for the Esricon: 03.03-04.03. 2027 in Bonn

Google Earth Engine Script 3:
This script applies the annual analysis to the northern region and adds a diagnostic for missing surface-temperature 
results. It exports the same set of annual products and the daily area table for Part 3.

Used Datasets:
Copernicus Marine Service. Baltic Sea Physics Reanalysis [data set]. Product BALTICSEA_MULTIYEAR_PHY_003_011.
Variables used are daily seafloor temperature (bottomT), daily potential temperature at approximately 0.5 m 
(thetao), and bathymetry (deptho). The temperature inputs span 1993–2025 across the workflow. 
DOI 10.48670/moi-00013

Copernicus Marine Service. Baltic Sea Biogeochemistry Reanalysis [data set]. Product BALTICSEA_MULTIYEAR_BGC_003_012. 
The analysis uses daily dissolved oxygen at the seafloor (o2b) for the target years, expressed in mg/L in the analysis 
rasters. DOI 10.48670/moi-00012

Hobday, A. J., Alexander, L. V., Perkins, S. E., Smale, D. A., Straub, S. C., Oliver, E. C. J., Benthuysen, J. A., 
Burrows, M. T., Donat, M. G., Feng, M., Holbrook, N. J., Moore, P. J., Scannell, H. A., Sen Gupta, A., & Wernberg, 
T. (2016). A hierarchical approach to defining marine heatwaves. Progress in Oceanography, 141, 227–238. 
DOI 10.1016/j.pocean.2015.12.014

Author: Justin Lingg-Laham
E-Mail: justinlingglaham@gmail.com
*/

var roi = ee.FeatureCollection(table).geometry();

var o2 = ee.Image(o2_2025);
var temp = ee.Image(temp_2025);

Map.clear();
Map.centerObject(roi, 7);

// import-check
print('O2-bands (365):', o2.bandNames().size());
print('Temperature-bands (365):', temp.bandNames().size());

// Calculate directly using the daily data series
// Masked values are not included in the calculation.
// Oxygen is already expressed in mg/L.

var validO2Days = o2.reduce(ee.Reducer.count()).rename('valid_o2_days');

var hypoxicDays = o2
  .lt(2)
  .reduce(ee.Reducer.sum())
  .rename('hypoxic_days')
  .updateMask(validO2Days.gt(0));

var hypoxicPercent = hypoxicDays
  .divide(validO2Days)
  .multiply(100)
  .rename('hypoxic_percent');

// Use the original grid for the threshold calculation.
// This ensures that the result does not depend on the map zoom level.
var nativeProjection = o2.select([0]).projection();

var result = hypoxicDays
  .addBands(hypoxicPercent)
  .addBands(validO2Days)
  .reproject(nativeProjection)
  .clip(roi);

// map
var colors = ['f7fbff', 'c6dbef', '6baed6','756bb1', 'b63679', '67001f'];

Map.addLayer(result.select('hypoxic_days'), {min: 0, max: 365, palette: colors},'Days with Ground-Oxygen < 2 mg/L | 2025',true);

Map.addLayer(  result.select('hypoxic_percent'),{min: 0, max: 100, palette: colors},'Percentage of days with low oxygen levels [%]',false);

Map.addLayer(
  result.select('valid_o2_days'), {min: 0, max: 365, palette: ['ffffff', '006d2c']},'Check: Valid Oxygen Days',false);

var checks = result
  .updateMask(result.select('valid_o2_days').gt(0))
  .reduceRegion({
    reducer: ee.Reducer.minMax(),
    geometry: roi,
    crs: nativeProjection,
    maxPixels: 1e7,
    tileScale: 4
  });

print('Review of Annual Figures:', checks);

// Bottom MHW + Hypoxia, Pilot Analysis 2025
// Prerequisites: Imports table, temp_2025, o2_2025, ref_bottom

var roi = ee.FeatureCollection(table).geometry();
var reference = ee.Image(ref_bottom);

var nativeProjection = ee.Image(temp_2025)
  .select([0]).projection();

// Assign daily bands and reference 
// The reference uses a 366-day calendar.
// That is why March 2025 also begins on reference day 61.

var dayNames = [];
var p90Indices = [];
var zeros = [];

var startTime = Date.UTC(2025, 0, 1);
var leapStart = Date.UTC(2000, 0, 1);

for (var i = 0; i < 365; i++) {
  var date = new Date(startTime + i * 86400000);
  var leapDate = Date.UTC(
    2000,
    date.getUTCMonth(),
    date.getUTCDate()
  );
  var index = Math.round((leapDate - leapStart) / 86400000);

  dayNames.push('d' + ('000' + i).slice(-3));
  p90Indices.push(366 + index);
  zeros.push(0);
}

var temperature = ee.Image(temp_2025).rename(dayNames);
var oxygen = ee.Image(o2_2025).rename(dayNames);

var threshold = reference.select(p90Indices, dayNames);

print('referencebands — 732:',reference.bandNames().size());

print('Tempbands — 365:', temperature.bandNames().size());

print(
  'oxygenbands — 365:', oxygen.bandNames().size());

// Postpone a batch

var zeroStack = ee.Image.constant(zeros)
  .rename(dayNames)
  .setDefaultProjection(nativeProjection);

// The result array `t` is assigned the input value of `t + offset`.
// For the event logic, 0 is used for values outside the year.

function shiftStack(image, offset) {
  var selected = [];
  var renamed = [];
  for (var t = 0; t < 365; t++) {
    var source = t + offset;
    if (source >= 0 && source < 365) {
      selected.push(source);
      renamed.push(dayNames[t]);
    }
  }

  return zeroStack.addBands(
    image.select(selected, renamed),
    null,
    true
  ).select(dayNames);
}

// Validity and Threshold Exceedance

// Invalid values remain identifiable via separate validity masks.
// The internal 0 prevents event detection for invalid values.

var validTemp = temperature.mask().gt(0)
  .and(threshold.mask().gt(0))
  .unmask(0, false);

var warm = temperature.gt(threshold)
  .unmask(0, false)
  .and(validTemp);

// At least five consecutive warm days

var starts = warm;
for (var ahead = 1; ahead <= 4; ahead++) {
  starts = starts.and(
    shiftStack(warm, ahead)
  );
}

var core = starts;
for (var behind = 1; behind <= 4; behind++) {
  core = core.or(
    shiftStack(starts, -behind)
  );
}

//Link events across known short gaps
// A valid gap day between two events.

var gap1 = core.not()
  .and(shiftStack(core, -1))
  .and(shiftStack(core, 1))
  .and(validTemp);

// First day of a valid two-day break.

var gap2First = core.not()
  .and(shiftStack(core.not(), 1))
  .and(shiftStack(core, -1))
  .and(shiftStack(core, 2))
  .and(validTemp)
  .and(shiftStack(validTemp, 1));

var mhw = core
  .or(gap1)
  .or(gap2First)
  .or(shiftStack(gap2First, -1));

// Hypoxia: Oxygen levels below 2 mg/L

var validO2 = oxygen.mask().gt(0)
  .unmask(0, false);

var hypoxic = oxygen.lt(2)
  .unmask(0, false)
  .and(validO2);

var jointValid = validTemp.and(validO2);

function sumDays(stack, name) {
  return stack.reduce(ee.Reducer.sum()).rename(name);
}

// Yearly 
var validTempDays = sumDays(validTemp, 'valid_temp_days');

var validO2Days = sumDays(validO2, 'valid_o2_days');

var validJointDays = sumDays(jointValid, 'valid_joint_days');

// Event days, including 1–2 connecting days in between.

var mhwDays = sumDays(mhw, 'mhw_days').updateMask(validTempDays.gt(0));

// Only warm days within these events.

var mhwHotDays = sumDays(mhw.and(warm), 'mhw_hot_days').updateMask(validTempDays.gt(0));

// Number of consecutive events.

var eventStarts = mhw.and(shiftStack(mhw, -1).not());

var eventCount = sumDays(eventStarts, 'mhw_events').updateMask(validTempDays.gt(0));

var hypoxicDays = sumDays(hypoxic, 'hypoxic_days').updateMask(validO2Days.gt(0));

// Days with an MHW event AND hypoxia.

var compoundDays = sumDays(mhw.and(hypoxic), 'compound_days').updateMask(validJointDays.gt(0));

// Percentage of days with valid data for both variables.

var compoundPercent = compoundDays
  .divide(validJointDays)
  .multiply(100)
  .rename('compound_percent')
  .updateMask(validJointDays.gt(0));

var result = mhwDays.addBands([
  mhwHotDays,
  eventCount,
  hypoxicDays,
  compoundDays,
  compoundPercent,
  validTempDays.updateMask(validTempDays.gt(0)),
  validO2Days.updateMask(validO2Days.gt(0)),
  validJointDays.updateMask(validJointDays.gt(0))
])
  .toFloat()
  .reproject(nativeProjection)
  .clip(roi);

// map

Map.centerObject(roi, 7);

Map.addLayer(result.select('mhw_days'), { min: 0, max: 330, palette: ['fff7ec', 'fdd49e', 'fc8d59', 'd7301f', '7f0000']}, 'Boden-MHW: Event Days 2025', true);

Map.addLayer(result.select('compound_days'), {min: 0, max: 100,  palette: ['f7f4f9', 'd4b9da', 'df65b0', 'ce1256', '67001f']}, 'Ground MHW + Hypoxia: Shared Days', false);

Map.addLayer(result.select('hypoxic_days'), {min: 0,max: 365, palette: ['f7fbff', 'c6dbef', '6baed6', '2171b5', '08306b']}, 'Hypoxie: TDays under 2 mg/L', false);

// checks

print('Review of Annual Figures:', result.select([
  'mhw_days',
  'mhw_hot_days',
  'mhw_events',
  'compound_days',
  'valid_temp_days',
  'valid_o2_days',
  'valid_joint_days'
]).reduceRegion({
  reducer: ee.Reducer.minMax(),
  geometry: roi,
  crs: nativeProjection,
  maxPixels: 1e8,
  tileScale: 4
}));

// Export for ArcGIS Pro

var grid = nativeProjection.getInfo();
Export.image.toDrive({
  image: result.unmask(-9999),
  description: 'Ostsee_Boden_MHW_Hypoxie_2025_part3',
  folder: 'Ostsee_Map',
  fileNamePrefix: 'Ostsee_Boden_MHW_Hypoxie_2025_part3',
  region: roi,
  crs: grid.crs,
  crsTransform: grid.transform,
  maxPixels: 1e8,
  fileFormat: 'GeoTIFF',
  formatOptions: {
    cloudOptimized: true,
    noData: -9999
  }
});


// SURFACE MHW + COMPARISON WITH BOTTOM MHW AND HYPOXIA
// Append this to the working bottom code below.

// Additional imports:
// surface_2025 = Baltic_Sea_surfaceT_C_2025
// ref_surface = Baltic Sea_surfaceT_Reference_1993_2025


//Temperature and Custom Surface Reference
var surfaceTemp = ee.Image(surface_2025).rename(dayNames);

var surfaceReference = ee.Image(ref_surface);

var surfaceThreshold = surfaceReference.select(p90Indices, dayNames);

print('Oberflächentemperatur: Bänder (soll 365)',surfaceTemp.bandNames().size());

print('Oberflächenreferenz: Bänder (soll 732)', surfaceReference.bandNames().size());

// Valid only if both temperature AND reference are present
var validSurface = surfaceTemp.mask().gt(0)
  .and(surfaceThreshold.mask().gt(0))
  .unmask(0, false);

var surfaceWarm = surfaceTemp.gt(surfaceThreshold)
  .unmask(0, false)
  .and(validSurface);

// Detect MHW

// Same rules as on the ground:
// > 90th percentile, at least 5 consecutive days.
// Qualified events with no more than 2 valid
// interruption days are combined.
// Missing values are not bridged.

function detectMHW(warmStack, validStack) {
  var starts5 = warmStack;
  for (var k = 1; k <= 4; k++) {
    starts5 = starts5.and(shiftStack(warmStack, k));
  }
  var core5 = starts5;
  for (var lag = 1; lag <= 4; lag++) {
    core5 = core5.or(shiftStack(starts5, -lag));
  }
  // one gapday
  var gapOne = core5.not()
    .and(shiftStack(core5, -1))
    .and(shiftStack(core5, 1))
    .and(validStack);

  // two gapdays
  var gapTwoFirst = core5.not()
    .and(shiftStack(core5.not(), 1))
    .and(shiftStack(core5, -1))
    .and(shiftStack(core5, 2))
    .and(validStack)
    .and(shiftStack(validStack, 1));

  return core5
    .or(gapOne)
    .or(gapTwoFirst)
    .or(shiftStack(gapTwoFirst, -1));
}

var surfaceMHW = detectMHW(surfaceWarm, validSurface);
var validBothTemp = validTemp.and(validSurface);
var validSurfaceO2 = validSurface.and(validO2);
var validAll = validBothTemp.and(validO2);
var validSurfaceDays = sumDays(validSurface, 'valid_surface_days');

var validBothTempDays = sumDays(validBothTemp, 'valid_both_temp_days');

var validSurfaceO2Days = sumDays(validSurfaceO2, 'valid_surface_o2_days');

var validAllDays = sumDays(validAll, 'valid_all_days');

// Surface MHW: Annual Key Figures
// Days with events, including valid connected gaps

var surfaceDays = sumDays(surfaceMHW, 'surface_mhw_days').updateMask(validSurfaceDays.gt(0));

// Only days above the threshold within the events
var surfaceHotDays = sumDays(surfaceMHW.and(surfaceWarm), 'surface_mhw_hot_days').updateMask(validSurfaceDays.gt(0));

// Number of events
var surfaceStarts = surfaceMHW.and(shiftStack(surfaceMHW, -1).not());

var surfaceEvents = sumDays(surfaceStarts, 'surface_mhw_events').updateMask(validSurfaceDays.gt(0));

// Daily Comparison of Surface and Ground Temperatures

// Only days with valid data for BOTH temperatures.
// A missing temperature does not count as "no MHW."

var bothDays = sumDays(mhw.and(surfaceMHW).and(validBothTemp),'both_mhw_days').updateMask(validBothTempDays.gt(0));

var bottomOnlyDays = sumDays(mhw.and(surfaceMHW.not()).and(validBothTemp),'bottom_only_mhw_days').updateMask(validBothTempDays.gt(0));

var surfaceOnlyDays = sumDays(surfaceMHW.and(mhw.not()).and(validBothTemp),'surface_only_mhw_days').updateMask(validBothTempDays.gt(0));

// Concurrent with hypoxia at the seafloor

var surfaceHypoxicDays = sumDays(surfaceMHW.and(hypoxic).and(validSurfaceO2),'surface_mhw_hypoxic_days').updateMask(validSurfaceO2Days.gt(0));

var tripleDays = sumDays(surfaceMHW.and(mhw).and(hypoxic).and(validAll),'triple_days').updateMask(validAllDays.gt(0));

// Percentage of days with a minimum hourly temperature at ground level that also had a minimum hourly temperature at the surface.
// Based on the number of days with a minimum hourly temperature at ground level for which both temperatures are valid.
var bottomOnJointDays = bothDays.add(bottomOnlyDays);

var surfaceOverlapPercent = bothDays
  .divide(bottomOnJointDays)
  .multiply(100)
  .rename('bottom_mhw_surface_overlap_pct')
  .updateMask(bottomOnJointDays.gt(0));

//Results grid: 13 bands

var surfaceResult = surfaceDays.addBands([
  surfaceHotDays,
  surfaceEvents,
  bothDays,
  bottomOnlyDays,
  surfaceOnlyDays,
  surfaceHypoxicDays,
  tripleDays,
  surfaceOverlapPercent,
  validSurfaceDays.updateMask(validSurfaceDays.gt(0)),
  validBothTempDays.updateMask(validBothTempDays.gt(0)),
  validSurfaceO2Days.updateMask(validSurfaceO2Days.gt(0)),
  validAllDays.updateMask(validAllDays.gt(0))
])
  .toFloat()
  .reproject(nativeProjection)
  .clip(roi);

// maps

Map.addLayer(surfaceResult.select('surface_mhw_days'),{ min: 0,max: 365,palette: ['fff7ec', 'fdd49e', 'fc8d59', 'd7301f', '7f0000']},'Surface MHW: Event Days 2025', true);

Map.addLayer(surfaceResult.select('bottom_only_mhw_days'),{min: 0,max: 365, palette: ['f7f4f9', 'd4b9da', 'c994c7', '88419d', '4d004b']}, 'Ground-level MHW without concurrent surface-level MHW',false);

Map.addLayer(surfaceResult.select('both_mhw_days'), {min: 0,max: 365,palette: ['fff7ec', 'fdd49e', 'fc8d59', 'd7301f', '7f0000']},'Simultaneous MHW: Surface + Ground',false);

Map.addLayer(surfaceResult.select('triple_days'),{min: 0, max: 365, palette: ['f7f4f9', 'd4b9da', 'df65b0', 'ce1256', '67001f']},'Surface MHW + Bottom MHW + Hypoxia', false);

// checks

print('Surface Inspection and Comparison:',
  surfaceResult.select([
    'surface_mhw_days',
    'surface_mhw_hot_days',
    'surface_mhw_events',
    'both_mhw_days',
    'bottom_only_mhw_days',
    'surface_only_mhw_days',
    'triple_days',
    'valid_surface_days',
    'valid_both_temp_days',
    'valid_all_days'
  ]).reduceRegion({
    reducer: ee.Reducer.minMax(),
    geometry: roi,
    crs: nativeProjection,
    maxPixels: 1e8,
    tileScale: 4
  })
);

// Export for ArcGIS Pro

Export.image.toDrive({
  image: surfaceResult.unmask(-9999),
  description: 'Ostsee_MHW_Oberflaeche_Boden_2025_part3',
  folder: 'Ostsee_Map',
  fileNamePrefix: 'Ostsee_MHW_Oberflaeche_Boden_2025_part3',
  region: roi,
  crs: grid.crs,
  crsTransform: grid.transform,
  maxPixels: 1e8,
  fileFormat: 'GeoTIFF',
  formatOptions: {
    cloudOptimized: true,
    noData: -9999
  }
});

// INTENSITY OF GROUND-LEVEL MAXIMUM WATER LEVEL | 2025
// Append to the existing GEE code.
// Reference data: 1993–2025

//  Select seasonal reference data 
// First 366 reference bands: mean values.
// Last 366 reference bands: p90 thresholds.
var bottomMeanIndices = p90Indices.map(function(i) {
  return i - 366;
});

var bottomClimatology = reference.select(bottomMeanIndices, dayNames);

// Temperature deviation from the reference standard [°C]
var bottomAnomaly = temperature.subtract(bottomClimatology);

var anomalyInMHW = bottomAnomaly.updateMask(mhw.and(validTemp));

var anomalyInCompound = bottomAnomaly.updateMask(mhw.and(hypoxic).and(validTemp).and(validO2));

// Annual Key Figures

// Average across all valid MHW event days.
// Longer events contribute more days accordingly
var meanIntensity = anomalyInMHW
  .reduce(ee.Reducer.mean())
  .rename('bottom_mhw_mean_anomaly_C');

var maxIntensity = anomalyInMHW
  .reduce(ee.Reducer.max())
  .rename('bottom_mhw_max_anomaly_C');

// Sum of daily deviations during the MHW.
// Unit: °C-days..
var cumulativeIntensity = anomalyInMHW
  .reduce(ee.Reducer.sum())
  .rename('bottom_mhw_cumulative_anomaly_Cdays');

// Mean deviation during floor MHW + hypoxia
var compoundIntensity = anomalyInCompound
  .reduce(ee.Reducer.mean())
  .rename('bottom_compound_mean_anomaly_C');

// Result: foru bands

var intensityResult = meanIntensity.addBands([
  maxIntensity,
  cumulativeIntensity,
  compoundIntensity
])
  .toFloat()
  .reproject(nativeProjection)
  .clip(roi);

Map.addLayer(intensityResult.select('bottom_mhw_mean_anomaly_C'),
  {min: 0,max: 6.5,palette: ['fff7ec', 'fdd49e', 'fc8d59', 'd7301f', '7f0000']},'Ground-level MHW: moderate intensity [°C]',false);

print('check about MHW-intensity:',
  intensityResult.reduceRegion({
    reducer: ee.Reducer.minMax(),
    geometry: roi,
    crs: nativeProjection,
    maxPixels: 1e8,
    tileScale: 4
  })
);

// export

Export.image.toDrive({
  image: intensityResult.unmask(-9999),
  description: 'Ostsee_Boden_MHW_Intensitaet_2025_part3',
  folder: 'Ostsee_Map',
  fileNamePrefix: 'Ostsee_Boden_MHW_Intensitaet_2025_part3',
  region: roi,
  crs: grid.crs,
  crsTransform: grid.transform,
  maxPixels: 1e8,
  fileFormat: 'GeoTIFF',
  formatOptions: {
    cloudOptimized: true,
    noData: -9999
  }
});

// DOUBLE STRESS: PERSISTENCE AND ANNUAL TREND 2025
// APPEND to the existing soil and surface code.

// Fixed analysis area from the existing results.
var storyMask = result.select('valid_joint_days')
  .mask().gt(0).clip(roi);

// Combined stress: low blood oxygen levels and hypoxia.
var compoundDaily = mhw.and(hypoxic).and(jointValid)
  .unmask(0, false).updateMask(storyMask);

// For the surface comparison, only fully valid days.
var comparableCompoundDaily = compoundDaily.and(validAll);

var noSurfaceDaily = comparableCompoundDaily
  .and(surfaceMHW.not());

// 1. Longest consecutive phase

// Day numbers 1 through 365.
var dayNumbers = [];
for (var storyDay = 1; storyDay <= 365; storyDay++) {
  dayNumbers.push(storyDay);
}
var dayCounter = ee.Image.constant(dayNumbers)
  .rename(dayNames)
  .setDefaultProjection(nativeProjection)
  .updateMask(storyMask);

// Phase length:
// Today's day number minus the last interruption.
// Missing values interrupt phases.
// Compound gaps are not additionally connected.
function longestStoryRun(flags, outputName) {
  var lastBreak = flags.not()
    .multiply(dayCounter)
    .toArray()
    .arrayAccum(0, ee.Reducer.max());
  return dayCounter.toArray()
    .subtract(lastBreak)
    .arrayReduce(ee.Reducer.max(), [0])
    .arrayGet([0])
    .rename(outputName);
}
var longestCompound = longestStoryRun(compoundDaily,'longest_compound_run_days');

var longestNoSurface = longestStoryRun(noSurfaceDaily,'longest_no_surface_run_days');

// 2. Portion Excluding Surface MHW

var comparableCompoundDays = sumDays(comparableCompoundDaily,'comparable_compound_days');

var noSurfaceDays = sumDays(noSurfaceDaily,'no_surface_compound_days');

// Denominator: Compound days with a valid surface area comparison.
// Without compound days, the percentage is undefined.

var noSurfacePercent = noSurfaceDays
  .divide(comparableCompoundDays)
  .multiply(100)
  .rename('no_surface_compound_pct')
  .updateMask(comparableCompoundDays.gt(0));

var storyValidDays = sumDays(validAll,'valid_all_days').updateMask(storyMask);

// 3. New raster

var storyRaster = longestCompound.addBands([
  longestNoSurface,
  comparableCompoundDays,
  noSurfaceDays,
  noSurfacePercent,
  storyValidDays
])
  .toFloat()
  .setDefaultProjection(nativeProjection)
  .clip(roi);

Map.addLayer(  storyRaster.select('longest_compound_run_days'), {min: 0,max: 100, palette: ['fff7fb', 'd4b9da', 'a66bbe', '6e247e', '350943']},'Longest Phase: Floor MHW + Hypoxia', false);

Map.addLayer(storyRaster.select('no_surface_compound_pct'), {min: 0, max: 100, palette: ['fff7ec', 'fdd49e', 'fc8d59', 'd7301f', '7f0000']},'Compound-days without surface-MHW (%)',false);

print('New Persistence Grid: Band Names', storyRaster.bandNames());

Export.image.toDrive({
  image: storyRaster.unmask(-9999),
  description: 'Ostsee_Doppelstress_Persistenz_2025_part3',
  folder: 'Ostsee_Map',
  fileNamePrefix: 'Ostsee_Doppelstress_Persistenz_2025_part3',
  region: roi,
  crs: grid.crs,
  crsTransform: grid.transform,
  maxPixels: 1e8,
  fileFormat: 'GeoTIFF',
  formatOptions: {
    cloudOptimized: true,
    noData: -9999
  }
});

//4. Daily Affected Area


// The ROI mask defines the analysis area.
// Buffered bounds prevent additional weighting
// of the same grid cells at the ROI boundary.

var storyRegion = roi.bounds(100).buffer(5000, 100);
var storyPixelArea = ee.Image.pixelArea().divide(1e6);

function storyAreaByDay(flags) {
  return flags.unmask(0, false)
    .updateMask(storyMask)
    .multiply(storyPixelArea)
    .reduceRegion({
      reducer: ee.Reducer.sum(),
      geometry: storyRegion,
      crs: grid.crs,
      crsTransform: grid.transform,
      maxPixels: 1e8,
      tileScale: 8
    });
}

// One dictionary per stack of books instead of 365 individual queries.
var areaSurface = storyAreaByDay(surfaceMHW.and(validSurface));

var areaCompound = storyAreaByDay(compoundDaily);
var areaNoSurface = storyAreaByDay(noSurfaceDaily);

var areaValidSurface = storyAreaByDay(validSurface);
var areaValidJoint = storyAreaByDay(jointValid);
var areaValidAll = storyAreaByDay(validAll);

// 5. Table with one row per day

var storyRows = [];
for (var storyIndex = 0; storyIndex < 365; storyIndex++) {
  var storyBand = dayNames[storyIndex];
  var storyDate = ee.Date('2025-01-01')
    .advance(storyIndex, 'day');
  var knownSurfaceArea = ee.Number(
    areaValidSurface.get(storyBand)
  );
  var knownJointArea = ee.Number(
    areaValidJoint.get(storyBand)
  );
  var knownAllArea = ee.Number(
    areaValidAll.get(storyBand)
  );
  storyRows.push(ee.Feature(null, {
    date: storyDate.format('YYYY-MM-dd'),
    surface_mhw_km2: ee.Algorithms.If(
      knownSurfaceArea.gt(0),
      areaSurface.get(storyBand),
      null
    ),
    compound_km2: ee.Algorithms.If(
      knownJointArea.gt(0),
      areaCompound.get(storyBand),
      null
    ),
    no_surface_compound_km2: ee.Algorithms.If(
      knownAllArea.gt(0),
      areaNoSurface.get(storyBand),
      null
    ),
    valid_surface_km2: knownSurfaceArea,
    valid_joint_km2: knownJointArea,
    valid_all_km2: knownAllArea
  }));
}

var storyDailyTable = ee.FeatureCollection(storyRows);

Export.table.toDrive({
  collection: storyDailyTable,
  description: 'Ostsee_Doppelstress_Tagesflaechen_2025_part3',
  folder: 'Ostsee_Map',
  fileNamePrefix: 'Ostsee_Doppelstress_Tagesflaechen_2025_part3',
  fileFormat: 'CSV',
  selectors: [
    'date',
    'surface_mhw_km2',
    'compound_km2',
    'no_surface_compound_km2',
    'valid_surface_km2',
    'valid_joint_km2',
    'valid_all_km2'
  ]
});

// DIAGNOSIS: Where are the surface values being lost?
// APPEND to the existing code.

// View original imports: expand and check asset paths.
print('diagnostic: surface-Import', ee.Image(surface_2025));
print('diagnosis: reference-Import', ee.Image(ref_surface));

// Check whether the reference is actually structured this way:
// Bands 0–365 = mean values, bands 366–731 = p90.
print('Reference: the first three band names', surfaceReference.bandNames().slice(0, 3));

print('reference: bandnames starting at index 366 – expected p90',surfaceReference.bandNames().slice(366, 369));

// Check availability independently of one another.
var debugTempMask = surfaceTemp.mask().gt(0).unmask(0, false);

var debugP90Mask = surfaceThreshold.mask().gt(0).unmask(0, false);

// Additional value check.
// -5 to 50 °C is just a generous diagnostic range.
// This block does not affect the MHW calculation.
var debugTempRange = surfaceTemp.gte(-5)
  .and(surfaceTemp.lte(50))
  .and(debugTempMask)
  .unmask(0, false);

var debugP90Range = surfaceThreshold.gte(-5)
  .and(surfaceThreshold.lte(50))
  .and(debugP90Mask)
  .unmask(0, false);

// Day counts per grid cell, including valid zeros.
var debugSurface = sumDays(debugTempMask, 'temperatur_maskierte_gueltige_tage'
).addBands([sumDays(debugP90Mask, 'p90_maskierte_gueltige_tage'),
  sumDays(debugTempRange, 'temperatur_tage_im_C_bereich'),
  sumDays(debugP90Range, 'p90_tage_im_C_bereich'),
  sumDays(debugTempRange.and(debugP90Range),'gemeinsame_tage_im_C_bereich'
  ),sumDays(validSurface, 'gueltige_tage_bisheriger_code'),
  surfaceResult.select('surface_mhw_days')
    .mask().gt(0).unmask(0, false)
    .rename('ergebnis_vorhanden_1_ja_0_nein')
]).clip(roi);

print('diagnosis surface Part 3 – Min/Max',
  debugSurface.reduceRegion({
    reducer: ee.Reducer.minMax(),
    geometry: roi,
    crs: grid.crs,
    crsTransform: grid.transform,
    maxPixels: 1e8,
    tileScale: 4
  })
);

Map.addLayer(debugSurface.select('p90_tage_im_C_bereich'),{min: 0, max: 365, palette: ['ff0000', 'ffff00', '008837']},'DIAGNOSIS: Valid p90 reference days',false);
