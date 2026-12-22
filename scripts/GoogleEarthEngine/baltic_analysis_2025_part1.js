/* ESRI Map Gallery 2027: Heat without a Trace
Map competition for the Esricon: 03.03-04.03. 2027 in Bonn

Google Earth Engine Script 1:
This script is used for applying annual analysis of Daily seafloor temperature, surface-layer temperature 
and seafloor oxygen for the first of three regions of the Baltic Sea for the Year 2025. The exported annual   
layers and daily area tables are then derived in R for merging the Baltic-Masaic from Part 1,2 and 3.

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

print("O2-Bands – expected 365:", o2.bandNames().size());
print("Temperatur-Bands – expected 365:", temp.bandNames().size());

// Calculate over Daily-Bands
// Oxygen in mg/L .

var validO2Days = o2
  .reduce(ee.Reducer.count())
  .rename('valid_o2_days');

var hypoxicDays = o2
  .lt(2)
  .reduce(ee.Reducer.sum())
  .rename('hypoxic_days')
  .updateMask(validO2Days.gt(0));

var hypoxicPercent = hypoxicDays
  .divide(validO2Days)
  .multiply(100)
  .rename('hypoxic_percent');

// Using Ground-raster for Threshold

var nativeProjection = o2.select([0]).projection();

var result = hypoxicDays
  .addBands(hypoxicPercent)
  .addBands(validO2Days)
  .reproject(nativeProjection)
  .clip(roi);

// map (hypoxic days)
var colors = ['f7fbff', 'c6dbef', '6baed6', '756bb1', 'b63679', '67001f'];

Map.addLayer(result.select('hypoxic_days'),{min: 0, max: 365, palette: colors},'Days with Greoundfloor-O2 < 2 mg/L | 2025',true);

Map.addLayer(result.select('hypoxic_percent'), {min: 0, max: 100, palette: colors},'share oxygen-low days [%]',false);

Map.addLayer(result.select('valid_o2_days'),{min: 0, max: 365, palette: ['ffffff', '006d2c']},'controll: Valid oxygen days',false);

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


// Ground-MHW + Hypoxie for 2025
// Needings: Imports table, temp_2025, o2_2025, ref_bottom (See R-Script)


var roi = ee.FeatureCollection(table).geometry();
var reference = ee.Image(ref_bottom);

var nativeProjection = ee.Image(temp_2025)
  .select([0]).projection();

// Assign Daily Bands and References 

// Reference uses a 366-Days-Calender (March begins with Reference day 61)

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
  var index = Math.round(
    (leapDate - leapStart) / 86400000
  );
  dayNames.push('d' + ('000' + i).slice(-3));
  p90Indices.push(366 + index);
  zeros.push(0);
}

var temperature = ee.Image(temp_2025).rename(dayNames);
var oxygen = ee.Image(o2_2025).rename(dayNames);

var threshold = reference.select(p90Indices, dayNames);

print('Referencebands — has to be: 732:', reference.bandNames().size());

print('Temperaturebands — has to be: 365:', temperature.bandNames().size());

print('Oxygenbands — has to be: 365:',oxygen.bandNames().size());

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

// Validity and Exceeding the Threshold

// Missing values remain identifiable via separate validity masks.
// The internal 0 prevents event detection for missing values.
var validTemp = temperature.mask().gt(0)
  .and(threshold.mask().gt(0))
  .unmask(0, false);

var warm = temperature.gt(threshold)
  .unmask(0, false)
  .and(validTemp);

// At least five consecutive warm days (Hobday et al., 2016)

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

// Connect events across known short gaps 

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

// Hypoxie: Oxygen lower then 2 mg/L

var validO2 = oxygen.mask().gt(0)
  .unmask(0, false);

var hypoxic = oxygen.lt(2)
  .unmask(0, false)
  .and(validO2);

var jointValid = validTemp.and(validO2);

function sumDays(stack, name) {
  return stack.reduce(ee.Reducer.sum()).rename(name);
}

// "Annual Financial Highlights"

var validTempDays = sumDays(validTemp, 'valid_temp_days');

var validO2Days = sumDays(validO2, 'valid_o2_days');

var validJointDays = sumDays(jointValid, 'valid_joint_days');

var mhwDays = sumDays(mhw, 'mhw_days')
  .updateMask(validTempDays.gt(0));

// Only warm days during these events.

var mhwHotDays = sumDays(
  mhw.and(warm), 'mhw_hot_days'
).updateMask(validTempDays.gt(0));

// Number of related events.

var eventStarts = mhw.and(shiftStack(mhw, -1).not());

var eventCount = sumDays(eventStarts, 'mhw_events').updateMask(validTempDays.gt(0));

var hypoxicDays = sumDays(hypoxic, 'hypoxic_days').updateMask(validO2Days.gt(0));

// Days with an MHW event AND hypoxia.

var compoundDays = sumDays(mhw.and(hypoxic), 'compound_days').updateMask(validJointDays.gt(0));

// Percentage of days with valid data for both measures.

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

// maps
Map.centerObject(roi, 7);

Map.addLayer(result.select('mhw_days'), {min: 0,max: 330, palette: ['fff7ec', 'fdd49e', 'fc8d59', 'd7301f', '7f0000']}, 'Boden-MHW: Ereignistage 2025', true);

Map.addLayer(result.select('compound_days'), {min: 0, max: 100, palette: ['f7f4f9', 'd4b9da', 'df65b0', 'ce1256', '67001f']}, 'Boden-MHW + Hypoxie: gemeinsame Tage', false);

Map.addLayer(result.select('hypoxic_days'), {min: 0,max: 365, palette: ['f7fbff', 'c6dbef', '6baed6', '2171b5', '08306b']}, 'Hypoxie: Tage unter 2 mg/L', false);

// Checks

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

//  Export for ArcGIS Pro 

var grid = nativeProjection.getInfo();

Export.image.toDrive({
  image: result.unmask(-9999),
  description: 'Ostsee_Boden_MHW_Hypoxie_2025_part1',
  folder: 'Ostsee_Map',
  fileNamePrefix: 'Ostsee_Boden_MHW_Hypoxie_2025_part1',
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


/* SURFACE HIGH WATER LEVEL + COMPARISON WITH GROUND HIGH WATER LEVEL AND HYPOXIA
Append this to the working base code below.

// Additional Imports:
// surface_2025 = Ostsee_surfaceT_C_2025
// ref_surface  = Ostsee_surfaceT_Referenz_1993_2025


*/ 
// Temperature and Local Surface Reference
var surfaceTemp = ee.Image(surface_2025).rename(dayNames);

var surfaceReference = ee.Image(ref_surface);

var surfaceThreshold = surfaceReference.select(p90Indices, dayNames);

print('Surface temperature: Bands (365)', surfaceTemp.bandNames().size());

print('Surface Reference: Bands (732)', surfaceReference.bandNames().size());

// Valid only if both temperature AND reference are present
var validSurface = surfaceTemp.mask().gt(0)
  .and(surfaceThreshold.mask().gt(0))
  .unmask(0, false);

var surfaceWarm = surfaceTemp.gt(surfaceThreshold)
  .unmask(0, false)
  .and(validSurface);

/* Identifying MHW (Marine Heatwaves) following Hobday et al., 2016
Same rules as on the ground:
> 90th percentile, at least 5 consecutive days.
Qualifying events with no more than 2 valid
days of interruption are combined.
*/ 

function detectMHW(warmStack, validStack) {
  var starts5 = warmStack;
  for (var k = 1; k <= 4; k++) {
    starts5 = starts5.and(shiftStack(warmStack, k));
  }
  var core5 = starts5;
  for (var lag = 1; lag <= 4; lag++) {
    core5 = core5.or(shiftStack(starts5, -lag));
  }

  // A day off
  var gapOne = core5.not()
    .and(shiftStack(core5, -1))
    .and(shiftStack(core5, 1))
    .and(validStack);

  // Two days of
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

// Days Valid for Both
var validBothTemp = validTemp.and(validSurface);

var validSurfaceO2 = validSurface.and(validO2);

var validAll = validBothTemp.and(validO2);

var validSurfaceDays = sumDays(validSurface, 'valid_surface_days');

var validBothTempDays = sumDays(validBothTemp, 'valid_both_temp_days');

var validSurfaceO2Days = sumDays(validSurfaceO2, 'valid_surface_o2_days');

var validAllDays = sumDays(  validAll, 'valid_all_days');

// Surface MHW: Annual Key Figures

// Event days, including valid associated gaps
var surfaceDays = sumDays(surfaceMHW, 'surface_mhw_days').updateMask(validSurfaceDays.gt(0));

// Only days above the threshold within the events
var surfaceHotDays = sumDays(surfaceMHW.and(surfaceWarm),'surface_mhw_hot_days').updateMask(validSurfaceDays.gt(0));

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

// Results grid: 13 bands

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

// Maps

Map.addLayer(
  surfaceResult.select('surface_mhw_days'), {min: 0,max: 365,palette: ['fff7ec', 'fdd49e', 'fc8d59', 'd7301f', '7f0000']},'Surface-MHW: mhw-Days 2025',true);

Map.addLayer(surfaceResult.select('bottom_only_mhw_days'),{min: 0,max: 365, palette: ['f7f4f9', 'd4b9da', 'c994c7', '88419d', '4d004b']},'Ground-level MHW without concurrent surface-level MHW', false);

Map.addLayer(surfaceResult.select('both_mhw_days'), {min: 0,max: 365,palette: ['fff7ec', 'fdd49e', 'fc8d59', 'd7301f', '7f0000']},'Simultaneous MHW: Surface + Ground',false);

Map.addLayer(
  surfaceResult.select('triple_days'),
  {min: 0,max: 365, palette: ['f7f4f9', 'd4b9da', 'df65b0', 'ce1256', '67001f']},'Surface MHW + Bottom MHW + Hypoxia', false);

// Checks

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
  description: 'Ostsee_MHW_Oberflaeche_Boden_2025_part1',
  folder: 'Ostsee_Map',
  fileNamePrefix: 'Ostsee_MHW_Oberflaeche_Boden_2025_part1',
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

/*
INTENSITY OF GROUND-LEVEL MAXIMUM HEAT | 2025
Append to the existing GEE code.
Reference period: 1993–2025

Select seasonal reference period 
*/ 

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

// Annual Financial Highlights

// Average across all valid MHW event days.
// Longer events contribute more days accordingly.

var meanIntensity = anomalyInMHW
  .reduce(ee.Reducer.mean())
  .rename('bottom_mhw_mean_anomaly_C');

var maxIntensity = anomalyInMHW
  .reduce(ee.Reducer.max())
  .rename('bottom_mhw_max_anomaly_C');

// Sum of daily deviations during the MHW.
// Unit: °C-days.

var cumulativeIntensity = anomalyInMHW
  .reduce(ee.Reducer.sum())
  .rename('bottom_mhw_cumulative_anomaly_Cdays');

// Mean deviation during floor MHW + hypoxia
var compoundIntensity = anomalyInCompound
  .reduce(ee.Reducer.mean())
  .rename('bottom_compound_mean_anomaly_C');

// Results: four bands

var intensityResult = meanIntensity.addBands([
  maxIntensity,
  cumulativeIntensity,
  compoundIntensity
])
  .toFloat()
  .reproject(nativeProjection)
  .clip(roi);

Map.addLayer(
  intensityResult.select('bottom_mhw_mean_anomaly_C'),{min: 0,max: 6.5, palette: ['fff7ec', 'fdd49e', 'fc8d59', 'd7301f', '7f0000']},'Floor MHW: medium intensity [°C]',false);

print('Monitoring MHW Intensity:',
  intensityResult.reduceRegion({
    reducer: ee.Reducer.minMax(),
    geometry: roi,
    crs: nativeProjection,
    maxPixels: 1e8,
    tileScale: 4
  })
);

// Export

Export.image.toDrive({
  image: intensityResult.unmask(-9999),
  description: 'Ostsee_Boden_MHW_Intensitaet_2025_part1',
  folder: 'Ostsee_Map',
  fileNamePrefix: 'Ostsee_Boden_MHW_Intensitaet_2025_part1',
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


//DOUBLE STRESS: PERSISTENCE AND ANNUAL PATTERN IN 2025
// APPEND to the existing soil and surface code.

// Fixed analysis area from the existing result.
var storyMask = result.select('valid_joint_days')
  .mask().gt(0).clip(roi);

// Combined stress: low blood oxygen levels and hypoxia.
var compoundDaily = mhw.and(hypoxic).and(jointValid)
  .unmask(0, false).updateMask(storyMask);

// For the surface comparison, only fully valid days.
var comparableCompoundDaily = compoundDaily.and(validAll);

var noSurfaceDaily = comparableCompoundDaily.and(surfaceMHW.not());

// Daily numbers 1 to 365.
var dayNumbers = [];
for (var storyDay = 1; storyDay <= 365; storyDay++) {
  dayNumbers.push(storyDay);
}
var dayCounter = ee.Image.constant(dayNumbers)
  .rename(dayNames)
  .setDefaultProjection(nativeProjection)
  .updateMask(storyMask);

// Length of a phase:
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

var longestNoSurface = longestStoryRun(  noSurfaceDaily,'longest_no_surface_run_days');

//  2. Portion excluding surface MHW

var comparableCompoundDays = sumDays(comparableCompoundDaily,'comparable_compound_days');

var noSurfaceDays = sumDays(noSurfaceDaily, 'no_surface_compound_days');

// Denominator: Compound days with a valid surface area comparison.
// Without compound days, the percentage is undefined.
var noSurfacePercent = noSurfaceDays
  .divide(comparableCompoundDays)
  .multiply(100)
  .rename('no_surface_compound_pct')
  .updateMask(comparableCompoundDays.gt(0));

var storyValidDays = sumDays(
  validAll,
  'valid_all_days'
).updateMask(storyMask);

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

Map.addLayer(storyRaster.select('longest_compound_run_days'),{min: 0,max: 100,palette: ['fff7fb', 'd4b9da', 'a66bbe', '6e247e', '350943']},'longest Phase: ground-MHW + Hypoxie',false);

Map.addLayer( storyRaster.select('no_surface_compound_pct'),  {min: 0,max: 100, palette: ['fff7ec', 'fdd49e', 'fc8d59', 'd7301f', '7f0000']},'Compound-days without surface-MHW (%)',false);

print('New Persistence Grid: Band Names', storyRaster.bandNames());

// The map colors shown above are just a preview.
// We'll check the maximum phase length using the exported raster.

Export.image.toDrive({
  image: storyRaster.unmask(-9999),
  description: 'Ostsee_Doppelstress_Persistenz_2025_part1',
  folder: 'Ostsee_Map',
  fileNamePrefix: 'Ostsee_Doppelstress_Persistenz_2025_part1',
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

// using a Dictionary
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
  description: 'Ostsee_Doppelstress_Tagesflaechen_2025_part1',
  folder: 'Ostsee_Map',
  fileNamePrefix: 'Ostsee_Doppelstress_Tagesflaechen_2025_part1',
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
