/* ESRI Map Gallery 2027: Heat without a Trace
Map competition for the Esricon: 03.03-04.03. 2027 in Bonn

Google Earth Engine Script 2:
This script investigates the spatial and temporal occurrence of marine
heatwaves and seafloor hypoxia within the second analysis region of the
Baltic Sea in 2025.

Outputs:
Four multiband GeoTIFF files containing annual metrics and one CSV file
containing daily affected areas.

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

var part = 'part2';
var year = 2025;

var roi = ee.FeatureCollection(table).geometry();
var nativeProjection = ee.Image(temp_2025)
  .select([0])
  .projection();

var grid = nativeProjection.getInfo();

var exportRegion = ee.Image(temp_2025)
  .geometry()
  .bounds(100);

Map.clear();
Map.centerObject(exportRegion, 6);

print('export-rectagle:', exportRegion);

// Calendar and Band Assignment

var dayNames = [];
var p90Indices = [];
var zeros = [];
var dayNumbers = [];

var startTime = Date.UTC(year, 0, 1);

var nDays = Math.round((Date.UTC(year + 1, 0, 1) - startTime) / 86400000);
var leapStart = Date.UTC(2000, 0, 1);

for (var i = 0; i < nDays; i++) {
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
  dayNumbers.push(i + 1);
}


// Import Control

print('Ground-T: Bands, expected ' + nDays, ee.Image(temp_2025).bandNames().size());

print('Surface-T: bands, expected ' + nDays, ee.Image(surface_2025).bandNames().size());

print('O2: Bands, expected ' + nDays, ee.Image(o2_2025).bandNames().size());

print('Groundreference: bands, expected: 732',ee.Image(ref_bottom).bandNames().size());

print(
  'Surfacereference: bands, expected: 732', ee.Image(ref_surface).bandNames().size());


// Inputs

var temperature = ee.Image(temp_2025).rename(dayNames);
var surfaceTemp = ee.Image(surface_2025).rename(dayNames);
var oxygen = ee.Image(o2_2025).rename(dayNames);

var reference = ee.Image(ref_bottom);
var surfaceReference = ee.Image(ref_surface);

var threshold = reference.select(p90Indices, dayNames);

var surfaceThreshold = surfaceReference.select(p90Indices, dayNames);


//  Helperfunctions

var zeroStack = ee.Image.constant(zeros)
  .rename(dayNames)
  .setDefaultProjection(nativeProjection);

// The result variable t is set to t + offset.
// Outside the year: 0, as in the previous code.

function shiftStack(image, offset) {
  var selected = [];
  var renamed = [];
  for (var t = 0; t < nDays; t++) {
    var source = t + offset;
    if (source >= 0 && source < nDays) {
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

function sumDays(stack, name) {
  return stack.reduce(ee.Reducer.sum()).rename(name);
}

// > p90, at least five consecutive warm days.
// Combine qualifying events across a maximum of two valid
// interruption days.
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
  var gapOne = core5.not()
    .and(shiftStack(core5, -1))
    .and(shiftStack(core5, 1))
    .and(validStack);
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
function checkRaster(image, label) {
  print(label, image.reduceRegion({
    reducer: ee.Reducer.minMax(),
    geometry: roi,
    crs: grid.crs,
    crsTransform: grid.transform,
    maxPixels: 1e8,
    tileScale: 4
  }));
}

// Common settings for all four raster exports.
function exportRaster(image, name) {
  var prefix = name + '_' + year + '_' + part;
  Export.image.toDrive({
    image: image.toFloat().unmask(-9999),
    description: prefix + '_fix',
    folder: 'Ostsee_Map',
    fileNamePrefix: prefix,
    region: exportRegion,
    crs: grid.crs,
    crsTransform: grid.transform,
    maxPixels: 1e8,
    fileFormat: 'GeoTIFF',
    formatOptions: {
      cloudOptimized: true,
      noData: -9999
    }
  });
}


// Daily Detection

var validTemp = temperature.mask().gt(0)
  .and(threshold.mask().gt(0))
  .unmask(0, false);

var validSurface = surfaceTemp.mask().gt(0)
  .and(surfaceThreshold.mask().gt(0))
  .unmask(0, false);

var validO2 = oxygen.mask().gt(0)
  .unmask(0, false);

var warm = temperature.gt(threshold)
  .unmask(0, false)
  .and(validTemp);

var surfaceWarm = surfaceTemp.gt(surfaceThreshold)
  .unmask(0, false)
  .and(validSurface);

var mhw = detectMHW(warm, validTemp);
var surfaceMHW = detectMHW(surfaceWarm, validSurface);

var hypoxic = oxygen.lt(2)
  .unmask(0, false)
  .and(validO2);

var jointValid = validTemp.and(validO2);
var validBothTemp = validTemp.and(validSurface);
var validSurfaceO2 = validSurface.and(validO2);
var validAll = validBothTemp.and(validO2);


// Floor MHW + Hypoxia: Nine bands

var validTempDays = sumDays(validTemp, 'valid_temp_days');
var validO2Days = sumDays(validO2, 'valid_o2_days');
var validJointDays = sumDays(jointValid, 'valid_joint_days');

var mhwDays = sumDays(mhw, 'mhw_days')
  .updateMask(validTempDays.gt(0));

var mhwHotDays = sumDays(mhw.and(warm), 'mhw_hot_days')
  .updateMask(validTempDays.gt(0));

var eventCount = sumDays(mhw.and(shiftStack(mhw, -1).not()),'mhw_events').updateMask(validTempDays.gt(0));

var hypoxicDays = sumDays(hypoxic, 'hypoxic_days')
  .updateMask(validO2Days.gt(0));

var compoundDays = sumDays(mhw.and(hypoxic),'compound_days').updateMask(validJointDays.gt(0));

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


//  Surface and Comparison: 13 bands 

var validSurfaceDays = sumDays(validSurface, 'valid_surface_days');

var validBothTempDays = sumDays(validBothTemp, 'valid_both_temp_days');

var validSurfaceO2Days = sumDays(validSurfaceO2, 'valid_surface_o2_days');

var validAllDays = sumDays(validAll, 'valid_all_days');

var surfaceDays = sumDays(surfaceMHW, 'surface_mhw_days').updateMask(validSurfaceDays.gt(0));

var surfaceHotDays = sumDays(surfaceMHW.and(surfaceWarm), 'surface_mhw_hot_days').updateMask(validSurfaceDays.gt(0));

var surfaceEvents = sumDays(surfaceMHW.and(shiftStack(surfaceMHW, -1).not()),'surface_mhw_events').updateMask(validSurfaceDays.gt(0));

var bothDays = sumDays(mhw.and(surfaceMHW).and(validBothTemp),'both_mhw_days').updateMask(validBothTempDays.gt(0));

var bottomOnlyDays = sumDays(mhw.and(surfaceMHW.not()).and(validBothTemp),'bottom_only_mhw_days').updateMask(validBothTempDays.gt(0));

var surfaceOnlyDays = sumDays(surfaceMHW.and(mhw.not()).and(validBothTemp),'surface_only_mhw_days').updateMask(validBothTempDays.gt(0));

var surfaceHypoxicDays = sumDays(  surfaceMHW.and(hypoxic).and(validSurfaceO2),'surface_mhw_hypoxic_days').updateMask(validSurfaceO2Days.gt(0));

var tripleDays = sumDays(surfaceMHW.and(mhw).and(hypoxic).and(validAll),'triple_days').updateMask(validAllDays.gt(0));

var bottomOnJointDays = bothDays.add(bottomOnlyDays);

var surfaceOverlapPercent = bothDays
  .divide(bottomOnJointDays)
  .multiply(100)
  .rename('bottom_mhw_surface_overlap_pct')
  .updateMask(bottomOnJointDays.gt(0));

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


// Floor MHW intensity: four bands

// Reference materials 1993–2022:
// First 366 reference bands.
var bottomMeanIndices = p90Indices.map(function(index) {
  return index - 366;
});

var bottomClimatology = reference.select(bottomMeanIndices, dayNames);

var bottomAnomaly = temperature.subtract(bottomClimatology);

var anomalyInMHW = bottomAnomaly.updateMask(mhw.and(validTemp));

var anomalyInCompound = bottomAnomaly.updateMask(mhw.and(hypoxic).and(validTemp).and(validO2));

var intensityResult = anomalyInMHW
  .reduce(ee.Reducer.mean())
  .rename('bottom_mhw_mean_anomaly_C')
  .addBands([
    anomalyInMHW.reduce(ee.Reducer.max())
      .rename('bottom_mhw_max_anomaly_C'),

    anomalyInMHW.reduce(ee.Reducer.sum())
      .rename('bottom_mhw_cumulative_anomaly_Cdays'),

    anomalyInCompound.reduce(ee.Reducer.mean())
      .rename('bottom_compound_mean_anomaly_C')
  ])
  .toFloat()
  .reproject(nativeProjection)
  .clip(roi);


// Double-Stress Persistence: Six bands

var storyMask = result.select('valid_joint_days').mask().gt(0).clip(roi);

var compoundDaily = mhw.and(hypoxic).and(jointValid)
  .unmask(0, false)
  .updateMask(storyMask);

var comparableCompoundDaily = compoundDaily.and(validAll);

var noSurfaceDaily = comparableCompoundDaily.and(surfaceMHW.not());

var dayCounter = ee.Image.constant(dayNumbers)
  .rename(dayNames)
  .setDefaultProjection(nativeProjection)
  .updateMask(storyMask);

// Missing values interrupt the phase.
// No further gap filling for double stress.
function longestStoryRun(flags, name) {
  var lastBreak = flags.not()
    .multiply(dayCounter)
    .toArray()
    .arrayAccum(0, ee.Reducer.max());
  return dayCounter.toArray()
    .subtract(lastBreak)
    .arrayReduce(ee.Reducer.max(), [0])
    .arrayGet([0])
    .rename(name);
}

var longestCompound = longestStoryRun(compoundDaily,'longest_compound_run_days');

var longestNoSurface = longestStoryRun(noSurfaceDaily,'longest_no_surface_run_days');

var comparableCompoundDays = sumDays(comparableCompoundDaily,'comparable_compound_days');

var noSurfaceDays = sumDays(noSurfaceDaily,'no_surface_compound_days');

var noSurfacePercent = noSurfaceDays
  .divide(comparableCompoundDays)
  .multiply(100)
  .rename('no_surface_compound_pct')
  .updateMask(comparableCompoundDays.gt(0));

var storyValidDays = sumDays(validAll, 'valid_all_days').updateMask(storyMask);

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


// maps

var orange = ['fff7ec', 'fdd49e', 'fc8d59', 'd7301f', '7f0000'];

var purple = ['fff7fb', 'd4b9da', 'a66bbe', '6e247e', '350943'];

Map.addLayer(result.select('mhw_days'), {min: 0, max: nDays, palette: orange},'Ground-MHW: Days',false);
Map.addLayer(surfaceResult.select('surface_mhw_days'),{min: 0, max: nDays, palette: orange},'Surface-MHW: Days',false);
Map.addLayer(result.select('hypoxic_days'), {min: 0, max: nDays, palette: ['f7fbff', '6baed6', '08306b']},'Hypoxie: days',false);
Map.addLayer(result.select('compound_days'),  {min: 0, max: nDays, palette: purple},'Double stress: Days',false);
Map.addLayer(storyRaster.select('longest_compound_run_days'),{min: 0, max: nDays, palette: purple},'Doublestress: longest phase',true);
Map.addLayer(storyRaster.select('no_surface_compound_pct'), {min: 0, max: 100, palette: purple},'Doublestress without surface-MHW [%]',false);

// checks
checkRaster(result.select([
  'mhw_days',
  'mhw_hot_days',
  'mhw_events',
  'compound_days',
  'valid_temp_days',
  'valid_o2_days',
  'valid_joint_days'
]), 'checks ground and Hypoxie:');

checkRaster(surfaceResult.select([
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
]), 'checks surface and comparison:');

checkRaster(intensityResult, 'check MHW-intensity:');

print(
  'persistency-raster: six bands',
  storyRaster.bandNames()
);


// -four GeoTIFF-exports (to reduce computing time)

exportRaster(result, 'Ostsee_Boden_MHW_Hypoxie');
exportRaster(surfaceResult,'Ostsee_MHW_Oberflaeche_Boden');

exportRaster(intensityResult,'Ostsee_Boden_MHW_Intensitaet');

exportRaster(storyRaster,'Ostsee_Doppelstress_Persistenz');


// Daily Areas and CSV 


// The ROI mask defines the analysis area.
// Buffered bounds prevent additional
// weighting of cells at the ROI boundary.
var storyRegion = exportRegion.buffer(5000, 100);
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
var areaSurface = storyAreaByDay(
  surfaceMHW.and(validSurface)
);
var areaCompound = storyAreaByDay(compoundDaily);
var areaNoSurface = storyAreaByDay(noSurfaceDaily);
var areaValidSurface = storyAreaByDay(validSurface);
var areaValidJoint = storyAreaByDay(jointValid);
var areaValidAll = storyAreaByDay(validAll);
var storyRows = [];

for (var t = 0; t < nDays; t++) {
  var band = dayNames[t];
  var knownSurface = ee.Number(
    areaValidSurface.get(band)
  );
  var knownJoint = ee.Number(
    areaValidJoint.get(band)
  );

  var knownAll = ee.Number(
    areaValidAll.get(band)
  );
  storyRows.push(ee.Feature(null, {
    date: ee.Date.fromYMD(year, 1, 1)
      .advance(t, 'day')
      .format('YYYY-MM-dd'),
    surface_mhw_km2: ee.Algorithms.If(
      knownSurface.gt(0),
      areaSurface.get(band),
      null
    ),
    compound_km2: ee.Algorithms.If(
      knownJoint.gt(0),
      areaCompound.get(band),
      null
    ),
    no_surface_compound_km2: ee.Algorithms.If(
      knownAll.gt(0),
      areaNoSurface.get(band),
      null
    ),
    valid_surface_km2: knownSurface,
    valid_joint_km2: knownJoint,
    valid_all_km2: knownAll
  }));
}

var csvPrefix = 'Ostsee_Doppelstress_Tagesflaechen_'
  + year + '_' + part;

Export.table.toDrive({
  collection: ee.FeatureCollection(storyRows),
  description: csvPrefix + '_fix',
  folder: 'Ostsee_Map',
  fileNamePrefix: csvPrefix,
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
