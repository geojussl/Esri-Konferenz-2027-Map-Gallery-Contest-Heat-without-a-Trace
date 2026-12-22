# Heat without a Trace

**Marine heatwaves and low-oxygen conditions on the entire Baltic seafloor, 2025. R workflow, 2025**  
Author: Justin Lingg-Laham 

How often do marine heatwaves (MHWs) and low oxygen coincide at the Baltic seafloor on days when the surface does not experience a heatwave? This notebook prepares the daily environmental data and turns regional Google Earth Engine (GEE) exports into maps, area estimates and a time series for 2025.

**How to use this notebook**  
Render the document to read the code without running it. For analysis, open the source in RStudio and run individual chunks interactively. Several chunks open file dialogs, install packages or overwrite existing outputs. Use a separate working copy of the data. The original R comments and console messages are in German.

Set `BALTIC_DATA` to the absolute path of the project data folder in your R session with `Sys.setenv(BALTIC_DATA = "D:/Baltic/data")`, adapting the example to your computer. The default is `data` under the current working directory. Set `BALTIC_ROI` to the Baltic boundary shapefile or select it when prompted.

**Reading guide**  
Start with the temperature records and work through the three regions. Pause after preparing the boundaries to run the regional GEE scripts separately. Resume with the exported rasters and tables. The last two appendices document the 2023 pilot and a design experiment.

## Contents

- [Temperature records and seasonal thresholds](#temperature-records-and-seasonal-thresholds)
- [Prepare daily inputs for 2025](#prepare-daily-inputs-for-2025)
- [Regional inputs for Part 2](#regional-inputs-for-part-2)
- [Regional inputs for Part 3](#regional-inputs-for-part-3)
- [Divide the Baltic Sea into analysis regions](#divide-the-baltic-sea-into-analysis-regions)
- [Combine the regional results](#combine-the-regional-results)
- [Map and quantify compound stress](#map-and-quantify-compound-stress)
- [Daily affected area](#daily-affected-area)
- [Appendix A · Southern Baltic pilot in 2023](#appendix-a--southern-baltic-pilot-in-2023)
- [Appendix B · Map layout experiment](#appendix-b--map-layout-experiment)

# Temperature records and seasonal thresholds

A warm day in winter and a warm day in summer require different benchmarks. The workflow estimates a seasonal threshold for each grid cell and treats surface and seafloor temperatures separately.

## Assemble daily seafloor temperatures

The first step reads the Copernicus Marine `bottomT` files, checks their dates and stacks the daily layers from 1993 through 2025. A companion CSV links each GeoTIFF band to its date.

<details>
<summary>Show R code</summary>

```r
# Alle bottomT-Downloads -> EIN GeoTIFF für 1993–2025
# Ein Band pro Tag, chronologisch sortiert

for (pkg in c("terra", "ncdf4")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)}}

library(terra)
library(ncdf4)

# Eine Datei aus dem Ordner mit allen Downloads auswählen
input_dir <- dirname(file.choose())
files <- list.files(input_dir,pattern = "\\.nc$",full.names = TRUE,ignore.case = TRUE)

if (length(files) == 0) stop("Keine NetCDF-Dateien gefunden.")

out_dir <- file.path(input_dir, "GEE_vorbereitung")
dir.create(out_dir, showWarnings = FALSE)

# Eigener temporärer Ordner für die Verarbeitung
temp_dir <- tempfile("terra_", tmpdir = out_dir)
dir.create(temp_dir)
terraOptions(memfrac = 0.4, tempdir = temp_dir)

start_date <- as.Date("1993-01-01")
end_date <- as.Date("2025-12-31")
expected <- seq(start_date, end_date, by = "day")

bbox <- ext(9.83, 21.19, 53.89, 57.48)

# Metadaten lesen
read_dates <- function(file) {
  nc <- nc_open(file)
  on.exit(nc_close(nc))

  if (!"bottomT" %in% names(nc$var)) {
    stop("Keine Variable bottomT in: ", basename(file))}

  unit <- ncatt_get(nc, "bottomT", "units")$value
  if (unit != "degrees_C") {
    stop("Temperatureinheit prüfen: ", unit)}

  calendar <- ncatt_get(nc, "time", "calendar")
  if (calendar$hasatt &&
      !calendar$value %in% c(
        "standard", "gregorian", "proleptic_gregorian"
      )) {
    stop("Unerwarteter Kalender: ", calendar$value)}

  time_unit <- ncatt_get(nc, "time", "units")$value
  if (!grepl("^seconds since 1970-01-01", time_unit)) {
    stop("Zeitkodierung bitte mitteilen: ", time_unit)}

  dates <- as.Date(as.POSIXct(
      ncvar_get(nc, "time"),
      origin = "1970-01-01",
      tz = "UTC"),
    tz = "UTC")

  if (anyNA(dates) || is.unsorted(dates)) {
    stop("Ungültige oder unsortierte Zeitachse: ", basename(file))}
  dates
}

date_lists <- lapply(files, read_dates)

# Nur Tage innerhalb der Referenzperiode auswählen
indices <- lapply(date_lists, function(d) {which(d >= start_date & d <= end_date)})

active <- lengths(indices) > 0
files <- files[active]
date_lists <- date_lists[active]
indices <- indices[active]

if (length(files) == 0) {
  stop("Keine Daten innerhalb von 1993–2022 gefunden.")
}

selected_dates <- lapply(seq_along(files), function(i) {date_lists[[i]][indices[[i]]]})

all_dates <- do.call(c, selected_dates)

# Vollständigkeit prüfen, bevor große Raster geschrieben werden
if (anyDuplicated(all_dates)) {
  stop("Doppelte Tage: Einige Download-Dateien überlappen sich.")
}

# Datumswerte vergleichen, unabhängig von Integer/Double
actual_days <- sort(as.numeric(all_dates))
expected_days <- as.numeric(expected)

if (length(actual_days) != length(expected_days) ||
    !all(actual_days == expected_days)) {

  missing_dates <- expected[!expected %in% all_dates]

  stop("Zeitachse unvollständig oder abweichend. Fehlende Tage: ",
    length(missing_dates),
    ". Beispiele: ",
    paste(head(missing_dates, 10), collapse = ", "))}

message("Zeitachse vollständig: ", length(all_dates), " Tage.")

# Dateien zuschneiden und auf Platte vorbereiten
parts <- vector("list", length(files))

for (i in seq_along(files)) {
  message("Verarbeite ", i, "/", length(files),
          ": ", basename(files[i]))

  x <- rast(
    files[i],
    subds = "bottomT",
    drivers = "NETCDF")

  stopifnot(nlyr(x) == length(date_lists[[i]]))

  # Geografische Koordinaten dieses Copernicus-Produkts
  if (is.na(crs(x)) || !nzchar(crs(x))) {
    crs(x) <- "EPSG:4326"
  }
  stopifnot(is.lonlat(x))

  x <- x[[indices[[i]]]]
  x <- crop(x, bbox, snap = "out")

  # Fehlwerte maskieren, gültige Nullwerte erhalten
  x[x == -999] <- NA

  if (i > 1 &&
      !compareGeom(parts[[1]], x,
                   lyrs = FALSE, stopOnError = FALSE)) {
    stop("Die Rastergitter passen nicht zusammen: ",
         basename(files[i]))}

  cache_file <- file.path(
    temp_dir, sprintf("block_%02d.tif", i))

  parts[[i]] <- writeRaster(
    x,
    cache_file,
    overwrite = TRUE,
    datatype = "FLT4S",
    NAflag = -9999,
    gdal = c(
      "COMPRESS=DEFLATE",
      "PREDICTOR=3",
      "TILED=YES",
      "INTERLEAVE=BAND",
      "BIGTIFF=IF_SAFER"
    )
  )
}

# Gemeinsam stapeln und nach Datum sortieren
all_data <- do.call(c, parts)

source_files <- rep(basename(files),times = lengths(selected_dates))

ordering <- order(all_dates)

all_data <- all_data[[ordering]]
all_dates <- all_dates[ordering]
source_files <- source_files[ordering]

names(all_data) <- paste0("temp_", format(all_dates, "%Y%m%d"))
time(all_data) <- all_dates

# Ein gemeinsames GeoTIFF schreiben 
output_file <- file.path(out_dir, "Ostsee_bottomT_daily_1993_2025.tif")

message("Schreibe gemeinsames GeoTIFF ...")

writeRaster(
  all_data,
  output_file,
  overwrite = TRUE,
  datatype = "FLT4S",
  NAflag = -9999,
  gdal = c(
    "COMPRESS=DEFLATE",
    "PREDICTOR=3",
    "TILED=YES",
    "INTERLEAVE=BAND",
    "BIGTIFF=IF_SAFER"
  )
)

# Datumszuordnung sichern
write.csv(
  data.frame(
    band = seq_along(all_dates),
    date = all_dates,
    band_name = names(all_data),
    source_file = source_files
  ),
  file.path(out_dir, "Band_Datum_1993_2025.csv"),
  row.names = FALSE
)

# Ausgabe kontrollieren
check <- rast(output_file)

stopifnot(nlyr(check) == length(expected),compareGeom(all_data, check, stopOnError = FALSE))

print(check)
message("Zeitraum: ", min(all_dates), " bis ", max(all_dates))
message("Tagesbänder: ", nlyr(check))
message("Dateigröße: ", round(file.info(output_file)$size / 1024^3, 2), " GiB")
message("Fertig: ", normalizePath(output_file))

# Temporäre Verarbeitungskopien entfernen
rm(parts, all_data, x, check)
gc()
terraOptions(tempdir = tempdir())
unlink(temp_dir, recursive = TRUE)
```

</details>

## Verify the calendar

Reopen the stack and compare its date index with the full daily calendar, including leap days. Check both the date sequence and band count before using the stack to estimate thresholds.

<details>
<summary>Show R code</summary>

```r
library(terra)

f <- file.choose()
r <- rast(f)

index <- read.csv(
  file.path(dirname(f), "Band_Datum_1993_2025.csv"),stringsAsFactors = FALSE)

dates <- as.Date(index$date)
expected <- seq(as.Date("1993-01-01"),as.Date("2025-12-31"),by = "day")

print(list(
  Zeilen = nrow(r),
  Spalten = ncol(r),
  Tagesbaender = nlyr(r),
  Aufloesung_Grad = res(r),
  Ausdehnung = as.vector(ext(r)),
  CRS = crs(r, proj = TRUE),
  Erstes_und_letztes_Band = names(r)[c(1, nlyr(r))],
  Dateigroesse_GiB = round(file.info(f)$size / 1024^3, 2),
  Zeitachse_vollstaendig =
    length(dates) == length(expected) &&
    !anyNA(dates) &&
    all(as.numeric(dates) == as.numeric(expected)),
  Bandanzahl_passend = nlyr(r) == nrow(index)
))
```

</details>

## Estimate the seafloor climatology

For each calendar day, the calculation pools temperatures within five days either side of that date across 1993–2022. It interpolates the reference for 29 February and smooths both series over 31 days. Bands 1–366 store the mean and bands 367–732 store the 90th percentile.

<details>
<summary>Show R code</summary>

```r
# Tages-TIFF -> saisonale Referenz für 1993–2022
# 366 Mittelwerte + 366 Schwellenwerte, jeweils in °C

for (pkg in c("terra", "matrixStats")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

library(terra)

berechne_referenz <- function() {

  # FERTIGE Ostsee_bottomT_daily_1993_2025.tif auswählen
  input_file <- normalizePath(file.choose(), mustWork = TRUE)
  input_dir <- dirname(input_file)

  csv_file <- file.path(input_dir, "Band_Datum_1993_2025.csv")

  if (!file.exists(csv_file)) {stop("Band_Datum_1993_2025.csv fehlt im Ordner der TIFF.")}

  terraOptions(tempdir = base::tempdir(),memfrac = 0.4)

  full <- rast(input_file)
  index <- read.csv(csv_file, stringsAsFactors = FALSE)

  if (!all(c("band", "date") %in% names(index))) {stop("Die CSV benötigt die Spalten band und date.")}

  dates <- as.Date(index$date)

  if (nrow(index) != nlyr(full) ||
      !identical(
        as.integer(index$band),
        seq_len(nlyr(full))
      ) ||
      anyNA(dates) ||
      anyDuplicated(dates) ||
      is.unsorted(dates)) {

    stop("Bandanzahl oder Datumszuordnung stimmen nicht.")
  }

  # Referenzperiode auswählen

  start <- as.Date("1993-01-01")
  end <- as.Date("2022-12-31")

  expected <- seq(start, end, by = "day")

  keep <- which(dates >= start & dates <= end)
  ref_dates <- dates[keep]

  if (length(ref_dates) != length(expected) ||
      !all(
        as.numeric(ref_dates) == as.numeric(expected)
      )) {

    stop("Die Referenzperiode 1993–2022 ist unvollständig.")
  }

  src <- full[[keep]]

  message("Referenz: ", length(ref_dates)," Tage aus 1993–2022.")

  # Einheitlicher 366-Tage-Kalender

  # Monat/Tag auf das Schaltjahr 2000 abbilden.
  # Der 1. März ist dadurch immer Kalendertag 61.
  doy <- as.integer(
    format(
      as.Date(
        paste0("2000-", format(ref_dates, "%m-%d"))
      ),
      "%j"
    )
  )

  calendar <- seq(
    as.Date("2000-01-01"),
    as.Date("2000-12-31"),
    by = "day"
  )

  # Je Kalendertag alle Referenzjahre berücksichtigen,
  # jeweils mit fünf echten Tagen davor und danach.
  pools <- lapply(seq_len(366), function(d) {

    if (d == 60L) return(integer(0))

    centres <- which(doy == d)

    p <- as.integer(outer(centres, -5:5, "+"))

    # Keine Beobachtungen außerhalb der Referenzperiode
    p[p >= 1L & p <= length(ref_dates)]
  })

  # Zusätzliche Qualitätsregel:
  # mindestens 90 % gültige Werte je Tagesfenster
  min_fraction <- 0.90

  # Zirkuläre 31-Tage-Glättung

  smooth31 <- function(z) {
    answer <- matrix(NA_real_, nrow(z), 366)
    for (d in seq_len(366)) {
      j <- ((d - 1L + (-15:15)) %% 366L) + 1L
      answer[, d] <- rowMeans(z[, j, drop = FALSE],na.rm = FALSE)
    }
    answer
  }

  # Ausgabe vorbereiten

  out_file <- file.path(input_dir,"Ostsee_bottomT_Referenz_1993_2022.tif")

  out <- rast(
    nrows = nrow(src),
    ncols = ncol(src),
    nlyrs = 732,
    xmin = xmin(src),
    xmax = xmax(src),
    ymin = ymin(src),
    ymax = ymax(src),
    crs = crs(src)
  )

  names(out) <- c(sprintf("mean_d%03d", 1:366), sprintf("p90_d%03d", 1:366))

  reading <- FALSE
  writing <- FALSE

  on.exit({if (reading) try(readStop(src), silent = TRUE)if (writing) try(writeStop(out), silent = TRUE)}, add = TRUE)

  readStart(src)
  reading <- TRUE

  block_rows <- 8L

  writeStart(
    out,
    filename = out_file,
    overwrite = TRUE,
    datatype = "FLT4S",
    NAflag = -9999,
    gdal = c(
      "COMPRESS=DEFLATE",
      "PREDICTOR=3",
      "TILED=NO",
      "BLOCKYSIZE=8",
      "INTERLEAVE=BAND",
      "BIGTIFF=IF_SAFER"
    )
  )

  writing <- TRUE
  starts <- seq.int(1L, nrow(src), by = block_rows)

  valid_cells <- numeric(732)
  input_range <- c(Inf, -Inf)

  # Blockweise berechnen

  for (b in seq_along(starts)) {
    row_start <- starts[b]
    nr <- min(block_rows, nrow(src) - row_start + 1L)

    message("Block ", b, "/", length(starts),": Rasterzeilen ", row_start, "–", row_start + nr - 1L)
    v <- readValues(src,row = row_start,nrows = nr, mat = TRUE)

    v[!is.finite(v)] <- NA_real_

    if (any(!is.na(v))) {
      r <- range(v, na.rm = TRUE)
      input_range <- c( min(input_range[1], r[1]),max(input_range[2], r[2]))
    }

    mu <- matrix(NA_real_, nrow(v), 366)
    q90 <- matrix(NA_real_, nrow(v), 366)

    for (d in setdiff(seq_len(366), 60L)) {
      pool <- pools[[d]]
      y <- v[, pool, drop = FALSE]
      counts <- rowSums(!is.na(y))
      good <- which(counts >= ceiling(min_fraction * length(pool)))

      if (length(good) > 0L) {
        mu[good, d] <- rowMeans(
          y[good, , drop = FALSE],
          na.rm = TRUE
        )
        q90[good, d] <- as.numeric(
          matrixStats::rowQuantiles(
            y,
            rows = good,
            probs = 0.90,
            na.rm = TRUE,
            type = 7L,
            useNames = FALSE
          )
        )
      }
    }

    # Nur die Referenzwerte für den 29. Februar interpolieren
    mu[, 60] <- (mu[, 59] + mu[, 61]) / 2
    q90[, 60] <- (q90[, 59] + q90[, 61]) / 2
    answer <- cbind(smooth31(mu), smooth31(q90))

    valid_cells <- valid_cells +
      colSums(is.finite(answer))

    writeValues(out,as.vector(answer),row_start,nr)
    rm(v, y, mu, q90, answer)
  }

  readStop(src)
  reading <- FALSE

  writeStop(out)
  writing <- FALSE

  # Ergebnis kontrollieren

  check <- rast(out_file)

  stopifnot(
    nlyr(check) == 732L,
    compareGeom(
      src,
      check,
      lyrs = FALSE,
      stopOnError = FALSE
    )
  )

  if (any(valid_cells == 0)) {
    stop("Mindestens ein Referenzband enthält keine gültigen Pixel.")}

  band_index <- data.frame(
    band = seq_len(732),
    band_name = names(out),
    variable = rep(c("mean", "p90"), each = 366),
    calendar_day = rep(seq_len(366), 2),
    month_day = rep(format(calendar, "%m-%d"), 2),
    units = "degrees_C",
    valid_pixels = valid_cells
  )

  write.csv(
    band_index,
    file.path(input_dir, "Referenz_Bandindex.csv"),
    row.names = FALSE
  )

  print(check)

  message("Gelesene Referenztemperaturen: ",round(input_range[1], 2), " bis ",round(input_range[2], 2), " °C.")
  message("Gültige Pixel je Referenzband: ",min(valid_cells), " bis ", max(valid_cells), ".")
  message("Dateigröße: ", round(file.info(out_file)$size / 1024^2, 1)," MiB." )
  message("Fertig: ", normalizePath(out_file))
  invisible(out_file)
}

berechne_referenz()
```

</details>

## Assemble daily surface temperatures

This step builds the near-surface record from `thetao`. The output names match the date index used below. If an older file ends in `_part2`, verify the region before pairing it with a temperature stack.

<details>
<summary>Show R code</summary>

```r
# Alle potentialRT-Downloads -> EIN GeoTIFF für 1993–2025
# Ein Band pro Tag, chronologisch sortiert

for (pkg in c("terra", "ncdf4")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

library(terra)
library(ncdf4)

# Eine Datei aus dem Ordner mit allen Downloads auswählen
input_dir <- dirname(file.choose())

files <- list.files(
  input_dir,
  pattern = "\\.nc$",
  full.names = TRUE,
  ignore.case = TRUE
)

if (length(files) == 0) stop("Keine NetCDF-Dateien gefunden.")

out_dir <- file.path(input_dir, "GEE_vorbereitung_surface")
dir.create(out_dir, showWarnings = FALSE)

# Eigener temporärer Ordner für die Verarbeitung
temp_dir <- tempfile("terra_", tmpdir = out_dir)
dir.create(temp_dir)
terraOptions(memfrac = 0.4, tempdir = temp_dir)

start_date <- as.Date("1993-01-01")
end_date <- as.Date("2025-12-31")
expected <- seq(start_date, end_date, by = "day")

bbox <- ext(9.83, 21.19, 53.89, 57.48)

# Metadaten lesen
read_dates <- function(file) {
  nc <- nc_open(file)
  on.exit(nc_close(nc))
  
  # Nur die oberste Tiefenstufe zulassen
  depth <- nc$dim$depth$vals
  
  if (is.null(depth) ||
      length(depth) != 1L ||
      !is.finite(depth[1]) ||
      abs(depth[1] - 0.5) > 0.1) {
  
    stop(
      "Erwartet wird genau eine Tiefenstufe bei etwa 0,5 m: ",
      basename(file)
    )
  }
  
  if (!"thetao" %in% names(nc$var)) {
    stop("Keine Variable thetao in: ", basename(file))
  }

  unit <- ncatt_get(nc, "thetao", "units")$value

  if (!unit %in% c("degrees_C", "degree_C")) {
    stop("Temperatureinheit prüfen: ", unit)
  }

  calendar <- ncatt_get(nc, "time", "calendar")
  if (calendar$hasatt &&
      !calendar$value %in% c(
        "standard", "gregorian", "proleptic_gregorian"
      )) {
    stop("Unerwarteter Kalender: ", calendar$value)
  }

  time_unit <- ncatt_get(nc, "time", "units")$value
  if (!grepl("^seconds since 1970-01-01", time_unit)) {
    stop("Zeitkodierung bitte mitteilen: ", time_unit)
  }

  dates <- as.Date(
    as.POSIXct(
      ncvar_get(nc, "time"),
      origin = "1970-01-01",
      tz = "UTC"
    ),
    tz = "UTC"
  )

  if (anyNA(dates) || is.unsorted(dates)) {
    stop("Ungültige oder unsortierte Zeitachse: ", basename(file))
  }

  dates
}

date_lists <- lapply(files, read_dates)
uebersicht <- data.frame(
  Datei = basename(files),
  Von = vapply(
    date_lists,
    function(d) format(min(d), "%Y-%m-%d"),
    character(1)
  ),
  Bis = vapply(
    date_lists,
    function(d) format(max(d), "%Y-%m-%d"),
    character(1)
  ),
  Tagesbaender = lengths(date_lists)
)

print(uebersicht, row.names = FALSE)

# Nur Tage innerhalb der Referenzperiode auswählen
indices <- lapply(date_lists, function(d) {
  which(d >= start_date & d <= end_date)
})

active <- lengths(indices) > 0
files <- files[active]
date_lists <- date_lists[active]
indices <- indices[active]

if (length(files) == 0) {
  stop("Keine Daten innerhalb von 1993–2025 gefunden.")
}

selected_dates <- lapply(seq_along(files), function(i) {
  date_lists[[i]][indices[[i]]]
})

all_dates <- do.call(c, selected_dates)

# Vollständigkeit prüfen, bevor große Raster geschrieben werden
if (anyDuplicated(all_dates)) {

  lookup <- data.frame(
    file_id = rep(seq_along(files), lengths(indices)),
    band_id = unlist(indices, use.names = FALSE),
    date = as.character(all_dates)
  )

  duplicate_dates <- unique(
    lookup$date[duplicated(lookup$date)]
  )

  keep_rows <- rep(TRUE, nrow(lookup))

  message(
    "Prüfe ", length(duplicate_dates),
    " mehrfach vorhandene Tage ..."
  )

  # Betroffene NetCDF-Dateien einmal öffnen
  used_files <- unique(
    lookup$file_id[lookup$date %in% duplicate_dates]
  )

  raster_cache <- lapply(used_files, function(i) {

    r <- rast(
      files[i],
      subds = "thetao",
      drivers = "NETCDF"
    )

    if (nlyr(r) != length(date_lists[[i]])) {
      stop(
        "Rasterbänder und Zeitachse passen nicht: ",
        basename(files[i])
      )
    }

    if (is.na(crs(r)) || !nzchar(crs(r))) {
      crs(r) <- "EPSG:4326"
    }

    if (!is.lonlat(r)) {
      stop("Koordinatensystem prüfen: ", basename(files[i]))
    }

    r
  })

  names(raster_cache) <- as.character(used_files)

  # Ein einzelnes Tagesraster lesen
  read_day <- function(row_id) {

    file_id <- lookup$file_id[row_id]
    band_id <- lookup$band_id[row_id]

    r <- raster_cache[[as.character(file_id)]][[band_id]]
    r <- crop(r, bbox, snap = "out")

    v <- values(r, mat = FALSE)
    v[!is.finite(v) | v == -999] <- NA_real_

    list(raster = r, values = v)
  }

  # Rastergitter, Temperaturwerte und Fehlwerte vergleichen
  for (d in duplicate_dates) {

    rows <- which(lookup$date == d)
    first <- read_day(rows[1])

    for (j in rows[-1]) {

      other <- read_day(j)

      same_grid <- compareGeom(
        first$raster,
        other$raster,
        lyrs = FALSE,
        stopOnError = FALSE
      )

      same_values <- isTRUE(
        all.equal(
          first$values,
          other$values,
          tolerance = 0,
          check.attributes = FALSE
        )
      )

      if (!same_grid || !same_values) {
        stop(
          "Doppelter Tag mit abweichendem Raster oder Werten: ", d,
          "\nDatei 1: ",
          basename(files[lookup$file_id[rows[1]]]),
          "\nDatei 2: ",
          basename(files[lookup$file_id[j]]),
          "\nDiese Downloads bitte prüfen."
        )
      }

      keep_rows[j] <- FALSE
    }
  }

  message(
    "Identische doppelte Tagesbänder entfernt: ",
    sum(!keep_rows)
  )

  # Bandauswahl bereinigen; Originaldateien bleiben erhalten
  indices <- lapply(seq_along(files), function(i) {
    lookup$band_id[keep_rows & lookup$file_id == i]
  })

  active <- lengths(indices) > 0

  files <- files[active]
  date_lists <- date_lists[active]
  indices <- indices[active]

  selected_dates <- lapply(seq_along(files), function(i) {
    date_lists[[i]][indices[[i]]]
  })

  all_dates <- do.call(c, selected_dates)

  rm(raster_cache, read_day, first, other, lookup)
  gc()
}

# Datumswerte vergleichen, unabhängig von Integer/Double
actual_days <- sort(as.numeric(all_dates))
expected_days <- as.numeric(expected)

if (length(actual_days) != length(expected_days) ||
    !all(actual_days == expected_days)) {

  missing_dates <- expected[!expected %in% all_dates]

  stop(
    "Zeitachse unvollständig oder abweichend. Fehlende Tage: ",
    length(missing_dates),
    ". Beispiele: ",
    paste(head(missing_dates, 10), collapse = ", ")
  )
}

message("Zeitachse vollständig: ", length(all_dates), " Tage.")

# Dateien zuschneiden und auf Platte vorbereiten
parts <- vector("list", length(files))

for (i in seq_along(files)) {
  message("Verarbeite ", i, "/", length(files),
          ": ", basename(files[i]))

  x <- rast(
    files[i],
    subds = "thetao",
    drivers = "NETCDF"
  )

  stopifnot(nlyr(x) == length(date_lists[[i]]))

  # Geografische Koordinaten dieses Copernicus-Produkts
  if (is.na(crs(x)) || !nzchar(crs(x))) {
    crs(x) <- "EPSG:4326"
  }
  stopifnot(is.lonlat(x))

  x <- x[[indices[[i]]]]
  x <- crop(x, bbox, snap = "out")

  # Fehlwerte maskieren, gültige Nullwerte erhalten
  x[x == -999] <- NA

  if (i > 1 &&
      !compareGeom(parts[[1]], x,
                   lyrs = FALSE, stopOnError = FALSE)) {
    stop("Die Rastergitter passen nicht zusammen: ",
         basename(files[i]))
  }

  cache_file <- file.path(
    temp_dir, sprintf("block_%02d.tif", i)
  )

  parts[[i]] <- writeRaster(
    x,
    cache_file,
    overwrite = TRUE,
    datatype = "FLT4S",
    NAflag = -9999,
    gdal = c(
      "COMPRESS=DEFLATE",
      "PREDICTOR=3",
      "TILED=YES",
      "INTERLEAVE=BAND",
      "BIGTIFF=IF_SAFER"
    )
  )
}

# Gemeinsam stapeln und nach Datum sortieren
all_data <- do.call(c, parts)

source_files <- rep(
  basename(files),
  times = lengths(selected_dates)
)

ordering <- order(all_dates)

all_data <- all_data[[ordering]]
all_dates <- all_dates[ordering]
source_files <- source_files[ordering]

names(all_data) <- paste0(
  "surfaceT_", format(all_dates, "%Y%m%d")
)
time(all_data) <- all_dates

# Ein gemeinsames GeoTIFF schreiben
output_file <- file.path(
  out_dir, "Ostsee_surfaceT_daily_1993_2025.tif"
)

message("Schreibe gemeinsames GeoTIFF ...")

writeRaster(
  all_data,
  output_file,
  overwrite = TRUE,
  datatype = "FLT4S",
  NAflag = -9999,
  gdal = c(
    "COMPRESS=DEFLATE",
    "PREDICTOR=3",
    "TILED=YES",
    "INTERLEAVE=BAND",
    "BIGTIFF=IF_SAFER"
  )
)

# Datumszuordnung sichern
write.csv(
  data.frame(
    band = seq_along(all_dates),
    date = all_dates,
    band_name = names(all_data),
    source_file = source_files
  ),
  file.path(out_dir, "Band_Datum_surfaceT_1993_2025.csv"),
  row.names = FALSE
)

# Ausgabe kontrollieren
check <- rast(output_file)

stopifnot(
  nlyr(check) == length(expected),
  compareGeom(all_data, check, stopOnError = FALSE)
)

print(check)
message("Zeitraum: ", min(all_dates), " bis ", max(all_dates))
message("Tagesbänder: ", nlyr(check))
message(
  "Dateigröße: ",
  round(file.info(output_file)$size / 1024^3, 2),
  " GiB"
)
message("Fertig: ", normalizePath(output_file))

# Temporäre Verarbeitungskopien entfernen
rm(parts, all_data, x, check)
gc()
terraOptions(tempdir = tempdir())
unlink(temp_dir, recursive = TRUE)
```

</details>

## Build the surface reference and extract the pilot year

The surface threshold uses its own 1993–2022 temperature distribution. This function also exports 2023 for the pilot, so it requires that year even when preparing the reference for 2025. The next chapter extracts the target year separately.

<details>
<summary>Show R code</summary>

```r
# Oberflächentemperatur: Eingabedateien für GEE vorbereiten
# Referenz 1993–2022 + Tagesdaten 2023

for (pkg in c("terra", "matrixStats")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

library(terra)

berechne_surfaceT_inputs <- function() {

  # FERTIGE Ostsee_surfaceT_daily_1993_2025.tif auswählen
  input_file <- normalizePath(file.choose(), mustWork = TRUE)
  input_dir <- dirname(input_file)

  csv_file <- file.path(
    input_dir,
    "Band_Datum_surfaceT_1993_2025.csv"
  )

  if (!file.exists(csv_file)) {
    stop(
      "Band_Datum_surfaceT_1993_2025.csv ",
      "fehlt im Ordner der Tages-TIFF."
    )
  }

  terraOptions(
    tempdir = base::tempdir(),
    memfrac = 0.4
  )

  full <- rast(input_file)
  index <- read.csv(csv_file, stringsAsFactors = FALSE)

  if (!all(c("band", "date") %in% names(index))) {
    stop("Die CSV benötigt die Spalten band und date.")
  }

  dates <- as.Date(index$date)

  if (nrow(index) != nlyr(full) ||
      !identical(
        as.integer(index$band),
        seq_len(nlyr(full))
      ) ||
      anyNA(dates) ||
      anyDuplicated(dates) ||
      is.unsorted(dates)) {

    stop("Bandanzahl oder Datumszuordnung stimmen nicht.")
  }

# Referenzperiode prüfen

  start <- as.Date("1993-01-01")
  end <- as.Date("2022-12-31")
  expected <- seq(start, end, by = "day")

  keep <- which(dates >= start & dates <= end)
  ref_dates <- dates[keep]

  if (length(ref_dates) != length(expected) ||
      !all(
        as.numeric(ref_dates) == as.numeric(expected)
      )) {

    stop("Die Referenzperiode 1993–2022 ist unvollständig.")
  }

  src <- full[[keep]]

  message(
    "Referenz: ", length(ref_dates),
    " Tage aus 1993–2022."
  )

  # Tagesdaten 2023 vorbereiten

  expected_2023 <- seq(
    as.Date("2023-01-01"),
    as.Date("2023-12-31"),
    by = "day"
  )

  keep_2023 <- which(
    dates >= min(expected_2023) &
    dates <= max(expected_2023)
  )

  dates_2023 <- dates[keep_2023]

  if (length(dates_2023) != 365L ||
      !all(
        as.numeric(dates_2023) ==
        as.numeric(expected_2023)
      )) {

    stop("Die Datumszuordnung für 2023 ist unvollständig.")
  }

  out_dir <- file.path(input_dir, "GEE_surfaceT")
  dir.create(out_dir, showWarnings = FALSE)

  file_2023 <- file.path(
    out_dir,
    "Ostsee_surfaceT_C_2023.tif"
  )

  annual <- full[[keep_2023]]

  names(annual) <- paste0(
    "surfaceT_", format(dates_2023, "%Y%m%d")
  )

  time(annual) <- dates_2023

  message("Schreibe Tages-TIFF für 2023 ...")

  writeRaster(
    annual,
    file_2023,
    overwrite = TRUE,
    datatype = "FLT4S",
    NAflag = -9999,
    gdal = c(
      "COMPRESS=DEFLATE",
      "PREDICTOR=3",
      "TILED=NO",
      "BLOCKYSIZE=8",
      "INTERLEAVE=BAND",
      "BIGTIFF=IF_SAFER"
    )
  )

  check_2023 <- rast(file_2023)

  stopifnot(
    nlyr(check_2023) == 365L,
    compareGeom(
      full,
      check_2023,
      lyrs = FALSE,
      stopOnError = FALSE
    )
  )

  valid_2023 <- as.numeric(
    global(check_2023, "notNA")[[1]]
  )

  if (all(valid_2023 == 0)) {
    stop("2023 enthält keine gültigen Temperaturwerte.")
  }

  write.csv(
    data.frame(
      band = seq_len(365),
      date = dates_2023,
      band_name = names(annual),
      valid_pixels = valid_2023
    ),
    file.path(out_dir, "Band_Datum_surfaceT_2023.csv"),
    row.names = FALSE
  )

  missing_2023 <- dates_2023[valid_2023 == 0]

  message(
    "2023: 365 Tagesbänder, davon ",
    length(missing_2023),
    " vollständig ohne gültige Temperaturwerte."
  )

  if (length(missing_2023) > 0) {
    message(
      "Betroffene Tage: ",
      paste(missing_2023, collapse = ", ")
    )
  }

  message(
    "Tages-TIFF fertig: ",
    normalizePath(file_2023)
  )

  rm(annual, check_2023)

# Einheitlicher 366-Tage-Kalender 
  doy <- as.integer(
    format(
      as.Date(
        paste0("2000-", format(ref_dates, "%m-%d"))
      ),
      "%j"
    )
  )

  calendar <- seq(
    as.Date("2000-01-01"),
    as.Date("2000-12-31"),
    by = "day"
  )

  # Je Kalendertag: Beobachtungen aus allen Referenzjahren
  # mit jeweils fünf echten Tagen davor und danach.
  pools <- lapply(seq_len(366), function(d) {

    if (d == 60L) return(integer(0))

    centres <- which(doy == d)

    p <- as.integer(
      outer(centres, -5:5, "+")
    )

    p[p >= 1L & p <= length(ref_dates)]
  })

  # Mindestens 90 % gültige Beobachtungen je Tagesfenster
  min_fraction <- 0.90

  # Zirkuläres 31-Tage-Mittel
  smooth31 <- function(z) {

    answer <- matrix(NA_real_, nrow(z), 366)

    for (d in seq_len(366)) {

      j <- ((d - 1L + (-15:15)) %% 366L) + 1L

      answer[, d] <- rowMeans(
        z[, j, drop = FALSE],
        na.rm = FALSE
      )
    }

    answer
  }

  # Referenz-TIFF vorbereiten

  out_file <- file.path(
    out_dir,
    "Ostsee_surfaceT_Referenz_1993_2022.tif"
  )

  out <- rast(
    nrows = nrow(src),
    ncols = ncol(src),
    nlyrs = 732,
    xmin = xmin(src),
    xmax = xmax(src),
    ymin = ymin(src),
    ymax = ymax(src),
    crs = crs(src)
  )

  names(out) <- c(
    sprintf("mean_d%03d", 1:366),
    sprintf("p90_d%03d", 1:366)
  )

  reading <- FALSE
  writing <- FALSE

  on.exit({
    if (reading) try(readStop(src), silent = TRUE)
    if (writing) try(writeStop(out), silent = TRUE)
  }, add = TRUE)

  readStart(src)
  reading <- TRUE

  block_rows <- 8L

  writeStart(
    out,
    filename = out_file,
    overwrite = TRUE,
    datatype = "FLT4S",
    NAflag = -9999,
    gdal = c(
      "COMPRESS=DEFLATE",
      "PREDICTOR=3",
      "TILED=NO",
      "BLOCKYSIZE=8",
      "INTERLEAVE=BAND",
      "BIGTIFF=IF_SAFER"
    )
  )

  writing <- TRUE

  starts <- seq.int(
    1L, nrow(src), by = block_rows
  )

  valid_cells <- numeric(732)
  input_range <- c(Inf, -Inf)

  # Referenz blockweise berechnen

  for (b in seq_along(starts)) {

    row_start <- starts[b]

    nr <- min(
      block_rows,
      nrow(src) - row_start + 1L
    )

    message(
      "Block ", b, "/", length(starts),
      ": Rasterzeilen ", row_start,
      "–", row_start + nr - 1L
    )

    v <- readValues(
      src,
      row = row_start,
      nrows = nr,
      mat = TRUE
    )

    v[!is.finite(v)] <- NA_real_

    if (any(!is.na(v))) {

      r <- range(v, na.rm = TRUE)

      input_range <- c(
        min(input_range[1], r[1]),
        max(input_range[2], r[2])
      )
    }

    mu <- matrix(NA_real_, nrow(v), 366)
    q90 <- matrix(NA_real_, nrow(v), 366)

    for (d in setdiff(seq_len(366), 60L)) {

      pool <- pools[[d]]
      y <- v[, pool, drop = FALSE]

      counts <- rowSums(!is.na(y))

      good <- which(
        counts >= ceiling(min_fraction * length(pool))
      )

      if (length(good) > 0L) {

        mu[good, d] <- rowMeans(
          y[good, , drop = FALSE],
          na.rm = TRUE
        )

        q90[good, d] <- as.numeric(
          matrixStats::rowQuantiles(
            y,
            rows = good,
            probs = 0.90,
            na.rm = TRUE,
            type = 7L,
            useNames = FALSE
          )
        )
      }
    }

    # Nur den Referenzwert für den 29. Februar interpolieren
    mu[, 60] <- (mu[, 59] + mu[, 61]) / 2
    q90[, 60] <- (q90[, 59] + q90[, 61]) / 2

    answer <- cbind(
      smooth31(mu),
      smooth31(q90)
    )

    valid_cells <- valid_cells +
      colSums(is.finite(answer))

    writeValues(
      out,
      as.vector(answer),
      row_start,
      nr
    )

    rm(v, y, mu, q90, answer)
  }

  readStop(src)
  reading <- FALSE

  writeStop(out)
  writing <- FALSE

  # Referenzausgabe kontrollieren

  check <- rast(out_file)

  stopifnot(
    nlyr(check) == 732L,
    compareGeom(
      src,
      check,
      lyrs = FALSE,
      stopOnError = FALSE
    )
  )

  if (any(valid_cells == 0)) {
    stop(
      "Mindestens ein Referenzband enthält keine gültigen Pixel."
    )
  }

  band_index <- data.frame(
    band = seq_len(732),
    band_name = names(out),
    variable = rep(c("mean", "p90"), each = 366),
    calendar_day = rep(seq_len(366), 2),
    month_day = rep(format(calendar, "%m-%d"), 2),
    units = "degrees_C",
    valid_pixels = valid_cells
  )

  write.csv(
    band_index,
    file.path(out_dir, "Referenz_Bandindex_surfaceT.csv"),
    row.names = FALSE
  )

  print(check)

  message(
    "Gelesene Referenztemperaturen: ",
    round(input_range[1], 2), " bis ",
    round(input_range[2], 2), " °C."
  )

  message(
    "Gültige Pixel je Referenzband: ",
    min(valid_cells), " bis ", max(valid_cells), "."
  )

  message(
    "Referenz-Dateigröße: ",
    round(file.info(out_file)$size / 1024^2, 1),
    " MiB."
  )

  message("Referenz fertig: ", normalizePath(out_file))
  message("Ausgabeordner: ", normalizePath(out_dir))

  invisible(
    c(referenz = out_file, jahr2023 = file_2023)
  )
}

berechne_surfaceT_inputs()
```

</details>

# Prepare daily inputs for 2025

Each region needs three daily stacks and two temperature references. Keep the files for each region together so that the temperature and oxygen values refer to the same locations.

## Part 1 · Extract both temperature series

The date indexes select the 365 days of 2025 from the two long records. The checks report days with no valid cells so that gaps can be investigated before upload.

<details>
<summary>Show R code</summary>

```r
if (!requireNamespace("terra", quietly = TRUE)) {
  install.packages("terra")
}
library(terra)

year <- 2025L

export_year <- function(prefix, index_name) {

  message(
    "Ostsee_", prefix,
    "_daily_1993_2025.tif auswählen."
  )

  f <- normalizePath(file.choose(), mustWork = TRUE)
  x <- rast(f)

  index_file <- file.path(dirname(f), index_name)

  if (!file.exists(index_file)) {
    stop("Datums-CSV fehlt: ", index_file)
  }

  idx <- read.csv(index_file)

  if (!all(c("band", "date") %in% names(idx))) {
    stop("CSV benötigt band und date.")
  }

  dates <- as.Date(idx$date)

  if (
    nrow(idx) != nlyr(x) ||
    anyNA(dates) ||
    anyDuplicated(dates) ||
    is.unsorted(dates) ||
    !all(idx$band == seq_len(nlyr(x)))
  ) {
    stop("Bandanzahl oder Datumszuordnung stimmen nicht.")
  }

  expected <- seq(
    as.Date(sprintf("%d-01-01", year)),
    as.Date(sprintf("%d-12-31", year)),
    by = "day"
  )

  keep <- which(
    format(dates, "%Y") == as.character(year)
  )

  if (
    length(keep) != length(expected) ||
    !all(dates[keep] == expected)
  ) {
    stop("Jahr ", year, " ist nicht vollständig enthalten.")
  }

  annual <- x[[keep]]

  names(annual) <- paste0(
    prefix, "_",
    format(expected, "%Y%m%d")
  )

  time(annual) <- expected

  out_dir <- file.path(
    dirname(f),
    paste0("GEE_Jahresdaten_", year)
  )

  dir.create(out_dir, showWarnings = FALSE)

  out_file <- file.path(
    out_dir,
    paste0("Ostsee_", prefix, "_C_", year, ".tif")
  )

  writeRaster(
    annual,
    out_file,
    overwrite = TRUE,
    datatype = "FLT4S",
    NAflag = -9999,
    gdal = c(
      "COMPRESS=DEFLATE",
      "PREDICTOR=3",
      "TILED=NO",
      "BLOCKYSIZE=8",
      "INTERLEAVE=BAND",
      "BIGTIFF=IF_SAFER"
    )
  )

  check <- rast(out_file)

  stopifnot(
    nlyr(check) == length(expected),
    compareGeom(annual, check, stopOnError = FALSE)
  )

  valid <- as.numeric(
    global(check, "notNA")[[1]]
  )

  if (!any(valid > 0)) {
    stop("Keine gültigen Temperaturwerte im Jahresauszug.")
  }

  write.csv(
    data.frame(
      band = seq_along(expected),
      date = expected,
      band_name = names(annual),
      valid_pixels = valid
    ),
    file.path(
      out_dir,
      paste0("Band_Datum_", prefix, "_", year, ".csv")
    ),
    row.names = FALSE
  )

  message(
    "Tagesbänder: ", nlyr(check),
    "; vollständig fehlende Tage: ", sum(valid == 0)
  )

  if (any(valid == 0)) {
    message(
      "Fehlende Tage: ",
      paste(expected[valid == 0], collapse = ", ")
    )
  }

  message("Fertig: ", normalizePath(out_file))
}

export_year(
  "bottomT",
  "Band_Datum_1993_2025.csv"
)

export_year(
  "surfaceT",
  "Band_Datum_surfaceT_1993_2025.csv"
)
```

</details>

## Part 1 · Standardise seafloor oxygen

The script reads the units of `o2b` and converts mmol/m³ to mg/L using a factor of 0.032. Values already in mg/L retain their scale. This makes the hypoxia threshold of less than 2 mg/L comparable across files.

<details>
<summary>Show R code</summary>

```r
# Sauerstoff-NetCDF 2024–2025 -> Tages-TIFF für 2025

for (pkg in c("terra", "ncdf4")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

library(terra)
library(ncdf4)

prepare_o2 <- function() {

  year <- 2025L

  # Bisheriger südlicher Ausschnitt
  bbox <- ext(9.83, 21.19, 53.89, 57.48)

  message("Die Sauerstoff-NetCDF für 2024–2025 auswählen.")
  f <- normalizePath(file.choose(), mustWork = TRUE)

  nc <- nc_open(f)
  on.exit(nc_close(nc), add = TRUE)

  # Variable und Einheit 
  if (!"o2b" %in% names(nc$var)) {
    stop(
      "Bodensauerstoff o2b fehlt. Variablen: ",
      paste(names(nc$var), collapse = ", ")
    )
  }

  oxygen_unit <- ncatt_get(nc, "o2b", "units")

  if (!oxygen_unit$hasatt) {
    stop("Einheit von o2b fehlt.")
  }

  u <- tolower(
    gsub("[[:space:]_^{}()]", "", oxygen_unit$value)
  )

  factor <- if (u %in% c("mmolm-3", "mmol/m3")) {
    0.032
  } else if (u %in% c("mgl-1", "mg/l")) {
    1
  } else {
    stop(
      "Unbekannte o2b-Einheit: ",
      oxygen_unit$value
    )
  }

  # Kalender und Zeitachse 
  calendar <- ncatt_get(nc, "time", "calendar")

  if (
    calendar$hasatt &&
    !calendar$value %in% c(
      "standard", "gregorian", "proleptic_gregorian"
    )
  ) {
    stop("Nicht unterstützter Kalender: ", calendar$value)
  }

  time_unit <- ncatt_get(nc, "time", "units")

  if (!time_unit$hasatt) {
    stop("Zeiteinheit fehlt.")
  }

  tu <- trimws(time_unit$value)

  if (!grepl("^(seconds|hours|days) since ", tu)) {
    stop("Nicht unterstützte Zeitkodierung: ", tu)
  }

  multiplier <- switch(
    sub(" since .*", "", tu),
    seconds = 1,
    hours = 3600,
    days = 86400
  )

  origin_text <- sub("^[^ ]+ since ", "", tu)
  origin_text <- sub(
    "(Z| UTC| [+-]00:00)$",
    "",
    origin_text
  )

  origin <- as.POSIXct(
    origin_text,
    tz = "UTC",
    tryFormats = c(
      "%Y-%m-%d %H:%M:%OS",
      "%Y-%m-%dT%H:%M:%OS",
      "%Y-%m-%d"
    )
  )

  if (is.na(origin)) {
    stop("Zeitursprung nicht lesbar: ", tu)
  }

  dates <- as.Date(
    origin +
      as.numeric(ncvar_get(nc, "time")) * multiplier,
    tz = "UTC"
  )

  if (
    anyNA(dates) ||
    anyDuplicated(dates) ||
    is.unsorted(dates)
  ) {
    stop("Ungültige Zeitachse oder mehrere Messungen pro Tag.")
  }

  # Genau das Analysejahr auswählen
  expected <- seq(
    as.Date(sprintf("%d-01-01", year)),
    as.Date(sprintf("%d-12-31", year)),
    by = "day"
  )

  keep <- which(
    format(dates, "%Y") == as.character(year)
  )

  if (
    length(keep) != length(expected) ||
    !all(dates[keep] == expected)
  ) {
    stop("2025 ist nicht vollständig als tägliche Zeitachse enthalten.")
  }

  # Raster lesen und umrechnen
  x <- rast(
    f,
    subds = "o2b",
    drivers = "NETCDF"
  )

  if (nlyr(x) != length(dates)) {
    stop("Rasterbänder passen nicht zur Zeitachse.")
  }

  if (!is.lonlat(x)) {
    stop("Geografisches Copernicus-Raster erwartet; CRS prüfen.")
  }

  x <- crop(x[[keep]], bbox, snap = "out")

  # Fehlwerte entfernen, gültige Nullwerte behalten
  x[x == -999 | x == -9999] <- NA

  # Bereits in mg/L vorliegende Werte werden nicht erneut umgerechnet
  x <- x * factor

  names(x) <- paste0(
    "o2b_",
    format(expected, "%Y%m%d")
  )

  time(x) <- expected

#m Schreiben
  out_dir <- file.path(
    dirname(f),
    paste0("GEE_o2_", year)
  )

  dir.create(out_dir, showWarnings = FALSE)

  out_file <- file.path(
    out_dir,
    paste0("Ostsee_o2b_mgL_", year, ".tif")
  )

  writeRaster(
    x,
    out_file,
    overwrite = TRUE,
    datatype = "FLT4S",
    NAflag = -9999,
    gdal = c(
      "COMPRESS=DEFLATE",
      "PREDICTOR=3",
      "TILED=NO",
      "BLOCKYSIZE=8",
      "INTERLEAVE=BAND",
      "BIGTIFF=IF_SAFER"
    )
  )

  # Ausgabe kontrollieren
  check <- rast(out_file)

  stopifnot(
    nlyr(check) == length(expected),
    compareGeom(x, check, stopOnError = FALSE)
  )

  valid <- as.numeric(
    global(check, "notNA")[[1]]
  )

  if (!any(valid > 0)) {
    stop("Kein gültiger Sauerstoffwert im Ausschnitt.")
  }

  write.csv(
    data.frame(
      band = seq_along(expected),
      date = expected,
      band_name = names(x),
      units = "mg/L",
      valid_pixels = valid
    ),
    file.path(
      out_dir,
      paste0("Band_Datum_o2b_", year, ".csv")
    ),
    row.names = FALSE
  )

  message(
    "Quelle: ", min(dates), " bis ", max(dates),
    "; Bänder: ", length(dates)
  )

  message(
    "Quelleneinheit: ", oxygen_unit$value,
    "; Faktor zu mg/L: ", factor
  )

  message(
    "Ausgabe: ", nlyr(check),
    " Tagesbänder für ", year
  )

  message(
    "Vollständig fehlende Tage: ",
    sum(valid == 0)
  )

  if (any(valid == 0)) {
    message(
      paste(expected[valid == 0], collapse = ", ")
    )
  }

  message("Fertig: ", normalizePath(out_file))
}

prepare_o2()
```

</details>

# Regional inputs for Part 2

The second region uses a separate bounding box. Run the setup first, then prepare all three variables in the same R session.

## Set the extent and processing rules

The bounding box limits the raster footprint. The functions below read NetCDF metadata, prepare daily layers and calculate temperature references in blocks to limit memory use.

<details>
<summary>Show R code</summary>

```r
for (p in c("terra", "ncdf4", "matrixStats")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}

library(terra)
library(ncdf4)

part <- "part2"
year <- 2025L

# West, Ost, Süd, Nord
bbox <- ext(16.5205, 30.5395, 56.1847, 60.7909)

terraOptions(memfrac = 0.4, tempdir = base::tempdir())

gdal_options <- c(
  "COMPRESS=DEFLATE", "PREDICTOR=3", "TILED=NO",
  "BLOCKYSIZE=8", "INTERLEAVE=BAND", "BIGTIFF=IF_SAFER"
)

read_metadata <- function(f, variable) {
  nc <- nc_open(f)
  on.exit(nc_close(nc))

  if (!variable %in% names(nc$var)) return(NULL)

  dims <- vapply(nc$var[[variable]]$dim, function(d) d$name, "")

  if (!"time" %in% dims) {
    stop("Keine Zeitdimension in ", basename(f))
  }

  if (variable == "thetao") {
    z <- nc$dim$depth$vals

    if (length(z) != 1L ||
        !is.finite(z[1]) ||
        abs(z[1] - 0.5) > 0.1) {
      stop(
        "thetao muss genau eine Tiefenstufe bei ca. 0,5 m haben: ",
        basename(f)
      )
    }
  }

  unit <- ncatt_get(nc, variable, "units")
  if (!unit$hasatt) stop("Einheit fehlt: ", basename(f))

  if (variable == "o2b") {
    u <- tolower(gsub("[[:space:]_^{}()]", "", unit$value))

    factor <- if (u %in% c("mmolm-3", "mmol/m3")) {
      0.032
    } else if (u %in% c("mgl-1", "mg/l")) {
      1
    } else {
      stop("O2-Einheit prüfen: ", unit$value)
    }
  } else {
    if (!unit$value %in% c("degrees_C", "degree_C")) {
      stop("Temperatureinheit prüfen: ", unit$value)
    }
    factor <- 1
  }

  cal <- ncatt_get(nc, "time", "calendar")

  if (cal$hasatt &&
      !cal$value %in% c(
        "standard", "gregorian", "proleptic_gregorian"
      )) {
    stop("Kalender prüfen: ", cal$value)
  }

  tu <- ncatt_get(nc, "time", "units")

  if (!tu$hasatt ||
      !grepl("^(seconds|hours|days) since ", tu$value)) {
    stop("Zeiteinheit prüfen: ", basename(f))
  }

  multiplier <- switch(
    sub(" since .*", "", tu$value),
    seconds = 1, hours = 3600, days = 86400
  )

  origin_text <- sub("^[^ ]+ since ", "", tu$value)
  origin_text <- sub("(Z| UTC| [+-]00:00)$", "", origin_text)

  origin <- as.POSIXct(
    origin_text,
    tz = "UTC",
    tryFormats = c(
      "%Y-%m-%d %H:%M:%OS",
      "%Y-%m-%dT%H:%M:%OS",
      "%Y-%m-%d"
    )
  )

  if (is.na(origin)) {
    stop("Zeitursprung nicht lesbar: ", tu$value)
  }

  dates <- as.Date(
    origin + as.numeric(ncvar_get(nc, "time")) * multiplier,
    tz = "UTC"
  )

  if (anyNA(dates) ||
      anyDuplicated(dates) ||
      is.unsorted(dates)) {
    stop("Ungültige tägliche Zeitachse: ", basename(f))
  }

  list(dates = dates, factor = factor, unit = unit$value)
}

prepare_downloads <- function(
    variable, prefix, temperature = TRUE
) {
  message(
    "Eine ", variable,
    "-NetCDF aus dem Ordner der Part-2-Downloads auswählen."
  )

  chosen <- normalizePath(file.choose(), mustWork = TRUE)

  if (is.null(read_metadata(chosen, variable))) {
    stop("Die ausgewählte Datei enthält kein ", variable)
  }

  files <- list.files(
    dirname(chosen),
    "\\.nc$",
    full.names = TRUE,
    ignore.case = TRUE
  )

  metadata <- lapply(files, read_metadata, variable = variable)

  active <- !vapply(metadata, is.null, logical(1))
  files <- files[active]
  metadata <- metadata[active]

  start <- as.Date(
    if (temperature) "1993-01-01"
    else sprintf("%d-01-01", year)
  )

  end <- as.Date(sprintf("%d-12-31", year))
  expected <- seq(start, end, by = "day")

  parts <- list()
  date_parts <- list()

  for (i in seq_along(files)) {
    m <- metadata[[i]]

    message(
      basename(files[i]), ": ",
      min(m$dates), " bis ", max(m$dates),
      "; ", m$unit
    )

    keep <- which(m$dates >= start & m$dates <= end)
    if (!length(keep)) next

    r <- rast(files[i], subds = variable, drivers = "NETCDF")

    if (nlyr(r) != length(m$dates)) {
      stop(
        "Bänder passen nicht zur Zeitachse: ",
        basename(files[i])
      )
    }

    if (is.na(crs(r)) || !nzchar(crs(r))) {
      crs(r) <- "EPSG:4326"
    }

    if (!is.lonlat(r)) {
      stop("Geografisches Copernicus-Raster erwartet.")
    }

    r <- crop(r[[keep]], bbox, snap = "out")

    # Gültige Nullwerte bleiben erhalten
    r[r == -999 | r == -9999] <- NA

    if (m$factor != 1) r <- r * m$factor

    if (length(parts) &&
        !compareGeom(
          parts[[1]], r,
          lyrs = FALSE, stopOnError = FALSE
        )) {
      stop(
        "Unterschiedliche Rastergitter oder Download-Ausschnitte: ",
        basename(files[i])
      )
    }

    parts[[length(parts) + 1L]] <- r
    date_parts[[length(date_parts) + 1L]] <- m$dates[keep]
  }

  if (!length(parts)) {
    stop("Keine Daten im benötigten Zeitraum.")
  }

  x <- do.call(c, parts)
  dates <- do.call(c, date_parts)

  # Doppelte Tage nur bei übereinstimmenden Werten entfernen
  duplicates <- which(duplicated(dates))

  for (j in duplicates) {
    first <- match(dates[j], dates)
    v <- values(x[[c(first, j)]], mat = TRUE)

    if (any(xor(is.na(v[, 1]), is.na(v[, 2]))) ||
        any(abs(v[, 1] - v[, 2]) > 1e-6, na.rm = TRUE)) {
      stop("Widersprüchliche Download-Duplikate am ", dates[j])
    }
  }

  keep <- which(!duplicated(dates))
  x <- x[[keep]]
  dates <- dates[keep]

  ordering <- order(dates)
  x <- x[[ordering]]
  dates <- dates[ordering]

  if (length(dates) != length(expected) ||
      !all(as.numeric(dates) == as.numeric(expected))) {
    missing <- expected[!expected %in% dates]

    stop(
      "Zeitachse unvollständig. Fehlende Tage: ",
      length(missing),
      ". Beispiele: ",
      paste(head(missing, 10), collapse = ", ")
    )
  }

  names(x) <- paste0(prefix, "_", format(dates, "%Y%m%d"))
  time(x) <- dates

  out_dir <- file.path(dirname(chosen), paste0("GEE_", part))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  if (temperature) {
    cache <- file.path(
      out_dir,
      paste0(
        "Ostsee_", prefix,
        "_daily_1993_2025_", part, ".tif"
      )
    )

    message("Schreibe gesamte Temperatur-Zeitreihe: ", cache)

    x <- writeRaster(
      x, cache,
      overwrite = TRUE,
      datatype = "FLT4S",
      NAflag = -9999,
      gdal = gdal_options
    )

    write.csv(
      data.frame(
        band = seq_along(dates),
        date = dates,
        band_name = names(x)
      ),
      sub("\\.tif$", "_Band_Datum.csv", cache),
      row.names = FALSE
    )
  }

  annual_dates <- seq(
    as.Date(sprintf("%d-01-01", year)),
    end,
    by = "day"
  )

  annual <- x[[match(annual_dates, dates)]]

  names(annual) <- paste0(
    prefix, "_", format(annual_dates, "%Y%m%d")
  )
  time(annual) <- annual_dates

  annual_file <- file.path(
    out_dir,
    paste0(
      "Ostsee_", prefix,
      if (temperature) "_C_" else "_mgL_",
      year, "_", part, ".tif"
    )
  )

  annual <- writeRaster(
    annual, annual_file,
    overwrite = TRUE,
    datatype = "FLT4S",
    NAflag = -9999,
    gdal = gdal_options
  )

  stopifnot(nlyr(annual) == length(annual_dates))

  valid <- as.numeric(global(annual, "notNA")[[1]])

  if (!any(valid > 0)) {
    stop("Jahresauszug enthält keine gültigen Werte.")
  }

  write.csv(
    data.frame(
      band = seq_along(annual_dates),
      date = annual_dates,
      band_name = names(annual),
      valid_pixels = valid
    ),
    sub("\\.tif$", "_Band_Datum.csv", annual_file),
    row.names = FALSE
  )

  message(
    "Jahresdatei: ", annual_file,
    "; vollständig fehlende Tage: ", sum(valid == 0)
  )

  if (any(valid == 0)) {
    message(paste(annual_dates[valid == 0], collapse = ", "))
  }

  list(
    raster = x,
    dates = dates,
    out_dir = out_dir,
    annual_file = annual_file,
    prefix = prefix
  )
}

make_reference <- function(data) {
  expected <- seq(
    as.Date("1993-01-01"),
    as.Date("2022-12-31"),
    by = "day"
  )

  keep <- match(expected, data$dates)

  if (anyNA(keep)) {
    stop("Referenzperiode 1993–2022 unvollständig.")
  }

  src <- data$raster[[keep]]

  doy <- as.integer(format(
    as.Date(paste0("2000-", format(expected, "%m-%d"))),
    "%j"
  ))

  # Tagesfenster: fünf echte Tage davor und danach
  pools <- lapply(1:366, function(d) {
    if (d == 60L) return(integer(0))

    p <- as.integer(outer(which(doy == d), -5:5, "+"))
    p[p >= 1L & p <= length(expected)]
  })

  smooth31 <- function(z) {
    answer <- matrix(NA_real_, nrow(z), 366)

    for (d in 1:366) {
      j <- ((d - 1L + (-15:15)) %% 366L) + 1L
      answer[, d] <- rowMeans(
        z[, j, drop = FALSE], na.rm = FALSE
      )
    }

    answer
  }

  out_file <- file.path(
    data$out_dir,
    paste0(
      "Ostsee_", data$prefix,
      "_Referenz_1993_2022_", part, ".tif"
    )
  )

  out <- rast(
    nrows = nrow(src),
    ncols = ncol(src),
    nlyrs = 732,
    xmin = xmin(src), xmax = xmax(src),
    ymin = ymin(src), ymax = ymax(src),
    crs = crs(src)
  )

  names(out) <- c(
    sprintf("mean_d%03d", 1:366),
    sprintf("p90_d%03d", 1:366)
  )

  reading <- FALSE
  writing <- FALSE

  on.exit({
    if (reading) try(readStop(src), silent = TRUE)
    if (writing) try(writeStop(out), silent = TRUE)
  }, add = TRUE)

  readStart(src)
  reading <- TRUE

  writeStart(
    out,
    filename = out_file,
    overwrite = TRUE,
    datatype = "FLT4S",
    NAflag = -9999,
    gdal = gdal_options
  )
  writing <- TRUE

  starts <- seq.int(1L, nrow(src), by = 8L)
  valid_cells <- numeric(732)

  for (b in seq_along(starts)) {
    row_start <- starts[b]
    nr <- min(8L, nrow(src) - row_start + 1L)

    message(
      data$prefix,
      " Referenzblock ", b, "/", length(starts)
    )

    v <- readValues(
      src, row = row_start, nrows = nr, mat = TRUE
    )
    v[!is.finite(v)] <- NA_real_

    mu <- matrix(NA_real_, nrow(v), 366)
    q90 <- matrix(NA_real_, nrow(v), 366)

    for (d in setdiff(1:366, 60L)) {
      y <- v[, pools[[d]], drop = FALSE]

      # Mindestens 90 % gültige Beobachtungen im Fenster
      good <- which(
        rowSums(!is.na(y)) >= ceiling(0.90 * ncol(y))
      )

      if (length(good)) {
        mu[good, d] <- rowMeans(
          y[good, , drop = FALSE],
          na.rm = TRUE
        )

        q90[good, d] <- as.numeric(
          matrixStats::rowQuantiles(
            y,
            rows = good,
            probs = 0.90,
            na.rm = TRUE,
            type = 7L,
            useNames = FALSE
          )
        )
      }
    }

    # Referenzwerte des 29. Februar interpolieren
    mu[, 60] <- (mu[, 59] + mu[, 61]) / 2
    q90[, 60] <- (q90[, 59] + q90[, 61]) / 2

    answer <- cbind(smooth31(mu), smooth31(q90))

    valid_cells <- valid_cells +
      colSums(is.finite(answer))

    writeValues(out, as.vector(answer), row_start, nr)
    rm(v, y, mu, q90, answer)
  }

  readStop(src)
  reading <- FALSE

  writeStop(out)
  writing <- FALSE

  check <- rast(out_file)

  stopifnot(
    nlyr(check) == 732L,
    compareGeom(
      src, check,
      lyrs = FALSE, stopOnError = FALSE
    )
  )

  if (any(valid_cells == 0)) {
    stop(
      "Mindestens ein Referenzband enthält keine gültigen Werte."
    )
  }

  calendar <- seq(
    as.Date("2000-01-01"),
    as.Date("2000-12-31"),
    by = "day"
  )

  write.csv(
    data.frame(
      band = 1:732,
      band_name = names(out),
      variable = rep(c("mean", "p90"), each = 366),
      month_day = rep(format(calendar, "%m-%d"), 2),
      valid_pixels = valid_cells
    ),
    sub("\\.tif$", "_Bandindex.csv", out_file),
    row.names = FALSE
  )

  message("Fertige Referenz: ", out_file)
  invisible(out_file)
}
```

</details>

## Seafloor temperature

Process the Part 2 bottom temperatures and retain both the annual stack and the local reference. Each daily value will be compared with the threshold for its own cell and calendar date.

<details>
<summary>Show R code</summary>

```r
bottom <- prepare_downloads("bottomT", "bottomT")
ref_bottom_file <- make_reference(bottom)
```

</details>

## Surface temperature

Repeat the calculation with near-surface temperatures. Separate thresholds allow a surface and a bottom heatwave to occur on different days in the same water column.

<details>
<summary>Show R code</summary>

```r
surface <- prepare_downloads("thetao", "surfaceT")
ref_surface_file <- make_reference(surface)
```

</details>

## Seafloor oxygen

Prepare the daily oxygen stack. The analysis uses a fixed concentration threshold, so this variable needs no percentile reference.

<details>
<summary>Show R code</summary>

```r
oxygen <- prepare_downloads(
  "o2b",
  "o2b",
  temperature = FALSE
)
```

</details>

## Check the five raster inputs

Confirm that the three daily stacks contain 365 bands each and both references contain 732. A geometry mismatch stops processing because a cell-by-cell comparison would be unreliable. Keep the Part 2 files separate for upload.

<details>
<summary>Show R code</summary>

```r
gee_files <- c(
  bottom$annual_file,
  surface$annual_file,
  oxygen$annual_file,
  ref_bottom_file,
  ref_surface_file
)

expected_bands <- c(365L, 365L, 365L, 732L, 732L)
rasters <- lapply(gee_files, rast)

stopifnot(
  all(vapply(rasters, nlyr, numeric(1)) == expected_bands)
)

for (r in rasters[-1]) {
  if (!compareGeom(
    rasters[[1]], r,
    lyrs = FALSE,
    stopOnError = FALSE
  )) {
    stop(
      "Die fünf Eingaben haben verschiedene Rastergitter/Ausschnitte."
    )
  }
}

print(
  data.frame(
    Datei = basename(gee_files),
    Baender = expected_bands
  ),
  row.names = FALSE
)
```

</details>

# Regional inputs for Part 3

The northern region overlaps Part 2 near its southern edge. Complete the Part 2 checks first because this setup redefines the regional extent and helper functions.

## Set the extent and processing rules

The bounding box limits the raster footprint. The functions below read NetCDF metadata, prepare daily layers and calculate temperature references in blocks to limit memory use.

<details>
<summary>Show R code</summary>

```r
for (p in c("terra", "ncdf4", "matrixStats")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}

library(terra)
library(ncdf4)

part <- "part3"
year <- 2025L

# Ausschnitt aus deinem Screenshot:
# West, Ost, Süd, Nord
bbox <- ext(
  16.8209,
  25.9333,
  59.9898,
  66.54880439056473
)

terraOptions(memfrac = 0.4, tempdir = base::tempdir())

gdal_options <- c(
  "COMPRESS=DEFLATE", "PREDICTOR=3", "TILED=NO",
  "BLOCKYSIZE=8", "INTERLEAVE=BAND", "BIGTIFF=IF_SAFER"
)

read_metadata <- function(f, variable) {
  nc <- nc_open(f)
  on.exit(nc_close(nc))

  if (!variable %in% names(nc$var)) return(NULL)

  dims <- vapply(nc$var[[variable]]$dim, function(d) d$name, "")

  if (!"time" %in% dims) {
    stop("Keine Zeitdimension in ", basename(f))
  }

  if (variable == "thetao") {
    z <- nc$dim$depth$vals

    if (length(z) != 1L ||
        !is.finite(z[1]) ||
        abs(z[1] - 0.5) > 0.1) {
      stop(
        "thetao muss genau eine Tiefenstufe bei ca. 0,5 m haben: ",
        basename(f)
      )
    }
  }

  unit <- ncatt_get(nc, variable, "units")
  if (!unit$hasatt) stop("Einheit fehlt: ", basename(f))

  if (variable == "o2b") {
    u <- tolower(gsub("[[:space:]_^{}()]", "", unit$value))

    factor <- if (u %in% c("mmolm-3", "mmol/m3")) {
      0.032
    } else if (u %in% c("mgl-1", "mg/l")) {
      1
    } else {
      stop("O2-Einheit prüfen: ", unit$value)
    }
  } else {
    if (!unit$value %in% c("degrees_C", "degree_C")) {
      stop("Temperatureinheit prüfen: ", unit$value)
    }
    factor <- 1
  }

  cal <- ncatt_get(nc, "time", "calendar")

  if (cal$hasatt &&
      !cal$value %in% c(
        "standard", "gregorian", "proleptic_gregorian"
      )) {
    stop("Kalender prüfen: ", cal$value)
  }

  tu <- ncatt_get(nc, "time", "units")

  if (!tu$hasatt ||
      !grepl("^(seconds|hours|days) since ", tu$value)) {
    stop("Zeiteinheit prüfen: ", basename(f))
  }

  multiplier <- switch(
    sub(" since .*", "", tu$value),
    seconds = 1, hours = 3600, days = 86400
  )

  origin_text <- sub("^[^ ]+ since ", "", tu$value)
  origin_text <- sub("(Z| UTC| [+-]00:00)$", "", origin_text)

  origin <- as.POSIXct(
    origin_text,
    tz = "UTC",
    tryFormats = c(
      "%Y-%m-%d %H:%M:%OS",
      "%Y-%m-%dT%H:%M:%OS",
      "%Y-%m-%d"
    )
  )

  if (is.na(origin)) {
    stop("Zeitursprung nicht lesbar: ", tu$value)
  }

  dates <- as.Date(
    origin + as.numeric(ncvar_get(nc, "time")) * multiplier,
    tz = "UTC"
  )

  if (anyNA(dates) ||
      anyDuplicated(dates) ||
      is.unsorted(dates)) {
    stop("Ungültige tägliche Zeitachse: ", basename(f))
  }

  list(dates = dates, factor = factor, unit = unit$value)
}

prepare_downloads <- function(
    variable, prefix, temperature = TRUE
) {
  message(
    "Eine ", variable,
    "-NetCDF aus dem Ordner der Part-2-Downloads auswählen."
  )

  chosen <- normalizePath(file.choose(), mustWork = TRUE)

  if (is.null(read_metadata(chosen, variable))) {
    stop("Die ausgewählte Datei enthält kein ", variable)
  }

  files <- list.files(
    dirname(chosen),
    "\\.nc$",
    full.names = TRUE,
    ignore.case = TRUE
  )

  metadata <- lapply(files, read_metadata, variable = variable)

  active <- !vapply(metadata, is.null, logical(1))
  files <- files[active]
  metadata <- metadata[active]

  start <- as.Date(
    if (temperature) "1993-01-01"
    else sprintf("%d-01-01", year)
  )

  end <- as.Date(sprintf("%d-12-31", year))
  expected <- seq(start, end, by = "day")

  parts <- list()
  date_parts <- list()

  for (i in seq_along(files)) {
    m <- metadata[[i]]

    message(
      basename(files[i]), ": ",
      min(m$dates), " bis ", max(m$dates),
      "; ", m$unit
    )

    keep <- which(m$dates >= start & m$dates <= end)
    if (!length(keep)) next

    r <- rast(files[i], subds = variable, drivers = "NETCDF")

    if (nlyr(r) != length(m$dates)) {
      stop(
        "Bänder passen nicht zur Zeitachse: ",
        basename(files[i])
      )
    }

    if (is.na(crs(r)) || !nzchar(crs(r))) {
      crs(r) <- "EPSG:4326"
    }

    if (!is.lonlat(r)) {
      stop("Geografisches Copernicus-Raster erwartet.")
    }

    r <- crop(r[[keep]], bbox, snap = "out")

    # Gültige Nullwerte bleiben erhalten
    r[r == -999 | r == -9999] <- NA

    if (m$factor != 1) r <- r * m$factor

    if (length(parts) &&
        !compareGeom(
          parts[[1]], r,
          lyrs = FALSE, stopOnError = FALSE
        )) {
      stop(
        "Unterschiedliche Rastergitter oder Download-Ausschnitte: ",
        basename(files[i])
      )
    }

    parts[[length(parts) + 1L]] <- r
    date_parts[[length(date_parts) + 1L]] <- m$dates[keep]
  }

  if (!length(parts)) {
    stop("Keine Daten im benötigten Zeitraum.")
  }

  x <- do.call(c, parts)
  dates <- do.call(c, date_parts)

  # Doppelte Tage nur bei übereinstimmenden Werten entfernen
  duplicates <- which(duplicated(dates))

  for (j in duplicates) {
    first <- match(dates[j], dates)
    v <- values(x[[c(first, j)]], mat = TRUE)

    if (any(xor(is.na(v[, 1]), is.na(v[, 2]))) ||
        any(abs(v[, 1] - v[, 2]) > 1e-6, na.rm = TRUE)) {
      stop("Widersprüchliche Download-Duplikate am ", dates[j])
    }
  }

  keep <- which(!duplicated(dates))
  x <- x[[keep]]
  dates <- dates[keep]

  ordering <- order(dates)
  x <- x[[ordering]]
  dates <- dates[ordering]

  if (length(dates) != length(expected) ||
      !all(as.numeric(dates) == as.numeric(expected))) {
    missing <- expected[!expected %in% dates]

    stop(
      "Zeitachse unvollständig. Fehlende Tage: ",
      length(missing),
      ". Beispiele: ",
      paste(head(missing, 10), collapse = ", ")
    )
  }

  names(x) <- paste0(prefix, "_", format(dates, "%Y%m%d"))
  time(x) <- dates

  out_dir <- file.path(dirname(chosen), paste0("GEE_", part))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  if (temperature) {
    cache <- file.path(
      out_dir,
      paste0(
        "Ostsee_", prefix,
        "_daily_1993_2025_", part, ".tif"
      )
    )

    message("Schreibe gesamte Temperatur-Zeitreihe: ", cache)

    x <- writeRaster(
      x, cache,
      overwrite = TRUE,
      datatype = "FLT4S",
      NAflag = -9999,
      gdal = gdal_options
    )

    write.csv(
      data.frame(
        band = seq_along(dates),
        date = dates,
        band_name = names(x)
      ),
      sub("\\.tif$", "_Band_Datum.csv", cache),
      row.names = FALSE
    )
  }

  annual_dates <- seq(
    as.Date(sprintf("%d-01-01", year)),
    end,
    by = "day"
  )

  annual <- x[[match(annual_dates, dates)]]

  names(annual) <- paste0(
    prefix, "_", format(annual_dates, "%Y%m%d")
  )
  time(annual) <- annual_dates

  annual_file <- file.path(
    out_dir,
    paste0(
      "Ostsee_", prefix,
      if (temperature) "_C_" else "_mgL_",
      year, "_", part, ".tif"
    )
  )

  annual <- writeRaster(
    annual, annual_file,
    overwrite = TRUE,
    datatype = "FLT4S",
    NAflag = -9999,
    gdal = gdal_options
  )

  stopifnot(nlyr(annual) == length(annual_dates))

  valid <- as.numeric(global(annual, "notNA")[[1]])

  if (!any(valid > 0)) {
    stop("Jahresauszug enthält keine gültigen Werte.")
  }

  write.csv(
    data.frame(
      band = seq_along(annual_dates),
      date = annual_dates,
      band_name = names(annual),
      valid_pixels = valid
    ),
    sub("\\.tif$", "_Band_Datum.csv", annual_file),
    row.names = FALSE
  )

  message(
    "Jahresdatei: ", annual_file,
    "; vollständig fehlende Tage: ", sum(valid == 0)
  )

  if (any(valid == 0)) {
    message(paste(annual_dates[valid == 0], collapse = ", "))
  }

  list(
    raster = x,
    dates = dates,
    out_dir = out_dir,
    annual_file = annual_file,
    prefix = prefix
  )
}

make_reference <- function(data) {
  expected <- seq(
    as.Date("1993-01-01"),
    as.Date("2022-12-31"),
    by = "day"
  )

  keep <- match(expected, data$dates)

  if (anyNA(keep)) {
    stop("Referenzperiode 1993–2022 unvollständig.")
  }

  src <- data$raster[[keep]]

  doy <- as.integer(format(
    as.Date(paste0("2000-", format(expected, "%m-%d"))),
    "%j"
  ))

  # Tagesfenster: fünf echte Tage davor und danach
  pools <- lapply(1:366, function(d) {
    if (d == 60L) return(integer(0))

    p <- as.integer(outer(which(doy == d), -5:5, "+"))
    p[p >= 1L & p <= length(expected)]
  })

  smooth31 <- function(z) {
    answer <- matrix(NA_real_, nrow(z), 366)

    for (d in 1:366) {
      j <- ((d - 1L + (-15:15)) %% 366L) + 1L
      answer[, d] <- rowMeans(
        z[, j, drop = FALSE], na.rm = FALSE
      )
    }

    answer
  }

  out_file <- file.path(
    data$out_dir,
    paste0(
      "Ostsee_", data$prefix,
      "_Referenz_1993_2022_", part, ".tif"
    )
  )

  out <- rast(
    nrows = nrow(src),
    ncols = ncol(src),
    nlyrs = 732,
    xmin = xmin(src), xmax = xmax(src),
    ymin = ymin(src), ymax = ymax(src),
    crs = crs(src)
  )

  names(out) <- c(
    sprintf("mean_d%03d", 1:366),
    sprintf("p90_d%03d", 1:366)
  )

  reading <- FALSE
  writing <- FALSE

  on.exit({
    if (reading) try(readStop(src), silent = TRUE)
    if (writing) try(writeStop(out), silent = TRUE)
  }, add = TRUE)

  readStart(src)
  reading <- TRUE

  writeStart(
    out,
    filename = out_file,
    overwrite = TRUE,
    datatype = "FLT4S",
    NAflag = -9999,
    gdal = gdal_options
  )
  writing <- TRUE

  starts <- seq.int(1L, nrow(src), by = 8L)
  valid_cells <- numeric(732)

  for (b in seq_along(starts)) {
    row_start <- starts[b]
    nr <- min(8L, nrow(src) - row_start + 1L)

    message(
      data$prefix,
      " Referenzblock ", b, "/", length(starts)
    )

    v <- readValues(
      src, row = row_start, nrows = nr, mat = TRUE
    )
    v[!is.finite(v)] <- NA_real_

    mu <- matrix(NA_real_, nrow(v), 366)
    q90 <- matrix(NA_real_, nrow(v), 366)

    for (d in setdiff(1:366, 60L)) {
      y <- v[, pools[[d]], drop = FALSE]

      # Mindestens 90 % gültige Beobachtungen im Fenster
      good <- which(
        rowSums(!is.na(y)) >= ceiling(0.90 * ncol(y))
      )

      if (length(good)) {
        mu[good, d] <- rowMeans(
          y[good, , drop = FALSE],
          na.rm = TRUE
        )

        q90[good, d] <- as.numeric(
          matrixStats::rowQuantiles(
            y,
            rows = good,
            probs = 0.90,
            na.rm = TRUE,
            type = 7L,
            useNames = FALSE
          )
        )
      }
    }

    # Referenzwerte des 29. Februar interpolieren
    mu[, 60] <- (mu[, 59] + mu[, 61]) / 2
    q90[, 60] <- (q90[, 59] + q90[, 61]) / 2

    answer <- cbind(smooth31(mu), smooth31(q90))

    valid_cells <- valid_cells +
      colSums(is.finite(answer))

    writeValues(out, as.vector(answer), row_start, nr)
    rm(v, y, mu, q90, answer)
  }

  readStop(src)
  reading <- FALSE

  writeStop(out)
  writing <- FALSE

  check <- rast(out_file)

  stopifnot(
    nlyr(check) == 732L,
    compareGeom(
      src, check,
      lyrs = FALSE, stopOnError = FALSE
    )
  )

  if (any(valid_cells == 0)) {
    stop(
      "Mindestens ein Referenzband enthält keine gültigen Werte."
    )
  }

  calendar <- seq(
    as.Date("2000-01-01"),
    as.Date("2000-12-31"),
    by = "day"
  )

  write.csv(
    data.frame(
      band = 1:732,
      band_name = names(out),
      variable = rep(c("mean", "p90"), each = 366),
      month_day = rep(format(calendar, "%m-%d"), 2),
      valid_pixels = valid_cells
    ),
    sub("\\.tif$", "_Bandindex.csv", out_file),
    row.names = FALSE
  )

  message("Fertige Referenz: ", out_file)
  invisible(out_file)
}
```

</details>

## Seafloor temperature

Process the Part 3 bottom temperatures and retain both the annual stack and the local reference. Each daily value will be compared with the threshold for its own cell and calendar date.

<details>
<summary>Show R code</summary>

```r
bottom <- prepare_downloads("bottomT", "bottomT")
ref_bottom_file <- make_reference(bottom)
```

</details>

## Surface temperature

Repeat the calculation with near-surface temperatures. Separate thresholds allow a surface and a bottom heatwave to occur on different days in the same water column.

<details>
<summary>Show R code</summary>

```r
surface <- prepare_downloads("thetao", "surfaceT")
ref_surface_file <- make_reference(surface)
```

</details>

## Seafloor oxygen

Prepare the daily oxygen stack. The analysis uses a fixed concentration threshold, so this variable needs no percentile reference.

<details>
<summary>Show R code</summary>

```r
oxygen <- prepare_downloads(
  "o2b",
  "o2b",
  temperature = FALSE
)
```

</details>

## Check the five raster inputs

Confirm that the three daily stacks contain 365 bands each and both references contain 732. A geometry mismatch stops processing because a cell-by-cell comparison would be unreliable. Keep the Part 3 files separate for upload.

<details>
<summary>Show R code</summary>

```r
gee_files <- c(
  bottom$annual_file,
  surface$annual_file,
  oxygen$annual_file,
  ref_bottom_file,
  ref_surface_file
)

expected_bands <- c(365L, 365L, 365L, 732L, 732L)
rasters <- lapply(gee_files, rast)

stopifnot(
  all(vapply(rasters, nlyr, numeric(1)) == expected_bands)
)

for (r in rasters[-1]) {
  if (!compareGeom(
    rasters[[1]], r,
    lyrs = FALSE,
    stopOnError = FALSE
  )) {
    stop(
      "Die fünf Eingaben haben verschiedene Rastergitter/Ausschnitte."
    )
  }
}

print(
  data.frame(
    Datei = basename(gee_files),
    Baender = expected_bands
  ),
  row.names = FALSE
)
```

</details>

# Divide the Baltic Sea into analysis regions

The Baltic boundary is split using the three download extents. Overlapping areas are assigned to a single region. Inspect the resulting polygons before using them to constrain the GEE analysis.

<details>
<summary>Show R code</summary>

```r
# Ostsee-Shapefile -> drei Parts für GEE
# Überlappungen werden jeweils einem Part zugeordnet.

for (pkg in c("sf", "zip")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

library(sf)

# Pfade

input_file <- Sys.getenv("BALTIC_ROI", unset = "")
if (!nzchar(input_file)) {
  input_file <- file.choose()
}

out_dir <- file.path(
  dirname(input_file),
  "ROI_GEE_3_Parts"
)

# Grenzen der Datenzuschnitte

bounds <- data.frame(
  part = c("part1", "part2", "part3"),
  west = c(9.83, 16.5205, 16.8209),
  east = c(21.19, 30.5395, 25.9333),
  south = c(53.89, 56.1847, 59.9898),
  north = c(57.48, 60.7909, 66.54880439056473)
)

# Verarbeitung 

split_baltic <- function() {

  if (!file.exists(input_file)) {
    stop("Shapefile nicht gefunden: ", input_file)
  }

  dir.create(
    out_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  # Die Zuschnittgrenzen sollen geraden Längen- und
  # Breitengraden folgen.
  # Die vorherige Einstellung wird danach wiederhergestellt.
  old_s2 <- sf_use_s2()
  on.exit(sf_use_s2(old_s2), add = TRUE)
  sf_use_s2(FALSE)

  raw <- st_read(input_file, quiet = TRUE)

  if (is.na(st_crs(raw))) {
    stop("Das Shapefile hat kein definiertes CRS.")
  }

  raw <- st_zm(
    st_transform(raw, 4326),
    drop = TRUE,
    what = "ZM"
  )

  # Polygonflächen bereinigen und zusammenführen
  polygons <- function(g) {
    g <- st_make_valid(g)
    g <- st_collection_extract(
      g, "POLYGON", warn = FALSE
    )
    g <- g[!st_is_empty(g)]

    if (!length(g)) return(NULL)

    st_union(g)
  }

  sea <- polygons(st_geometry(raw))

  if (is.null(sea)) {
    stop("Keine Polygonflächen im Shapefile gefunden.")
  }

  # Flächenkontrolle in einer flächentreuen Projektion
  area_km2 <- function(g) {
    if (is.null(g) ||
        !length(g) ||
        all(st_is_empty(g))) {
      return(0)
    }

    sum(
      as.numeric(st_area(st_transform(g, 3035)))
    ) / 1e6
  }

  # Shapefile schreiben und für GEE verpacken
  write_shape_zip <- function(x, stem) {

    shp <- file.path(
      out_dir, paste0(stem, ".shp")
    )

    st_write(
      x,
      shp,
      driver = "ESRI Shapefile",
      delete_layer = TRUE,
      quiet = TRUE
    )

    components <- list.files(
      out_dir,
      pattern = paste0(
        "^", stem, "\\.(shp|shx|dbf|prj|cpg)$"
      ),
      ignore.case = TRUE
    )

    required <- paste0(
      stem, c(".shp", ".shx", ".dbf", ".prj")
    )

    if (!all(required %in% components)) {
      stop(
        "Shapefile-Komponenten fehlen für: ", stem
      )
    }

    archive <- file.path(
      out_dir, paste0(stem, ".zip")
    )

    if (file.exists(archive)) unlink(archive)

    zip::zipr(
      archive,
      files = components,
      root = out_dir
    )
  }

  # Drei Parts erzeugen

  parts <- vector("list", nrow(bounds))
  assigned <- NULL

  for (i in seq_len(nrow(bounds))) {

    b <- bounds[i, ]

    rectangle <- st_as_sfc(st_bbox(
      c(
        xmin = b$west,
        ymin = b$south,
        xmax = b$east,
        ymax = b$north
      ),
      crs = st_crs(4326)
    ))

    # Ostsee innerhalb des jeweiligen Rechtecks
    piece <- st_intersection(sea, rectangle)

    # Bereits einem vorherigen Part zugeordnete
    # Flächen entfernen
    if (!is.null(assigned)) {
      piece <- st_difference(piece, assigned)
    }

    piece <- polygons(piece)

    if (is.null(piece)) {
      stop(
        "Keine verbleibende Fläche für ", b$part
      )
    }

    parts[[i]] <- st_sf(
      part = b$part,
      geometry = piece
    )

    assigned <- if (is.null(assigned)) {
      piece
    } else {
      st_union(assigned, piece)
    }
  }

  # Überlappungen kontrollieren

  for (pair in combn(
    seq_along(parts), 2, simplify = FALSE
  )) {

    overlap <- st_intersection(
      st_geometry(parts[[pair[1]]]),
      st_geometry(parts[[pair[2]]])
    )

    if (area_km2(overlap) > 1e-6) {
      stop("Unerwartete Flächenüberlappung.")
    }
  }

  combined <- do.call(rbind, parts)

  # Welche Ausgangsflächen fehlen in allen drei Parts?
  missing <- polygons(
    st_difference(sea, assigned)
  )

  missing_area <- area_km2(missing)

  # Dateien speichern

  for (i in seq_along(parts)) {
    write_shape_zip(
      parts[[i]],
      paste0("roi_", bounds$part[i])
    )
  }

  if (!is.null(missing)) {

    write_shape_zip(
      st_sf(
        part = "uncovered",
        geometry = missing
      ),
      "roi_nicht_abgedeckt"
    )

  } else {

    # Alte Lückendateien eines früheren Laufs entfernen
    stale <- list.files(
      out_dir,
      pattern = paste0(
        "^roi_nicht_abgedeckt",
        "\\.(shp|shx|dbf|prj|cpg|zip)$"
      ),
      full.names = TRUE,
      ignore.case = TRUE
    )

    if (length(stale)) unlink(stale)
  }

  report <- data.frame(
    part = bounds$part,
    area_km2 = round(
      vapply(
        parts,
        function(p) area_km2(st_geometry(p)),
        numeric(1)
      ),
      3
    )
  )

  write.csv(
    report,
    file.path(out_dir, "Part_Flaechen.csv"),
    row.names = FALSE
  )

  write.csv(
    bounds,
    file.path(out_dir, "Zuschnitt_Grenzen.csv"),
    row.names = FALSE
  )

  print(report, row.names = FALSE)

  message(
    "Nicht abgedeckte ROI-Fläche: ",
    round(missing_area, 3),
    " km²"
  )

  if (missing_area > 1e-6) {
    warning(
      "Nicht das ganze Ausgangs-Shapefile ist abgedeckt. ",
      "Bitte roi_nicht_abgedeckt.shp prüfen; ",
      "dort fehlen gegebenenfalls Datenzuschnitte."
    )
  }

  # Kartenvorschau 

  colors <- c(
    "#FDBE85", "#8C78B6", "#74A9CF"
  )

  plot(
    sea,
    col = "grey90",
    border = "grey60",
    main = "Ostsee: drei ROIs ohne Flächenüberlappung",
    axes = TRUE
  )

  plot(
    st_geometry(combined),
    add = TRUE,
    col = colors,
    border = "grey30"
  )

  if (!is.null(missing)) {
    plot(
      missing,
      add = TRUE,
      col = "#E41A1C",
      border = NA
    )
  }

  legend(
    "topleft",
    legend = c(
      bounds$part, "Nicht abgedeckt"
    ),
    fill = c(colors, "#E41A1C"),
    bty = "n"
  )

  message(
    "Fertig: ",
    normalizePath(out_dir, winslash = "/")
  )

  invisible(combined)
}

roi_parts <- split_baltic()
```

</details>

# Combine the regional results

**External step** — Upload the five inputs for each region and its boundary to GEE. Run the regional scripts and download four annual raster products and one daily area CSV per region. The following R steps also require bathymetry.

## Mosaic annual rasters and bathymetry

Place the exports under `raw_data/GEE_Jahresdaten_2025` in `gee_2025_part1`, `part2/gee_output_part2` and `part3/gee_output_part3`. The merge checks grid alignment and limits automatic coordinate adjustments to 0.1% of a cell. Larger shifts require inspection.

<details>
<summary>Show R code</summary>

```r
# Ostsee 2025: Part 1 + Part 2 + Part 3 zusammenführen
# Vier GEE-Ergebnisprodukte + Bathymetrie


if (!requireNamespace("terra", quietly = TRUE)) {
  install.packages("terra")
}
library(terra)

merge_baltic_2025 <- function() {

  #  1. Ordner 

  base_dir <- Sys.getenv(
    "BALTIC_DATA",
    unset = "data"
  )

  raw_dir <- file.path(
    base_dir, "raw_data", "GEE_Jahresdaten_2025"
  )

  part_dirs <- c(
    file.path(raw_dir, "gee_2025_part1"),
    file.path(raw_dir, "part2", "gee_output_part2"),
    file.path(raw_dir, "part3", "gee_output_part3")
  )

  out_dir <- file.path(
    base_dir, "processed_data", "Ostsee_Mosaik_2025"
  )

  dir.create(
    out_dir, recursive = TRUE, showWarnings = FALSE
  )

  # Temporäre Dateien außerhalb des Ausgabeordners
  old_options <- terraOptions(print = FALSE)

  task_temp <- tempfile("baltic_merge_")
  dir.create(task_temp)

  terraOptions(
    tempdir = task_temp,
    memfrac = 0.4,
    progress = 1
  )

  on.exit({
    terraOptions(
      tempdir = old_options$tempdir,
      memfrac = old_options$memfrac,
      progress = old_options$progress
    )
    gc()
    unlink(task_temp, recursive = TRUE)
  }, add = TRUE)

  # 2. Erwartete Bänder

  bands <- list(

    Ostsee_Boden_MHW_Hypoxie = c(
      "mhw_days",
      "mhw_hot_days",
      "mhw_events",
      "hypoxic_days",
      "compound_days",
      "compound_percent",
      "valid_temp_days",
      "valid_o2_days",
      "valid_joint_days"
    ),

    Ostsee_MHW_Oberflaeche_Boden = c(
      "surface_mhw_days",
      "surface_mhw_hot_days",
      "surface_mhw_events",
      "both_mhw_days",
      "bottom_only_mhw_days",
      "surface_only_mhw_days",
      "surface_mhw_hypoxic_days",
      "triple_days",
      "bottom_mhw_surface_overlap_pct",
      "valid_surface_days",
      "valid_both_temp_days",
      "valid_surface_o2_days",
      "valid_all_days"
    ),

    Ostsee_Boden_MHW_Intensitaet = c(
      "bottom_mhw_mean_anomaly_C",
      "bottom_mhw_max_anomaly_C",
      "bottom_mhw_cumulative_anomaly_Cdays",
      "bottom_compound_mean_anomaly_C"
    ),

    Ostsee_Doppelstress_Persistenz = c(
      "longest_compound_run_days",
      "longest_no_surface_run_days",
      "comparable_compound_days",
      "no_surface_compound_days",
      "no_surface_compound_pct",
      "valid_all_days"
    ),

    Ostsee_Bathymetrie = "depth_m"
  )

# 3. Eingabedateien

  files <- lapply(names(bands)[1:4], function(product) {
    file.path(
      part_dirs,
      paste0(product, "_2025_part", 1:3, ".tif")
    )
  })

  names(files) <- names(bands)[1:4]

  # Schreibweisen entsprechend deinen Screenshots!
  files$Ostsee_Bathymetrie <- c(
    file.path(
      part_dirs[1],
      "bathymerty",
      "Ostsee_Bathymetrie_Analysegrid.tif"
    ),
    file.path(
      part_dirs[2],
      "bathymetry",
      "Ostsee_Bathymetrie_Analysegrid.tif"
    ),
    file.path(
      part_dirs[3],
      "Analyse_2023",
      "Ostsee_Bathymetrie_Analysegrid.tif"
    )
  )

  missing <- unlist(files, use.names = FALSE)
  missing <- missing[!file.exists(missing)]

  if (length(missing)) {
    stop(
      "Diese Dateien fehlen:\n",
      paste(missing, collapse = "\n")
    )
  }

  # 4. Rastergitter prüfen

  same_grid <- function(a, b) {

    same <- compareGeom(
      a, b,
      crs = TRUE,
      ext = FALSE,
      rowcol = FALSE,
      res = TRUE,
      lyrs = FALSE,
      stopOnError = FALSE
    )

    # Ausschnitte dürfen unterschiedlich sein.
    # Ihre Zellgrenzen müssen auf demselben Gitter liegen.
    offsets <- c(
      (xmin(a) - xmin(b)) / res(a)[1],
      (ymin(a) - ymin(b)) / res(a)[2]
    )

    isTRUE(same) &&
      all(abs(offsets - round(offsets)) < 1e-6)
  }

  rasters <- lapply(names(files), function(product) {

    lapply(files[[product]], function(path) {

      r <- rast(path)
      expected <- bands[[product]]

      if (nlyr(r) != length(expected)) {
        stop(
          "Bandanzahl stimmt nicht: ", path,
          "\nErwartet: ", length(expected),
          "; gefunden: ", nlyr(r)
        )
      }

      if (!nzchar(crs(r))) {
        stop("CRS fehlt: ", path)
      }

      # Erhaltene GEE-Bandnamen auf Reihenfolge prüfen.
      # Bei generischen TIFF-Bandnamen gilt die oben
      # dokumentierte Reihenfolge unseres GEE-Exports.
      if (
        product != "Ostsee_Bathymetrie" &&
        any(names(r) %in% expected) &&
        !identical(names(r), expected)
      ) {
        stop(
          "Bandnamen/Reihenfolge prüfen: ", path
        )
      }

      # NoData entfernen; echte Nullwerte erhalten!
      r <- ifel(r == -9999, NA, r)
      names(r) <- expected

      r
    })
  })

  names(rasters) <- names(files)

  #  Rastergitter prüfen und dokumentieren

template <- rasters[[1]][[1]]

# Maximal 0,1 % einer Rasterzelle korrigieren.
# Größere Abweichungen werden NICHT automatisch angepasst.
tolerance_cells <- 0.001

grid_rows <- list()

for (product in names(rasters)) {
  for (i in 1:3) {

    r <- rasters[[product]][[i]]

    crs_ok <- isTRUE(
      compareGeom(
        template, r,
        crs = TRUE,
        ext = FALSE,
        rowcol = FALSE,
        res = FALSE,
        lyrs = FALSE,
        stopOnError = FALSE
      )
    )

    step <- res(template)

    # Nächstgelegene Zellgrenzen auf dem Referenzgitter
    left <- xmin(template) +
      round((xmin(r) - xmin(template)) / step[1]) *
      step[1]

    bottom <- ymin(template) +
      round((ymin(r) - ymin(template)) / step[2]) *
      step[2]

    target <- c(
      left,
      left + ncol(r) * step[1],
      bottom,
      bottom + nrow(r) * step[2]
    )

    # Größte Abweichung der vier Rastergrenzen,
    # ausgedrückt als Anteil einer Rasterzelle
    shift <- max(
      abs(
        c(xmin(r), xmax(r), ymin(r), ymax(r)) -
          target
      ) / c(step[1], step[1], step[2], step[2])
    )

    allowed <- crs_ok &&
      is.finite(shift) &&
      shift <= tolerance_cells

    grid_rows[[length(grid_rows) + 1L]] <- data.frame(
      product = product,
      part = i,
      nrow = nrow(r),
      ncol = ncol(r),
      xres = res(r)[1],
      yres = res(r)[2],
      xmin = xmin(r),
      xmax = xmax(r),
      ymin = ymin(r),
      ymax = ymax(r),
      same_crs = crs_ok,
      max_shift_cells = shift,
      grid_acceptable = allowed
    )

    if (allowed) {

      # Nur winzige Abweichungen der Georeferenzierung
      # angleichen. Pixelwerte werden nicht interpoliert.
      ext(r) <- ext(target)

      rasters[[product]][[i]] <- r
    }
  }
}

grid_report <- do.call(rbind, grid_rows)

write.csv(
  grid_report,
  file.path(out_dir, "Kontrolle_Rastergitter.csv"),
  row.names = FALSE
)

print(
  grid_report[, c(
    "product",
    "part",
    "xres",
    "yres",
    "same_crs",
    "max_shift_cells",
    "grid_acceptable"
  )],
  row.names = FALSE,
  digits = 10
)

if (any(!grid_report$grid_acceptable)) {
  stop(
    "Rastergitter weichen deutlich ab. ",
    "Siehe Kontrolle_Rastergitter.csv. ",
    "Keine automatische Neuabtastung durchgeführt."
  )
}

# Nach der kleinen Geometriekorrektur erneut prüfen
for (product in names(rasters)) {
  for (i in 1:3) {

    if (!same_grid(template, rasters[[product]][[i]])) {
      stop(
        "Gitterprüfung nach kleiner Geometriekorrektur ",
        "fehlgeschlagen: ", product, ", Part ", i
      )
    }
  }
}
  

  #  5. Überschneidungen vergleichen

  # Kleine Rundungsunterschiede bei Float-Werten erlauben.
  tolerance <- 1e-4

  reports <- list()
  pairs <- combn(1:3, 2, simplify = FALSE)

  for (product in names(rasters)) {

    message("Prüfe Überschneidungen: ", product)

    for (pair in pairs) {

      a <- rasters[[product]][[pair[1]]]
      b <- rasters[[product]][[pair[2]]]

      box <- c(
        max(xmin(a), xmin(b)),
        min(xmax(a), xmax(b)),
        max(ymin(a), ymin(b)),
        min(ymax(a), ymax(b))
      )

      shared <- conflicts <- rep(0, nlyr(a))
      max_diff <- rep(NA_real_, nlyr(a))

      if (box[1] < box[2] && box[3] < box[4]) {

        a <- crop(a, ext(box), snap = "near")
        b <- crop(b, ext(box), snap = "near")

        stopifnot(compareGeom(a, b))

        # Nur Zellen vergleichen, die in beiden Parts
        # für das jeweilige Band gültige Werte besitzen.
        joint <- !is.na(a) & !is.na(b)
        delta <- ifel(joint, abs(a - b), NA)

        shared <- as.numeric(
          global(joint, "sum", na.rm = TRUE)[, 1]
        )

        conflicts <- as.numeric(
          global(
            ifel(joint, abs(a - b) > tolerance, 0),
            "sum",
            na.rm = TRUE
          )[, 1]
        )

        max_diff <- as.numeric(
          global(delta, "max", na.rm = TRUE)[, 1]
        )

        max_diff[!is.finite(max_diff)] <- NA_real_
      }

      reports[[length(reports) + 1L]] <- data.frame(
        product = product,
        part_a = pair[1],
        part_b = pair[2],
        band = seq_along(bands[[product]]),
        band_name = bands[[product]],
        shared_valid_cells = shared,
        conflicting_cells = conflicts,
        max_abs_difference = max_diff
      )
    }
  }

  report <- do.call(rbind, reports)

  write.csv(
    report,
    file.path(out_dir, "Kontrolle_Ueberschneidungen.csv"),
    row.names = FALSE
  )

  if (any(report$conflicting_cells > 0)) {

    print(
      report[report$conflicting_cells > 0, ],
      row.names = FALSE
    )

    stop(
      "Abweichende Werte in Überschneidungen. ",
      "Details stehen in der Kontroll-CSV. ",
      "Referenzen/Inputs prüfen; es wurde nichts gemittelt."
    )
  }

    #  6. Vollständiges Mosaik + EPSG:32634

  export_dir <- file.path(out_dir, "EPSG32634")

  native_dir <- file.path(
    export_dir, "Originalgitter_fuer_Statistik"
  )

  dir.create(
    native_dir, recursive = TRUE, showWarnings = FALSE
  )

  wopt <- list(
    datatype = "FLT4S",
    NAflag = -9999,
    gdal = c(
      "COMPRESS=DEFLATE",
      "PREDICTOR=3",
      "TILED=YES",
      "INTERLEAVE=BAND",
      "BIGTIFF=IF_SAFER"
    )
  )

  # Gesamtausdehnung aus allen Produkten und allen drei Parts
  full_extent <- ext(template)

  for (product in names(rasters)) {
    for (r in rasters[[product]]) {
      full_extent <- ext(
        min(xmin(full_extent), xmin(r)),
        max(xmax(full_extent), xmax(r)),
        min(ymin(full_extent), ymin(r)),
        max(ymax(full_extent), ymax(r))
      )
    }
  }

  message("Gesamtausdehnung im Originalgitter:")
  print(full_extent)

  sum_cells <- function(z) {
    as.numeric(
      global(z, "sum", na.rm = TRUE)[, 1]
    )
  }

  native_files <- list()
  checks <- list()

  # Vollständige Mosaike im Originalgitter

  for (product in names(rasters)) {

    message("Baue vollständiges Mosaik: ", product)

    x <- rasters[[product]]

    # Alle Parts auf dieselbe Gesamtausdehnung erweitern.
    # Neue Randzellen sind NA; vorhandene Werte bleiben erhalten.
    expanded <- lapply(x, function(r) {
      terra::extend(
        r, full_extent, snap = "near", fill = NA
      )
    })

    stopifnot(
      compareGeom(expanded[[1]], expanded[[2]]),
      compareGeom(expanded[[1]], expanded[[3]])
    )

    # Fehlende Werte mit den anderen Parts füllen.
    # Echte Nullwerte bleiben gültig.
    merged <- terra::cover(
      expanded[[1]], expanded[[2]]
    )

    merged <- terra::cover(
      merged, expanded[[3]]
    )

    names(merged) <- bands[[product]]

    output_native <- file.path(
      native_dir,
      paste0(product, "_2025_mosaik_originalgrid.tif")
    )

    native <- writeRaster(
      merged,
      output_native,
      overwrite = TRUE,
      wopt = wopt
    )

    stopifnot(
      compareGeom(native, expanded[[1]])
    )

    # Jeden Part und jedes Band nach dem Schreiben prüfen
    for (i in 1:3) {

      piece <- crop(
        native, ext(x[[i]]), snap = "near"
      )

      stopifnot(
        compareGeom(piece, x[[i]])
      )

      source_valid <- !is.na(x[[i]])
      joint_valid <- source_valid & !is.na(piece)

      checks[[length(checks) + 1L]] <- data.frame(
        product = product,
        part = i,
        band = seq_along(bands[[product]]),
        band_name = bands[[product]],

        input_valid_cells = sum_cells(source_valid),

        lost_cells = sum_cells(
          source_valid & is.na(piece)
        ),

        changed_cells = sum_cells(
          ifel(
            joint_valid,
            abs(piece - x[[i]]) > tolerance,
            0
          )
        )
      )
    }

    # Das Mosaik darf nur dort Werte haben,
    # wo mindestens ein Eingangsraster Werte besitzt.
    expected_valid <- !is.na(expanded[[1]]) |
      !is.na(expanded[[2]]) |
      !is.na(expanded[[3]])

    mask_errors <- sum_cells(
      !is.na(native) != expected_valid
    )

    if (any(mask_errors > 0)) {
      stop("Gültigkeitsmaske stimmt nicht: ", product)
    }

    qa <- do.call(rbind, checks)

    write.csv(
      qa,
      file.path(
        export_dir, "Kontrolle_Vollstaendigkeit.csv"
      ),
      row.names = FALSE
    )

    if (any(qa$lost_cells > 0 | qa$changed_cells > 0)) {
      stop(
        "Pixel fehlen oder weichen ab. ",
        "Siehe Kontrolle_Vollstaendigkeit.csv."
      )
    }

    native_files[[product]] <- output_native
  }

  message("Pixelkontrolle je Part, jeweils Band 1:")

  print(
    qa[qa$band == 1, ],
    row.names = FALSE
  )

  #  Gemeinsames Zielgitter in EPSG:32634

  target_crs <- "EPSG:32634"
  target_resolution_m <- 2000

  prototype <- project(
    rast(native_files[[1]])[[1]],
    target_crs,
    method = "near",
    res = target_resolution_m,
    origin = c(0, 0)
  )

  target_grid <- rast(prototype)

  result <- list()
  manifest <- list()

  for (product in names(native_files)) {

    message("Projiziere nach EPSG:32634: ", product)

    native <- rast(native_files[[product]])

    output <- file.path(
      export_dir,
      paste0(product, "_2025_mosaik_EPSG32634.tif")
    )

    # Nächster Nachbar vermeidet interpolierte Tageszahlen.
    projected <- project(
      native, target_grid, method = "near"
    )

    names(projected) <- bands[[product]]

    projected <- writeRaster(
      projected,
      output,
      overwrite = TRUE,
      wopt = wopt
    )

    check <- rast(output)

    stopifnot(
      nlyr(check) == length(bands[[product]]),
      identical(names(check), bands[[product]]),
      compareGeom(
        target_grid, check, lyrs = FALSE
      )
    )

    result[[product]] <- output

    manifest[[product]] <- data.frame(
      product = product,
      band = seq_along(bands[[product]]),
      band_name = bands[[product]],
      output_file = output,
      originalgrid_file = native_files[[product]],
      crs = target_crs,
      resolution_m = target_resolution_m,
      input_part1 = files[[product]][1],
      input_part2 = files[[product]][2],
      input_part3 = files[[product]][3]
    )
  }

  write.csv(
    do.call(rbind, manifest),
    file.path(
      export_dir, "Bandzuordnung_und_Quelldateien.csv"
    ),
    row.names = FALSE
  )

  message(
    "Fertig! Neue Dateien: ",
    normalizePath(export_dir, winslash = "/")
  )

  invisible(result)

} # Ende der Funktion

# Gesamte Funktion ausführen
mosaik_dateien <- merge_baltic_2025()

# Neue Oberflächenkarte direkt in R kontrollieren
plot(
  rast(
    mosaik_dateien$Ostsee_MHW_Oberflaeche_Boden
  )[[1]],
  main = "Oberflächen-MHW 2025: alle drei Parts"
)
```

</details>

# Map and quantify compound stress

Compound stress means that a seafloor heatwave and hypoxia occur in the same cell on the same day. A day without a concurrent surface MHW can only be classified when the surface observation is valid.

## Export map layers and define the comparison area

The workflow extracts map bands for ArcGIS Pro and restricts annual comparisons to cells with 365 jointly valid days. This improves comparability but excludes areas with incomplete coverage. A 30-day continuous episode is a stricter condition than 30 scattered days.

<details>
<summary>Show R code</summary>

```r
# Ostsee 2025: Kartenbänder + erste Flächenstatistik
# Eingabe: korrigierte Mosaike, alle im selben Ordner/Gitter

if (!requireNamespace("terra", quietly = TRUE)) {
  install.packages("terra")
}
library(terra)

# Eine aktuelle Mosaik-TIFF auswählen.
input_dir <- dirname(file.choose())

out_dir <- file.path(input_dir, "Karten_und_Statistik_2025")
map_dir <- file.path(out_dir, "Kartenbaender")
dir.create(map_dir, recursive = TRUE, showWarnings = FALSE)

#  Mosaike laden 
read_stack <- function(prefix, expected_bands) {

  paths <- list.files(
    input_dir,
    pattern = paste0("^", prefix, "_2025_mosaik.*\\.tif$"),
    full.names = TRUE,
    ignore.case = TRUE
  )

  if (length(paths) != 1L) {
    stop(
      "Erwartet genau eine Mosaik-Datei für ", prefix,
      "; gefunden: ", length(paths),
      ". Bitte den Ordner mit den aktuellen Mosaiken auswählen."
    )
  }

  x <- rast(paths)

  if (nlyr(x) != expected_bands) {
    stop("Unerwartete Bandanzahl in: ", basename(paths))
  }

  # Null bleibt gültig; -9999 wird zu NoData.
  ifel(x == -9999, NA, x)
}

bottom <- read_stack("Ostsee_Boden_MHW_Hypoxie", 9)
surface <- read_stack("Ostsee_MHW_Oberflaeche_Boden", 13)
persist <- read_stack("Ostsee_Doppelstress_Persistenz", 6)
intensity <- read_stack("Ostsee_Boden_MHW_Intensitaet", 4)

for (x in list(surface, persist, intensity)) {
  if (!compareGeom(bottom, x, lyrs = FALSE,
                   stopOnError = FALSE)) {
    stop("Die Mosaike liegen nicht auf demselben Rastergitter.")
  }
}

# Einzelbänder für ArcGIS
layers <- list(
  Oberflaechen_MHW_Tage = surface[[1]],
  Boden_MHW_Tage = bottom[[1]],
  Hypoxie_Tage = bottom[[4]],
  Doppelstress_Tage = bottom[[5]],
  Doppelstress_laengste_Phase = persist[[1]],
  Boden_MHW_ohne_Oberflaechen_MHW_Tage = surface[[5]],
  Doppelstress_ohne_Oberflaechen_MHW_Prozent = persist[[5]],
  Boden_MHW_mittlere_Intensitaet_C = intensity[[1]]
)

for (label in names(layers)) {
  x <- layers[[label]]
  names(x) <- label

  writeRaster(
    x,
    file.path(map_dir, paste0(label, "_2025.tif")),
    overwrite = TRUE,
    datatype = "FLT4S",
    NAflag = -9999,
    gdal = c("COMPRESS=DEFLATE", "PREDICTOR=3")
  )
}

#  Einheitliches Gebiet für den Vergleich 
# Nur Zellen mit 365 gemeinsam gültigen Tagen:
# Boden-Temperatur, Oberflächen-Temperatur und Sauerstoff.
# Damit vergleichen wir alle Kennzahlen auf derselben Fläche.

common <- bottom[[9]] == 365 &
          surface[[13]] == 365 &
          persist[[6]] == 365

area <- cellSize(
  bottom[[1]], unit = "km", transform = TRUE, rcx = 1000
)

weights <- ifel(common, area, NA)

total <- function(x) {
  as.numeric(global(x, "sum", na.rm = TRUE)[1, 1])
}

analysis_area <- total(weights)

if (!is.finite(analysis_area) || analysis_area <= 0) {
  stop(
    "Keine Fläche mit 365 gemeinsam gültigen Tagen. ",
    "Aktuelle Imports und Gültigkeitsbänder prüfen."
  )
}

available_area <- total(
  ifel(bottom[[9]] > 0, area, NA)
)

coverage <- data.frame(
  Bodenanalysegebiet_km2 = available_area,
  Vollstaendig_vergleichbares_Gebiet_km2 = analysis_area,
  Vergleichbare_Flaeche_Prozent =
    100 * analysis_area / available_area
)

print(coverage, row.names = FALSE)

write.csv(
  coverage,
  file.path(out_dir, "Datenabdeckung_2025.csv"),
  row.names = FALSE
)

# Erste Kennzahlen
summarise_layer <- function(x, label) {

  x <- mask(x, weights)

  valid_area <- total(ifel(!is.na(x), weights, NA))
  affected_area <- total(ifel(x > 0, weights, NA))

  data.frame(
    Kennzahl = label,
    Auswertungsflaeche_km2 = valid_area,
    Mittel_Tage_flaechengewichtet =
      total(x * weights) / valid_area,
    Maximum_Tage =
      as.numeric(global(x, "max", na.rm = TRUE)[1, 1]),
    Mindestens_einmal_betroffen_km2 = affected_area,
    Mindestens_einmal_betroffen_Prozent =
      100 * affected_area / valid_area
  )
}

stats <- do.call(rbind, list(
  summarise_layer(surface[[1]], "Oberflächen-MHW"),
  summarise_layer(bottom[[1]], "Boden-MHW"),
  summarise_layer(bottom[[4]], "Hypoxie"),
  summarise_layer(bottom[[5]], "Doppelstress insgesamt"),
  summarise_layer(persist[[1]], "Längste Doppelstressphase")
))

print(stats, row.names = FALSE)

write.csv(
  stats,
  file.path(out_dir, "Flaechenstatistik_2025.csv"),
  row.names = FALSE
)

# Fläche mit mindestens 30 UNUNTERBROCHENEN Doppelstress-Tagen.
long_run <- mask(persist[[1]], weights)

persistent_area <- total(
  ifel(long_run >= 30, weights, NA)
)

persistence_stats <- data.frame(
  Schwelle_ununterbrochene_Tage = 30,
  Betroffene_Flaeche_km2 = persistent_area,
  Anteil_am_Vergleichsgebiet_Prozent =
    100 * persistent_area / analysis_area
)

print(persistence_stats, row.names = FALSE)

write.csv(
  persistence_stats,
  file.path(out_dir, "Doppelstress_mindestens_30_Tage.csv"),
  row.names = FALSE
)

message(
  "Fertig! Ausgabe: ",
  normalizePath(out_dir, winslash = "/")
)

```

</details>

## Inspect northern coverage

A test polygon isolates the northern Baltic. Use this check to distinguish cells with missing observations from valid cells where no surface heatwave occurred.

<details>
<summary>Show R code</summary>

```r
# Welcher Ordner wurde tatsächlich ausgewertet?
print(input_dir)

# Prüffläche ausschließlich im nördlichen Part.
north <- vect(
  paste0(
    "POLYGON ((17 61.3, 25.5 61.3, ",
    "25.5 65.7, 17 65.7, 17 61.3))"
  ),
  crs = "EPSG:4326"
)

north <- project(north, crs(surface))

checks <- c(
  surface[[10]],  # gültige Oberflächentage
  surface[[13]],  # gemeinsam gültige Tage
  persist[[6]]    # gemeinsam gültige Tage im Persistenzexport
)

names(checks) <- c(
  "Oberflaeche_gueltig",
  "Oberflaechenvergleich_gueltig",
  "Persistenzvergleich_gueltig"
)

north_checks <- mask(crop(checks, north), north)

# Anzahl nördlicher Rasterzellen mit mindestens einem gültigen Tag.
print(global(north_checks > 0, "sum", na.rm = TRUE))
```

</details>

## Compare surface and bottom events

Run this block after the annual statistics. Multiplying affected days by cell area gives km²·days, so repeated exposure counts repeatedly. The separate annual footprint counts each affected cell only once.

<details>
<summary>Show R code</summary>

```r

# Wie viel Bodenbelastung tritt ohne Oberflächen-MHW auf?
# Voraussetzung: vorherigen Statistikabschnitt ausgeführt


# Nur das bereits geprüfte gemeinsame Analysegebiet verwenden.
on_domain <- function(x) {
  mask(x, weights)
}

# Flächengewichtete Ereignistage: Einheit km² × Tage.
area_days <- function(x) {
  total(on_domain(x) * weights)
}

safe_percent <- function(numerator, denominator) {
  if (!is.finite(denominator) || denominator <= 0) {
    return(NA_real_)
  }
  100 * numerator / denominator
}

#  Doppelstress
# Persistenzband 3: Doppelstress-Tage mit gültigem Vergleich.
# Persistenzband 4: davon Tage ohne Oberflächen-MHW.
compound_area_days <- area_days(persist[[3]])
hidden_compound_area_days <- area_days(persist[[4]])

#  Boden-MHW
# Oberflächenvergleich, Band 4: beide Ebenen gleichzeitig.
# Oberflächenvergleich, Band 5: ausschließlich Boden-MHW.
both_area_days <- area_days(surface[[4]])
bottom_only_area_days <- area_days(surface[[5]])

# Räumliche Jahresbilanz
# Fläche mit mindestens einem Doppelstress-Tag
# ohne gleichzeitige Oberflächen-MHW.
hidden_days <- on_domain(persist[[4]])

hidden_area <- total(
  ifel(hidden_days > 0, weights, NA)
)

# Grundlegende Konsistenzprüfung.
if (hidden_compound_area_days >
    compound_area_days + 1e-6) {
  stop("Teilmenge größer als Gesamtmenge: Bänder prüfen.")
}

hidden_stats <- data.frame(
  Kennzahl = c(
    "Doppelstress-Flaechentage ohne Oberflaechen-MHW",
    "Boden-MHW-Flaechentage ohne Oberflaechen-MHW",
    "Flaeche mit mindestens einem solchen Doppelstress-Tag"
  ),
  Anteil_Prozent = c(
    safe_percent(
      hidden_compound_area_days,
      compound_area_days
    ),
    safe_percent(
      bottom_only_area_days,
      both_area_days + bottom_only_area_days
    ),
    safe_percent(hidden_area, analysis_area)
  ),
  Flaeche_km2 = c(NA_real_, NA_real_, hidden_area)
)

print(hidden_stats, row.names = FALSE)

write.csv(
  hidden_stats,
  file.path(out_dir, "Verborgener_Doppelstress_2025.csv"),
  row.names = FALSE
)
```

</details>

## Compare water depths

The analysis groups valid cells by bathymetric depth and compares surface and seafloor heatwaves within each class. A second figure separates compound stress by whether a surface heatwave occurred on the same day.

<details>
<summary>Show R code</summary>

```r

# Ostsee 2025: Belastung nach Wassertiefe
# Voraussetzung: vorherige Statistikabschnitte ausgeführt


if (!requireNamespace("ggplot2", quietly = TRUE)) {
  install.packages("ggplot2")
}

library(terra)
library(ggplot2)

required <- c("bottom", "surface", "persist",
              "weights", "analysis_area", "out_dir")

if (!all(vapply(required, exists, logical(1)))) {
  stop("Bitte zuerst den bisherigen Statistikabschnitt ausführen.")
}

depth_out <- file.path(out_dir, "Tiefenklassen")
dir.create(depth_out, recursive = TRUE, showWarnings = FALSE)

#  1. Aktualisierte Bathymetrie auswählen
message("Bitte die aktualisierte Bathymetrie-Mosaik-TIFF auswählen.")
depth_file <- file.choose()

depth <- rast(depth_file)

if (nlyr(depth) != 1L) {
  stop("Erwartet wird ein Bathymetrieraster mit genau einem Band.")
}
if (!nzchar(crs(depth))) {
  stop("Das Koordinatensystem der Bathymetrie fehlt.")
}

depth <- ifel(depth == -9999, NA, depth)

# Unser bisheriger Bathymetrieexport enthält positive Tiefen in Metern.
depth <- ifel(depth > 0, depth, NA)

if (!compareGeom(depth, bottom[[1]], stopOnError = FALSE)) {
  message("Passe Bathymetrie an das Analyseraster an ...")
  depth <- project(depth, bottom[[1]], method = "near")
}

depth <- mask(depth, weights)

# 2. Datenabdeckung
sum_raster <- function(x) {
  as.numeric(global(x, "sum", na.rm = TRUE)[1, 1])
}

depth_weights <- mask(weights, depth)
known_area <- sum_raster(depth_weights)

if (!is.finite(known_area) || known_area <= 0) {
  stop("Keine gültigen positiven Tiefen im Analysegebiet.")
}

coverage <- data.frame(
  Vergleichsgebiet_km2 = analysis_area,
  Mit_gueltiger_Tiefe_km2 = known_area,
  Ohne_gueltige_Tiefe_km2 = analysis_area - known_area,
  Bathymetrieabdeckung_Prozent = 100 * known_area / analysis_area
)

print(coverage, row.names = FALSE)

write.csv(
  coverage,
  file.path(depth_out, "Bathymetrie_Datenabdeckung.csv"),
  row.names = FALSE
)

#  3. Tiefenklassen
# Grenzen: jeweils größer als Untergrenze,
# kleiner/gleich Obergrenze.
breaks <- c(0, 20, 50, 100, 200, Inf)
labels <- c("0-20 m", ">20-50 m", ">50-100 m",
            ">100-200 m", ">200 m")

metrics <- list(
  surface = surface[[1]],
  bottom = bottom[[1]],
  hypoxia = bottom[[4]],
  compound = persist[[3]],
  hidden = persist[[4]]
)

safe_pct <- function(a, b) {
  if (!is.finite(b) || b <= 0) return(NA_real_)
  100 * a / b
}

rows <- lapply(seq_along(labels), function(i) {

  in_class <- depth > breaks[i] & depth <= breaks[i + 1]
  class_weights <- ifel(in_class, depth_weights, NA)
  class_area <- sum_raster(class_weights)

  mean_days <- function(x) {
    if (class_area <= 0) return(NA_real_)
    sum_raster(mask(x, class_weights) * class_weights) / class_area
  }

  means <- vapply(metrics, mean_days, numeric(1))

  long_area <- sum_raster(
    ifel(
      mask(persist[[1]], class_weights) >= 30,
      class_weights,
      NA
    )
  )

  data.frame(
    Tiefenklasse = labels[i],
    Flaeche_km2 = class_area,
    Oberflaechen_MHW_Tage = unname(means["surface"]),
    Boden_MHW_Tage = unname(means["bottom"]),
    Hypoxie_Tage = unname(means["hypoxia"]),
    Doppelstress_Tage = unname(means["compound"]),
    Doppelstress_ohne_Surface_Tage = unname(means["hidden"]),
    Ohne_Surface_Anteil_Prozent =
      safe_pct(means["hidden"], means["compound"]),
    Mindestens_30_Tage_am_Stueck_Flaechenanteil_Prozent =
      safe_pct(long_area, class_area)
  )
})

depth_stats <- do.call(rbind, rows)
rownames(depth_stats) <- NULL

print(depth_stats, row.names = FALSE)

write.csv(
  depth_stats,
  file.path(depth_out, "Belastung_nach_Wassertiefe_2025.csv"),
  row.names = FALSE
)

# 4. Grafikdaten
# Klassen ohne vorhandene Tiefendaten nicht darstellen.
plot_stats <- depth_stats[depth_stats$Flaeche_km2 > 0, ]

plot_stats$Tiefenklasse <- factor(
  plot_stats$Tiefenklasse,
  levels = rev(labels)
)

temp_points <- rbind(
  data.frame(
    Tiefenklasse = plot_stats$Tiefenklasse,
    Tage = plot_stats$Oberflaechen_MHW_Tage,
    Ebene = "Oberfläche"
  ),
  data.frame(
    Tiefenklasse = plot_stats$Tiefenklasse,
    Tage = plot_stats$Boden_MHW_Tage,
    Ebene = "Boden"
  )
)

caption <- sprintf(
  paste0(
    "2025; flächengewichtete Mittelwerte einschließlich Nullwerten.\n",
    "Auswertung nur mit gültiger Tiefe: %.1f %% des Vergleichsgebiets."
  ),
  coverage$Bathymetrieabdeckung_Prozent
)

plot_theme <- theme_minimal(base_size = 12) +
  theme(
    text = element_text(colour = "#002060"),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    legend.position = "bottom",
    plot.title = element_text(face = "bold"),
    plot.caption = element_text(size = 9, hjust = 0)
  )

# 5. Oberfläche vs. Boden
p_temperature <- ggplot(plot_stats) +
  geom_segment(
    aes(
      x = Oberflaechen_MHW_Tage,
      xend = Boden_MHW_Tage,
      y = Tiefenklasse,
      yend = Tiefenklasse
    ),
    colour = "#C5CBD3",
    linewidth = 2
  ) +
  geom_point(
    data = temp_points,
    aes(x = Tage, y = Tiefenklasse, colour = Ebene),
    size = 4
  ) +
  scale_colour_manual(
    values = c("Oberfläche" = "#E69F00", "Boden" = "#D55E00")
  ) +
  scale_x_continuous(
    limits = c(0, 365),
    breaks = seq(0, 360, 60)
  ) +
  labs(
    title = "Hitzestress nach Wassertiefe",
    x = "Mittlere MHW-Ereignistage",
    y = "Wassertiefe",
    colour = NULL,
    caption = caption
  ) +
  plot_theme

print(p_temperature)

# 6. Doppelstress aufteilen
with_surface <- plot_stats$Doppelstress_Tage -
                plot_stats$Doppelstress_ohne_Surface_Tage

if (any(with_surface < -1e-6)) {
  stop("Doppelstress-Teilmenge größer als Gesamtmenge: Bänder prüfen.")
}

compound_plot <- rbind(
  data.frame(
    Tiefenklasse = plot_stats$Tiefenklasse,
    Tage = plot_stats$Doppelstress_ohne_Surface_Tage,
    Zustand = "Ohne Oberflächen-MHW"
  ),
  data.frame(
    Tiefenklasse = plot_stats$Tiefenklasse,
    Tage = pmax(with_surface, 0),
    Zustand = "Mit Oberflächen-MHW"
  )
)

p_compound <- ggplot(
  compound_plot,
  aes(x = Tage, y = Tiefenklasse, fill = Zustand)
) +
  geom_col(width = 0.65) +
  scale_fill_manual(
    values = c(
      "Ohne Oberflächen-MHW" = "#6F3C85",
      "Mit Oberflächen-MHW" = "#C8B6DB"
    )
  ) +
  scale_x_continuous(
    limits = c(0, 365),
    breaks = seq(0, 360, 60)
  ) +
  labs(
    title = "Doppelstress am Boden",
    subtitle = "Boden-MHW und Hypoxie am selben Tag",
    x = "Mittlere Doppelstress-Tage",
    y = "Wassertiefe",
    fill = NULL,
    caption = caption
  ) +
  plot_theme

print(p_compound)

# 7. Grafiken speichern
plots <- list(
  MHW_nach_Wassertiefe = p_temperature,
  Doppelstress_nach_Wassertiefe = p_compound
)

for (name in names(plots)) {

  ggsave(
    file.path(depth_out, paste0(name, "_2025.png")),
    plot = plots[[name]],
    width = 8.5, height = 4.8, units = "in",
    dpi = 300, bg = "white"
  )

  ggsave(
    file.path(depth_out, paste0(name, "_2025.pdf")),
    plot = plots[[name]],
    width = 8.5, height = 4.8, units = "in",
    bg = "white"
  )
}

message(
  "Fertig: ",
  normalizePath(depth_out, winslash = "/")
)
```

</details>

# Daily affected area

Annual maps cannot tell us which dates two regional exports counted twice. The daily series therefore requires a separate overlap correction.

## Reconstruct overlapping days

For the Part 1 and Part 2 overlap, the script reconstructs daily events from temperatures, oxygen and reference thresholds. It checks reconstructed counts against the annual GEE rasters before subtracting duplicate areas. Inspect the correction tables alongside the merged CSV.

<details>
<summary>Show R code</summary>

```r
# Ostsee 2025: drei Tagesflaechen-CSVs vereinigen, Ueberlappung abziehen.
# In RStudio diese gesamte Datei mit Source ausfuehren.
# Jahresrastern allein fehlen die Termine der Ereignisse. Deshalb werden
# ausschliesslich die gemeinsamen Part-1/Part-2-Zellen aus den vorhandenen
# Temperatur-/O2-Tagesrastern und den GEE-Referenzen rekonstruiert.
# Die 5-Tage-Erkennung und das Verbinden von 1-2 gueltigen Lueckentagen
# entsprechen Ostsee_GEE_2025_part2_korrigiert.txt (nicht neu definierte MHWs).
# Referenz: erste 366 Baender Mittelwert, naechste 366 Baender p90;
# Zuordnung von 2025 zum 366-Tage-Kalender wie im vorhandenen GEE-Code.
# Raeumliche Prioritaet: Part 1 vor Part 2 vor Part 3.
# Flaechen: terra::cellSize(unit='km'); keine pauschale Skalierung.
# Dokumentation: https://rspatial.github.io/terra/reference/cellSize.html
# https://rspatial.github.io/terra/reference/extract.html

bereinige_tagesflaechen <- function(
  base_dir = Sys.getenv("BALTIC_DATA", "data")
) {
  if (!requireNamespace('terra', quietly = TRUE)) {
    stop('Bitte zuerst install.packages("terra") ausfuehren.')
  }
  if (!dir.exists(base_dir)) {
    if (.Platform$OS.type == 'windows') {
      base_dir <- utils::choose.dir(caption = 'Bitte den data-Ordner des Ostsee-Projekts waehlen')
    } else {
      base_dir <- readline('Pfad zum data-Ordner: ')
    }
  }
  if (is.na(base_dir) || !dir.exists(base_dir)) stop('Kein gueltiger data-Ordner.')
  out_dir <- file.path(base_dir, 'processed_data', 'Ostsee_Tagesflaechen_2025_R')
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  input_paths <- character()
  input_log <- file.path(out_dir, 'Eingabedateien.csv')
  if (file.exists(input_log)) {
    previous <- tryCatch(read.csv(input_log, stringsAsFactors = FALSE),
                         error = function(e) NULL)
    if (!is.null(previous) && all(c('Eingang', 'Pfad') %in% names(previous))) {
      keep <- !is.na(previous$Pfad) & file.exists(previous$Pfad)
      input_paths <- setNames(previous$Pfad[keep], previous$Eingang[keep])
    }
  }
  all_files <- list.files(base_dir, recursive = TRUE, full.names = TRUE)
  # Ergebnisse dieses Zusatzes sind keine Eingangsdaten.
  all_files <- all_files[!startsWith(
    normalizePath(all_files, winslash = '/', mustWork = FALSE),
    paste0(normalizePath(out_dir, winslash = '/', mustWork = FALSE), '/')
  )]

  choose_input <- function(label, pattern, part = NULL) {
    if (label %in% names(input_paths) && file.exists(input_paths[[label]])) {
      message(label, ': ', input_paths[[label]])
      return(input_paths[[label]])
    }
    hits <- all_files[grepl(pattern, basename(all_files), ignore.case = TRUE)]
    if (!is.null(part)) {
      # Sowohl Ordnernamen (part2, bottomT_part2) als auch Dateisuffix pruefen.
      token <- paste0('(^|[/_])part', part, '([/_\\.]|$)')
      hits <- hits[grepl(token, gsub('\\\\', '/', hits), ignore.case = TRUE)]
    }
    if (length(hits) == 1L) {
      path <- hits[1]
      message(label, ': ', path)
    } else {
      message('\nBitte auswaehlen: ', label)
      if (length(hits) > 1L) message('Mehrere Kandidaten:\n', paste(hits, collapse = '\n'))
      path <- file.choose()
    }
    input_paths[label] <<- normalizePath(path, winslash = '/', mustWork = TRUE)
    # Auswahl sofort merken, auch falls eine spaetere Pruefung abbricht.
    write.csv(data.frame(Eingang = names(input_paths), Pfad = unname(input_paths)),
              input_log, row.names = FALSE)
    path
  }
  load_raster <- function(path, bands) {
    r <- terra::rast(path)
    if (terra::nlyr(r) != bands) {
      stop('Falsche Bandanzahl in ', basename(path), ': erwartet ', bands,
           ', gefunden ', terra::nlyr(r), '. Bitte das angegebene ORIGINAL-Raster waehlen.')
    }
    if (!nzchar(terra::crs(r))) stop('CRS fehlt: ', basename(path))
    r
  }

  dates <- seq(as.Date('2025-01-01'), as.Date('2025-12-31'), by = 'day')
  cols <- c('surface_mhw_km2', 'compound_km2', 'no_surface_compound_km2',
            'valid_surface_km2', 'valid_joint_km2', 'valid_all_km2')
  csvs <- lapply(1:3, function(i) {
    pattern <- paste0('^Ostsee_Doppelstress_Tagesflaechen_2025_part', i,
                      if (i == 2L) '_fix' else '', '\\.csv$')
    path <- choose_input(paste('Tagesflaechen-CSV Part', i), pattern)
    d <- read.csv(path, na.strings = c('', 'NA', 'null'), check.names = FALSE)
    if (!all(c('date', cols) %in% names(d))) stop('Falsche Tagesflaechen-CSV: ', path)
    d$date <- as.Date(d$date, format = '%Y-%m-%d')
    d <- d[order(d$date), c('date', cols)]
    if (nrow(d) != 365L || anyNA(d$date) || anyDuplicated(d$date) ||
        !identical(as.character(d$date), as.character(dates))) {
      stop('Die CSV muss genau alle 365 Tage von 2025 enthalten: ', path)
    }
    if (!all(vapply(d[cols], is.numeric, logical(1))) ||
        any(!is.finite(as.matrix(d[cols]))) || any(as.matrix(d[cols]) < 0)) {
      stop('Nichtnumerische, fehlende oder negative Flaechen: ', path)
    }
    d
  })

  control_path <- choose_input('Kontrolle_Ueberschneidungen.csv', '^Kontrolle_Ueberschneidungen\\.csv$')
  control <- read.csv(control_path, stringsAsFactors = FALSE)
  req <- c('product', 'part_a', 'part_b', 'band_name', 'shared_valid_cells', 'conflicting_cells')
  if (!all(req %in% names(control))) stop('Falsche Ueberschneidungs-Kontrolltabelle.')
  joint <- control[control$product == 'Ostsee_Boden_MHW_Hypoxie' &
                     control$band_name == 'valid_joint_days', ]
  if (nrow(joint) != 3L || anyNA(joint$shared_valid_cells) ||
      any(control$conflicting_cells > 0, na.rm = TRUE)) {
    stop('Die Kontrolltabelle ist unvollstaendig oder enthaelt Wertkonflikte.')
  }
  p12 <- joint[joint$part_a == 1 & joint$part_b == 2, ]
  if (nrow(p12) != 1L || any(joint$shared_valid_cells[joint$part_b == 3] > 0)) {
    stop('Dieses Skript behandelt ausschliesslich Part-1/Part-2-Ueberlappung.')
  }

  a1 <- load_raster(choose_input('Original: Boden-MHW/Hypoxie Part 1 (9 Baender)',
         '^Ostsee_Boden_MHW_Hypoxie_2025_part1(_fix)?\\.tif$'), 9L)
  a2 <- load_raster(choose_input('Original: Boden-MHW/Hypoxie Part 2 (9 Baender)',
         '^Ostsee_Boden_MHW_Hypoxie_2025_part2(_fix)?\\.tif$'), 9L)
  # Dasselbe Referenzgitter und dieselbe Toleranz wie beim Rastermosaik:
  # Part 1 ist die Vorlage. Alle VIER Rasterraender muessen innerhalb
  # von 0.001 Zellen liegen. Das erfasst auch aufsummierte Aufloesungsdrifts.
  # Nur die Georeferenzierung in Arbeitsspeicher wird berichtigt; Zellwerte,
  # Zeilen, Spalten und Originaldateien bleiben unveraendert.
  grid_template <- a1[[1]]
  grid_report <- NULL
  align_grid <- function(r, template = grid_template, tolerance_cells = 0.001) {
    step <- terra::res(template)
    left <- terra::xmin(template) +
      round((terra::xmin(r) - terra::xmin(template)) / step[1]) * step[1]
    bottom <- terra::ymin(template) +
      round((terra::ymin(r) - terra::ymin(template)) / step[2]) * step[2]
    target <- c(left, left + ncol(r) * step[1],
                bottom, bottom + nrow(r) * step[2])
    original <- c(terra::xmin(r), terra::xmax(r), terra::ymin(r), terra::ymax(r))
    drift <- max(abs(original - target) / c(step[1], step[1], step[2], step[2]))
    crs_ok <- isTRUE(terra::same.crs(r, template))
    allowed <- crs_ok && is.finite(drift) && drift <= tolerance_cells
    source <- paste(basename(terra::sources(r)), collapse = '; ')
    grid_report <<- rbind(grid_report, data.frame(
      Datei = source, CRS_passend = crs_ok,
      Aufloesung_x = terra::res(r)[1], Aufloesung_y = terra::res(r)[2],
      Maximale_Randabweichung_Zellen = drift,
      Zulaessig = allowed, stringsAsFactors = FALSE))
    report_path <- file.path(out_dir, 'Kontrolle_Rastergitter.csv')
    write.csv(grid_report, report_path, row.names = FALSE)
    if (!allowed) {
      stop('Raster passt nicht zum Part-1-Originalgitter: ', source,
           '. Maximale Randabweichung: ', signif(drift, 6),
           ' Zellen (erlaubt: ', tolerance_cells, '); CRS passend: ', crs_ok,
           '. Einzelheiten: ', report_path)
    }
    terra::ext(r) <- terra::ext(target)
    r
  }
  a2 <- align_grid(a2)
  cells2 <- which(as.numeric(terra::values(a2[[9]], mat = FALSE)) > 0)
  coords2 <- terra::xyFromCell(a2, cells2)
  p1_joint <- as.numeric(terra::extract(a1[[9]], coords2)[, 1])
  overlap_cells <- cells2[!is.na(p1_joint) & p1_joint > 0]
  if (length(overlap_cells) != p12$shared_valid_cells) {
    stop('Gefundene gemeinsame Zellen: ', length(overlap_cells),
         '; Kontrolltabelle: ', p12$shared_valid_cells,
         '. Bitte dieselben Originaldateien wie beim Mosaik waehlen.')
  }
  message('\nGemeinsame Zellen: ', length(overlap_cells))
  correction <- data.frame(date = dates)
  for (name in cols) correction[[name]] <- rep(0, 365)

  if (length(overlap_cells) > 0L) {
    xy <- terra::xyFromCell(a2, overlap_cells)
    get_values <- function(r, expected_cols = terra::nlyr(r)) {
      r <- align_grid(r)
      z <- as.matrix(terra::extract(r, xy))
      if (nrow(z) != nrow(xy) || ncol(z) != expected_cols) stop('Unerwartete Extraktionsdimension.')
      z[z == -9999] <- NA_real_
      z
    }
    read_source <- function(label, pattern, n) {
      path <- choose_input(label, pattern, part = 2L)
      get_values(load_raster(path, n))
    }
    message('Lese nur die gemeinsamen Zellen aus den Part-2-Tagesrastern.')
    bt <- read_source('Part 2: Bodentemperatur 2025, Celsius, 365 Baender',
                      '^Ostsee_bottomT_C_2025(_part2)?\\.tif$', 365L)
    st <- read_source('Part 2: Oberflaechentemperatur 2025, Celsius, 365 Baender',
                      '^Ostsee_surfaceT_C_2025(_part2)?\\.tif$', 365L)
    o2 <- read_source('Part 2: Bodensauerstoff 2025, mg/L, 365 Baender',
                      '^Ostsee_o2b_mgL_2025(_part2)?\\.tif$', 365L)
    br <- read_source('Part 2: Bodenreferenz 1993-2022, 732 Baender',
                      '^Ostsee_bottomT_Referenz_1993_2022(_part2)?\\.tif$', 732L)
    sr <- read_source('Part 2: Oberflaechenreferenz 1993-2022, 732 Baender',
                      '^Ostsee_surfaceT_Referenz_1993_2022(_part2)?\\.tif$', 732L)
    doy366 <- as.integer(as.Date(paste0('2000-', format(dates, '%m-%d'))) -
                          as.Date('2000-01-01')) + 1L
    bp90 <- br[, 366L + doy366, drop = FALSE]
    sp90 <- sr[, 366L + doy366, drop = FALSE]
    valid_b <- is.finite(bt) & is.finite(bp90)
    valid_s <- is.finite(st) & is.finite(sp90)
    valid_o <- is.finite(o2)
    # Die vorhandene GEE-Auswertung verwendet die Eingabewerte und ihre
    # NoData-Masken direkt, ohne zusaetzliche Min-/Max-Grenzen. Dasselbe gilt
    # hier: keine geratenen Einheitenumrechnungen und keine neue Datenmaske.
    # Wertebereiche dokumentieren; der verbindliche Abgleich gegen die
    # Jahresraster weiter unten prueft alle rekonstruierten Ueberlappungszellen.
    value_range <- function(label, x, valid) {
      z <- x[valid]
      data.frame(Daten = label, Gueltige_Werte = length(z),
                 Minimum = if (length(z)) min(z) else NA_real_,
                 Maximum = if (length(z)) max(z) else NA_real_)
    }
    write.csv(rbind(value_range('Bodentemperatur_Eingabe', bt, valid_b),
                    value_range('Oberflaechentemperatur_Eingabe', st, valid_s),
                    value_range('Bodensauerstoff_Eingabe', o2, valid_o)),
              file.path(out_dir, 'Kontrolle_Eingabewerte.csv'), row.names = FALSE)

    shift <- function(x, offset) {
      out <- matrix(FALSE, nrow(x), ncol(x))
      target <- seq_len(ncol(x))
      source <- target + offset
      keep <- source >= 1L & source <= ncol(x)
      out[, target[keep]] <- x[, source[keep], drop = FALSE]
      out
    }
    detect_mhw <- function(warm, valid) {
      warm[!valid] <- FALSE
      starts5 <- warm
      for (k in 1:4) starts5 <- starts5 & shift(warm, k)
      core5 <- starts5
      for (lag in 1:4) core5 <- core5 | shift(starts5, -lag)
      gap1 <- !core5 & shift(core5, -1) & shift(core5, 1) & valid
      gap2first <- !core5 & shift(!core5, 1) & shift(core5, -1) &
        shift(core5, 2) & valid & shift(valid, 1)
      core5 | gap1 | gap2first | shift(gap2first, -1)
    }
    bottom_mhw <- detect_mhw(bt > bp90, valid_b)
    surface_mhw <- detect_mhw(st > sp90, valid_s)
    hypoxic <- o2 < 2
    hypoxic[!valid_o] <- FALSE
    valid_joint <- valid_b & valid_o
    valid_all <- valid_joint & valid_s
    compound <- bottom_mhw & hypoxic & valid_joint
    no_surface <- compound & valid_all & !surface_mhw

    # Alle rekonstruierten gemeinsamen Zellen gegen die GEE-Jahresraster
    # pruefen. Bei Fehlern entstehen keine vermeintlich korrigierten Summen.
    original_bottom <- get_values(a2)
    annual_surface <- load_raster(choose_input('Original: Oberflaeche/Boden Part 2 (13 Baender)',
      '^Ostsee_MHW_Oberflaeche_Boden_2025_part2(_fix)?\\.tif$'), 13L)
    annual_story <- load_raster(choose_input('Original: Persistenz Part 2 (6 Baender)',
      '^Ostsee_Doppelstress_Persistenz_2025_part2(_fix)?\\.tif$'), 6L)
    original_surface <- get_values(annual_surface)
    original_story <- get_values(annual_story)
    checks <- list(
      bottom_mhw_days = list(rowSums(bottom_mhw), original_bottom[, 1]),
      hypoxic_days = list(rowSums(hypoxic), original_bottom[, 4]),
      compound_days = list(rowSums(compound), original_bottom[, 5]),
      valid_temp_days = list(rowSums(valid_b), original_bottom[, 7]),
      valid_o2_days = list(rowSums(valid_o), original_bottom[, 8]),
      valid_joint_days = list(rowSums(valid_joint), original_bottom[, 9]),
      surface_mhw_days = list(rowSums(surface_mhw), original_surface[, 1]),
      valid_surface_days = list(rowSums(valid_s), original_surface[, 10]),
      valid_all_days = list(rowSums(valid_all), original_surface[, 13]),
      no_surface_compound_days = list(rowSums(no_surface), original_story[, 4])
    )
    check_report <- do.call(rbind, lapply(names(checks), function(name) {
      x <- checks[[name]]
      delta <- abs(x[[1]] - x[[2]])
      data.frame(Kennzahl = name, Zellen = length(delta),
                 Abweichende_Zellen = sum(!is.finite(delta) | delta > 1e-4),
                 Maximale_Abweichung_Tage = if (any(is.finite(delta))) max(delta, na.rm = TRUE) else NA_real_)
    }))
    write.csv(check_report, file.path(out_dir, 'Kontrolle_Rekonstruktion.csv'), row.names = FALSE)
    print(check_report, row.names = FALSE)
    if (any(check_report$Abweichende_Zellen > 0L)) {
      stop('Rekonstruktion stimmt nicht mit den GEE-Jahresrastern ueberein. ',
           'Bitte Kontrolle_Rekonstruktion.csv schicken. Noch keine Summen korrigiert.')
    }

    pixel_areas <- terra::cellSize(a2[[9]], unit = 'km', transform = TRUE,
                                  rcx = max(nrow(a2), ncol(a2)))
    weights <- as.numeric(terra::extract(pixel_areas, xy)[, 1])
    if (any(!is.finite(weights) | weights <= 0)) stop('Ungueltige Zellflaechen.')
    flags <- list(surface_mhw & valid_s, compound, no_surface,
                  valid_s, valid_joint, valid_all)
    for (i in seq_along(cols)) {
      correction[[cols[i]]] <- as.numeric(crossprod(weights, flags[[i]] * 1))
    }
    message('R-Zellflaeche der Ueberlappung: ', round(sum(weights), 3), ' km2')
  }

  merged <- csvs[[1]]
  for (name in cols) {
    corrected_part2 <- csvs[[2]][[name]] - correction[[name]]
    if (any(corrected_part2 < -1e-6)) {
      stop('Korrektur waere groesser als die Part-2-Flaeche: ', name,
           '. CSV, Rastergitter und Quelle pruefen.')
    }
    merged[[name]] <- csvs[[1]][[name]] + pmax(0, corrected_part2) + csvs[[3]][[name]]
  }
  if (any(merged$no_surface_compound_km2 > merged$compound_km2 + 1e-6) ||
      any(merged$compound_km2 > merged$valid_joint_km2 + 1e-6) ||
      any(merged$surface_mhw_km2 > merged$valid_surface_km2 + 1e-6)) {
    stop('Korrigierte Flaechen verletzen ihre Teilmengenbeziehungen.')
  }
  write.csv(correction, file.path(out_dir, 'Abgezogene_Ueberlappung_2025.csv'), row.names = FALSE)
  merged_path <- file.path(out_dir, 'Ostsee_Doppelstress_Tagesflaechen_2025_mosaik_R.csv')
  write.csv(merged, merged_path, row.names = FALSE)
  write.csv(data.frame(Eingang = names(input_paths), Pfad = unname(input_paths)),
            file.path(out_dir, 'Eingabedateien.csv'), row.names = FALSE)
  expected_area <- 375732.354431393 # letzter gepruefter Mosaikstand vom 10.10.2026
  summary <- data.frame(
    Kennzahl = c('Gemeinsame_Zellen_1_2', 'Unbereinigte_Flaeche_km2',
                 'Abgezogene_Flaeche_km2_Min', 'Abgezogene_Flaeche_km2_Max',
                 'Bereinigte_Flaeche_km2_Min', 'Bereinigte_Flaeche_km2_Max',
                 'Referenz_Mosaikflaeche_km2', 'Restabweichung_km2_Min', 'Restabweichung_km2_Max'),
    Wert = c(length(overlap_cells), sum(vapply(csvs, function(d) d$valid_all_km2[1], numeric(1))),
             min(correction$valid_all_km2), max(correction$valid_all_km2),
             min(merged$valid_all_km2), max(merged$valid_all_km2), expected_area,
             min(merged$valid_all_km2 - expected_area), max(merged$valid_all_km2 - expected_area))
  )
  write.csv(summary, file.path(out_dir, 'Kontrolle_Flaechensumme.csv'), row.names = FALSE)
  print(summary, row.names = FALSE)
  message('\nGespeichert: ', merged_path)
  message('Bitte die Mosaik-CSV und Kontrolle_Flaechensumme.csv zur abschliessenden Pruefung schicken.')
  message('Die zeitliche Doppelzaehlung ist zellweise korrigiert. Restabweichungen koennen ',
          'aus unterschiedlichen Flaechenberechnungen oder Randgewichtungen stammen; ',
          'sie wurden nicht durch einen Korrekturfaktor versteckt.')
  invisible(merged)
}

bereinige_tagesflaechen()

```

</details>

## Plot the annual cycle

The corrected daily areas show when surface heatwaves and seafloor compound stress expanded or receded. The area without a simultaneous surface heatwave is a subset of compound stress. The plot leaves gaps where observations are missing.

<details>
<summary>Show R code</summary>

```r
# Kapitel 5: Jahresverlauf fuer die dunkelblaue Ostsee-Karte.
# Eingang: fertig bereinigte Tagesflaechen-Mosaik-CSV (alle drei Parts).
# In RStudio mit Source ausfuehren oder diesen Inhalt in Kapitel 5 einsetzen.
# Ausgabe: PNG (600 dpi), PDF und SVG, jeweils mit Kartenhintergrund.
# Fuer einen transparenten Export: transparent_background <- TRUE setzen.
# Die Flaechen und die Definition der Kennzahl bleiben unveraendert.
# Dokumentation: https://ggplot2.tidyverse.org/reference/theme.html
# https://ggplot2.tidyverse.org/reference/ggsave.html

transparent_background <- FALSE
plot_width_cm <- 28
plot_height_cm <- 11
font_family <- "sans"

for (pkg in c("ggplot2", "patchwork", "svglite")) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}
library(ggplot2)
library(patchwork)

input_file <- paste0(
  Sys.getenv("BALTIC_DATA", "data"), "/",
  "processed_data/Ostsee_Tagesflaechen_2025_R/",
  "Ostsee_Doppelstress_Tagesflaechen_2025_mosaik_R.csv"
)
if (!file.exists(input_file)) {
  message("Bitte die bereinigte Tagesflaechen-Mosaik-CSV auswaehlen.")
  input_file <- file.choose()
}
d <- read.csv(input_file, na.strings = c("", "NA", "null"))
required <- c("date", "surface_mhw_km2", "compound_km2",
              "no_surface_compound_km2", "valid_surface_km2",
              "valid_joint_km2", "valid_all_km2")
if (!all(required %in% names(d))) stop("Bitte die bereinigte Tagesflaechen-Mosaik-CSV auswaehlen.")
d$date <- as.Date(d$date)
if (anyNA(d$date) || anyDuplicated(d$date)) stop("Datumswerte fehlen oder sind doppelt.")
d <- d[order(d$date), ]
years <- unique(format(d$date, "%Y"))
if (length(years) != 1L) stop("Die CSV muss genau ein Jahr enthalten.")
year <- as.integer(years)
start <- as.Date(sprintf("%d-01-01", year))
finish <- as.Date(sprintf("%d-01-01", year + 1L))
expected <- seq(start, finish - 1, by = "day")
if (length(d$date) != length(expected) || !all(d$date == expected)) {
  stop("Die CSV benötigt eine Zeile für jeden Kalendertag; Messlücken bleiben NA.")
}

# Farben aus der Kartenansicht: Navy, Orange, Magenta und Violett.
navy <- "#0C1C32"
light <- "#F3F5FB"
muted <- "#91A6C3"
grid_colour <- "#273B57"
orange <- "#FF8B00"
magenta <- "#C83795"
violet <- "#8055AE"
background <- if (transparent_background) "transparent" else navy

# Fehlende Beobachtungen bleiben Lücken, auch wenn sie als 0 exportiert wurden.
d$surface_mhw_km2[d$valid_surface_km2 <= 0 | is.na(d$valid_surface_km2)] <- NA
d$compound_km2[d$valid_joint_km2 <= 0 | is.na(d$valid_joint_km2)] <- NA
d$no_surface_compound_km2[d$valid_all_km2 <= 0 | is.na(d$valid_all_km2)] <- NA
ok <- is.finite(d$compound_km2) & is.finite(d$no_surface_compound_km2)
if (any(d$no_surface_compound_km2[ok] > d$compound_km2[ok] + 0.001)) {
  stop("Die Teilmenge ohne Oberflächen-MHW ist größer als der Doppelstress.")
}
same_coverage <- all(abs(d$valid_joint_km2[ok] - d$valid_all_km2[ok]) < 0.001)
if (!same_coverage) stop("Für die Prozentzahl sind identische gültige Flächen nötig.")
denominator <- sum(d$compound_km2[ok])
share <- if (denominator > 0) 100 * sum(d$no_surface_compound_km2[ok]) / denominator else NA_real_

# Tausend km² für kürzere Achsenbeschriftungen
d$surface <- d$surface_mhw_km2 / 1000
d$compound <- d$compound_km2 / 1000
d$hidden <- d$no_surface_compound_km2 / 1000

# Getrennte Gruppen verhindern Linien und Flächen über Datenlücken hinweg.
d$surface_group <- cumsum(!is.finite(d$surface))
d$bottom_group <- cumsum(!is.finite(d$compound) | !is.finite(d$hidden))
surface_data <- d[is.finite(d$surface), ]
bottom_data <- d[is.finite(d$compound) & is.finite(d$hidden), ]
missing <- d$date[!is.finite(d$compound) | !is.finite(d$hidden)]
if (nrow(surface_data) == 0 || nrow(bottom_data) == 0) stop("Keine gültigen Tagesflächen.")

months <- seq(start, by = "month", length.out = 12)
month_labels <- c("Jan", "Feb", "Mär", "Apr", "Mai", "Jun",
                  "Jul", "Aug", "Sep", "Okt", "Nov", "Dez")
x_scale <- function() scale_x_date(
  limits = c(start, finish), breaks = months, labels = month_labels,
  expand = expansion(mult = 0)
)
base_theme <- theme_minimal(base_size = 9, base_family = font_family) + theme(
  text = element_text(colour = light),
  plot.background = element_rect(fill = background, colour = NA),
  panel.background = element_rect(fill = background, colour = NA),
  legend.background = element_rect(fill = background, colour = NA),
  legend.box.background = element_rect(fill = background, colour = NA),
  plot.title = element_text(face = "bold", size = 9.5, margin = margin(b = 5)),
  plot.title.position = "plot",
  panel.grid.minor = element_blank(),
  panel.grid.major.x = element_blank(),
  panel.grid.major.y = element_line(colour = grid_colour, linewidth = 0.25),
  axis.text = element_text(colour = muted, size = 8),
  axis.title.x = element_blank(),
  axis.title.y = element_text(colour = muted, size = 8, margin = margin(r = 7)),
  axis.ticks = element_blank(),
  legend.title = element_blank(),
  legend.position = "bottom",
  legend.direction = "horizontal",
  legend.text = element_text(colour = muted, size = 8),
  legend.key = element_rect(fill = background, colour = NA),
  legend.key.height = grid::unit(2.5, "mm"),
  legend.key.width = grid::unit(6, "mm"),
  legend.spacing.x = grid::unit(2, "mm"),
  legend.margin = margin(t = 3, b = 0),
  plot.margin = margin(3, 6, 2, 5)
)

# Panel 1: taegliche Oberflaechen-MHW-Flaeche.
p_surface <- ggplot(surface_data, aes(date, group = surface_group)) +
  geom_ribbon(aes(ymin = 0, ymax = surface), fill = orange, alpha = 0.17) +
  geom_line(aes(y = surface), colour = orange, linewidth = 0.55) +
  x_scale() +
  scale_y_continuous(limits = c(0, NA),
                     expand = expansion(mult = c(0, 0.06))) +
  labs(title = "OBERFLÄCHE  |  Marine Hitzewellen", y = "1.000 km²") +
  base_theme + theme(plot.title = element_text(colour = orange),
                     axis.text.x = element_blank())

# Panel 2: die violette Flaeche ist eine Teilmenge des Doppelstresses.
# Darstellung ab Null, nicht gestapelt; keine Glaettung der Tageswerte.
p_bottom <- ggplot(bottom_data, aes(date, group = bottom_group))
if (length(missing) > 0) {
  p_bottom <- p_bottom + geom_rect(
    data = data.frame(xmin = missing - 0.5, xmax = missing + 0.5),
    aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
    inherit.aes = FALSE, fill = muted, alpha = 0.3
  )
}
p_bottom <- p_bottom +
  geom_ribbon(aes(ymin = 0, ymax = compound, fill = "Doppelstress insgesamt"),
              alpha = 0.24) +
  geom_ribbon(aes(ymin = 0, ymax = hidden, fill = "Davon ohne Oberflächen-MHW"),
              alpha = 0.78) +
  geom_line(aes(y = hidden), colour = violet, linewidth = 0.3) +
  geom_line(aes(y = compound), colour = magenta, linewidth = 0.6) +
  scale_fill_manual(
    values = c("Doppelstress insgesamt" = magenta,
               "Davon ohne Oberflächen-MHW" = violet),
    breaks = c("Doppelstress insgesamt", "Davon ohne Oberflächen-MHW")
  ) +
  guides(fill = guide_legend(nrow = 1, override.aes = list(alpha = 1))) +
  x_scale() +
  scale_y_continuous(limits = c(0, NA),
                     expand = expansion(mult = c(0, 0.06))) +
  labs(title = "MEERESBODEN  |  Marine Hitzewelle + Sauerstoffmangel",
       y = "1.000 km²") +
  base_theme + theme(plot.title = element_text(colour = magenta))

share_text <- if (is.finite(share)) paste0(
  format(round(share, 1), decimal.mark = ",", nsmall = 1),
  " % der Doppelstress-Flächentage ohne gleichzeitige Oberflächen-MHW"
) else "Keine Doppelstress-Flächentage im ausgewählten Jahr"
caption <- paste0(
  "Tägliche Fläche · unterschiedliche Flächenskalen · ",
  "MHW-Referenz: 1993–2022 · Hypoxie: O₂ < 2 mg/L"
)
if (length(missing) > 0) {
  caption <- paste0(caption, " · graue Striche: ", length(missing), " fehlende Vergleichstage")
}
figure <- (p_surface / p_bottom) +
  plot_layout(heights = c(1, 1.12)) +
  plot_annotation(
    title = paste0("JAHRESVERLAUF  |  OSTSEE ", year),
    subtitle = share_text,
    caption = caption,
    theme = theme(
      text = element_text(family = font_family, colour = light),
      plot.background = element_rect(fill = background, colour = NA),
      plot.title = element_text(size = 12, face = "bold", margin = margin(b = 3)),
      plot.subtitle = element_text(size = 9, colour = muted, margin = margin(b = 9)),
      plot.caption = element_text(size = 7, colour = muted, hjust = 0,
                                 margin = margin(t = 4)),
      plot.margin = margin(8, 9, 6, 7)
    )
  )
print(figure)

out_dir <- file.path(dirname(input_file), "Grafiken_Karte")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
stem <- file.path(out_dir, paste0("Ostsee_Jahresverlauf_Karte_", year))
ggsave(paste0(stem, ".png"), figure, width = plot_width_cm,
       height = plot_height_cm, units = "cm", dpi = 600, bg = background)
ggsave(paste0(stem, ".pdf"), figure, width = plot_width_cm,
       height = plot_height_cm, units = "cm", bg = background)
ggsave(paste0(stem, ".svg"), figure, device = svglite::svglite,
       width = plot_width_cm, height = plot_height_cm, units = "cm", bg = background)
message("Gespeichert in: ", normalizePath(out_dir, winslash = "/"))
message("Anteil ohne Oberflaechen-MHW (Flaechentage): ",
        format(round(share, 1), decimal.mark = ",", nsmall = 1), " %")

```

</details>

## Identify compound days without a surface event

The pilot compares the two annual products and checks surface coverage before isolating compound days without a simultaneous surface heatwave.

<details>
<summary>Show R code</summary>

```r

# Boden-MHW + Hypoxie OHNE gleichzeitige Oberflächen-MHW
# Jahresauswertung 2023

if (!requireNamespace("terra", quietly = TRUE)) {
  install.packages("terra")
}
library(terra)

# 1. Eingabedateien auswählen

message("Zuerst Ostsee_Boden_MHW_Hypoxie_2023.tif auswählen.")
bottom_file <- file.choose()

message("Jetzt Ostsee_MHW_Oberflaeche_Boden_2023.tif auswählen.")
surface_file <- file.choose()

bottom <- rast(bottom_file)
surface <- rast(surface_file)

# 2. Raster und Bänder prüfen

if (!compareGeom(
  bottom, surface,
  lyrs = FALSE,
  stopOnError = FALSE
)) {
  stop("Die Rastergitter passen nicht zusammen.")
}

if (
  !all(c("compound_days", "valid_joint_days") %in% names(bottom)) ||
  !all(c("triple_days", "valid_all_days") %in% names(surface))
) {
  print(names(bottom))
  print(names(surface))
  stop("Erforderliche Bänder fehlen. Dateiauswahl prüfen.")
}

# Prüfen, ob für sämtliche gemeinsam gültigen Boden-Tage
# auch Oberflächendaten verfügbar sind.
# Fehlende Oberflächendaten dürfen nicht als "keine MHW" zählen.

same_valid_days <- surface[["valid_all_days"]] ==
  bottom[["valid_joint_days"]]

n_different <- global(
  ifel(same_valid_days, 0, 1),
  "sum",
  na.rm = TRUE
)[1, 1]

if (!is.finite(n_different) || n_different > 0) {
  stop(
    "Unterschiedliche gültige Tage: ",
    "Tagesdaten für die Berechnung nötig."
  )
}

# 3. Neues Raster berechnen

out <- ifel(
  same_valid_days,
  bottom[["compound_days"]] - surface[["triple_days"]],
  NA
)

# Nicht endliche Werte als NoData behandeln
out[!is.finite(out)] <- NA

names(out) <- "bottom_mhw_hypoxic_without_surface_mhw_days"

# Werte kontrollieren
minimum <- global(out, "min", na.rm = TRUE)[1, 1]
maximum <- global(out, "max", na.rm = TRUE)[1, 1]

if (
  !is.finite(minimum) ||
  !is.finite(maximum) ||
  minimum < 0
) {
  stop("Unplausible Differenz oder keine gültigen Rasterwerte.")
}

# 4. GeoTIFF speichern

out_dir <- file.path(dirname(bottom_file), "Analyse_2023")
dir.create(out_dir, showWarnings = FALSE)

output_file <- file.path(
  out_dir,
  "Ostsee_Boden_MHW_Hypoxie_ohne_Oberflaechen_MHW_2023.tif"
)

writeRaster(
  out,
  output_file,
  overwrite = TRUE,
  datatype = "INT2S",
  NAflag = -9999,
  gdal = c(
    "COMPRESS=DEFLATE",
    "PREDICTOR=2",
    "TILED=YES"
  )
)

message("Wertebereich: ", minimum, " bis ", maximum, " Tage.")
message("Gespeichert: ", normalizePath(output_file))

# 5. Vorschau

plot(
  out,
  main = "Boden-MHW + Hypoxie ohne Oberflächen-MHW | 2023"
)
```

</details>

## Compare the pilot results by depth

The bathymetry layer is aligned to the pilot grid using nearest-neighbour sampling. Cell-area weights account for differences in the size of geographic grid cells.

<details>
<summary>Show R code</summary>

```r
# Bathymetrie -> GeoTIFF + Vergleich nach Wassertiefe
# Südliche Ostsee | 2023

if (!requireNamespace("terra", quietly = TRUE)) {
  install.packages("terra")
}
library(terra)

# 1. Dateien auswählen

message("Die neue Copernicus-Bathymetrie (.nc) auswählen.")
nc_file <- file.choose()

message("Ostsee_Boden_MHW_Hypoxie_2023.tif auswählen.")
bottom_file <- file.choose()

bottom <- rast(bottom_file)

required <- c("mhw_days", "hypoxic_days", "compound_days")

if (!all(required %in% names(bottom))) {
  print(names(bottom))
  stop("Bitte den ursprünglichen Boden-Jahresexport auswählen.")
}

# 2. Wassertiefe lesen

# deptho enthält die Wassertiefe in Metern.
bathy <- rast(
  nc_file,
  subds = "deptho",
  drivers = "NETCDF"
)

if (nlyr(bathy) != 1) {
  stop("Erwartet wird genau ein Band für deptho.")
}

# Die geprüfte Datei verwendet geografische Koordinaten.
if (is.na(crs(bathy)) || !nzchar(crs(bathy))) {
  crs(bathy) <- "EPSG:4326"
}

if (!is.lonlat(bathy) || !is.lonlat(bottom)) {
  stop("Erwartet werden die geografischen Originalraster.")
}

bathy[!is.finite(bathy) | bathy <= 0] <- NA

# 3. Auf das Analyse-Raster ausrichten

template <- bottom[["compound_days"]]
template[!is.finite(template)] <- NA

bathy <- crop(bathy, ext(template), snap = "out")

# Nächster Nachbar erhält die originalen Tiefenwerte.
bathy <- resample(bathy, template, method = "near")

# Gleiche räumliche Maske wie unsere Boden-Auswertung
bathy <- mask(bathy, template)
names(bathy) <- "depth_m"

stopifnot(
  compareGeom(bathy, template, stopOnError = FALSE)
)

missing_depth <- global(
  ifel(!is.na(template) & is.na(bathy), 1, 0),
  "sum",
  na.rm = TRUE
)[1, 1]

if (!is.finite(missing_depth) || missing_depth > 0) {
  stop("Wassertiefe fehlt für gültige Analysezellen. Gebiet prüfen.")
}

#4. GeoTIFF speichern

out_dir <- file.path(dirname(bottom_file), "Analyse_2023")
dir.create(out_dir, showWarnings = FALSE)

output_file <- file.path(
  out_dir,
  "Ostsee_Bathymetrie_Analysegrid.tif"
)

writeRaster(
  bathy,
  output_file,
  overwrite = TRUE,
  datatype = "FLT4S",
  NAflag = -9999,
  gdal = c(
    "COMPRESS=DEFLATE",
    "PREDICTOR=3",
    "TILED=YES"
  )
)

#  5. Flächengewichtete Mittelwerte

# Geografische Rasterzellen besitzen unterschiedliche Flächen.
area <- cellSize(bathy, unit = "km", mask = TRUE)
names(area) <- "area_km2"

data <- as.data.frame(
  c(bathy, bottom[[required]], area),
  na.rm = TRUE
)

names(data) <- c("depth_m", required, "area_km2")

# Nur vollständig gültige Werte verwenden
data <- data[
  rowSums(!is.finite(as.matrix(data))) == 0,
]

data$depth_class <- cut(
  data$depth_m,
  breaks = c(0, 20, 50, 100, Inf),
  labels = c("0-20 m", ">20-50 m", ">50-100 m", ">100 m"),
  include.lowest = TRUE
)

summary_depth <- do.call(
  rbind,
  lapply(levels(data$depth_class), function(group) {

    d <- data[data$depth_class == group, ]
    if (nrow(d) == 0) return(NULL)

    data.frame(
      depth_class = group,
      area_km2 = round(sum(d$area_km2), 1),

      mean_mhw_days = round(
        weighted.mean(d$mhw_days, d$area_km2), 1
      ),

      mean_hypoxic_days = round(
        weighted.mean(d$hypoxic_days, d$area_km2), 1
      ),

      mean_compound_days = round(
        weighted.mean(d$compound_days, d$area_km2), 1
      )
    )
  })
)

print(summary_depth, row.names = FALSE)

write.csv(
  summary_depth,
  file.path(out_dir, "Ostsee_Tiefenvergleich_2023.csv"),
  row.names = FALSE
)

message("Bathymetrie gespeichert: ", normalizePath(output_file))

plot(bathy, main = "Wassertiefe im Analysegebiet [m]")
```

</details>

