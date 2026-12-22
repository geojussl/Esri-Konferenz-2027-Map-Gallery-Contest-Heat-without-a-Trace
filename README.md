# Esri-Konferenz-2027-Map-Gallery-Contest-Heat-without-a-Trace
## Heat without a Trace: Marine heatwaves and low-oxygen conditions on the entire Baltic seafloor, 2025
This project contains the workflow-steps to create my Map for the Map Gallery Contest at the 2027 Esri Conference, held March 3-4 in Bonn, Germany. 

Author: Justin Lingg-Laham
M.Sc. Environmental Geography and Management
Kiel University, Germany

## Project Overview
Marine heatwaves and low-oxygen zones are both conidered environmental stressors in marine ecosystems. In the Baltic Sea in particular, climate change is causing both phenomena to inentsify dramatically. While sirface temperatures are commonly used to investigate marine heatwaves, thermal extremes at the seafloor may occur without simultaneous marine heatwaves at the sea surface.  

This project investigates the spatial and temporal distribution of marine heatwaves and seafloor hypoxia across the Baltic Sea in 2025, with particular emphasis on the co-occurrence of both stressors and their relationship with surface marine heatwaves.

The project combines spatial data processing, time-series analysis and scientific cartography using R, Google Earth Engine and ArcGIS Pro.

Each part below contains the sections of one Earth Engine script in their original order. The scripts use preprocessed assets. The R notebook documents how the temperature and oxygen stacks, references and study-area polygons are prepared.

##  Explore the Interactive Baltic Sea Atlas

As a small addition, the results can be viewed interactively via the following link (Generated via js. in Visual Studio Code, Just as an addition for people, who are interested in the topic):
[**→ Launch Interactive Baltic Sea Atlas**](https://geojussl.github.io/Esri-Konferenz-2027-Map-Gallery-Contest-Heat-without-a-Trace/website/docs/)

- Explore eight environmental map layers
- Compare surface and seafloor marine heatwaves
- Inspect individual raster cells
- Explore 365 days of environmental conditions
- Investigate environmental stress across water depths
- Download the underlying results

## Data Sources
-Dataset: Baltic Sea Physics Reanalysis (Variable: bottomT) = Seafloor temperature
-Dataset: Baltic Sea Physics Reanalysis (Variable: thetao) = near-Surface temperature
-Dataset: Baltic Sea Physics Reanalysis (Variable: deptho) = Bathymetry
-Dataset: Baltic Sea Biogeochemistry Reanalysis (Variable: o2b) = Seafloor dissolved oxygen

The temperature analysis uses a climatological reference period of 1993-2022 and focuses on environmental conditions in 2025!

## Workflow
The Analysis consists of five main processing steps:
1. Acquistion and preprocessing of Copernicus Marine Service Datasets in R
2. Calcualtion of seasonally varying temperature thresholds
3. Detection of marine heatwaves, hypoxia and compound stress in Google Earth Engine
4. Statistical Analysis and visualisation in R
5. Cartographic design and map production in ArcGIS pro

## References:
Generated using E.U. Copernicus Marine Service Information. The map documentation records an access date of 2 October 2026.

Copernicus Marine Service. Baltic Sea Physics Reanalysis [data set]. Product BALTICSEA_MULTIYEAR_PHY_003_011. Variables used are daily seafloor temperature (bottomT), daily potential temperature at approximately 0.5 m (thetao), and bathymetry (deptho). The temperature inputs span 1993–2025 across the workflow. DOI 10.48670/moi-00013

Copernicus Marine Service. Baltic Sea Biogeochemistry Reanalysis [data set]. Product BALTICSEA_MULTIYEAR_BGC_003_012. The analysis uses daily dissolved oxygen at the seafloor (o2b) for the target years, expressed in mg/L in the analysis rasters. DOI 10.48670/moi-00012

Hobday, A. J., Alexander, L. V., Perkins, S. E., Smale, D. A., Straub, S. C., Oliver, E. C. J., Benthuysen, J. A., Burrows, M. T., Donat, M. G., Feng, M., Holbrook, N. J., Moore, P. J., Scannell, H. A., Sen Gupta, A., & Wernberg, T. (2016). A hierarchical approach to defining marine heatwaves. Progress in Oceanography, 141, 227–238. DOI 10.1016/j.pocean.2015.12.014
