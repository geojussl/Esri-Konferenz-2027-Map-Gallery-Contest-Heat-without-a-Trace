# Esri-Konferenz-2027-Map-Gallery-Contest-Heat-without-a-Trace
## Heat without a Trace: Marine heatwaves and low-oxygen conditions on the entire Baltic seafloor, 2025
This project contains the workflow-steps to create my Map for the Map Gallery Contest at the 2027 Esri Conference, held March 3-4 in Bonn, Germany. 

Daily seafloor temperature, surface-layer temperature and seafloor oxygen are used to map marine heatwaves and low-oxygen conditions in the Baltic Sea, usimg the Google Earth Engine, R and ArcGIS Pro.
Each part below contains the sections of one Earth Engine script in their original order. The scripts use preprocessed assets. The R notebook documents how the temperature and oxygen stacks, references and study-area polygons are prepared.

## References:
Generated using E.U. Copernicus Marine Service Information. The map documentation records an access date of 2 October 2026.

Copernicus Marine Service. Baltic Sea Physics Reanalysis [data set]. Product BALTICSEA_MULTIYEAR_PHY_003_011. Variables used are daily seafloor temperature (bottomT), daily potential temperature at approximately 0.5 m (thetao), and bathymetry (deptho). The temperature inputs span 1993–2025 across the workflow. DOI 10.48670/moi-00013

Copernicus Marine Service. Baltic Sea Biogeochemistry Reanalysis [data set]. Product BALTICSEA_MULTIYEAR_BGC_003_012. The analysis uses daily dissolved oxygen at the seafloor (o2b) for the target years, expressed in mg/L in the analysis rasters. DOI 10.48670/moi-00012

Hobday, A. J., Alexander, L. V., Perkins, S. E., Smale, D. A., Straub, S. C., Oliver, E. C. J., Benthuysen, J. A., Burrows, M. T., Donat, M. G., Feng, M., Holbrook, N. J., Moore, P. J., Scannell, H. A., Sen Gupta, A., & Wernberg, T. (2016). A hierarchical approach to defining marine heatwaves. Progress in Oceanography, 141, 227–238. DOI 10.1016/j.pocean.2015.12.014
