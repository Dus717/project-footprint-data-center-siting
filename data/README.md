# Data sources and local placement

Raw third-party data are not redistributed in this repository. Download the versions used in the study from the official providers and place them under a local `data/raw/` directory. Keep the provider's licence and citation with each download.

| Dataset | Provider | Study use | Expected local location | Redistribution |
|---|---|---|---|---|
| Annual NLCD land cover | MRLC / USGS | Land-cover composition and conversion proxy | `data/raw/nlcd/` | Do not redistribute raw rasters |
| Microsoft Global ML Building Footprints, 2026-02-03 release | Microsoft | Exact existing-building area intersecting each project footprint; rasterised mask for continuity analysis | `data/raw/buildings/` | Do not redistribute the full collection |
| Controlled-access and secondary-highway layers | USGS The National Map, National Transportation Dataset | Major public-road crossing and buffered road exclusion for continuity | `data/raw/transportation/` | Obtain from The National Map; do not bundle raw files |
| USGS 3DEP elevation | USGS | Slope proxy | `data/raw/3dep/` | Do not redistribute raw DEM tiles |
| PAD-US | U.S. Geological Survey | GAP 1-2 protected-land overlap | `data/raw/pad_us/` | Do not redistribute raw database |
| National Wetlands Inventory | U.S. Fish and Wildlife Service | Wetland context and interpretation | `data/raw/nwi/` | Do not redistribute raw database |
| ERA5-Land hourly data | Copernicus Climate Change Service / ECMWF | Dry-bulb and wet-bulb degree-hours | `data/raw/era5_land/` | Do not redistribute local raw cache |
| Aqueduct water-risk layers | World Resources Institute | Water stress, depletion and drought risk | `data/raw/aqueduct/` | Follow WRI terms; do not bundle raw layers |
| U.S. state boundaries | U.S. Census / Natural Earth | Cartographic context | `data/raw/boundaries/` | Download current licensed source |

For every local download, record provider, version or year, access date, URL, checksum and licence in a local manifest. The public repository should contain only the manifest and permitted derived summaries.

Building polygons are transformed to EPSG:5070 and intersected directly with each project footprint. Intersections are unioned within a footprint before occupied area is divided by nominal gross project area. The frozen transportation layers contain the controlled-access and secondary-highway classes observed as MTFCC S1100 and S1200 in the downloaded features.
