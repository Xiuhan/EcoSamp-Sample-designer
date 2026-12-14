# EcoSamp: Environmental Sample Designing Algorithm

R package for generating ecological sample point designs from user-supplied spatial data and sampling constraints.

## What is EcoSamp?

**`ecosamp`** is an R package for automating ecological sampling designs. It provides a main integrative function (`ecosamp()`) along with helper functions to:

- Clean and prepare user-supplied spatial maps (`sf`, `RasterLayer`, or `SpatRaster`)
- Stratify land-use/habitat and/or experimental treatment categories
- Derive relevant landscape variables (distances to habitat edges, roads, and water; elevation; slope)
- Generate sample points under customisable spatial constraints using either **random** or **maximum-distance** sampling
- Return a data frame containing sample point coordinates and associated landscape variables

This anonymous repository contains the `ecosamp` R package for peer review. An example dataset and annotated walkthrough script are provided separately in the manuscript's Supplementary Information.

## Installation

1. Click **Download Repository** on this Anonymous GitHub page to download the `.zip` archive.
2. In R, install the package and its dependencies using [`remotes`](https://cran.r-project.org/package=remotes):

```r
# install.packages("remotes") # if not already installed
remotes::install_local(
  "path/to/EcoSamp-Sample-designer-8D1D.zip",
  subdir = "ecosamp",
  dependencies = TRUE
)
```

## Getting Started

The main function `ecosamp()` integrates all spatial inputs and sampling constraints in a single call. At minimum, it requires `n_total` and `map_habitat`, with optional arguments for stratification and spatial filtering:

```r
library(ecosamp)

# Minimal usage
output_sites <- ecosamp(
  n_total = 15,
  map_habitat = map_habitat
)

# Example with optional constraints
output_sites <- ecosamp(
  n_total = 15,
  map_habitat = map_habitat,
  index_habitat = index_habitat,
  map_treatmt = map_treatmt,
  index_treatmt = index_treatmt,
  point_number_min = 2,
  point_dist_min = 500,
  edge_dist_min = 100,
  map_roads = map_roads,
  road_dist_min = 50,
  road_dist_max = 500,
  map_waters = map_waters,
  water_dist_min = 100,
  map_elevation = map_elevation,
  slope_max = 30,
  max_distance_sampling = FALSE,
  area_weighting = TRUE,
  plot_results = TRUE
)
```

For a complete end-to-end walkthrough using real spatial layers, please refer to the example dataset and annotated R script in the Supplementary Information.

## Arguments

| Argument | Description |
| :--- | :--- |
| `n_total` | **Required.** Integer. Total number of sample points to generate. |
| `map_habitat` | **Required.** `RasterLayer`, `SpatRaster`, or `sf` object. Habitat type map of the study region. |
| `sd_crs` | *(Optional)* Character string. UTM CRS code for the desired output (e.g., `"EPSG:32723"`). If `NULL`, a UTM CRS matching `map_habitat` is assigned automatically. Default: `NULL`. |
| `latlon_crs` | *(Optional)* Character string. Alternative CRS code for output coordinates. If `NULL`, WGS 84 (`EPSG:4326`, latitude/longitude in degrees) is used. Default: `NULL`. |
| `map_res` | *(Optional)* Numeric. Spatial resolution (in metres) used for map processing. Default: `5`. |
| `map_treatmt` | *(Optional)* `RasterLayer`, `SpatRaster`, or `sf` object. Treatment type map of the study region. |
| `map_roads` | *(Optional)* `sf` object. Map of roads/tracks in the study region. |
| `map_waters` | *(Optional)* `sf` object. Map of hydrography/water bodies in the study region. |
| `map_elevation` | *(Optional)* `RasterLayer` or `SpatRaster`. Elevation map of the study region. |
| `map_slope` | *(Optional)* `RasterLayer` or `SpatRaster`. Slope angle map of the study region. Automatically calculated from `map_elevation` if not provided. |
| `index_habitat` | *(Optional)* Data frame. When `map_habitat` is an `sf` object, a 2-column data frame (`Field`: unique habitat names; `Index`: unique numeric code for each habitat) used for rasterisation. Habitats with `Index = 0` are excluded from sampling. If `NULL`, a unique positive integer is assigned to each habitat type. Default: `NULL`. |
| `index_treatmt` | *(Optional)* Data frame. When `map_treatmt` is an `sf` object, a 2-column data frame (`Field`: unique treatment names; `Index`: unique numeric code for each treatment) used for rasterisation. Treatments with `Index = 0` are excluded from sampling. If `NULL`, a unique positive integer is assigned to each treatment type. Default: `NULL`. |
| `point_number_min` | *(Optional)* Integer. Minimum number of sample points in each habitat (or habitat–treatment) bin. Default: `0`. |
| `point_dist_min` | *(Optional)* Numeric. Minimum distance between sample points (metres). Default: `0`. |
| `edge_dist_min` | *(Optional)* Numeric. Minimum distance from sample points to habitat edges (metres). Default: `0`. |
| `edge_dist_max` | *(Optional)* Numeric. Maximum distance from sample points to habitat edges (metres). Ignored if `0`. Default: `0`. |
| `water_dist_min` | *(Optional)* Numeric. Minimum distance from sample points to water (metres). Requires `map_waters`. Default: `0`. |
| `water_dist_max` | *(Optional)* Numeric. Maximum distance from sample points to water (metres). Requires `map_waters`. Ignored if `0`. Default: `0`. |
| `road_dist_min` | *(Optional)* Numeric. Minimum distance from sample points to roads (metres). Requires `map_roads`. Default: `0`. |
| `road_dist_max` | *(Optional)* Numeric. Maximum distance from sample points to roads (metres). Requires `map_roads`. Ignored if `0`. Default: `0`. |
| `elevation_min` | *(Optional)* Numeric. Minimum elevation of sample points (metres). Requires `map_elevation`. Ignored if `0`. Default: `0`. |
| `elevation_max` | *(Optional)* Numeric. Maximum elevation of sample points (metres). Requires `map_elevation`. Ignored if `0`. Default: `0`. |
| `slope_min` | *(Optional)* Numeric. Minimum slope angle for sample points (degrees). Requires `map_slope` or `map_elevation`. Ignored if `0`. Default: `0`. |
| `slope_max` | *(Optional)* Numeric. Maximum slope angle for sample points (degrees). Requires `map_slope` or `map_elevation`. Ignored if `0`. Default: `0`. |
| `max_distance_sampling` | *(Optional)* Logical. If `TRUE`, each new point is placed at the eligible pixel furthest from existing points; if `FALSE`, points are allocated randomly within eligible regions. Default: `FALSE`. |
| `area_weighting` | *(Optional)* Logical. If `TRUE`, sample points are generated in ascending order of eligible bin area (reducing the chance that small bins are excluded by nearby points in larger bins); if `FALSE`, eligible bins are selected randomly. Default: `TRUE`. |
| `plot_results` | *(Optional)* Logical. If `TRUE`, plots the generated sample points over the habitat map. Default: `FALSE`. |

## Output

`ecosamp()` returns a `data.frame` containing:

- Sample point IDs
- Coordinates in both the projected UTM CRS (`sd_crs`) and geographic/alternative CRS (`latlon_crs`)
- Habitat type (and, when supplied/calculated, treatment type, distance to habitat edge, distance to road, distance to water, elevation, and slope angle)

## License

This project is licensed under the MIT License — see the [LICENSE](LICENSE) file for details.
