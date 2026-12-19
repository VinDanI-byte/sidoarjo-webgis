# Sidoarjo WebGIS & Sentinel-2 Land Cover Analysis

An interactive WebGIS and R-based remote sensing workflow for analyzing spectral indices, land cover classification, and zonal statistics across the 18 districts (kecamatan) of Kabupaten Sidoarjo, East Java.

## Data Sources
* **Satellite Imagery:** Copernicus Sentinel-2B Level-2A (Tile `T49MFM`, Processing Baseline `05.12`)
  * West scene: `2026-06-26` (`S2B_MSIL2A_20260626T023529`)
  * East scene: `2026-08-12` (`S2B_MSIL2A_20260812T022529`)
* **Administrative Boundaries:** Peta Rupa Bumi Indonesia (RBI) scale 1:25,000, Kabupaten Sidoarjo (Ina-Geoportal / BIG, 2022)

## Scripts & Methodology

### Resampling Approach (Manual vs. Library)
This repository includes a standalone manual bilinear interpolation script (`resampling.r`) implemented with `stars` that calculates geographic pixel centers, continuous source indices, fractional weights, and the four-neighbor weighted sum to resample 20 m Sentinel-2 bands (e.g., `B11`) to a 10 m grid (`B04`).

In the final processing pipeline (`Rcode_2.R`), we switched to the built-in `terra::resample()` function (`method = "bilinear"` for 20 m bands `B05`, `B11`, and `B12`, and `method = "near"` for aligning the east and west 10 m tiles) for better processing speed and stability across the full mosaicked dataset.

### Processing Workflow (`Rcode_2.R`)
1. **Preprocessing & Mosaicking:** Crops both Sentinel-2B scenes to the Kabupaten Sidoarjo boundary, masks orbit-edge no-data pixels (`B04 <= 0`), mosaics the west and east tiles, and converts digital numbers to surface reflectance using the Baseline `05.12` formula: `(DN - 1000) / 10000`, clamped to `[0, 1]`.
2. **Spectral Indices:** Computes four normalized difference indices:
   * **NDVI (Vegetation):** `(B08 - B04) / (B08 + B04)`
   * **NDBI (Built-up):** `(B11 - B08) / (B11 + B08)`
   * **NDWI (Water):** `(B03 - B08) / (B03 + B08)`
   * **NDCI (Cloud):** `(B02 - B11) / (B02 + B11)`
3. **Rule-Based Classification (4 Classes):**
   * **Awan (Cloud):** `NDCI > -0.05` and `B02 > 0.16`
   * **Air (Water):** `NDWI > 0.00`
   * **Vegetasi (Vegetation):** `NDVI > 0.25`
   * **Bangunan (Built-up):** `NDBI > 0.00` (assigned as default fallback for remaining valid pixels)
4. **Zonal Statistics:** Uses `exactextractr` to extract `mean`, `min`, `max`, `median`, and `stdev` of all four indices for each of the 18 kecamatan, exported as `.xlsx` and `.csv` tables.
5. **Map Generation:** Produces 300 DPI maps of the cropped true-color mosaic, the 4 spectral indices, and the final land cover classification.

## R Packages Used
* `terra` (raster processing, resampling, mosaicking, classification)
* `stars` (used in `resampling.r` for the manual bilinear implementation)
* `sf` and `dplyr` (vector boundary handling and table manipulation)
* `exactextractr` (zonal statistics per kecamatan)
* `ggplot2` and `ggspatial` (cartographic layout, scale bar, north arrow)
* `writexl` (Excel export)
