# Spectral index analysis and land cover classification of Sidoarjo Regency

Course: Spatial Programming A  
Study area: Sidoarjo Regency, East Java, Indonesia  
Processing environment: R 4.6.2 (`terra`, `sf`, `dplyr`, `ggplot2`, `ggspatial`, `exactextractr`, `writexl`)

---

## 1. Region of interest

Sidoarjo Regency in East Java Province was selected as the study area because it contains all four target land cover classes within a compact coastal and deltaic plain. The western and central districts (such as Tarik, Prambon, Krembung, Balongbendo, and Tulangan) are dominated by irrigated paddy fields and rural vegetation. The northern and central urban corridor bordering Surabaya (Waru, Taman, Gedangan, and Sidoarjo District) consists of dense residential settlements, commercial zones, and industrial estates. Along the eastern coast facing the Madura Strait (Sedati, Buduran, Sidoarjo, Candi, Tanggulangin, Porong, and Jabon), extensive brackish-water aquaculture ponds (`tambak`) and river channels form prominent water bodies, alongside the Porong mudflow basin in the south. Partial cloud cover present in the June 2026 Sentinel-2 acquisition over central-western Sidoarjo also allows the cloud class to be evaluated alongside surface land cover classes.

---

## 2. Satellite and administrative data

### 2.1 Sentinel-2 Level-2A imagery

Surface reflectance imagery was obtained from the Copernicus Open Access Hub (Copernicus Data Space Ecosystem) in Sentinel-2 Level-2A format on tile `T49MFM` (UTM Zone 49S, `EPSG:32749`). Two Sentinel-2B acquisitions under Processing Baseline `05.12` were used:

1. `S2B_MSIL2A_20260626T023529_N0512_R089_T49MFM_20260626T053203.SAFE` (acquired on 26 June 2026, relative orbit `R089`, scene cloud coverage assessment 26.99%).
2. `S2B_MSIL2A_20260812T022529_N0512_R046_T49MFM_20260812T052535.SAFE` (acquired on 12 August 2026, relative orbit `R046`).

Inspection of the 26 June 2026 product showed that the eastern edge of orbit swath `R089` crosses eastern Sidoarjo, leaving coastal areas in Sedati, Jabon, and eastern Sidoarjo District outside the swath (`DN = 0` no-data). Because Sidoarjo sits on the boundary between two adjacent Sentinel-2 orbit tracks, the 12 August 2026 `R046` scene (which covers eastern Sidoarjo and the coastal aquaculture belt under clear skies) was combined with the 26 June 2026 `R089` scene so the entire regency could be analyzed without missing eastern districts.

### 2.2 Administrative boundaries

Administrative boundary data were obtained from Ina-Geoportal using the 1:25,000 scale Rupa Bumi Indonesia (RBI) dataset for Sidoarjo Regency (`2022_RBI25K_KABSIDOARJO.gdb`). Two polygon layers were extracted from the file geodatabase:

1. `ADMINISTRASI_AR_KABKOTA`, filtered to `WADMKK == "Sidoarjo"` for regency-level image clipping.
2. `ADMINISTRASI_AR_KECAMATAN`, filtered to `WADMKK == "Sidoarjo"` and dissolved by district name (`NAMOBJ`) into 18 single-row district polygons (Balongbendo, Buduran, Candi, Gedangan, Jabon, Krembung, Krian, Porong, Prambon, Sedati, Sidoarjo, Sukodono, Taman, Tanggulangin, Tarik, Tulangan, Waru, and Wonoayu) for zonal statistics.

The standalone shapefile `Indeks_KabSidoarjo.shp` in the same download package is only a map-sheet index grid and was not used as an administrative boundary.

---

## 3. Image cropping and preprocessing

All processing was carried out in R using `terra` and `sf`. Both administrative layers were reprojected to match the Sentinel-2 coordinate reference system (`EPSG:32749`). From each scene, four 10 m bands (`B02` Blue, `B03` Green, `B04` Red, `B08` NIR) and three 20 m bands (`B05` Red Edge 1, `B11` SWIR 1, `B12` SWIR 2) were cropped to the Sidoarjo regency extent, and the 20 m bands were resampled to the 10 m grid via bilinear interpolation.

Pixels outside each orbit swath (`B04 <= 0`) were converted to `NA` prior to merging, and `terra::cover()` was used to fill the empty eastern swath of the 26 June 2026 scene with valid pixels from the 12 August 2026 scene. Because both products follow Processing Baseline `05.12` (`BOA_QUANTIFICATION_VALUE = 10000` and `BOA_ADD_OFFSET = -1000` in `MTD_MSIL2A.xml`), digital numbers were converted to bottom-of-atmosphere surface reflectance using:

$$\text{Reflectance} = \frac{\text{DN} - 1000}{10000}$$

Values were clamped to `[0, 1]` and masked strictly to the Sidoarjo Regency polygon. Figure 1 shows the resulting cropped True Color Image (`TCI`) overlaid with the 18 district boundaries.

![Cropped Sentinel-2 Level-2A true color mosaic of Sidoarjo Regency](Peta_Citra_Cropped_Sidoarjo.png)

---

## 4. Spectral index calculation and land cover classification

### 4.1 Spectral index formulas

Four normalized difference indices were calculated from the calibrated 10 m mosaic (`s2_crop`), guarding against division by zero (`NA` where denominator equals 0):

1. Normalized Difference Vegetation Index (NDVI) for vegetation:
   $$\text{NDVI} = \frac{\text{B08} - \text{B04}}{\text{B08} + \text{B04}}$$
2. Normalized Difference Built-up Index (NDBI) for built-up areas:
   $$\text{NDBI} = \frac{\text{B11} - \text{B08}}{\text{B11} + \text{B08}}$$
3. Normalized Difference Water Index (NDWI) for water bodies:
   $$\text{NDWI} = \frac{\text{B03} - \text{B08}}{\text{B03} + \text{B08}}$$
4. Normalized Difference Cloud Index (NDCI) for clouds:
   $$\text{NDCI} = \frac{\text{B02} - \text{B11}}{\text{B02} + \text{B11}}$$

Figure 2 displays the spatial distribution of all four indices across Sidoarjo Regency.

![Four spectral indices (NDVI, NDBI, NDWI, NDCI) across Sidoarjo Regency](Peta_4_Indeks_Spektral_Sidoarjo.png)

### 4.2 Threshold selection and classification hierarchy

Because spectral indices overlap across certain surfaces (for example, open water absorbs strongly in `B11` and can yield positive `(B02 - B11)/(B02 + B11)` values despite low blue reflectance), pixels were assigned sequentially in priority order:

1. Clouds: `NDCI > -0.05` and `B02 > 0.16` (capturing bright clouds while excluding dark water bodies).
2. Water: remaining pixels with `NDWI > 0.00`.
3. Vegetation: remaining pixels with `NDVI > 0.25`.
4. Buildings (built-up and non-vegetated urban surfaces): remaining pixels with `NDBI > 0.00` as well as residual dry non-vegetated land within the regency mask so no valid pixel remains unclassified.

Class pixel counts and area coverage derived from the 10 m classification raster (`Klasifikasi_Sidoarjo.tif`, 100 m^2 per pixel) are summarized in Table 1.

| Class | Map color | Pixel count | Area (km^2) | Share (%) |
| :--- | :--- | ---: | ---: | ---: |
| Vegetation (`Vegetasi`) | Green (`#2E8B57`) | 4,402,291 | 440.23 | 60.71 |
| Buildings (`Bangunan`) | Red (`#E41A1C`) | 1,786,483 | 178.65 | 24.64 |
| Water (`Air`) | Blue (`#1F78B4`) | 992,622 | 99.26 | 13.69 |
| Clouds (`Awan`) | Light grey (`#E0E0E0`) | 69,889 | 6.99 | 0.96 |
| **Total** | | **7,251,285** | **725.13** | **100.00** |

Vegetation covers the largest share (60.71%, 440.23 km^2), followed by built-up areas (24.64%, 178.65 km^2) concentrated in northern and central Sidoarjo, water bodies (13.69%, 99.26 km^2) concentrated along the eastern aquaculture coast and river channels, and clouds (0.96%, 6.99 km^2) over the central-western sector. Figure 3 presents the composite classification map with legend, scale bar, north arrow, title, and data source.

![Composite land cover classification map of Sidoarjo Regency](Peta_Klasifikasi_Sidoarjo.png)

---

## 5. Zonal statistics per district

Zonal statistics (`mean`, `min`, `max`, `median`, and `stdev`) were extracted for all four spectral indices across all 18 districts using `exactextractr::exact_extract()`. The full 21-column single-row-per-district table is saved in `Zonal_Statistics_Sidoarjo.xlsx` and `Zonal_Statistics_Sidoarjo.csv` for landscape printout. For readability in portrait report pages, Tables 2a through 2d present the exact per-district results grouped by index.

The zonal statistics match the land cover patterns observed on the composite map:
- Inland agricultural districts show the highest mean NDVI, led by Krembung (0.5516), Prambon (0.5140), Tulangan (0.5046), Tarik (0.4850), and Balongbendo (0.4768), along with the lowest mean NDWI values (-0.5055 to -0.4310).
- Northern urban and industrial districts bordering Surabaya are the only districts with positive mean NDBI: Gedangan (0.0346), Waru (0.0263), and Taman (0.0097).
- Eastern coastal districts have the highest mean NDWI and highest standard deviations due to the mix of urban/agricultural land and wide coastal ponds: Jabon (mean NDWI -0.1283, stdev 0.5273), Sedati (mean NDWI -0.1473, stdev 0.4638), and Sidoarjo (mean NDWI -0.2059, stdev 0.4279). These same coastal districts also record the lowest mean NDVI (Sedati 0.2182, Jabon 0.2210).
- Inland central-western districts with small cloud patches show localized high maximum NDCI values, such as Taman (0.8141) and Sukodono (0.7411), while higher mean NDCI in Sedati (-0.1446) and Jabon (-0.1950) reflects water absorption in SWIR band `B11` rather than cloud cover.

### Table 2a. NDVI zonal statistics per district

| District | Mean | Min | Max | Median | Stdev |
| :--- | ---: | ---: | ---: | ---: | ---: |
| Balongbendo | 0.4768 | -0.4091 | 0.9414 | 0.4920 | 0.2384 |
| Buduran | 0.2791 | -1.0000 | 1.0000 | 0.3045 | 0.4017 |
| Candi | 0.3197 | -1.0000 | 1.0000 | 0.3077 | 0.3256 |
| Gedangan | 0.3475 | -0.5567 | 1.0000 | 0.2844 | 0.2916 |
| Jabon | 0.2210 | -1.0000 | 1.0000 | 0.3405 | 0.5290 |
| Krembung | 0.5516 | -0.8025 | 0.9803 | 0.6393 | 0.2405 |
| Krian | 0.3790 | -0.3108 | 0.9495 | 0.3383 | 0.2431 |
| Porong | 0.3662 | -1.0000 | 1.0000 | 0.3880 | 0.3897 |
| Prambon | 0.5140 | -0.4010 | 0.9429 | 0.5692 | 0.2209 |
| Sedati | 0.2182 | -1.0000 | 1.0000 | 0.2387 | 0.4650 |
| Sidoarjo | 0.2510 | -1.0000 | 1.0000 | 0.2799 | 0.4262 |
| Sukodono | 0.3940 | -1.0000 | 1.0000 | 0.3421 | 0.2627 |
| Taman | 0.3213 | -1.0000 | 1.0000 | 0.2436 | 0.2782 |
| Tanggulangin | 0.3518 | -1.0000 | 1.0000 | 0.3491 | 0.3656 |
| Tarik | 0.4850 | -0.8676 | 0.9594 | 0.5246 | 0.2626 |
| Tulangan | 0.5046 | -0.1691 | 1.0000 | 0.5549 | 0.2415 |
| Waru | 0.2649 | -1.0000 | 1.0000 | 0.1841 | 0.2884 |
| Wonoayu | 0.4384 | -0.4306 | 1.0000 | 0.4271 | 0.2499 |

### Table 2b. NDBI zonal statistics per district

| District | Mean | Min | Max | Median | Stdev |
| :--- | ---: | ---: | ---: | ---: | ---: |
| Balongbendo | -0.1035 | -0.5386 | 0.6662 | -0.1300 | 0.1728 |
| Buduran | -0.0675 | -1.0000 | 1.0000 | -0.0651 | 0.3140 |
| Candi | -0.0752 | -1.0000 | 1.0000 | -0.0584 | 0.2740 |
| Gedangan | 0.0346 | -0.6584 | 0.8011 | 0.0533 | 0.2009 |
| Jabon | -0.1216 | -1.0000 | 1.0000 | -0.2159 | 0.3922 |
| Krembung | -0.1107 | -0.6439 | 0.7653 | -0.1523 | 0.1807 |
| Krian | -0.0444 | -0.5717 | 0.7587 | -0.0492 | 0.1817 |
| Porong | -0.1051 | -1.0000 | 1.0000 | -0.1232 | 0.2839 |
| Prambon | -0.1092 | -0.5702 | 0.7391 | -0.1394 | 0.1597 |
| Sedati | -0.2161 | -1.0000 | 1.0000 | -0.2337 | 0.3351 |
| Sidoarjo | -0.0689 | -1.0000 | 1.0000 | -0.0649 | 0.3429 |
| Sukodono | -0.0548 | -0.8417 | 1.0000 | -0.0588 | 0.1864 |
| Taman | 0.0097 | -0.7659 | 1.0000 | 0.0380 | 0.2008 |
| Tanggulangin | -0.1574 | -1.0000 | 1.0000 | -0.1656 | 0.2916 |
| Tarik | -0.1165 | -0.7365 | 0.6852 | -0.1501 | 0.1797 |
| Tulangan | -0.0965 | -0.5969 | 0.7055 | -0.1244 | 0.1758 |
| Waru | 0.0263 | -1.0000 | 1.0000 | 0.0760 | 0.2390 |
| Wonoayu | -0.1003 | -0.6418 | 0.7493 | -0.1228 | 0.1640 |

### Table 2c. NDWI zonal statistics per district

| District | Mean | Min | Max | Median | Stdev |
| :--- | ---: | ---: | ---: | ---: | ---: |
| Balongbendo | -0.4310 | -0.8575 | 0.5273 | -0.4487 | 0.1885 |
| Buduran | -0.2339 | -1.0000 | 1.0000 | -0.3068 | 0.4032 |
| Candi | -0.2800 | -1.0000 | 1.0000 | -0.3156 | 0.3258 |
| Gedangan | -0.3590 | -1.0000 | 0.8430 | -0.3440 | 0.2339 |
| Jabon | -0.1283 | -1.0000 | 1.0000 | -0.2760 | 0.5273 |
| Krembung | -0.5055 | -0.9236 | 0.8564 | -0.5602 | 0.1762 |
| Krian | -0.3589 | -0.8774 | 0.2973 | -0.3474 | 0.1908 |
| Porong | -0.3114 | -1.0000 | 1.0000 | -0.3759 | 0.3740 |
| Prambon | -0.4632 | -0.8619 | 0.5683 | -0.5018 | 0.1700 |
| Sedati | -0.1473 | -1.0000 | 1.0000 | -0.2261 | 0.4638 |
| Sidoarjo | -0.2059 | -1.0000 | 1.0000 | -0.2910 | 0.4279 |
| Sukodono | -0.3879 | -1.0000 | 1.0000 | -0.3711 | 0.2040 |
| Taman | -0.3334 | -1.0000 | 1.0000 | -0.3105 | 0.2244 |
| Tanggulangin | -0.2825 | -1.0000 | 1.0000 | -0.3169 | 0.3578 |
| Tarik | -0.4328 | -0.8540 | 0.9259 | -0.4673 | 0.2166 |
| Tulangan | -0.4609 | -0.9645 | 0.2113 | -0.4993 | 0.1858 |
| Waru | -0.2700 | -1.0000 | 1.0000 | -0.2528 | 0.2621 |
| Wonoayu | -0.3992 | -1.0000 | 0.4777 | -0.4061 | 0.2026 |

### Table 2d. NDCI zonal statistics per district

| District | Mean | Min | Max | Median | Stdev |
| :--- | ---: | ---: | ---: | ---: | ---: |
| Balongbendo | -0.4507 | -1.0000 | 0.3963 | -0.4982 | 0.1833 |
| Buduran | -0.3551 | -1.0000 | 1.0000 | -0.4282 | 0.3842 |
| Candi | -0.3750 | -1.0000 | 1.0000 | -0.4515 | 0.3552 |
| Gedangan | -0.5182 | -1.0000 | 0.5722 | -0.5347 | 0.2052 |
| Jabon | -0.1950 | -1.0000 | 1.0000 | -0.2998 | 0.4622 |
| Krembung | -0.5649 | -1.0000 | 0.6940 | -0.6077 | 0.1612 |
| Krian | -0.4127 | -0.9383 | 0.5138 | -0.4441 | 0.1894 |
| Porong | -0.3833 | -1.0000 | 1.0000 | -0.5112 | 0.3957 |
| Prambon | -0.4877 | -0.9031 | 0.5909 | -0.5282 | 0.1559 |
| Sedati | -0.1446 | -1.0000 | 1.0000 | -0.2851 | 0.5216 |
| Sidoarjo | -0.3149 | -1.0000 | 1.0000 | -0.4121 | 0.4009 |
| Sukodono | -0.4697 | -1.0000 | 0.7411 | -0.4975 | 0.2262 |
| Taman | -0.4566 | -1.0000 | 0.8141 | -0.4813 | 0.2285 |
| Tanggulangin | -0.3188 | -1.0000 | 1.0000 | -0.4405 | 0.4403 |
| Tarik | -0.4594 | -0.9210 | 0.7456 | -0.5127 | 0.2046 |
| Tulangan | -0.4998 | -1.0000 | 0.5369 | -0.5394 | 0.1787 |
| Waru | -0.4273 | -1.0000 | 1.0000 | -0.4545 | 0.2526 |
| Wonoayu | -0.4169 | -1.0000 | 0.5631 | -0.4682 | 0.2310 |

---

## Appendix: Complete R processing script

```r
library(terra)
library(sf)
library(dplyr)
library(ggplot2)
library(ggspatial)
library(exactextractr)
library(writexl)

# 1. Output directory and Sidoarjo administrative boundaries
out_dir  <- "F:/Pemrograman Spasial/Output_Sidoarjo"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

gdb_path <- "F:/Pemrograman Spasial/RBI Sidoarjo/Sidoarjo/2022_RBI25K_KABSIDOARJO.gdb"

kab_sdo <- st_read(gdb_path, layer = "ADMINISTRASI_AR_KABKOTA") %>%
  filter(WADMKK == "Sidoarjo") %>%
  st_make_valid()

kec_sdo <- st_read(gdb_path, layer = "ADMINISTRASI_AR_KECAMATAN") %>%
  filter(WADMKK == "Sidoarjo") %>%
  st_make_valid() %>%
  group_by(NAMOBJ) %>%
  summarise(SHAPE = st_union(SHAPE), .groups = "drop")

# 2. Load and mosaic Sentinel-2 scenes (R089 west-central + R046 east)
img_west <- "F:/Pemrograman Spasial/Sentinel/S2B_MSIL2A_20260626T023529_N0512_R089_T49MFM_20260626T053203.SAFE/GRANULE/L2A_T49MFM_A048592_20260626T025911/IMG_DATA"
img_east <- "F:/Pemrograman Spasial/Sentinel/S2B_MSIL2A_20260812T022529_N0512_R046_T49MFM_20260812T052535.SAFE/S2B_MSIL2A_20260812T022529_N0512_R046_T49MFM_20260812T052535.SAFE/GRANULE/L2A_T49MFM_A049264_20260812T024653/IMG_DATA"

load_s2_scene <- function(img_dir, prefix, roi_vect, template = NULL) {
  b10 <- rast(c(
    file.path(img_dir, paste0("R10m/", prefix, "_B02_10m.jp2")),
    file.path(img_dir, paste0("R10m/", prefix, "_B03_10m.jp2")),
    file.path(img_dir, paste0("R10m/", prefix, "_B04_10m.jp2")),
    file.path(img_dir, paste0("R10m/", prefix, "_B08_10m.jp2"))
  ))
  names(b10) <- c("B02", "B03", "B04", "B08")

  b20 <- rast(c(
    file.path(img_dir, paste0("R20m/", prefix, "_B05_20m.jp2")),
    file.path(img_dir, paste0("R20m/", prefix, "_B11_20m.jp2")),
    file.path(img_dir, paste0("R20m/", prefix, "_B12_20m.jp2"))
  ))
  names(b20) <- c("B05", "B11", "B12")

  if (is.null(template)) {
    b10_c <- crop(b10, roi_vect)
  } else {
    b10_c <- resample(crop(b10, roi_vect), template, method = "near")
  }
  b20_c <- resample(crop(b20, roi_vect), b10_c, method = "bilinear")

  st <- c(b10_c, b20_c)
  st <- ifel(st[["B04"]] <= 0, NA, st)
  return(st)
}

ref_crs <- crs(rast(file.path(img_west, "R10m/T49MFM_20260626T023529_B04_10m.jp2")))
kab_utm <- st_transform(kab_sdo, ref_crs)
kec_utm <- st_transform(kec_sdo, ref_crs)
roi_v   <- vect(kab_utm)

s2_west <- load_s2_scene(img_west, "T49MFM_20260626T023529", roi_v)
s2_east <- load_s2_scene(img_east, "T49MFM_20260812T022529", roi_v, template = s2_west[[1]])
s2_mosaic_dn <- cover(s2_west, s2_east)

s2_crop <- (s2_mosaic_dn - 1000) / 10000
s2_crop <- clamp(s2_crop, lower = 0, upper = 1, values = TRUE)
s2_crop <- mask(s2_crop, roi_v)
writeRaster(s2_crop, file.path(out_dir, "S2_Sidoarjo_Mosaic_Cropped.tif"), overwrite = TRUE)

# 3. Cropped true-color mosaic (TCI)
tci_w <- crop(rast(file.path(img_west, "R10m/T49MFM_20260626T023529_TCI_10m.jp2")), roi_v)
tci_e <- resample(crop(rast(file.path(img_east, "R10m/T49MFM_20260812T022529_TCI_10m.jp2")), roi_v), tci_w, method = "near")
tci_w <- ifel((tci_w[[1]] + tci_w[[2]] + tci_w[[3]]) == 0, NA, tci_w)
tci_e <- ifel((tci_e[[1]] + tci_e[[2]] + tci_e[[3]]) == 0, NA, tci_e)
tci_mosaic <- mask(cover(tci_w, tci_e), roi_v)

png(file.path(out_dir, "Peta_Citra_Cropped_Sidoarjo.png"), width = 2800, height = 2000, res = 300)
plotRGB(tci_mosaic, r = 1, g = 2, b = 3, stretch = "lin", mar = c(2, 2, 3.5, 1))
plot(st_geometry(kec_utm), add = TRUE, border = "yellow", lwd = 1.2)
title("Citra Sentinel-2 L2A Hasil Cropping - Kabupaten Sidoarjo", cex.main = 1.3)
dev.off()

# 4. Spectral indices and 4-class land cover classification
nd_index <- function(a, b) {
  ifel((a + b) == 0, NA, (a - b) / (a + b))
}

ndvi <- nd_index(s2_crop[["B08"]], s2_crop[["B04"]])
ndbi <- nd_index(s2_crop[["B11"]], s2_crop[["B08"]])
ndwi <- nd_index(s2_crop[["B03"]], s2_crop[["B08"]])
ndci <- nd_index(s2_crop[["B02"]], s2_crop[["B11"]])

idx_stack <- c(ndvi, ndbi, ndwi, ndci)
names(idx_stack) <- c("NDVI", "NDBI", "NDWI", "NDCI")

is_awan <- (ndci > -0.05) & (s2_crop[["B02"]] > 0.16)
is_air  <- !is_awan & (ndwi > 0.00)
is_veg  <- !is_awan & !is_air & (ndvi > 0.25)
is_bgn  <- !is_awan & !is_air & !is_veg & (ndbi > 0.00)

lc_num <- ifel(is_awan, 4,
          ifel(is_air,  3,
          ifel(is_veg,  1,
          ifel(is_bgn,  2, 2))))
lc_num <- mask(lc_num, roi_v)

lc <- lc_num
levels(lc) <- data.frame(
  value = 1:4,
  class = c("Vegetasi", "Bangunan", "Air", "Awan")
)
writeRaster(lc, file.path(out_dir, "Klasifikasi_Sidoarjo.tif"), overwrite = TRUE)

# 5. Zonal statistics per district
zonal_tbl <- exact_extract(
  idx_stack,
  kec_utm,
  fun = c("mean", "min", "max", "median", "stdev"),
  append_cols = "NAMOBJ"
) %>%
  rename(Kecamatan = NAMOBJ) %>%
  arrange(Kecamatan) %>%
  mutate(across(where(is.numeric), ~ round(.x, 4)))

write_xlsx(zonal_tbl, file.path(out_dir, "Zonal_Statistics_Sidoarjo.xlsx"))
write.csv(zonal_tbl, file.path(out_dir, "Zonal_Statistics_Sidoarjo.csv"), row.names = FALSE)

# 6. Composite classification map and 4-index figure
lc_plot <- aggregate(lc_num, fact = 2, fun = "modal", na.rm = TRUE)
lc_df <- as.data.frame(lc_plot, xy = TRUE, na.rm = TRUE)
names(lc_df)[3] <- "Kelas"
lc_df$Kelas <- factor(lc_df$Kelas, levels = 1:4, labels = c("Vegetasi", "Bangunan", "Air", "Awan"))

warna_kelas <- c(
  "Vegetasi" = "#2E8B57",
  "Bangunan" = "#E41A1C",
  "Air"      = "#1F78B4",
  "Awan"     = "#E0E0E0"
)

peta <- ggplot() +
  geom_raster(data = lc_df, aes(x = x, y = y, fill = Kelas)) +
  geom_sf(data = kec_utm, fill = NA, color = "black", linewidth = 0.35) +
  coord_sf(crs = st_crs(kec_utm), expand = TRUE) +
  scale_fill_manual(values = warna_kelas, name = "Kelas Tutupan Lahan") +
  annotation_scale(location = "bl", width_hint = 0.25) +
  annotation_north_arrow(
    location = "tl",
    which_north = "true",
    style = north_arrow_fancy_orienteering()
  ) +
  labs(
    title = "Peta Klasifikasi Tutupan Lahan Kabupaten Sidoarjo",
    subtitle = "Analisis Indeks Spektral (NDVI, NDBI, NDWI, NDCI)",
    caption = "Sumber Data: Sentinel-2B Level-2A (26 Juni & 12 Agustus 2026, Copernicus)\nBatas Administrasi RBI 1:25.000 (Ina-Geoportal/BIG, 2022)",
    x = NULL, y = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5),
    plot.caption = element_text(size = 8.5, hjust = 0.5),
    legend.position = "right",
    panel.grid.major = element_line(color = "grey85", linewidth = 0.2)
  )

ggsave(
  filename = file.path(out_dir, "Peta_Klasifikasi_Sidoarjo.png"),
  plot = peta,
  width = 11, height = 8, dpi = 300, bg = "white"
)

idx_plot <- aggregate(idx_stack, fact = 4, fun = "mean", na.rm = TRUE)
idx_wide <- as.data.frame(idx_plot, xy = TRUE, na.rm = TRUE)
idx_names <- c("NDVI", "NDBI", "NDWI", "NDCI")
idx_df <- do.call(rbind, lapply(idx_names, function(nm) {
  data.frame(x = idx_wide$x, y = idx_wide$y, Indeks = nm, Nilai = idx_wide[[nm]])
}))
idx_df$Indeks <- factor(idx_df$Indeks, levels = idx_names)

peta_indeks <- ggplot() +
  geom_raster(data = idx_df, aes(x = x, y = y, fill = Nilai)) +
  geom_sf(data = kec_utm, fill = NA, color = "black", linewidth = 0.25) +
  coord_sf(crs = st_crs(kec_utm), expand = TRUE) +
  facet_wrap(~ Indeks, ncol = 2) +
  scale_fill_viridis_c(option = "viridis", limits = c(-1, 1), name = "Nilai Indeks") +
  labs(
    title = "Peta Indeks Spektral Kabupaten Sidoarjo",
    subtitle = "NDVI (Vegetasi), NDBI (Bangunan), NDWI (Air), dan NDCI (Awan)",
    caption = "Sumber Data: Sentinel-2B Level-2A (26 Juni & 12 Agustus 2026, Copernicus) & RBI 1:25.000 (Ina-Geoportal/BIG, 2022)",
    x = NULL, y = NULL
  ) +
  theme_minimal(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5),
    plot.caption = element_text(size = 8, hjust = 0.5),
    strip.text = element_text(face = "bold", size = 11),
    axis.text = element_text(size = 7)
  )

ggsave(
  filename = file.path(out_dir, "Peta_4_Indeks_Spektral_Sidoarjo.png"),
  plot = peta_indeks,
  width = 12, height = 9, dpi = 300, bg = "white"
)
```
