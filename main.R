library(terra)
library(sf)
library(dplyr)
library(ggplot2)
library(ggspatial)
library(exactextractr)
library(writexl)

# ============================================================
# 1. FOLDER OUTPUT & BATAS ADMINISTRASI SIDOARJO
# ============================================================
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

# ============================================================
# 2. FUNGSI MUAT & CROP SENTINEL-2 (BARAT + TIMUR)
# ============================================================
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
  # Jadikan area hitam luar sapuan orbit (DN <= 0) sebagai NA sebelum mosaic & kalibrasi
  st <- ifel(st[["B04"]] <= 0, NA, st)
  return(st)
}

# Samakan CRS batas wilayah dengan citra
ref_crs <- crs(rast(file.path(img_west, "R10m/T49MFM_20260626T023529_B04_10m.jp2")))
kab_utm <- st_transform(kab_sdo, ref_crs)
kec_utm <- st_transform(kec_sdo, ref_crs)
roi_v   <- vect(kab_utm)

# Muat masing-masing sisi lalu gabungkan (mosaic)
s2_west <- load_s2_scene(img_west, "T49MFM_20260626T023529", roi_v)
s2_east <- load_s2_scene(img_east, "T49MFM_20260812T022529", roi_v, template = s2_west[[1]])

s2_mosaic_dn <- cover(s2_west, s2_east)

# Kalibrasi Surface Reflectance (Baseline 05.12) & mask tepat ke batas Sidoarjo
s2_crop <- (s2_mosaic_dn - 1000) / 10000
s2_crop <- clamp(s2_crop, lower = 0, upper = 1, values = TRUE)
s2_crop <- mask(s2_crop, roi_v)

writeRaster(s2_crop, file.path(out_dir, "S2_Sidoarjo_Mosaic_Cropped.tif"), overwrite = TRUE)

# ============================================================
# 3. CEK CITRA WARNA ASLI (TCI) GABUNGAN BARAT + TIMUR
# ============================================================
tci_w <- crop(rast(file.path(img_west, "R10m/T49MFM_20260626T023529_TCI_10m.jp2")), roi_v)
tci_e <- resample(crop(rast(file.path(img_east, "R10m/T49MFM_20260812T022529_TCI_10m.jp2")), roi_v), tci_w, method = "near")

tci_w <- ifel((tci_w[[1]] + tci_w[[2]] + tci_w[[3]]) == 0, NA, tci_w)
tci_e <- ifel((tci_e[[1]] + tci_e[[2]] + tci_e[[3]]) == 0, NA, tci_e)
tci_mosaic <- mask(cover(tci_w, tci_e), roi_v)

plotRGB(tci_mosaic, r = 1, g = 2, b = 3, stretch = "lin")

# ============================================================
# 4. HITUNG 4 INDEKS SPEKTRAL & KLASIFIKASI 4 KELAS
# ============================================================
nd_index <- function(a, b) {
  ifel((a + b) == 0, NA, (a - b) / (a + b))
}

ndvi <- nd_index(s2_crop[["B08"]], s2_crop[["B04"]]) # Vegetasi
ndbi <- nd_index(s2_crop[["B11"]], s2_crop[["B08"]]) # Bangunan
ndwi <- nd_index(s2_crop[["B03"]], s2_crop[["B08"]]) # Air
ndci <- nd_index(s2_crop[["B02"]], s2_crop[["B11"]]) # Awan

idx_stack <- c(ndvi, ndbi, ndwi, ndci)
names(idx_stack) <- c("NDVI", "NDBI", "NDWI", "NDCI")
print(summary(idx_stack))

# Threshold (NDCI > -0.05 & B02 > 0.16 untuk menangkap awan putih tanpa salah deteksi air/bangunan)
th_ndci_awan <- -0.05
th_ndwi_air  <-  0.00
th_ndvi_veg  <-  0.25
th_ndbi_bgn  <-  0.00

is_awan <- (ndci > th_ndci_awan) & (s2_crop[["B02"]] > 0.16)
is_air  <- !is_awan & (ndwi > th_ndwi_air)
is_veg  <- !is_awan & !is_air & (ndvi > th_ndvi_veg)
is_bgn  <- !is_awan & !is_air & !is_veg & (ndbi > th_ndbi_bgn)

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

print(freq(lc))
writeRaster(lc, file.path(out_dir, "Klasifikasi_Sidoarjo.tif"), overwrite = TRUE)

# ============================================================
# 5. ZONAL STATISTICS PER KECAMATAN (18 KECAMATAN)
# ============================================================
zonal_tbl <- exact_extract(
  idx_stack,
  kec_utm,
  fun = c("mean", "min", "max", "median", "stdev"),
  append_cols = "NAMOBJ"
) %>%
  rename(Kecamatan = NAMOBJ) %>%
  arrange(Kecamatan) %>%
  mutate(across(where(is.numeric), ~ round(.x, 4)))

print(zonal_tbl)

write_xlsx(zonal_tbl, file.path(out_dir, "Zonal_Statistics_Sidoarjo.xlsx"))
write.csv(zonal_tbl, file.path(out_dir, "Zonal_Statistics_Sidoarjo.csv"), row.names = FALSE)

# ============================================================
# 6. PETA KLASIFIKASI KOMPOSIT SIAP PRINT
# ============================================================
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

print(peta)

ggsave(
  filename = file.path(out_dir, "Peta_Klasifikasi_Sidoarjo.png"),
  plot = peta,
  width = 11, height = 8, dpi = 300, bg = "white"
)

# ============================================================
# TAMBAHAN: SIMPAN VISUAL LANGKAH 3 (CROPPING) & LANGKAH 4.1 (4 INDEKS)
# ============================================================

# 1. Peta Citra Sentinel-2 Hasil Cropping (Langkah 3)
png(file.path(out_dir, "Peta_Citra_Cropped_Sidoarjo.png"), width = 2800, height = 2000, res = 300)
plotRGB(tci_mosaic, r = 1, g = 2, b = 3, stretch = "lin", mar = c(2, 2, 3.5, 1))
plot(st_geometry(kec_utm), add = TRUE, border = "yellow", lwd = 1.2)
title("Citra Sentinel-2 L2A Hasil Cropping - Kabupaten Sidoarjo", cex.main = 1.3)
dev.off()

# 2. Peta 4 Indeks Spektral: NDVI, NDBI, NDWI, NDCI (Langkah 4.1)
# Tutup device gambar kalau ada yang masih nyangkut
while (dev.cur() > 1) dev.off()

# 2. Peta 4 Indeks Spektral: NDVI, NDBI, NDWI, NDCI (Langkah 4.1 - versi ringan)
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