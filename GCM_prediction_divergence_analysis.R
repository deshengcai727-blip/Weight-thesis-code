library(terra)
library(ggplot2)
library(tidyterra)
library(patchwork)
library(RColorBrewer)
library(dplyr)
library(tidyr)
library(pheatmap)
library(sf)
library(scales)

root_dir <- "D:/wendang/ArcGIS/Uncertainty_CV_pramary/BIO"

target_scenario <- "ssp245_2050"

gcm_ids <- as.character(1:13)

gcm_labels <- c(
  "1"  = "GCM-01",  "2"  = "GCM-02",  "3"  = "GCM-03",
  "4"  = "GCM-04",  "5"  = "GCM-05",  "6"  = "GCM-06",
  "7"  = "GCM-07",  "8"  = "GCM-08",  "9"  = "GCM-09",
  "10" = "GCM-10",  "11" = "GCM-11",  "12" = "GCM-12",
  "13" = "GCM-13"
)

bio_vars <- c("bio2", "bio3", "bio4", "bio13")

bio_labels <- c(
  bio2  = "Bio2: Mean Diurnal Range (°C)",
  bio3  = "Bio3: Isothermality (%)",
  bio4  = "Bio4: Temperature Seasonality",
  bio13 = "Bio13: Precip. Wettest Month (mm)"
)

palette_map <- c(
  bio2  = "RdYlBu",
  bio3  = "RdYlBu",
  bio4  = "YlOrRd",
  bio13 = "YlGnBu"
)

output_dir <- paste0("output_", target_scenario)
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

cat("========================================\n")
cat("  Reading data:", target_scenario, "\n")
cat("========================================\n")

raster_list <- list()
fail_count  <- 0

for (gcm in gcm_ids) {
  for (var in bio_vars) {
    fpath <- file.path(root_dir, gcm, target_scenario, paste0(var, ".asc"))
    if (file.exists(fpath)) {
      r <- rast(fpath)
      key <- paste(var, gcm, sep = "|")
      raster_list[[key]] <- r
    } else {
      warning("File missing: ", fpath)
      fail_count <- fail_count + 1
    }
  }
}

cat("Files loaded:", length(raster_list), "\n")
if (fail_count > 0) cat("Files missing:", fail_count, "\n")


plot_facet_map <- function(var_name, gcm_ids, raster_list,
                           gcm_labels, bio_labels, palette) {

  keys <- paste(var_name, gcm_ids, sep = "|")
  keys <- keys[keys %in% names(raster_list)]
  if (length(keys) == 0) return(NULL)

  val_range <- sapply(keys, function(k) {
    v <- values(raster_list[[k]], na.rm = TRUE)
    c(min(v), max(v))
  })
  global_min <- min(val_range[1, ])
  global_max <- max(val_range[2, ])

  df_all <- do.call(rbind, lapply(keys, function(k) {
    gcm_id <- strsplit(k, "\\|")[[1]][2]
    r  <- raster_list[[k]]
    df <- as.data.frame(r, xy = TRUE)
    colnames(df)[3] <- "value"
    df$GCM <- gcm_labels[gcm_id]
    df <- df[!is.na(df$value), ]
    return(df)
  }))

  df_all$GCM <- factor(df_all$GCM, levels = gcm_labels[gcm_ids])

  p <- ggplot(df_all, aes(x = x, y = y, fill = value)) +
    geom_raster() +
    facet_wrap(~ GCM, ncol = 4) +
    scale_fill_distiller(
      palette   = palette,
      direction = 1,
      limits    = c(global_min, global_max),
      name      = var_name
    ) +
    coord_equal(expand = FALSE) +
    labs(
      title    = bio_labels[var_name],
      subtitle = paste0("Scenario: ", target_scenario, " | 13 GCMs"),
      x = "Longitude", y = "Latitude"
    ) +
    theme_minimal(base_size = 10) +
    theme(
      plot.title       = element_text(size = 13, face = "bold", hjust = 0.5),
      plot.subtitle    = element_text(size = 10, hjust = 0.5, colour = "grey40"),
      strip.text       = element_text(size = 8, face = "bold"),
      strip.background = element_rect(fill = "grey92", colour = NA),
      axis.text        = element_text(size = 5),
      axis.title       = element_text(size = 8),
      legend.position  = "bottom",
      legend.key.width  = unit(2.5, "cm"),
      legend.key.height = unit(0.35, "cm"),
      legend.title     = element_text(size = 9, face = "bold"),
      legend.text      = element_text(size = 7),
      panel.border     = element_rect(colour = "grey75", fill = NA, linewidth = 0.3)
    )

  return(p)
}

cat("\n[Fig1] Facet spatial maps...\n")
for (var in bio_vars) {
  p <- plot_facet_map(var, gcm_ids, raster_list,
                      gcm_labels, bio_labels, palette_map[var])
  if (!is.null(p)) {
    fname <- paste0("Fig1_facet_", var, "_", target_scenario)
    ggsave(file.path(output_dir, paste0(fname, ".png")),
           p, width = 14, height = 12, dpi = 300)
    ggsave(file.path(output_dir, paste0(fname, ".pdf")),
           p, width = 14, height = 12)
    cat("  done:", var, "\n")
  }
}


plot_mean_cv_map <- function(var_name, gcm_ids, raster_list,
                             bio_labels, palette) {

  keys <- paste(var_name, gcm_ids, sep = "|")
  keys <- keys[keys %in% names(raster_list)]
  if (length(keys) == 0) return(NULL)

  stack <- rast(lapply(keys, function(k) raster_list[[k]]))

  r_mean <- app(stack, fun = mean, na.rm = TRUE)
  r_sd   <- app(stack, fun = sd,   na.rm = TRUE)
  r_cv   <- r_sd / abs(r_mean) * 100

  df_mean <- as.data.frame(r_mean, xy = TRUE)
  colnames(df_mean)[3] <- "value"
  df_mean <- df_mean[!is.na(df_mean$value), ]

  df_sd <- as.data.frame(r_sd, xy = TRUE)
  colnames(df_sd)[3] <- "value"
  df_sd <- df_sd[!is.na(df_sd$value), ]

  df_cv <- as.data.frame(r_cv, xy = TRUE)
  colnames(df_cv)[3] <- "value"
  df_cv <- df_cv[!is.na(df_cv$value) & is.finite(df_cv$value), ]

  p_mean <- ggplot(df_mean, aes(x, y, fill = value)) +
    geom_raster() +
    scale_fill_distiller(palette = palette, direction = 1, name = "Mean") +
    coord_equal(expand = FALSE) +
    labs(title = "Ensemble Mean", x = "Longitude", y = "Latitude") +
    theme_minimal(base_size = 10) +
    theme(plot.title = element_text(size = 11, face = "bold", hjust = 0.5),
          legend.position = "bottom", legend.key.width = unit(1.8, "cm"))

  p_sd <- ggplot(df_sd, aes(x, y, fill = value)) +
    geom_raster() +
    scale_fill_viridis_c(option = "inferno", name = "SD") +
    coord_equal(expand = FALSE) +
    labs(title = "Inter-model SD", x = "Longitude", y = "Latitude") +
    theme_minimal(base_size = 10) +
    theme(plot.title = element_text(size = 11, face = "bold", hjust = 0.5),
          legend.position = "bottom", legend.key.width = unit(1.8, "cm"))

  p_cv <- ggplot(df_cv, aes(x, y, fill = value)) +
    geom_raster() +
    scale_fill_viridis_c(option = "magma", name = "CV (%)") +
    coord_equal(expand = FALSE) +
    labs(title = "CV (%)", x = "Longitude", y = "Latitude") +
    theme_minimal(base_size = 10) +
    theme(plot.title = element_text(size = 11, face = "bold", hjust = 0.5),
          legend.position = "bottom", legend.key.width = unit(1.8, "cm"))

  p_combined <- p_mean + p_sd + p_cv +
    plot_annotation(
      title    = bio_labels[var_name],
      subtitle = paste0("Scenario: ", target_scenario, " | 13-GCM ensemble"),
      theme    = theme(
        plot.title    = element_text(size = 14, face = "bold", hjust = 0.5),
        plot.subtitle = element_text(size = 10, hjust = 0.5, colour = "grey40")
      )
    )

  return(p_combined)
}

cat("\n[Fig2] Ensemble mean + SD + CV maps...\n")
for (var in bio_vars) {
  p <- plot_mean_cv_map(var, gcm_ids, raster_list, bio_labels, palette_map[var])
  if (!is.null(p)) {
    fname <- paste0("Fig2_mean_sd_cv_", var, "_", target_scenario)
    ggsave(file.path(output_dir, paste0(fname, ".png")),
           p, width = 18, height = 7, dpi = 300)
    ggsave(file.path(output_dir, paste0(fname, ".pdf")),
           p, width = 18, height = 7)
    cat("  done:", var, "\n")
  }
}


cat("\n[Fig3] Boxplots...\n")

df_box <- do.call(rbind, lapply(bio_vars, function(var) {
  do.call(rbind, lapply(gcm_ids, function(gcm) {
    key <- paste(var, gcm, sep = "|")
    if (key %in% names(raster_list)) {
      vals <- values(raster_list[[key]], na.rm = TRUE)
      if (length(vals) > 5000) {
        set.seed(42)
        vals <- sample(vals, 5000)
      }
      data.frame(
        Variable = var,
        GCM      = gcm_labels[gcm],
        Value    = as.numeric(vals)
      )
    }
  }))
}))

df_box$Variable <- factor(df_box$Variable, levels = bio_vars,
                          labels = c("Bio2\nMean Diurnal Range",
                                     "Bio3\nIsothermality",
                                     "Bio4\nTemp. Seasonality",
                                     "Bio13\nPrecip. Wettest Month"))
df_box$GCM <- factor(df_box$GCM, levels = gcm_labels)

p_box <- ggplot(df_box, aes(x = GCM, y = Value, fill = GCM)) +
  geom_boxplot(outlier.size = 0.3, outlier.alpha = 0.3, linewidth = 0.3) +
  facet_wrap(~ Variable, scales = "free_y", ncol = 2) +
  scale_fill_manual(values = colorRampPalette(brewer.pal(12, "Set3"))(13)) +
  labs(
    title    = "GCM prediction distributions",
    subtitle = paste0("Scenario: ", target_scenario),
    x = NULL, y = "Value"
  ) +
  theme_minimal(base_size = 10) +
  theme(
    plot.title       = element_text(size = 14, face = "bold", hjust = 0.5),
    plot.subtitle    = element_text(size = 10, hjust = 0.5, colour = "grey40"),
    strip.text       = element_text(size = 11, face = "bold"),
    strip.background = element_rect(fill = "grey92", colour = NA),
    axis.text.x      = element_text(angle = 45, hjust = 1, size = 7),
    legend.position  = "none",
    panel.grid.major.x = element_blank()
  )

ggsave(file.path(output_dir, paste0("Fig3_boxplot_", target_scenario, ".png")),
       p_box, width = 14, height = 10, dpi = 300)
ggsave(file.path(output_dir, paste0("Fig3_boxplot_", target_scenario, ".pdf")),
       p_box, width = 14, height = 10)
cat("  done: boxplot\n")


cat("\n[Fig4] Heatmap...\n")

df_heat <- do.call(rbind, lapply(bio_vars, function(var) {
  do.call(rbind, lapply(gcm_ids, function(gcm) {
    key <- paste(var, gcm, sep = "|")
    if (key %in% names(raster_list)) {
      vals <- values(raster_list[[key]], na.rm = TRUE)
      data.frame(Variable = var, GCM = gcm_labels[gcm], Mean = mean(vals))
    }
  }))
}))

df_heat <- df_heat %>%
  group_by(Variable) %>%
  mutate(
    Ensemble_Mean = mean(Mean),
    Anomaly_pct   = (Mean - Ensemble_Mean) / abs(Ensemble_Mean) * 100
  ) %>%
  ungroup()

mat_anomaly_pct <- df_heat %>%
  select(GCM, Variable, Anomaly_pct) %>%
  pivot_wider(names_from = Variable, values_from = Anomaly_pct) %>%
  tibble::column_to_rownames("GCM") %>%
  as.matrix()

png(file.path(output_dir, paste0("Fig4_heatmap_", target_scenario, ".png")),
    width = 8, height = 7, units = "in", res = 300)
pheatmap(
  mat_anomaly_pct,
  color           = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
  breaks          = seq(-max(abs(mat_anomaly_pct), na.rm = TRUE),
                        max(abs(mat_anomaly_pct), na.rm = TRUE),
                        length.out = 101),
  cluster_rows    = TRUE,
  cluster_cols    = FALSE,
  display_numbers = TRUE,
  number_format   = "%.1f",
  fontsize_number = 9,
  fontsize_row    = 10,
  fontsize_col    = 11,
  angle_col       = 45,
  main = paste0("GCM anomaly heatmap (%) — ", target_scenario),
  labels_col = c("Bio2", "Bio3", "Bio4", "Bio13")
)
dev.off()

pdf(file.path(output_dir, paste0("Fig4_heatmap_", target_scenario, ".pdf")),
    width = 8, height = 7)
pheatmap(
  mat_anomaly_pct,
  color           = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
  breaks          = seq(-max(abs(mat_anomaly_pct), na.rm = TRUE),
                        max(abs(mat_anomaly_pct), na.rm = TRUE),
                        length.out = 101),
  cluster_rows    = TRUE,
  cluster_cols    = FALSE,
  display_numbers = TRUE,
  number_format   = "%.1f",
  fontsize_number = 9,
  fontsize_row    = 10,
  fontsize_col    = 11,
  angle_col       = 45,
  main = paste0("GCM anomaly heatmap (%) — ", target_scenario),
  labels_col = c("Bio2", "Bio3", "Bio4", "Bio13")
)
dev.off()
cat("  done: heatmap\n")


cat("\n[Fig5] GCM dendrogram...\n")

common_mask <- raster_list[[paste(bio_vars[1], gcm_ids[1], sep = "|")]]
common_mask <- !is.na(common_mask)

for (var in bio_vars) {
  for (gcm in gcm_ids) {
    key <- paste(var, gcm, sep = "|")
    if (key %in% names(raster_list)) {
      common_mask <- common_mask & !is.na(raster_list[[key]])
    }
  }
}

mask_indices <- which(values(common_mask) == TRUE)
cat("  Common valid pixels:", length(mask_indices), "\n")

if (length(mask_indices) < 10) {
  warning("Too few common valid pixels; skipping dendrogram")
} else {

  global_stats <- list()
  for (var in bio_vars) {
    all_vals <- c()
    for (gcm in gcm_ids) {
      key <- paste(var, gcm, sep = "|")
      if (key %in% names(raster_list)) {
        vals <- values(raster_list[[key]])[mask_indices]
        all_vals <- c(all_vals, vals)
      }
    }
    global_stats[[var]] <- list(mean = mean(all_vals, na.rm = TRUE),
                                sd   = sd(all_vals, na.rm = TRUE))
  }

  gcm_feature_list <- lapply(gcm_ids, function(gcm) {
    feat <- c()
    for (var in bio_vars) {
      key <- paste(var, gcm, sep = "|")
      if (key %in% names(raster_list)) {
        vals <- values(raster_list[[key]])[mask_indices]
        gm  <- global_stats[[var]]$mean
        gsd <- global_stats[[var]]$sd
        if (!is.na(gsd) && gsd > 0) {
          vals_z <- (vals - gm) / gsd
        } else {
          vals_z <- vals - gm
        }
        feat <- c(feat, vals_z)
      }
    }
    return(feat)
  })
  names(gcm_feature_list) <- gcm_labels[gcm_ids]

  feat_lengths <- sapply(gcm_feature_list, length)
  if (length(unique(feat_lengths)) == 1) {
    gcm_matrix <- do.call(rbind, gcm_feature_list)
    dist_mat   <- dist(gcm_matrix, method = "euclidean")
    hc         <- hclust(dist_mat, method = "ward.D2")

    png(file.path(output_dir, paste0("Fig5_dendrogram_", target_scenario, ".png")),
        width = 10, height = 6, units = "in", res = 300)
    par(mar = c(5, 4, 4, 2))
    plot(hc,
         main = paste0("GCM dendrogram (Ward.D2) — ", target_scenario),
         xlab = "", ylab = "Height",
         sub  = "Based on bio2, bio3, bio4, bio13 (cross-GCM z-score)",
         cex  = 0.9, hang = -1)
    rect.hclust(hc, k = 3, border = c("red", "blue", "forestgreen"))
    dev.off()

    pdf(file.path(output_dir, paste0("Fig5_dendrogram_", target_scenario, ".pdf")),
        width = 10, height = 6)
    par(mar = c(5, 4, 4, 2))
    plot(hc,
         main = paste0("GCM dendrogram (Ward.D2) — ", target_scenario),
         xlab = "", ylab = "Height",
         sub  = "Based on bio2, bio3, bio4, bio13 (cross-GCM z-score)",
         cex  = 0.9, hang = -1)
    rect.hclust(hc, k = 3, border = c("red", "blue", "forestgreen"))
    dev.off()

    cat("  done: dendrogram\n")
  } else {
    warning("Feature vector lengths differ across GCMs after common masking")
  }
}


cat("\n[Summary] Generating statistics table...\n")

summary_table <- do.call(rbind, lapply(bio_vars, function(var) {
  do.call(rbind, lapply(gcm_ids, function(gcm) {
    key <- paste(var, gcm, sep = "|")
    if (key %in% names(raster_list)) {
      vals <- values(raster_list[[key]], na.rm = TRUE)
      data.frame(
        Scenario = target_scenario,
        Variable = var,
        GCM_ID   = gcm,
        GCM_Name = gcm_labels[gcm],
        Mean     = round(mean(vals), 3),
        Median   = round(median(vals), 3),
        SD       = round(sd(vals), 3),
        Min      = round(min(vals), 3),
        Max      = round(max(vals), 3),
        CV_pct   = round(sd(vals) / abs(mean(vals)) * 100, 2)
      )
    }
  }))
}))

write.csv(summary_table,
          file.path(output_dir, paste0("summary_", target_scenario, ".csv")),
          row.names = FALSE)

cat("  done: summary table\n")
cat("\n========================================\n")
cat("  All outputs saved to:", output_dir, "\n")
cat("========================================\n")
