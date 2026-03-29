rm(list = ls())
gc()

need_pkgs <- c("readxl", "terra")
invisible(lapply(need_pkgs, function(p) {
    if (!requireNamespace(p, quietly = TRUE))
        stop(sprintf("Missing package: %s; please run install.packages('%s')", p, p))
    library(p, character.only = TRUE)
}))

options(stringsAsFactors = FALSE)
terraOptions(progress = 1)

n_gcm     <- 13
gcm_names <- paste0("GCM", seq_len(n_gcm))
scenarios <- c("ssp126", "ssp245", "ssp585")
periods   <- c("2030s",  "2050s",  "2070s")

kge_ref  <- 1 - sqrt(2)
eps_zero <- .Machine$double.eps
eps_cv   <- 1.0

hist_files <- list(
    Pr    = "D:/小论文出图汇总/不确定分析/泰勒图原始数据/降水/Pr.xlsx",
    Tmean = "D:/小论文出图汇总/不确定分析/泰勒图原始数据/平均气温/Tmean.xlsx",
    Tmax  = "D:/小论文出图汇总/不确定分析/泰勒图原始数据/最大气温/Tmax.xlsx",
    Tmin  = "D:/小论文出图汇总/不确定分析/泰勒图原始数据/最低气温/Tmin.xlsx"
)

future_base_dir <- "D:/wendang/ArcGIS/Uncertainty Analysis/P/GCMs"
out_dir         <- "D:/wendang/ArcGIS/Uncertainty Analysis/P/KGE_weighted_results"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

read_hist_excel <- function(path, gcm_names) {

    if (!file.exists(path))
        stop(sprintf("Historical Excel not found: %s", path))

    sheets <- excel_sheets(path)
    if (length(sheets) < 1)
        stop(sprintf("No sheets in Excel file: %s", path))

    df        <- as.data.frame(read_excel(path, sheet = sheets[1]))
    names(df) <- trimws(names(df))

    required_cols <- c("Year", "Obs", gcm_names)
    missing_cols  <- setdiff(required_cols, names(df))
    if (length(missing_cols) > 0)
        stop(sprintf("File %s missing required columns: %s",
                     path, paste(missing_cols, collapse = ", ")))

    df <- df[, required_cols, drop = FALSE]
    df[] <- lapply(df, function(x) suppressWarnings(as.numeric(x)))

    if (anyNA(df$Year))
        stop(sprintf("Non-numeric values in Year column: %s", path))
    if (anyDuplicated(df$Year) > 0)
        stop(sprintf("Duplicate years found: %s", path))

    df <- df[order(df$Year), , drop = FALSE]

    if (nrow(df) < 3)
        stop(sprintf("Fewer than 3 valid rows in: %s", path))

    df
}

calc_one_variable_stats <- function(df, var_name, gcm_names, kge_ref) {

    out_list <- lapply(gcm_names, function(gcm) {

        cc  <- complete.cases(df[, c("Obs", gcm)])
        obs <- df$Obs[cc]
        sim <- df[[gcm]][cc]
        n   <- length(obs)

        if (n < 3)
            stop(sprintf("Variable %s / %s has fewer than 3 valid samples", var_name, gcm))

        mu_obs <- mean(obs)
        mu_sim <- mean(sim)
        sd_obs <- sd(obs)
        sd_sim <- sd(sim)

        if (is.na(sd_obs) || sd_obs < eps_zero)
            stop(sprintf("Variable %s observed SD is near zero", var_name))
        if (is.na(mu_obs) || abs(mu_obs) < eps_zero)
            stop(sprintf("Variable %s observed mean is near zero", var_name))

        cor_val <- suppressWarnings(cor(sim, obs))
        if (is.na(cor_val))
            stop(sprintf("Variable %s / %s correlation is NA", var_name, gcm))

        alpha_val <- sd_sim  / sd_obs
        beta_val  <- mu_sim  / mu_obs

        bias_val  <- mu_sim  - mu_obs
        rmse_val  <- sqrt(mean((sim - obs)^2))
        crmse_val <- sqrt(mean(((sim - mu_sim) - (obs - mu_obs))^2))

        kge_val <- 1 - sqrt((cor_val   - 1)^2 +
                             (alpha_val - 1)^2 +
                             (beta_val  - 1)^2)

        score_val <- max(kge_val - kge_ref, 0)

        data.frame(
            Variable    = var_name,
            Model       = gcm,
            N           = n,
            Mean_Obs    = mu_obs,
            Mean_GCM    = mu_sim,
            Std_Obs     = sd_obs,
            Std_Dev     = sd_sim,
            Correlation = cor_val,
            RMSE        = rmse_val,
            CRMSE       = crmse_val,
            Bias        = bias_val,
            Alpha       = alpha_val,
            Beta        = beta_val,
            KGE         = kge_val,
            Score       = score_val,
            stringsAsFactors = FALSE
        )
    })

    do.call(rbind, out_list)
}

calc_final_weights <- function(all_stats, gcm_names) {

    score_mean <- aggregate(Score ~ Model, data = all_stats,
                            FUN = mean, na.rm = TRUE,
                            na.action = na.pass)

    score_mean <- score_mean[match(gcm_names, score_mean$Model), , drop = FALSE]

    missing_gcms <- gcm_names[is.na(score_mean$Score)]
    if (length(missing_gcms) > 0)
        stop(sprintf("Missing composite scores for: %s",
                     paste(missing_gcms, collapse = ", ")))

    total_score <- sum(score_mean$Score)
    if (total_score <= 0)
        stop("Total composite score <= 0; cannot normalise to weights")

    score_mean$Weight <- score_mean$Score / total_score
    rownames(score_mean) <- NULL
    score_mean
}

get_future_tif_path <- function(base_dir, gcm_index, scenario, period) {
    file.path(
        base_dir,
        as.character(gcm_index),
        sprintf("GCM%d_%s_%s_avg.tif", gcm_index, scenario, period)
    )
}

load_and_check_rasters <- function(paths, gcm_names) {

    missing_files <- paths[!file.exists(paths)]
    if (length(missing_files) > 0)
        stop(sprintf("Future TIF files not found:\n%s",
                     paste(missing_files, collapse = "\n")))

    raster_list <- lapply(paths, rast)
    ref <- raster_list[[1]]

    for (i in seq_along(raster_list)[-1]) {
        ok <- compareGeom(
            ref, raster_list[[i]],
            stopOnError = FALSE,
            crs    = TRUE,
            ext    = TRUE,
            rowcol = TRUE,
            res    = TRUE
        )
        if (!isTRUE(ok))
            stop(sprintf("Raster geometry mismatch: %s", paths[i]))
    }

    s        <- do.call(c, raster_list)
    names(s) <- gcm_names
    s
}

process_one_combo <- function(base_dir, scenario, period,
                              weights_df, out_dir, eps_cv, gcm_names) {

    tif_paths <- vapply(
        seq_along(gcm_names),
        function(i) get_future_tif_path(base_dir, i, scenario, period),
        FUN.VALUE = character(1)
    )

    s <- load_and_check_rasters(tif_paths, gcm_names)

    w <- weights_df$Weight[match(gcm_names, weights_df$Model)]
    if (anyNA(w))
        stop(sprintf("Weight-GCM name mismatch: %s_%s", scenario, period))
    if (abs(sum(w) - 1) > 1e-8)
        stop("Final weights do not sum to 1")

    M <- length(w)

    weighted_mean <- s[[1]] * w[1]
    for (m in 2:M) {
        weighted_mean <- weighted_mean + s[[m]] * w[m]
    }

    weighted_var <- (s[[1]] - weighted_mean)^2 * w[1]
    for (m in 2:M) {
        weighted_var <- weighted_var + (s[[m]] - weighted_mean)^2 * w[m]
    }
    weighted_sd <- sqrt(weighted_var)

    abs_mean    <- abs(weighted_mean)
    weighted_cv <- (weighted_sd / abs_mean) * 100
    weighted_cv[abs_mean < eps_cv] <- NA

    tag      <- sprintf("%s_%s", scenario, period)
    out_mean <- file.path(out_dir, sprintf("KGE_weighted_mean_%s.tif", tag))
    out_sd   <- file.path(out_dir, sprintf("KGE_weighted_sd_%s.tif",   tag))
    out_cv   <- file.path(out_dir, sprintf("KGE_weighted_cv_%s.tif",   tag))

    writeRaster(weighted_mean, out_mean, overwrite = TRUE)
    writeRaster(weighted_sd,   out_sd,   overwrite = TRUE)
    writeRaster(weighted_cv,   out_cv,   overwrite = TRUE)

    data.frame(Scenario   = scenario,
               Period     = period,
               MeanRaster = out_mean,
               SDRaster   = out_sd,
               CVRaster   = out_cv,
               stringsAsFactors = FALSE)
}

make_wide <- function(df, val_col) {
    reshape(
        df[, c("Variable", "Model", val_col)],
        timevar   = "Variable",
        idvar     = "Model",
        direction = "wide"
    )
}

# --- Main ---

cat(strrep("=", 60), "\n")
cat("Step 8.1: Read historical Excel for all 4 variables and compute KGE\n")
cat(strrep("=", 60), "\n")

all_stats <- do.call(rbind, lapply(names(hist_files), function(var_name) {
    cat(sprintf("  Processing variable: %s\n", var_name))
    df_var <- read_hist_excel(hist_files[[var_name]], gcm_names)
    calc_one_variable_stats(df_var, var_name, gcm_names, kge_ref)
}))
rownames(all_stats) <- NULL

n_expected <- length(hist_files) * n_gcm
if (nrow(all_stats) != n_expected)
    stop(sprintf("Row count mismatch: expected %d, got %d",
                 n_expected, nrow(all_stats)))

cat(sprintf("\n  Validation passed: %d variables x %d GCMs = %d rows\n",
            length(hist_files), n_gcm, nrow(all_stats)))

vars_in_stats <- unique(all_stats$Variable)
cat(sprintf("  Variables used for weighting: %s\n\n",
            paste(vars_in_stats, collapse = ", ")))

hist_stats_csv <- file.path(out_dir, "Historical_KGE_details_by_variable.csv")
write.csv(all_stats, hist_stats_csv, row.names = FALSE)
cat(sprintf("Historical detail table saved:\n  %s\n\n", hist_stats_csv))

cat(strrep("=", 60), "\n")
cat("Step 8.2: Equal-weight average of 4-variable Scores -> final weights\n")
cat(strrep("=", 60), "\n")

final_weights <- calc_final_weights(all_stats, gcm_names)
weights_csv   <- file.path(out_dir, "Final_GCM_weights_KGE.csv")
write.csv(final_weights, weights_csv, row.names = FALSE)

cat("\nFinal weights:\n")
print(final_weights)
cat(sprintf("\n  Weight sum check: %.10f (should be 1.0)\n", sum(final_weights$Weight)))
cat(sprintf("  Weights saved: %s\n\n", weights_csv))

cat(strrep("=", 60), "\n")
cat("Step 8.3: Export auxiliary check tables (KGE wide + Score wide)\n")
cat(strrep("=", 60), "\n")

write.csv(make_wide(all_stats, "KGE"),
          file.path(out_dir, "KGE_wide_by_model.csv"),   row.names = FALSE)
write.csv(make_wide(all_stats, "Score"),
          file.path(out_dir, "Score_wide_by_model.csv"), row.names = FALSE)
cat("KGE and Score wide tables saved.\n\n")

cat(strrep("=", 60), "\n")
cat("Step 8.4: Weighted ensemble of future precipitation rasters\n")
cat("  Base dir: ", future_base_dir, "\n")
cat("  Combinations: 3 scenarios x 3 periods = 9\n")
cat(strrep("=", 60), "\n")

combos <- expand.grid(scenario = scenarios, period = periods,
                      stringsAsFactors = FALSE)

raster_index <- do.call(rbind, lapply(seq_len(nrow(combos)), function(i) {
    scn <- combos$scenario[i]
    prd <- combos$period[i]
    cat(sprintf("  Processing: %s - %s\n", scn, prd))
    process_one_combo(
        base_dir   = future_base_dir,
        scenario   = scn,
        period     = prd,
        weights_df = final_weights,
        out_dir    = out_dir,
        eps_cv     = eps_cv,
        gcm_names  = gcm_names
    )
}))
rownames(raster_index) <- NULL

raster_index_csv <- file.path(out_dir, "Output_raster_index.csv")
write.csv(raster_index, raster_index_csv, row.names = FALSE)
cat(sprintf("\nRaster index saved:\n  %s\n\n", raster_index_csv))

cat(strrep("=", 60), "\n")
cat("All done!\n\n")
cat(sprintf("  1. Read %d historical variables (%s)\n",
            length(hist_files), paste(names(hist_files), collapse = "/")))
cat(sprintf("  2. Computed KGE -> Score for %d variable-GCM pairs\n", nrow(all_stats)))
cat(sprintf("  3. Equal-weight average across 4 variables -> composite score\n"))
cat(sprintf("  4. Normalised to weights (sum = %.10f)\n", sum(final_weights$Weight)))
cat(sprintf("  5. Pixel-wise weighted statistics for 9 scenario-period combos\n"))
cat(sprintf("  6. Output: %d TIF files (mean/sd/cv per combo)\n",
            nrow(raster_index) * 3))
cat(sprintf("\nOutput directory: %s\n", out_dir))
cat(strrep("=", 60), "\n")
