#########################################Format ######################################################
Without_Correction <- as.data.frame(Without_Correction)## The dataset without correction
Combat_Corrected   <- as.data.frame(Combat_Corrected)## The dataset corrected using the Combat
LOESS_Corrected    <- as.data.frame(LOESS_Corrected) ## The dataset corrected using the LOESS approach


# Fonction principale compute_BCI (mode: individual, intra, inter, all)

compute_BCI <- function(data,
                        batch_col = NULL,
                        mode = c("individual", "intra", "inter", "all"),
                        variance_threshold = 0.95,
                        center_method_individual = c("global", "batch"),
                        center_method_inter = c("mean", "median"),
                        ref_batch = NULL,
                        save_csv = TRUE,
                        prefix = "BCI") {
  if (!requireNamespace("corpcor", quietly = TRUE)) stop("Le package 'corpcor' est requis.")
  
  mode <- match.arg(mode)
  center_method_individual <- match.arg(center_method_individual)
  center_method_inter <- match.arg(center_method_inter)
  
  # Prétraitement (imputation + PCA)
  numeric_cols <- sapply(data, is.numeric)
  data[, numeric_cols] <- lapply(data[, numeric_cols], function(x) {
    x[is.na(x)] <- median(x, na.rm = TRUE)
    return(x)
  })
  pca_result <- stats::prcomp(data[, numeric_cols], scale. = TRUE)
  cum_var <- cumsum(pca_result$sdev^2 / sum(pca_result$sdev^2))
  n_comp <- which(cum_var >= variance_threshold)[1]
  pca_data <- as.data.frame(pca_result$x[, 1:n_comp, drop = FALSE])
  if (!is.null(batch_col)) pca_data[[batch_col]] <- data[[batch_col]]
  
  # Sous-fonctions internes
  compute_individual <- function(ref = c("global", "batch")) {
    ref <- match.arg(ref)
    dist_all <- data.frame()
    
    if (ref == "global") {
      center <- apply(pca_data[, 1:n_comp], 2, median)
      cov_matrix <- tryCatch({
        cov_mat <- stats::cov(pca_data[, 1:n_comp])
        if (det(cov_mat) <= .Machine$double.eps) stop("Singular matrix")
        cov_mat
      }, error = function(e) corpcor::cov.shrink(pca_data[, 1:n_comp]))
      
      mah <- stats::mahalanobis(pca_data[, 1:n_comp], center = center, cov = cov_matrix)
      dist_all <- data.frame(ID = seq_len(nrow(pca_data)),
                             Group = if (!is.null(batch_col)) pca_data[[batch_col]] else "Global",
                             Mahalanobis_Distance = mah,
                             Reference = "Global")
      
    } else {
      batch_list <- split(pca_data, pca_data[[batch_col]])
      for (b in names(batch_list)) {
        subset <- batch_list[[b]][, 1:n_comp]
        center <- apply(subset, 2, median)
        cov_matrix <- tryCatch({
          cov_mat <- stats::cov(subset)
          if (det(cov_mat) <= .Machine$double.eps) stop("Singular matrix")
          cov_mat
        }, error = function(e) corpcor::cov.shrink(subset))
        
        mah <- stats::mahalanobis(subset, center = center, cov = cov_matrix)
        dist_df_b <- data.frame(ID = seq_len(nrow(subset)), Group = b,
                                Mahalanobis_Distance = mah, Reference = "Batch")
        dist_all <- rbind(dist_all, dist_df_b)
      }
    }
    return(dist_all)
  }
  
  compute_intra <- function() {
    batch_list <- split(pca_data, pca_data[[batch_col]])
    summary_df <- data.frame()
    intra_values <- c()
    for (b in names(batch_list)) {
      subset <- batch_list[[b]][, 1:n_comp, drop = FALSE]
      center <- apply(subset, 2, median)
      cov_matrix <- tryCatch({
        cov_mat <- stats::cov(subset)
        if (det(cov_mat) <= .Machine$double.eps) stop("Singular matrix")
        cov_mat
      }, error = function(e) corpcor::cov.shrink(subset))
      
      mah <- stats::mahalanobis(subset, center = center, cov = cov_matrix)
      weights <- rep(1, length(mah))
      BCI_value <- sum(weights * mah) / sum(weights)
      intra_values <- c(intra_values, BCI_value)
      summary_df <- rbind(summary_df, data.frame(Batch = b, Intra_BCI = BCI_value))
    }
    global_median <- median(intra_values)
    global_mean <- mean(intra_values)
    summary_df <- rbind(summary_df,
                        data.frame(Batch = "Global_Median", Intra_BCI = global_median),
                        data.frame(Batch = "Global_Mean", Intra_BCI = global_mean))
    return(summary_df)
  }
  
  compute_inter <- function(center_method, ref_batch) {
    bary_list <- by(pca_data[, 1:n_comp], pca_data[[batch_col]], function(df) {
      if (center_method == "mean") colMeans(df) else apply(df, 2, median)
    })
    bary_df <- do.call(rbind, bary_list)
    rownames(bary_df) <- names(bary_list)
    
    cov_matrix <- tryCatch({
      cov_mat <- stats::cov(bary_df)
      if (det(cov_mat) <= .Machine$double.eps) stop("Singular matrix")
      cov_mat
    }, error = function(e) corpcor::cov.shrink(bary_df))
    
    ref <- bary_df[ref_batch, ]
    mah <- stats::mahalanobis(bary_df, center = ref, cov = cov_matrix)
    dist_df <- data.frame(Batch = rownames(bary_df),
                          Mahalanobis_Distance = mah,
                          Reference = rownames(bary_df) == ref_batch)
    
    # ✅ Ajout médiane et moyenne des distances inter
    dist_df <- rbind(dist_df,
                     data.frame(Batch = "Global_Median",
                                Mahalanobis_Distance = median(mah),
                                Reference = NA),
                     data.frame(Batch = "Global_Mean",
                                Mahalanobis_Distance = mean(mah),
                                Reference = NA))
    
    return(dist_df)
  }
  
  distances <- list()
  
  if (mode %in% c("individual", "all")) {
    distances$individual <- compute_individual(center_method_individual)
  }
  
  if (mode %in% c("intra", "all")) {
    distances$intra <- compute_intra()
  }
  
  if (mode %in% c("inter", "all")) {
    if (is.null(ref_batch)) {
      batch_names <- unique(pca_data[[batch_col]])
      ref_batch <- batch_names[1]
    }
    distances$inter <- compute_inter(center_method_inter, ref_batch)
  }
  
  if (save_csv) {
    for (k in intersect(c("individual", "intra", "inter"), names(distances))) {
      dfile <- file.path(getwd(), paste0(prefix, "_", k, "_Distances_", format(Sys.Date(), "%Y%m%d"), ".csv"))
      utils::write.csv(distances[[k]], dfile, row.names = FALSE)
      message("✅ Fichier ", k, " enregistré : ", dfile)
    }
  }
  
  return(distances)
}


####################################################################################################
############################################Application of the functions#############################
#####################################################################################################
###----------------1)Estimation of the BCI & Plot before correction -----------------------------
BCI_WIthout_correction <- compute_BCI(Without_Correction,
                        batch_col = "batch",
                        mode =  "all",
                        variance_threshold = 0.95,
                        center_method_individual = c("global", "batch"),
                        center_method_inter = c("mean", "median"),
                        ref_batch = NULL,
                        save_csv = TRUE,
                        prefix = "BCI_WithoutC")

###----------------2) Estimation of the BCI & Plot after Combat correction -----------------------------
BCI_Combat_correction <- compute_BCI(Combat_Correction,
                                      batch_col = "batch",
                                      mode =  "all",
                                      variance_threshold = 0.95,
                                      center_method_individual = c("global", "batch"),
                                      center_method_inter = c("mean", "median"),
                                      ref_batch = NULL,
                                      save_csv = TRUE,
                                      prefix = "BCI_Combat")

###----------------3) Estimation of the BCI & Plot after LOESS correction -----------------------------
BCI_LOESS_correction <- compute_BCI(LOESS_Correction,
                                      batch_col = "batch",
                                      mode =  "all",
                                      variance_threshold = 0.95,
                                      center_method_individual = c("global", "batch"),
                                      center_method_inter = c("mean", "median"),
                                      ref_batch = NULL,
                                      save_csv = TRUE,
                                      prefix = "BCI_LOESS")