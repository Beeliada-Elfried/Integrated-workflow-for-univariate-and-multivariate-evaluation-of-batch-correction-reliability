###################################################################################################################################################################
#######################Function for the estimation of the convex hull based visualization,and intra,inter and dispersion index ####################################
###################################################################################################################################################################

# ---- [1] Verification / Installation of the packages ----
required_packages <- c("ggplot2", "qpdf")
installed <- required_packages %in% rownames(installed.packages())
if (any(!installed)) {
  install.packages(required_packages[!installed])
}
lapply(required_packages, library, character.only = TRUE)

# ---- [2] Generic function for convex hull ----
calculate_convex_indicators <- function(data, met, batch_col, order_col, impute_method, show_points, label_prefix) {
  d <- data[, c(batch_col, order_col, met)]
  colnames(d) <- c("Batch", "InjectionOrder", "Metabolite")
  d <- d[!is.na(d$InjectionOrder), ]
  
  hull_data_list <- list()
  kept_batches <- c()
  
  for (b in unique(d$Batch)) {
    batch_data <- d[d$Batch == b, ]
    if (sum(!is.na(batch_data$Metabolite)) < 3) {
      if (impute_method == "mean") {
        val <- mean(batch_data$Metabolite, na.rm = TRUE)
        batch_data$Metabolite[is.na(batch_data$Metabolite)] <- val
      } else if (impute_method == "median") {
        val <- median(batch_data$Metabolite, na.rm = TRUE)
        batch_data$Metabolite[is.na(batch_data$Metabolite)] <- val
      } else {
        next
      }
    }
    
    if (nrow(batch_data) >= 3) {
      idx <- chull(batch_data$InjectionOrder, batch_data$Metabolite)
      hull_data_list[[b]] <- batch_data[c(idx, idx[1]), ]
      kept_batches <- c(kept_batches, b)
    }
  }
  
  intraB_area <- 0
  interB_area <- 0
  
  for (b in kept_batches) {
    h <- hull_data_list[[b]]
    x <- h$InjectionOrder
    y <- h$Metabolite
    intraB_area <- intraB_area + 0.5 * abs(sum(x * c(y[-1], y[1]) - c(x[-1], x[1]) * y))
  }
  
  all_hull_points <- do.call(rbind, hull_data_list)
  if (nrow(all_hull_points) >= 3) {
    idx_inter <- chull(all_hull_points$InjectionOrder, all_hull_points$Metabolite)
    inter_hull <- all_hull_points[c(idx_inter, idx_inter[1]), ]
    x <- inter_hull$InjectionOrder
    y <- inter_hull$Metabolite
    interB_area <- 0.5 * abs(sum(x * c(y[-1], y[1]) - c(x[-1], x[1]) * y))
  }
  
  ratio <- intraB_area / (interB_area + 1)
  
  indicators <- data.frame(
    Metabolite = met,
    IntraB = intraB_area,
    InterB = interB_area,
    Ratio = ratio
  )
  
  # Creation of the graphics
  plot <- ggplot(d[d$Batch %in% kept_batches, ], aes(x = InjectionOrder, y = Metabolite, color = Batch)) +
    geom_point(size = ifelse(show_points, 2, 0)) +
    geom_polygon(data = do.call(rbind, hull_data_list),
                 aes(x = InjectionOrder, y = Metabolite, group = Batch, fill = Batch),
                 alpha = 0.2, color = NA,
                 inherit.aes = FALSE) +
    labs(
      title = paste0(label_prefix, "Convex Hull - ", met),
      subtitle = paste0("IntraB = ", round(intraB_area, 2), 
                        ", InterB = ", round(interB_area, 2),
                        ", Ratio = ", round(ratio, 2)),
      x = "Injection Order",
      y = paste("Intensity -", met)
    ) +
    theme_minimal()
  
  return(list(indicators = indicators, plot = plot))
}

# ---- [3] Fonction unique combinée globale et batch-wise ----
analyze_metabolites_convex_combined <- function(data,
                                                metabolite_columns,
                                                batch_col = "Batch",
                                                injection_order_col = "InjectionOrder",
                                                impute_if_needed = "none",  # "none", "mean", "median"
                                                mode = c("global", "batchwise"),
                                                show_points = TRUE,
                                                export_indicators = TRUE,
                                                export_path = NULL,
                                                save_pdf = TRUE,
                                                pdf_width = 7,
                                                pdf_height = 5) {
  mode <- match.arg(mode)
  
  # Define default export path
  if (is.null(export_path)) {
    export_path <- paste0("convex_outputs_", mode)
  }
  if (!dir.exists(export_path)) dir.create(export_path, recursive = TRUE)
  
  # Verifications
  if (!all(metabolite_columns %in% colnames(data))) stop("One or multiple metabolites missing.")
  if (!batch_col %in% colnames(data)) stop("batch column missing.")
  if (!injection_order_col %in% colnames(data)) stop("Injection order column missing")
  
  # if mode batchwise, create columns BatchwiseOrder
  if (mode == "batchwise") {
    data$BatchwiseOrder <- NA_integer_
    for (b in unique(data[[batch_col]])) {
      idx <- which(data[[batch_col]] == b)
      data$BatchwiseOrder[idx] <- seq_along(idx)
    }
    order_col_use <- "BatchwiseOrder"
  } else {
    order_col_use <- injection_order_col
  }
  
  indicators_list <- list()
  pdf_files <- c()
  
  for (met in metabolite_columns) {
    res <- calculate_convex_indicators(
      data = data,
      met = met,
      batch_col = batch_col,
      order_col = order_col_use,
      impute_method = impute_if_needed,
      show_points = show_points,
      label_prefix = paste0(toupper(substr(mode,1,1)), substr(mode,2,nchar(mode)), " - ")
    )
    
    indicators_list[[met]] <- res$indicators
    
    if (save_pdf) {
      pdf_file <- file.path(export_path, paste0(mode, "_ConvexHull_", met, ".pdf"))
      pdf(pdf_file, width = pdf_width, height = pdf_height)
      print(res$plot)
      dev.off()
      pdf_files <- c(pdf_files, pdf_file)
    }
  }
  
  # Merged the PDFsinto a unique file
  if (save_pdf && length(pdf_files) > 1) {
    combined_pdf <- file.path(export_path, paste0(mode, "_ConvexHull_Combined.pdf"))
    qpdf::pdf_combine(input = pdf_files, output = combined_pdf)
    message("combined PDF created : ", combined_pdf)
  }
  
  all_indicators <- do.call(rbind, indicators_list)
  
  if (export_indicators) {
    indicators_file <- file.path(export_path, paste0(mode, "_indicators.csv"))
    write.csv(all_indicators, indicators_file, row.names = FALSE)
    message("Exported indicators : ", indicators_file)
  }
  
  return(all_indicators)
}

###########################################################################################################################
###########Application of the functions on the difference reference compound, before and after batch correction ###########
###########################################################################################################################
Without_target_Correction <- as.data.frame(Without_target_Correction)## The dataset without correction
Combat_target_Corrected   <- as.data.frame(Combat_target_Corrected)## The dataset corrected using the Combat
LOESS_target_Corrected    <- as.data.frame(LOESS_target_Corrected) ## The dataset corrected using the LOESS approach

#####Metabolites names:  all the dataset have the same names so we extract it once
var_names_target <-names(Without_target_Correction[,c(6:ncol(Without_target_Correction))])## In our context the metabolites start from columns 6

#1--------------- Without correction------------------------
analyze_metabolites_convex_combined (data=Without_target_Correction,
                                                var_names2,
                                                batch_col = "batch",
                                                injection_order_col = "InjectionOrder",
                                                impute_if_needed = "median",
                                                mode = "global",
                                                show_points = FALSE,
                                                export_indicators = TRUE,
                                                export_path = NULL,
                                                save_pdf = TRUE,
                                                pdf_width = 7,
                                                pdf_height = 5)
#2------------------- With Combat correction------------------------
analyze_metabolites_convex_combined (data=Combat_target_Correction,
                                     var_names,
                                     batch_col = "batch",
                                     injection_order_col = "InjectionOrder",
                                     impute_if_needed = "median",
                                     mode = "global",
                                     show_points = FALSE,
                                     export_indicators = TRUE,
                                     export_path = NULL,
                                     save_pdf = TRUE,
                                     pdf_width = 7,
                                     pdf_height = 5)

#3-------------------- With Combat correction-----------------------
analyze_metabolites_convex_combined (data=LOESS_target_Correction,
                                     var_names,
                                     batch_col = "batch",
                                     injection_order_col = "InjectionOrder",
                                     impute_if_needed = "median",
                                     mode = "global",
                                     show_points = FALSE,
                                     export_indicators = TRUE,
                                     export_path = NULL,
                                     save_pdf = TRUE,
                                     pdf_width = 7,
                                     pdf_height = 5)