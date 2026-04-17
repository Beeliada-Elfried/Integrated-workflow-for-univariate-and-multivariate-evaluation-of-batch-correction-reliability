
#########################################Dataset ######################################################
Without_target_Correction <- as.data.frame(Without_target_Correction)## The dataset without correction
Combat_target_Corrected   <- as.data.frame(Combat_target_Corrected)## The dataset corrected using the Combat
LOESS_target_Corrected    <- as.data.frame(LOESS_target_Corrected) ## The dataset corrected using the LOESS approach

####################################################################################################
############################### Coefficient of variation ###########################################
####################################################################################################

##------------------------ The Function ------------------------
compute_and_export_cv <- function(data,
                                  file_prefix = "cv_results",
                                  na_strategy = c("mean", "median", "exclude"),
                                  output_dir = ".") {
  na_strategy <- match.arg(na_strategy)
  
  # Automatic conversion of columns to numeric if possible/needed
  data <- data.frame(lapply(data, function(col) {
    if (is.factor(col) || is.character(col)) {
      suppressWarnings(as.numeric(as.character(col)))
    } else {
      col
    }
  }))
  
  # Function for the treatment of the NA
  handle_na <- function(x) {
    if (!is.numeric(x)) return(NA)
    if (all(is.na(x))) return(NA)
    if (na_strategy == "mean") {
      x[is.na(x)] <- mean(x, na.rm = TRUE)
    } else if (na_strategy == "median") {
      x[is.na(x)] <- median(x, na.rm = TRUE)
    } else if (na_strategy == "exclude") {
      x <- na.omit(x)
    }
    return(x)
  }
  
  # Calculate the coefficient of variation.
  calculate_cv <- function(x) {
    x <- handle_na(x)
    if (length(x) == 0 || is.na(mean(x)) || mean(x) == 0) return(NA)
    (sd(x) / mean(x)) * 100
  }
  
  #Applying the function for CV astimation to the numeric columns
  cv_values <- sapply(data, function(column) {
    if (is.numeric(column)) {
      calculate_cv(column)
    } else {
      NA
    }
  })
  
  # Results as data frame
  cv_df <- data.frame(Column = names(cv_values), CV = round(cv_values, 2))
  
  # Generate a name with timestamp
  timestamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
  random_id <- sample(1000:9999, 1)
  filename <- paste0(file_prefix, "_", timestamp, "_", random_id, ".csv")
  filepath <- file.path(output_dir, filename)
  
  # Exporter
  write.csv(cv_df, file = filepath, row.names = FALSE)
  
  # Retourner the saving path and the results
  message("Fichier exporté : ", filepath)
  return(cv_df)
}


##------------------------ Application of the function ------------------------

cv_without_C_target__output <- compute_and_export_cv(Without_target_Correction,
                                   file_prefix = "Without_correction_CV")

cv_Combat_C_target_output <- compute_and_export_cv(Combat_target_Correction,
                                   file_prefix = "Combat_correction_CV")

cv_LOESS_C_target_output <- compute_and_export_cv(LOESS_target_Correction,
                                            file_prefix = "LOESS_correction_CV")