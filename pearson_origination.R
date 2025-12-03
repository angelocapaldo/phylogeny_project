# Install required packages if not already installed
if (!require("tidyverse", quietly = TRUE)) {
  install.packages("tidyverse")
}

# Load required packages
library(tidyverse)

# Set working directory
setwd("D:/documentos/pal/philogen")

# Read temperature and bathymetry data
temp_data_path <- "D:/documentos/pal/philogen/temp_cretaceous.csv"
bath_data_path <- "D:/documentos/pal/philogen/bathimetry_cret.csv"
temp_data <- read.csv(temp_data_path)
bath_data <- read.csv(bath_data_path)

# Ensure numeric columns are properly converted
temp_data$Age_Ma <- as.numeric(as.character(temp_data$Age_Ma))
temp_data$Temperature_C <- as.numeric(as.character(temp_data$Temperature_C))
bath_data$Time_Ma <- as.numeric(as.character(bath_data$Time_Ma))
bath_data$Sea_Level_m_above_Present <- as.numeric(as.character(bath_data$Sea_Level_m_above_Present))

# Remove any rows with NA values in critical columns
temp_data <- temp_data[!is.na(temp_data$Age_Ma) & !is.na(temp_data$Temperature_C), ]
bath_data <- bath_data[!is.na(bath_data$Time_Ma) & !is.na(bath_data$Sea_Level_m_above_Present), ]

# Prepare temperature and sea level data for correlation
# Match to origination data by stage midpoint (mid_ma)
cat("\nPreparing temperature and sea level data for correlation analysis.\n")

# Create a data frame with temperature and sea level values at the midpoints of each stage
env_data_by_stage <- origination_data %>%
  select(stage, mid_ma) %>%
  mutate(mid_ma = as.numeric(as.character(mid_ma))) %>%
  mutate(
    temperature = sapply(mid_ma, function(age) {
      age <- as.numeric(age)
      closest_idx <- which.min(abs(temp_data$Age_Ma - age))
      temp_data$Temperature_C[closest_idx]
    }),
    sea_level = sapply(mid_ma, function(age) {
      age <- as.numeric(age)
      closest_idx <- which.min(abs(bath_data$Time_Ma - age))
      bath_data$Sea_Level_m_above_Present[closest_idx]
    })
  ) %>%
  group_by(stage) %>%
  summarize(
    temperature = mean(temperature, na.rm = TRUE),
    sea_level = mean(sea_level, na.rm = TRUE)
  )

# Check environmental data
cat("\nTemperature and sea level data by stage:\n")
print(env_data_by_stage)

# Merge with origination data
cat("\nMerging origination data with temperature and sea level data by stage.\n")
data_for_correlation <- origination_data %>%
  select(stage, n_orig) %>%
  rename(Origination = n_orig) %>%
  inner_join(env_data_by_stage, by = "stage")

# Check merged data
cat("\nMerged data for correlation analysis (origination, temperature, sea level):\n")
print(data_for_correlation)

# Define output directory
output_dir <- "D:/documentos/pal/philogen"
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
  cat("\nCreated output directory:", output_dir, "\n")
}

# Function to perform and interpret Pearson's correlation test
perform_correlation_test <- function(x, y, x_name, y_name, direction = "direct") {
  cat("\nPerforming Pearson's correlation test between", x_name, "and", y_name, "\n")
  cat("Testing for", direction, "correlation (", 
      ifelse(direction == "direct", paste0("higher ", x_name, " with higher ", y_name),
             paste0("higher ", x_name, " with lower ", y_name)), ")\n")
  
  if (sum(!is.na(x)) > 1 && sum(!is.na(y)) > 1) {
    cor_test <- cor.test(x, y, method = "pearson")
    
    # Print results
    cat("Correlation coefficient (r):", round(cor_test$estimate, 3), "\n")
    cat("P-value:", format(cor_test$p.value, digits = 3, scientific = TRUE), "\n")
    cat("Degrees of freedom:", cor_test$parameter, "\n")
    cat("95% Confidence Interval:", round(cor_test$conf.int[1], 3), "to", round(cor_test$conf.int[2], 3), "\n")
    
    # Interpret correlation direction and significance
    if (cor_test$p.value < 0.05) {
      cat("Interpretation: The correlation is statistically significant (p < 0.05), indicating a linear relationship.\n")
      
      if (cor_test$estimate > 0) {
        cat("DIRECT CORRELATION FOUND (r =", round(cor_test$estimate, 3), "): Higher", x_name, "is associated with higher", y_name, ".\n")
        if (y_name == "Temperature") {
          cat("This suggests that higher temperatures are associated with higher", x_name, ", possibly due to favorable climatic conditions for Eusuchia speciation.\n")
        } else if (y_name == "Sea Level") {
          cat("This suggests that higher sea levels are associated with higher", x_name, ", possibly due to increased marine or coastal habitats promoting speciation.\n")
        }
      } else {
        cat("INVERSE CORRELATION FOUND (r =", round(cor_test$estimate, 3), "): Higher", x_name, "is associated with lower", y_name, ".\n")
        if (y_name == "Temperature") {
          cat("This suggests that lower temperatures are associated with higher", x_name, ", possibly indicating adaptation to cooler climates or ecological shifts promoting speciation.\n")
        } else if (y_name == "Sea Level") {
          cat("This suggests that lower sea levels are associated with higher", x_name, ", possibly due to expanded terrestrial habitats or reduced flooding promoting speciation.\n")
        }
      }
      
      cat("Strength: |r| =", round(abs(cor_test$estimate), 3), "(", 
          ifelse(abs(cor_test$estimate) > 0.7, "strong", 
                 ifelse(abs(cor_test$estimate) > 0.3, "moderate", "weak")), "correlation).\n")
      
      # Check if the result matches the expected direction
      if (direction == "direct" && cor_test$estimate <= 0) {
        cat("Note: Expected direct correlation, but found inverse or no correlation.\n")
      } else if (direction == "inverse" && cor_test$estimate >= 0) {
        cat("Note: Expected inverse correlation, but found direct or no correlation.\n")
      }
    } else {
      cat("Interpretation: The correlation is not statistically significant (p >= 0.05), suggesting no clear linear relationship between", x_name, "and", y_name, ".\n")
      cat("No evidence for", direction, "correlation between", x_name, "and", y_name, ".\n")
    }
    
    # Return results for saving
    list(
      estimate = cor_test$estimate,
      p.value = cor_test$p.value,
      parameter = cor_test$parameter,
      conf.int = cor_test$conf.int
    )
  } else {
    cat("Insufficient data for correlation test between", x_name, "and", y_name, ". At least two non-NA data points are required.\n")
    return(NULL)
  }
}

# Perform correlation tests
cat("\n=== Correlation Analysis ===\n")
cat("TESTING FOR DIRECT AND INVERSE CORRELATIONS\n\n")

# Origination vs. Temperature (Direct)
cat("\n--- Eusuchia Origination vs. Temperature (Direct) ---\n")
results_origination_temp_direct <- perform_correlation_test(
  data_for_correlation$Origination,
  data_for_correlation$temperature,
  "Eusuchia origination",
  "Temperature",
  direction = "direct"
)

# Origination vs. Temperature (Inverse)
cat("\n--- Eusuchia Origination vs. Temperature (Inverse) ---\n")
results_origination_temp_inverse <- perform_correlation_test(
  data_for_correlation$Origination,
  data_for_correlation$temperature,
  "Eusuchia origination",
  "Temperature",
  direction = "inverse"
)

# Origination vs. Sea Level (Direct)
cat("\n--- Eusuchia Origination vs. Sea Level (Direct) ---\n")
results_origination_sea_level_direct <- perform_correlation_test(
  data_for_correlation$Origination,
  data_for_correlation$sea_level,
  "Eusuchia origination",
  "Sea Level",
  direction = "direct"
)

# Origination vs. Sea Level (Inverse)
cat("\n--- Eusuchia Origination vs. Sea Level (Inverse) ---\n")
results_origination_sea_level_inverse <- perform_correlation_test(
  data_for_correlation$Origination,
  data_for_correlation$sea_level,
  "Eusuchia origination",
  "Sea Level",
  direction = "inverse"
)

# Save results
tryCatch({
  # Save merged data
  cat("\nSaving merged data to CSV.\n")
  write.csv(data_for_correlation, file.path(output_dir, "eusuchia_origination_temperature_sea_level_for_correlation.csv"), row.names = FALSE)
  
  # Save correlation results to text file
  cat("\nSaving correlation results to text file.\n")
  sink(file.path(output_dir, "eusuchia_origination_correlation_test_results.txt"))
  
  cat("=== Pearson's Correlation Test Results ===\n\n")
  cat("TESTING FOR DIRECT AND INVERSE CORRELATIONS\n\n")
  
  # Origination vs. Temperature (Direct)
  cat("Eusuchia Origination vs. Temperature (Direct)\n")
  if (!is.null(results_origination_temp_direct)) {
    cat("Correlation coefficient (r):", round(results_origination_temp_direct$estimate, 3), "\n")
    cat("P-value:", format(results_origination_temp_direct$p.value, digits = 3, scientific = TRUE), "\n")
    cat("Degrees of freedom:", results_origination_temp_direct$parameter, "\n")
    cat("95% Confidence Interval:", round(results_origination_temp_direct$conf.int[1], 3), "to", round(results_origination_temp_direct$conf.int[2], 3), "\n")
    
    if (results_origination_temp_direct$p.value < 0.05) {
      cat("Interpretation: Statistically significant (p < 0.05).\n")
      if (results_origination_temp_direct$estimate > 0) {
        cat("DIRECT CORRELATION FOUND: Higher Eusuchia origination is associated with higher temperatures.\n")
        cat("This suggests that higher temperatures are associated with higher speciation rates, possibly due to favorable climatic conditions.\n")
      } else {
        cat("INVERSE CORRELATION FOUND: Higher Eusuchia origination is associated with lower temperatures.\n")
        cat("This suggests that Eusuchia speciation may increase in cooler climates.\n")
        cat("Note: Expected direct correlation, but found inverse correlation.\n")
      }
      cat("Strength: |r| =", round(abs(results_origination_temp_direct$estimate), 3), "(", 
          ifelse(abs(results_origination_temp_direct$estimate) > 0.7, "strong", 
                 ifelse(abs(results_origination_temp_direct$estimate) > 0.3, "moderate", "weak")), "correlation).\n")
    } else {
      cat("Interpretation: Not statistically significant (p >= 0.05).\n")
      cat("No evidence for direct correlation between Eusuchia origination and temperature.\n")
    }
  } else {
    cat("Insufficient data for correlation test.\n")
  }
  
  cat("\n")
  
  # Origination vs. Temperature (Inverse)
  cat("Eusuchia Origination vs. Temperature (Inverse)\n")
  if (!is.null(results_origination_temp_inverse)) {
    cat("Correlation coefficient (r):", round(results_origination_temp_inverse$estimate, 3), "\n")
    cat("P-value:", format(results_origination_temp_inverse$p.value, digits = 3, scientific = TRUE), "\n")
    cat("Degrees of freedom:", results_origination_temp_inverse$parameter, "\n")
    cat("95% Confidence Interval:", round(results_origination_temp_inverse$conf.int[1], 3), "to", round(results_origination_temp_inverse$conf.int[2], 3), "\n")
    
    if (results_origination_temp_inverse$p.value < 0.05) {
      cat("Interpretation: Statistically significant (p < 0.05).\n")
      if (results_origination_temp_inverse$estimate < 0) {
        cat("INVERSE CORRELATION FOUND: Higher Eusuchia origination is associated with lower temperatures.\n")
        cat("This suggests that Eusuchia speciation may increase in cooler climates.\n")
      } else {
        cat("DIRECT CORRELATION FOUND: Higher Eusuchia origination is associated with higher temperatures.\n")
        cat("This suggests that higher temperatures are associated with higher speciation rates, possibly due to favorable climatic conditions.\n")
        cat("Note: Expected inverse correlation, but found direct correlation.\n")
      }
      cat("Strength: |r| =", round(abs(results_origination_temp_inverse$estimate, 3)), "(", 
          ifelse(abs(results_origination_temp_inverse$estimate) > 0.7, "strong", 
                 ifelse(abs(results_origination_temp_inverse$estimate) > 0.3, "moderate", "weak")), "correlation).\n")
    } else {
      cat("Interpretation: Not statistically significant (p >= 0.05).\n")
      cat("No evidence for inverse correlation between Eusuchia origination and temperature.\n")
    }
  } else {
    cat("Insufficient data for correlation test.\n")
  }
  
  cat("\n")
  
  # Origination vs. Sea Level (Direct)
  cat("Eusuchia Origination vs. Sea Level (Direct)\n")
  if (!is.null(results_origination_sea_level_direct)) {
    cat("Correlation coefficient (r):", round(results_origination_sea_level_direct$estimate, 3), "\n")
    cat("P-value:", format(results_origination_sea_level_direct$p.value, digits = 3, scientific = TRUE), "\n")
    cat("Degrees of freedom:", results_origination_sea_level_direct$parameter, "\n")
    cat("95% Confidence Interval:", round(results_origination_sea_level_direct$conf.int[1], 3), "to", round(results_origination_sea_level_direct$conf.int[2], 3), "\n")
    
    if (results_origination_sea_level_direct$p.value < 0.05) {
      cat("Interpretation: Statistically significant (p < 0.05).\n")
      if (results_origination_sea_level_direct$estimate > 0) {
        cat("DIRECT CORRELATION FOUND: Higher Eusuchia origination is associated with higher sea levels.\n")
        cat("This suggests that higher sea levels are associated with higher speciation rates, possibly due to increased marine or coastal habitats.\n")
      } else {
        cat("INVERSE CORRELATION FOUND: Higher Eusuchia origination is associated with lower sea levels.\n")
        cat("This suggests that lower sea levels are associated with higher speciation rates, possibly due to expanded terrestrial habitats.\n")
        cat("Note: Expected direct correlation, but found inverse correlation.\n")
      }
      cat("Strength: |r| =", round(abs(results_origination_sea_level_direct$estimate), 3), "(", 
          ifelse(abs(results_origination_sea_level_direct$estimate) > 0.7, "strong", 
                 ifelse(abs(results_origination_sea_level_direct$estimate) > 0.3, "moderate", "weak")), "correlation).\n")
    } else {
      cat("Interpretation: Not statistically significant (p >= 0.05).\n")
      cat("No evidence for direct correlation between Eusuchia origination and sea level.\n")
    }
  } else {
    cat("Insufficient data for correlation test.\n")
  }
  
  cat("\n")
  
  # Origination vs. Sea Level (Inverse)
  cat("Eusuchia Origination vs. Sea Level (Inverse)\n")
  if (!is.null(results_origination_sea_level_inverse)) {
    cat("Correlation coefficient (r):", round(results_origination_sea_level_inverse$estimate, 3), "\n")
    cat("P-value:", format(results_origination_sea_level_inverse$p.value, digits = 3, scientific = TRUE), "\n")
    cat("Degrees of freedom:", results_origination_sea_level_inverse$parameter, "\n")
    cat("95% Confidence Interval:", round(results_origination_sea_level_inverse$conf.int[1], 3), "to", round(results_origination_sea_level_inverse$conf.int[2], 3), "\n")
    
    if (results_origination_sea_level_inverse$p.value < 0.05) {
      cat("Interpretation: Statistically significant (p < 0.05).\n")
      if (results_origination_sea_level_inverse$estimate < 0) {
        cat("INVERSE CORRELATION FOUND: Higher Eusuchia origination is associated with lower sea levels.\n")
        cat("This suggests that lower sea levels are associated with higher speciation rates, possibly due to expanded terrestrial habitats.\n")
      } else {
        cat("DIRECT CORRELATION FOUND: Higher Eusuchia origination is associated with higher sea levels.\n")
        cat("This suggests that higher sea levels are associated with higher speciation rates, possibly due to increased marine or coastal habitats.\n")
        cat("Note: Expected inverse correlation, but found direct correlation.\n")
      }
      cat("Strength: |r| =", round(abs(results_origination_sea_level_inverse$estimate), 3), "(", 
          ifelse(abs(results_origination_sea_level_inverse$estimate) > 0.7, "strong", 
                 ifelse(abs(results_origination_sea_level_inverse$estimate) > 0.3, "moderate", "weak")), "correlation).\n")
    } else {
      cat("Interpretation: Not statistically significant (p >= 0.05).\n")
      cat("No evidence for inverse correlation between Eusuchia origination and sea level.\n")
    }
  } else {
    cat("Insufficient data for correlation test.\n")
  }
  
  sink()
  cat("\nResults saved successfully in", output_dir, "\n")
}, error = function(e) {
  cat("\nError saving results:", conditionMessage(e), "\n")
  cat("Saving in current working directory.\n")
  write.csv(data_for_correlation, "eusuchia_origination_temperature_sea_level_for_correlation.csv", row.names = FALSE)
  sink("eusuchia_origination_correlation_test_results.txt")
  
  # Repeat output for fallback
  cat("=== Pearson's Correlation Test Results ===\n\n")
  cat("TESTING FOR DIRECT AND INVERSE CORRELATIONS\n\n")
  
  cat("Eusuchia Origination vs. Temperature (Direct)\n")
  if (!is.null(results_origination_temp_direct)) {
    cat("Correlation coefficient (r):", round(results_origination_temp_direct$estimate, 3), "\n")
    cat("P-value:", format(results_origination_temp_direct$p.value, digits = 3, scientific = TRUE), "\n")
    cat("Degrees of freedom:", results_origination_temp_direct$parameter, "\n")
    cat("95% Confidence Interval:", round(results_origination_temp_direct$conf.int[1], 3), "to", round(results_origination_temp_direct$conf.int[2], 3), "\n")
    
    if (results_origination_temp_direct$p.value < 0.05) {
      cat("Interpretation: Statistically significant (p < 0.05).\n")
      if (results_origination_temp_direct$estimate > 0) {
        cat("DIRECT CORRELATION FOUND: Higher Eusuchia origination is associated with higher temperatures.\n")
        cat("This suggests that higher temperatures are associated with higher speciation rates, possibly due to favorable climatic conditions.\n")
      } else {
        cat("INVERSE CORRELATION FOUND: Higher Eusuchia origination is associated with lower temperatures.\n")
        cat("This suggests that Eusuchia speciation may increase in cooler climates.\n")
        cat("Note: Expected direct correlation, but found inverse correlation.\n")
      }
      cat("Strength: |r| =", round(abs(results_origination_temp_direct$estimate), 3), "(", 
          ifelse(abs(results_origination_temp_direct$estimate) > 0.7, "strong", 
                 ifelse(abs(results_origination_temp_direct$estimate) > 0.3, "moderate", "weak")), "correlation).\n")
    } else {
      cat("Interpretation: Not statistically significant (p >= 0.05).\n")
      cat("No evidence for direct correlation between Eusuchia origination and temperature.\n")
    }
  } else {
    cat("Insufficient data for correlation test.\n")
  }
  
  cat("\n")
  
  cat("Eusuchia Origination vs. Temperature (Inverse)\n")
  if (!is.null(results_origination_temp_inverse)) {
    cat("Correlation coefficient (r):", round(results_origination_temp_inverse$estimate, 3), "\n")
    cat("P-value:", format(results_origination_temp_inverse$p.value, digits = 3, scientific = TRUE), "\n")
    cat("Degrees of freedom:", results_origination_temp_inverse$parameter, "\n")
    cat("95% Confidence Interval:", round(results_origination_temp_inverse$conf.int[1], 3), "to", round(results_origination_temp_inverse$conf.int[2], 3), "\n")
    
    if (results_origination_temp_inverse$p.value < 0.05) {
      cat("Interpretation: Statistically significant (p < 0.05).\n")
      if (results_origination_temp_inverse$estimate < 0) {
        cat("INVERSE CORRELATION FOUND: Higher Eusuchia origination is associated with lower temperatures.\n")
        cat("This suggests that Eusuchia speciation may increase in cooler climates.\n")
      } else {
        cat("DIRECT CORRELATION FOUND: Higher Eusuchia origination is associated with higher temperatures.\n")
        cat("This suggests that higher temperatures are associated with higher speciation rates, possibly due to favorable climatic conditions.\n")
        cat("Note: Expected inverse correlation, but found direct correlation.\n")
      }
      cat("Strength: |r| =", round(abs(results_origination_temp_inverse$estimate), 3), "(", 
          ifelse(abs(results_origination_temp_inverse$estimate) > 0.7, "strong", 
                 ifelse(abs(results_origination_temp_inverse$estimate) > 0.3, "moderate", "weak")), "correlation).\n")
    } else {
      cat("Interpretation: Not statistically significant (p >= 0.05).\n")
      cat("No evidence for inverse correlation between Eusuchia origination and temperature.\n")
    }
  } else {
    cat("Insufficient data for correlation test.\n")
  }
  
  cat("\n")
  
  cat("Eusuchia Origination vs. Sea Level (Direct)\n")
  if (!is.null(results_origination_sea_level_direct)) {
    cat("Correlation coefficient (r):", round(results_origination_sea_level_direct$estimate, 3), "\n")
    cat("P-value:", format(results_origination_sea_level_direct$p.value, digits = 3, scientific = TRUE), "\n")
    cat("Degrees of freedom:", results_origination_sea_level_direct$parameter, "\n")
    cat("95% Confidence Interval:", round(results_origination_sea_level_direct$conf.int[1], 3), "to", round(results_origination_sea_level_direct$conf.int[2], 3), "\n")
    
    if (results_origination_sea_level_direct$p.value < 0.05) {
      cat("Interpretation: Statistically significant (p < 0.05).\n")
      if (results_origination_sea_level_direct$estimate > 0) {
        cat("DIRECT CORRELATION FOUND: Higher Eusuchia origination is associated with higher sea levels.\n")
        cat("This suggests that higher sea levels are associated with higher speciation rates, possibly due to increased marine or coastal habitats.\n")
      } else {
        cat("INVERSE CORRELATION FOUND: Higher Eusuchia origination is associated with lower sea levels.\n")
        cat("This suggests that lower sea levels are associated with higher speciation rates, possibly due to expanded terrestrial habitats.\n")
        cat("Note: Expected direct correlation, but found inverse correlation.\n")
      }
      cat("Strength: |r| =", round(abs(results_origination_sea_level_direct$estimate), 3), "(", 
          ifelse(abs(results_origination_sea_level_direct$estimate) > 0.7, "strong", 
                 ifelse(abs(results_origination_sea_level_direct$estimate) > 0.3, "moderate", "weak")), "correlation).\n")
    } else {
      cat("Interpretation: Not statistically significant (p >= 0.05).\n")
      cat("No evidence for direct correlation between Eusuchia origination and sea level.\n")
    }
  } else {
    cat("Insufficient data for correlation test.\n")
  }
  
  cat("\n")
  
  cat("Eusuchia Origination vs. Sea Level (Inverse)\n")
  if (!is.null(results_origination_sea_level_inverse)) {
    cat("Correlation coefficient (r):", round(results_origination_sea_level_inverse$estimate, 3), "\n")
    cat("P-value:", format(results_origination_sea_level_inverse$p.value, digits = 3, scientific = TRUE), "\n")
    cat("Degrees of freedom:", results_origination_sea_level_inverse$parameter, "\n")
    cat("95% Confidence Interval:", round(results_origination_sea_level_inverse$conf.int[1], 3), "to", round(results_origination_sea_level_inverse$conf.int[2], 3), "\n")
    
    if (results_origination_sea_level_inverse$p.value < 0.05) {
      cat("Interpretation: Statistically significant (p < 0.05).\n")
      if (results_origination_sea_level_inverse$estimate < 0) {
        cat("INVERSE CORRELATION FOUND: Higher Eusuchia origination is associated with lower sea levels.\n")
        cat("This suggests that lower sea levels are associated with higher speciation rates, possibly due to expanded terrestrial habitats.\n")
      } else {
        cat("DIRECT CORRELATION FOUND: Higher Eusuchia origination is associated with higher sea levels.\n")
        cat("This suggests that higher sea levels are associated with higher speciation rates, possibly due to increased marine or coastal habitats.\n")
        cat("Note: Expected inverse correlation, but found direct correlation.\n")
      }
      cat("Strength: |r| =", round(abs(results_origination_sea_level_inverse$estimate), 3), "(", 
          ifelse(abs(results_origination_sea_level_inverse$estimate) > 0.7, "strong", 
                 ifelse(abs(results_origination_sea_level_inverse$estimate) > 0.3, "moderate", "weak")), "correlation).\n")
    } else {
      cat("Interpretation: Not statistically significant (p >= 0.05).\n")
      cat("No evidence for inverse correlation between Eusuchia origination and sea level.\n")
    }
  } else {
    cat("Insufficient data for correlation test.\n")
  }
  
  sink()
  cat("\nResults saved in current working directory.\n")
})

cat("\nCorrelation analysis complete. Check output files in", output_dir, "or current working directory.\n")
cat("\nNote: This analysis tested for direct and inverse correlations.\n")
cat("A direct correlation (positive r, p < 0.05) indicates that as the environmental variable increases, Eusuchia origination increases.\n")
cat("An inverse correlation (negative r, p < 0.05) indicates that as the environmental variable increases, Eusuchia origination decreases.\n")