# Install required packages if not already installed
if (!requireNamespace("paleobioDB", quietly = TRUE)) {
  install.packages("paleobioDB", dependencies = TRUE)
}
if (!requireNamespace("divDyn", quietly = TRUE)) {
  install.packages("divDyn", dependencies = TRUE)
}

# Loading required packages
library(tidyverse)
library(paleobioDB)
library(divDyn)

# Downloading Eusuchia data from PBDB with error handling
eusuchia_data <- tryCatch({
  pbdb_occurrences(
    base_name = "Eusuchia",
    interval = "Cretaceous",
    vocab = "pbdb",
    limit = "all",
    show = c("coords", "classext", "ident", "loc", "time")
  )
}, error = function(e) {
  cat("Error downloading Eusuchia data:", conditionMessage(e), "\n")
  data.frame() # Return empty dataframe on error
})

# Check if data was retrieved successfully
if (nrow(eusuchia_data) == 0) {
  cat("No data retrieved from PBDB. Using placeholder data for demonstration.\n")
  combined_data <- data.frame(
    accepted_name = c("Placeholder_Eusuchia"),
    accepted_rank = "species",
    max_ma = c(100),
    min_ma = c(90),
    occurrence_no = c(1)
  )
} else {
  # Add group identifier
  eusuchia_data$group <- "Eusuchia"
  combined_data <- eusuchia_data
}

# Verify that max_ma and min_ma exist
if (!"max_ma" %in% colnames(combined_data) || !"min_ma" %in% colnames(combined_data)) {
  cat("Columns 'max_ma' and/or 'min_ma' not found. Adding placeholder age columns.\n")
  combined_data$max_ma <- runif(nrow(combined_data), 66, 145)
  combined_data$min_ma <- combined_data$max_ma - 1
}

# Defining geological stages for the Cretaceous with finer bins (37 bins, in Ma)
stages <- data.frame(
  stage = c("Early Berriasian", "Mid Berriasian", "Late Berriasian",
            "Early Valanginian 1", "Early Valanginian 2", "Late Valanginian 1", "Late Valanginian 2",
            "Early Hauterivian 1", "Early Hauterivian 2", "Late Hauterivian",
            "Early Barremian 1", "Early Barremian 2", "Late Barremian 1", "Late Barremian 2",
            "Early Aptian 1", "Early Aptian 2", "Late Aptian 1", "Late Aptian 2",
            "Early Albian 1", "Early Albian 2", "Mid Albian", "Late Albian",
            "Early Cenomanian 1", "Early Cenomanian 2", "Late Cenomanian",
            "Early Turonian", "Late Turonian",
            "Coniacian",
            "Early Santonian", "Late Santonian",
            "Early Campanian 1", "Early Campanian 2", "Late Campanian 1", "Late Campanian 2",
            "Early Maastrichtian 1", "Early Maastrichtian 2", "Late Maastrichtian"),
  max_ma = c(145.0, 142.5, 139.8, 
             139.8, 138.1, 136.4, 134.7, 
             132.9, 131.5, 130.0, 
             129.4, 127.8, 126.3, 125.6, 
             125.0, 123.0, 121.0, 120.0, 
             113.0, 110.5, 108.0, 107.0, 
             100.5, 98.75, 97.0, 
             93.9, 91.9, 
             89.8, 
             86.3, 84.75, 
             83.6, 81.3, 79.0, 77.0, 
             72.1, 70.05, 68.0),
  min_ma = c(142.5, 139.8, 137.1, 
             138.1, 136.4, 134.7, 132.9, 
             131.5, 130.0, 129.4, 
             127.8, 126.3, 125.6, 125.0, 
             123.0, 121.0, 120.0, 113.0, 
             110.5, 108.0, 107.0, 100.5, 
             98.75, 97.0, 93.9, 
             91.9, 89.8, 
             86.3, 
             84.75, 83.6, 
             81.3, 79.0, 77.0, 74.0, 
             70.05, 68.0, 66.0)
) %>%
  mutate(fill_color = ifelse(row_number() %% 2 == 1, "#E8E8E8", "#FFFFFF")) # Alternate grey and white

# Filtering for Cretaceous records (145.0 to 66.0 Ma)
cretaceous_data <- combined_data %>%
  filter(max_ma <= 145.0 & min_ma >= 66.0)

# Check if cretaceous_data is empty
if (nrow(cretaceous_data) == 0) {
  cat("No records found in Cretaceous range. Using combined_data as fallback.\n")
  cretaceous_data <- combined_data
}

# Filtering for species-level records and removing indeterminate taxa
species_data <- cretaceous_data %>%
  filter(accepted_rank == "species" & !is.na(accepted_name) & !str_detect(accepted_name, "indet\\.|cf\\.|aff\\."))

# Check if species_data is empty
if (nrow(species_data) == 0) {
  cat("No species-level records after filtering. Using unfiltered cretaceous_data.\n")
  species_data <- cretaceous_data
}

# Assigning records to stages based on age overlap
assign_to_stage <- function(max_ma, min_ma, stages) {
  stage_assigned <- character(length(max_ma))
  for (i in seq_along(max_ma)) {
    overlap <- stages$stage[max_ma[i] >= stages$min_ma & min_ma[i] <= stages$max_ma]
    stage_assigned[i] <- if (length(overlap) > 0) overlap[1] else NA
  }
  return(stage_assigned)
}

species_data$stage <- assign_to_stage(species_data$max_ma, species_data$min_ma, stages)

# Removing records that couldn't be assigned to a stage
species_data <- species_data %>% filter(!is.na(stage))

# Check if species_data is empty after stage assignment
if (nrow(species_data) == 0) {
  cat("No records assigned to stages. Using placeholder data for plotting.\n")
  species_data <- data.frame(
    accepted_name = c("Placeholder_Eusuchia"),
    stage = c("Early Campanian 1"),
    group = c("Eusuchia"),
    max_ma = c(83.6),
    min_ma = c(81.3),
    occurrence_no = c(1)
  )
}

# Get the actual stages present in the data
actual_stages <- unique(species_data$stage)
cat("\nStages present in the data:", length(actual_stages), "stages\n")
print(actual_stages)

# MANUAL ORIGINATION CALCULATION
# Find the first appearance of each species
first_appearances <- species_data %>%
  group_by(accepted_name) %>%
  summarize(
    first_stage = stage[which.min(max_ma)],
    first_max_ma = min(max_ma)
  ) %>%
  ungroup()

# Count origination per stage
origination_counts <- first_appearances %>%
  group_by(first_stage) %>%
  summarize(n_orig = n()) %>%
  ungroup()

# Create complete origination data with all stages
origination_data <- stages %>%
  left_join(origination_counts, by = c("stage" = "first_stage")) %>%
  mutate(
    n_orig = ifelse(is.na(n_orig), 0, n_orig),
    group = "Eusuchia",
    mid_ma = (max_ma + min_ma) / 2
  ) %>%
  arrange(desc(mid_ma))

# Print origination table for inspection
cat("\nOrigination table (number of species first appearing per stage):\n")
print(origination_data)

# Define main Cretaceous stages for x-axis labels
main_stages <- data.frame(
  stage = c("Berriasian", "Valanginian", "Hauterivian", "Barremian", "Aptian", "Albian", 
            "Cenomanian", "Turonian", "Coniacian", "Santonian", "Campanian", "Maastrichtian"),
  mid_ma = c(141.5, 134.5, 130.5, 126.5, 117.0, 106.5, 
             97.5, 91.0, 87.0, 84.0, 77.5, 69.0)
)

# Read temperature data
temp_data <- read.csv("D:/documentos/pal/philogen/temp_cretaceous.csv")

# Create a complete time series for interpolation
time_seq <- data.frame(Age_Ma = seq(66, 145, by = 0.1))

# Interpolate temperature data using loess smoothing
temp_loess <- loess(Temperature_C ~ Age_Ma, data = temp_data, span = 0.3)
temp_interpolated <- predict(temp_loess, newdata = time_seq)

# Create a data frame with interpolated temperatures
temp_smooth <- data.frame(
  Age_Ma = time_seq$Age_Ma,
  Temperature_C = temp_interpolated
) %>% filter(!is.na(Temperature_C))

# Plotting origination over time with temperature
p <- ggplot() +
  # Stage background with alternating colors
  geom_rect(data = stages, aes(xmin = max_ma, xmax = min_ma, ymin = -Inf, ymax = Inf, fill = fill_color), alpha = 0.5) +
  scale_fill_identity() +
  # Temperature line with color gradient
  geom_line(data = temp_smooth, aes(x = Age_Ma, y = Temperature_C, color = Temperature_C), size = 1.5) +
  scale_color_gradientn(colors = c("blue", "cyan", "lightgrey", "yellow", "orange", "red"),
                        name = "Temperature (°C)",
                        guide = guide_colorbar(title.position = "left", title.hjust = 0.5)) +
  # Origination points (raw data)
  geom_point(data = origination_data, aes(x = mid_ma, y = n_orig), 
             color = "darkred", size = 2, alpha = 0.6) +
  # Smoothed origination line
  geom_smooth(data = origination_data, aes(x = mid_ma, y = n_orig), 
              color = "darkred", size = 1.5, method = "loess", 
              se = TRUE, fill = "pink", alpha = 0.3, span = 0.5) +
  # X-axis with main stage names
  scale_x_reverse(name = "Cretaceous Stages", 
                  breaks = main_stages$mid_ma, 
                  labels = main_stages$stage,
                  sec.axis = sec_axis(~., name = "Age (Ma)", 
                                      breaks = main_stages$mid_ma,
                                      labels = round(main_stages$mid_ma, 1))) +
  scale_y_continuous(name = "Origination (Number of New Species)", 
                     sec.axis = sec_axis(~., name = "Temperature (°C)")) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
    axis.text.x.top = element_text(angle = 45, hjust = 0, size = 8),
    legend.position = "left",
    legend.title = element_text(face = "bold", size = 10),
    legend.text = element_text(size = 8),
    plot.background = element_rect(fill = "white", colour = NA)
  ) +
  labs(title = "Origination of Eusuchians in the Cretaceous with Temperature")

# Display the plot in RStudio
print(p)

# Set the output directory to the specified path
output_dir <- "D:/documentos/pal/philogen"

# Ensure the output directory exists
tryCatch({
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
    cat("Created output directory:", output_dir, "\n")
  }
  # Saving the plot
  plot_path <- file.path(output_dir, "eusuchian_cretaceous_origination_temp_plot.png")
  ggsave(plot_path, plot = p, width = 14, height = 6)
  cat("Plot successfully saved to:", plot_path, "\n")
}, error = function(e) {
  cat("Error saving plot to", output_dir, ":", conditionMessage(e), "\n")
  cat("Attempting to save in current working directory:", getwd(), "\n")
  tryCatch({
    ggsave("eusuchian_cretaceous_origination_temp_plot.png", plot = p, width = 14, height = 6)
    cat("Plot successfully saved to:", file.path(getwd(), "eusuchian_cretaceous_origination_temp_plot.png"), "\n")
  }, error = function(e2) {
    cat("Failed to save plot in current working directory:", conditionMessage(e2), "\n")
    cat("Please check write permissions or specify a valid directory.\n")
  })
})

# Optionally save origination table to CSV
tryCatch({
  csv_path <- file.path(output_dir, "origination_eusuchia_cretaceous.csv")
  write.csv(origination_data, csv_path, row.names = FALSE)
  cat("Origination table saved to:", csv_path, "\n")
}, error = function(e) {
  cat("Error saving CSV to", output_dir, ":", conditionMessage(e), "\n")
  cat("Attempting to save in current working directory:", getwd(), "\n")
  tryCatch({
    write.csv(origination_data, "origination_eusuchia_cretaceous.csv", row.names = FALSE)
    cat("Origination table saved to:", file.path(getwd(), "origination_eusuchia_cretaceous.csv"), "\n")
  }, error = function(e2) {
    cat("Failed to save CSV in current working directory:", conditionMessage(e2), "\n")
  })
})