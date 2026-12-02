
# ==============================================================================
# 1. LOAD LIBRARIES & EXTERNAL FUNCTIONS
# ==============================================================================
library(dplyr)
library(broom)
library(readr)
library(tidyverse)
library(forcats)
library(sf)
library(tools)
library(scales) 
library(stringr)
library(terra)
source("functions.R") # Loads custom functions

# ==============================================================================
# 2. GLOBAL PARAMETERS & CONFIGURATION
# ==============================================================================
# Define directory paths once
RESULTS_DIR <- "results/"
DATA_DIR <- "data/"
FIGURES_DIR <- "figures/"

# Create them if they don't exist
dir.create(RESULTS_DIR, showWarnings = FALSE)
dir.create(DATA_DIR, showWarnings = FALSE)
dir.create(FIGURES_DIR, showWarnings = FALSE)

# ==============================================================================
# 3. DATA LOADING
# ==============================================================================
master_tif_list <- c(
  list.files(path = "outputs", pattern = "\\.tif$", full.names = TRUE),
  list.files(path = "outputs2", pattern = "\\.tif$", full.names = TRUE)
)

# Identify the Base Text baseline used for baseline performance metrics
base_text_path <- master_tif_list[
  str_detect(basename(master_tif_list), "^mastomys_baseline_FULL_PROMPT\\.tif$")
]
if (length(base_text_path) != 1L) {
  stop("Expected exactly one mastomys_baseline_FULL_PROMPT.tif raster.")
}

# Index the category-matched full-prompt maps used for ablation deltas
full_prompt_paths <- master_tif_list[
  str_detect(basename(master_tif_list), "_FULL_PROMPT\\.tif$")
]
full_prompt_categories <- basename(full_prompt_paths) %>%
  str_remove("^mastomys_") %>%
  str_remove("_FULL_PROMPT\\.tif$")
if (anyDuplicated(full_prompt_categories)) {
  stop("Found duplicate category full-prompt raster names.")
}
names(full_prompt_paths) <- full_prompt_categories

# Load all GeoTIFFs into a virtual stack for global extraction
raster_stack <- rast(master_tif_list) 

#Load arHa database (with columns: Longitude, Latitude, Presence)
arha_data <- read_csv("data/arHa_m.nat_lassa_gt.csv") 


# ==============================================================================
# 4. DATA TRANSFORMATION 
# ==============================================================================
# GLOBAL .TIF CALCULATION

# Generate 1,000 random spatial points across the map's extent
set.seed(42) # Ensures reproducibility
global_points <- spatSample(raster_stack[[1]], size = 1000, method = "random", as.points = TRUE, na.rm = TRUE)

# Extract probabilities across all models for these random points
extracted_values <- terra::extract(raster_stack, global_points)

# Calculate Global Deltas

raw_df <- extracted_values %>%
  mutate(Row_ID = row_number()) %>%
  select(-ID)

long_df <- raw_df %>%
  pivot_longer(
    cols = -Row_ID, # Pivot everything EXCEPT Row_ID
    names_to = "File_Name", 
    values_to = "Probability"
  ) %>%
  mutate(
    # Clean up the file names to get the core category
    Category = str_remove_all(File_Name, "^mastomys_|_FULL_PROMPT.*|_dropped_.*"),
    Is_Full_Prompt = str_detect(File_Name, "FULL_PROMPT")
  )

# Separate Baseline models (Row_ID will now exist!)
full_prompts <- long_df %>%
  filter(Is_Full_Prompt) %>%
  select(Row_ID, Category, Full_Prob = Probability)


# Calculate Delta (Ablated - Baseline)
delta_df <- long_df %>%
  filter(!Is_Full_Prompt) %>%
  left_join(full_prompts, by = c("Row_ID", "Category")) %>%
  mutate(Delta = Probability - Full_Prob) %>% # Probability is the Ablated value
  drop_na(Delta)

# FORMAT FILENAME & EXPORT for visualisation script

# Clean up the dataframe before saving
final_export_df <- delta_df %>%
  rename(ablation_target = File_Name) %>%
  word_category_extraction() %>%
  # Select only the columns you need for the visualisation script
  select(
    Row_ID, 
    macro_category, 
    ablated_word, 
    Full_Prob, 
    Ablated_Prob = Probability, 
    global_delta = Delta
  )

# SAVE

write_csv(final_export_df, file.path(RESULTS_DIR, "processed_global_deltas.csv"))

# 5. INTEGRATE ABLATION METRICS (Python Output)

# Load and clean the Python metrics summary
# Ensure your working directory is set to where the CSV is located
file_path <- file.path(DATA_DIR, "ablation_metrics_summary.csv")
ablation_data <- read_csv(file_path)

# 2. Clean the Data
# Remove any rows where calculations failed (NaNs that became blanks)
categorised_data <- ablation_data %>%
  filter(!is.na(cosine_similarity) & !is.na(mean_spatial_delta)) %>%
  word_category_extraction() #Categorise the data

write_csv(categorised_data, file.path(RESULTS_DIR, "categorised_data.csv"))

# 6. LOCAL HOTSPOT EXTRACTION (ArHa Points)
arha_points <- vect(arha_data, geom = c("Longitude", "Latitude"), crs = "EPSG:4326")

# Load the Base Text map to project coordinates and preserve baseline predictions
base_text_raster <- rast(base_text_path)
arha_points <- project(arha_points, crs(base_text_raster))

# Extract Base Text probabilities once for baseline performance metrics
base_text_extracted <- terra::extract(base_text_raster, arha_points)
arha_data$baseline_probability <- base_text_extracted[, 2]

# Extract each category's full-prompt probabilities at the same ArHa records
category_full_prompt_probabilities <- lapply(full_prompt_paths, function(path) {
  category_raster <- rast(path)
  terra::extract(category_raster, arha_points)[, 2]
})

# Process only actual ablation rasters, not full-prompt reference rasters
ablated_tifs_only <- master_tif_list[
  str_detect(basename(master_tif_list), "_dropped_")
]
ablated_categories <- basename(ablated_tifs_only) %>%
  str_remove("^mastomys_") %>%
  str_remove("_dropped_.*$")
missing_categories <- setdiff(unique(ablated_categories), names(full_prompt_paths))
if (length(missing_categories) > 0) {
  stop(
    "Missing category full-prompt raster(s) for: ",
    paste(missing_categories, collapse = ", ")
  )
}

# Batch process ablated maps against their category-matched full prompts

# Run the loop: Extract probabilities for every file and bind them into one huge dataset
all_extracted_results <- purrr::map_dfr(ablated_tifs_only, function(current_file) {
  
  current_raster <- rast(current_file)
  # Extract probabilities at the ArHa trapping records (161 rows in the current dataset)
  ablated_extracted <- terra::extract(current_raster, arha_points)
  
  # Clean up the file name to just get the ablated target string
  clean_target_name <- file_path_sans_ext(basename(current_file))
  category_name <- clean_target_name %>%
    str_remove("^mastomys_") %>%
    str_remove("_dropped_.*$")
  category_full_prompt_extracted <- category_full_prompt_probabilities[[category_name]]
  
  # Calculate local deltas and attach the target name
  temp_results <- arha_data %>%
    mutate(
      ablated_probability = ablated_extracted[, 2],
      category_full_prompt_probability = category_full_prompt_extracted,
      local_spatial_delta = ablated_probability - category_full_prompt_probability,
      ablation_target = clean_target_name
    )
  
  # Force R to delete the heavy spatial map from RAM before the next loop
  rm(current_raster, ablated_extracted)
  gc() 
  return(temp_results)
})

# Takes around 5 minutes to run loop locally in R (on macbook pro 2023 16gb ram)

# 7. STRATIFICATION & SYNTHESIS
# Group by both the specific word dropped AND the Presence flag
stratified_summary <- all_extracted_results %>%
  group_by(ablation_target, Presence) %>%
  summarise(
    site_count = n(),
    
    # Use median to ignore extreme outliers caused by the class imbalance
    median_local_shift = median(local_spatial_delta, na.rm = TRUE),
    
    # Use IQR to see how wildly the predictions fluctuate at these sites
    shift_iqr = IQR(local_spatial_delta, na.rm = TRUE),
    
    worst_local_drop = min(local_spatial_delta, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  # Sort so the absolute worst predictive failures at Lassa hotspots float to the top
  arrange(desc(Presence), worst_local_drop)

# 7.b) DUAL METRIC JOIN: MERGING GLOBAL AND LOCAL
# Isolate vector hotspot failures and strip 'mastomys_' so keys match Python
hotspot_failures <- stratified_summary %>%
  filter(Presence == 1) %>% 
  mutate(ablation_target = str_remove(ablation_target, "^mastomys_")) %>%
  select(ablation_target, worst_local_drop, median_local_shift, shift_iqr)

# Join categorised_data (from Section 5) with hotspot_failures
master_synthesis <- categorised_data %>%
  mutate(ablation_target = str_remove(ablation_target, "^mastomys_")) %>%
  inner_join(hotspot_failures, by = "ablation_target") %>%
  arrange(desc(mean_spatial_delta), worst_local_drop)

# Check that it matched ~579 rows and min cosine is ~0.793:
print(paste("Rows matched:", nrow(master_synthesis)))
print(summary(master_synthesis$cosine_similarity))


# 8. FINAL DATA EXPORT

#save raw hotspot failure results
write_csv(hotspot_failures, file.path(RESULTS_DIR, "raw_hotspot_failures.csv"))

# Save the master dataframe containing all raw point calculations
write_csv(all_extracted_results, file.path(RESULTS_DIR, "arha_all_local_deltas.csv"))

# Save the summarised, stratified ranking
write_csv(stratified_summary, file.path(RESULTS_DIR, "arha_stratified_summary.csv"))

# Save the final dual-metric synthesis
write_csv(master_synthesis, file.path(RESULTS_DIR,"master_ablation_synthesis.csv"))
