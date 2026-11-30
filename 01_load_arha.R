# GET THE R DATA FROM GITHUB
library(tidyverse)

# 1. Define the Raw GitHub URL for this specific .rds file
rds_url <- "https://raw.githubusercontent.com/DidDrog11/arha-macroecology/v0.91/data/database/Project_ArHa_database_2026-01-09.rds"

# 2. Create a secure temporary file path on your Mac
temp_file <- tempfile(fileext = ".rds")

# 3. Download the binary file (mode = "wb" is critical to avoid corruption)
print("Downloading ArHa RDS database from GitHub...")
download.file(rds_url, destfile = temp_file, mode = "wb")

# 4. Read the R data object into your environment
arha_raw <- readRDS(temp_file)

# 5. Clean up the temporary file from your system
unlink(temp_file)

# 6. APPLY THE FILTERING LOGIC

print("Merging relational tables and filtering for West African Lassa...")

# 1. Zip the Host and Pathogen tables together
arha_merged <- inner_join(arha_raw$host, arha_raw$pathogen)

# 2. Run the strict filters on the newly merged table
arha_data <- arha_merged %>%
  filter(
    # Strict biological filter
    host_species == "Mastomys natalensis",
    pathogen_species_ncbi == "Mammarenavirus lassaense",
    
    # Strict geographic bounding box for West Africa
    longitude >= -17.5 & longitude <= 15.0,
    latitude >= 0.0 & latitude <= 18.0,
    
    # Drop rows where ONLY inconclusive tests occurred 
    # (i.e., we only want rows with definitive positive or negative counts)
    (number_positive > 0 | number_negative > 0)
  ) %>%
  rename(
    # Capitalise coordinates to match downstream PCA/Heatmap scripts
    Longitude = longitude,
    Latitude = latitude
  ) %>%
  mutate(
    # The rigorous binary conversion based purely on raw field counts
    Presence = if_else(number_positive > 0, 1, 0)
  )

# Check the final count of your ground truth rows
print(paste("Data ready! Total rows matching criteria:", nrow(arha_data)))

# Select ONLY the clean, flat columns you need for your map validation
#For Mastomys and Lassa Fever Presence
arha_export <- arha_data %>%
  dplyr::select(Longitude, Latitude, Presence)

#Now put arha data back into a csv for further analysis
dir.create("data", showWarnings = FALSE)
output_file_path <- "data/arHa_m.nat_lassa_gt.csv"
write.csv(arha_export, file = output_file_path, row.names = FALSE)
cat(sprintf("Data written to %s as a CSV.\n", output_file_path))
