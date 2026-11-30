# ==============================================================================
# LIBRARIES
# ==============================================================================
library(dplyr)
library(stringr)
# ==============================================================================
# FUNCTIONS
# ==============================================================================
word_category_extraction<- function(df) {
   df %>% mutate(
      macro_category = case_when(
        str_detect(ablation_target, "baseline") ~ "Base Text",
        str_detect(ablation_target, "anthropogenic_commensalism") ~ "Anthropogenic Commensalism (9)",
        str_detect(ablation_target, "breeding_feeding_dd7") ~ "Breeding & Feeding (7)",
        str_detect(ablation_target, "breeding_feeding_dd8") ~ "Breeding & Feeding (8)",
        str_detect(ablation_target, "epidemiological_c") ~ "Epidemiological (5)",
        str_detect(ablation_target, "basic_habitat_c") ~ "Basic Habitat (6)",
        str_detect(ablation_target, "geographical_dd1") ~ "Geographical (1)",
        str_detect(ablation_target, "geographical_dd2") ~ "Geographical (2)",
        str_detect(ablation_target, "species_named") ~ "Species Named (3)",
        str_detect(ablation_target, "presence") ~ "Presence (4)",
        str_detect(ablation_target, "wider_endemic_range") ~ "Wider Endemic Range (11)",
        str_detect(ablation_target, "endemic_range") ~ "Endemic Range (10)",
        str_detect(ablation_target, "reservoir_niche") ~ "Reservoir Niche (12)",
        TRUE ~ "Other"
      ),
      
      # Extract the specific word dropped
      ablated_word = word(ablation_target, 2, sep = "_dropped_"),
      # Clean the 2-digit prefix
      ablated_word = str_replace(ablated_word, "^\\d{2}_", ""),
      plot_label = paste0(macro_category, ": ", ablated_word)
    )
  }
  