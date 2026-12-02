# ==============================================================================
# 1. LOAD LIBRARIES & EXTERNAL FUNCTIONS
# ==============================================================================
library(tidyverse)
library(ggplot2)
library(scales)
library(patchwork) 
library(terra)
library(ggrepel)
library(forcats)
library(sf)
library(tools)
library(dplyr)
library(readr)
library(pROC)
library(PRROC)
library(ecospat)
library(stringr)
source("functions.R") # Load custom functions
# ==============================================================================
# 2. GLOBAL PARAMETERS & CONFIGURATION
# ==============================================================================

# The Scientific Threshold (ROPE)
noise_threshold <- 0.01

# Define Universal Colour Dictionary
# All 13 prompt category have a unique hexidecimal colour for visual consistency.

universal_category_colours <- c(
  "Anthropogenic Commensalism (9)" = "#E41A1C",
  "Breeding & Feeding (7)"         = "#377EB8",
  "Breeding & Feeding (8)"         = "#4DAF4A",
  "Epidemiological (5)"            = "#984EA3",
  "Basic Habitat (6)"              = "#FF7F00",
  "Geographical (1)"               = "#A65628",
  "Geographical (2)"               = "#F781BF",
  "Species Named (3)"              = "#17BECF",
  "Presence (4)"                   = "#E6AB02",
  "Wider Endemic Range (11)"       = "#7570B3",
  "Endemic Range (10)"             = "#E7298A",
  "Reservoir Niche (12)"           = "#000080",
  "Base Text"                      = "#999999"
)

# ==============================================================================
# 3. DATA LOADING
# ==============================================================================
# Data for global analysis (including Hurdle 1 and 2)
categorised_deltas_df <- read_csv("results/processed_global_deltas.csv")

# Data for cosine similarity, lollipop and delta scatter plots
categorised_data <- read_csv("results/categorised_data.csv")

# Load the global metrics from the Python pipeline for cosine similarity and delta
master_synthesis <- read_csv("results/master_ablation_synthesis.csv")

#Load stratified summary (model specificity)
stratified_summary <- read_csv("results/arha_stratified_summary.csv") 

#Load the raw local deltas for roc-auc visualisations
raw_deltas <- read_csv("results/arha_all_local_deltas.csv")

# ==============================================================================
# 4. ANALYSIS & VISUALISATION
# ==============================================================================
# LE-SINR GLOBAL ABLATION VISUALISATION

# THE TWO HURDLES
# Calculate Frequency and Magnitude

# Hurdle 1: Frequency Calculation
# What percentage of the global map was actually affected by this word?
frequency_df <- categorised_deltas_df %>%
  group_by(macro_category) %>%
  summarize(
    total_pixels = n(),
    affected_pixels = sum(abs(global_delta) > noise_threshold),
    pct_affected = (affected_pixels / total_pixels) * 100,
    .groups = "drop"
  ) %>%
  # We will sort the entire plot based on which word has the widest global reach
  arrange(pct_affected) %>%
  mutate(macro_category = factor(macro_category, levels = macro_category))

# Hurdle 2: assess impact magnitude only for observations affected beyond the
# scientific noise threshold, using the global delta exported by engineering.
magnitude_df <- categorised_deltas_df %>%
  filter(abs(global_delta) > noise_threshold) %>%
  mutate(macro_category = factor(
    macro_category,
    levels = levels(frequency_df$macro_category)
  ))

# 1. VISUALISATION: BUILDING THE PANELS

# Panel A: Frequency Bar Chart
p_freq <- ggplot(frequency_df, aes(x = pct_affected, y = macro_category)) +
  geom_col(aes(fill = macro_category), color = "black", alpha = 0.8) +
  scale_fill_manual(values = universal_category_colours, guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05))) + # Starts bars exactly at 0
  labs(
    title = "Hurdle 1: Global Reach",
    subtitle = "% of map where AI changed prediction",
    x = "% of Global Pixels Affected",
    y = NULL
  ) +
  theme_minimal(base_size = 16) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 14, color = "gray30"),
    axis.text.y = element_text(face = "bold", size = 12),
    panel.grid.major.y = element_blank()
  )


# Panel B: Magnitude Boxplot
p_mag <- ggplot(magnitude_df, aes(x = global_delta, y = macro_category)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "black", linewidth = 1) +
  geom_boxplot(
    aes(fill = macro_category), 
    alpha = 0.7, 
    outlier.shape = 21, 
    outlier.fill = "white", 
    outlier.size = 1.2,
    outlier.alpha = 0.4
  ) +
  scale_fill_manual(values = universal_category_colours, guide = "none") +
  scale_x_continuous(
    breaks = scales::pretty_breaks(n = 6), 
    labels = scales::label_number(accuracy = 0.01) 
  ) +
  coord_cartesian(xlim = c(-0.46, 0.46)) + # Adjust based on your outliers
  labs(
    title = "Hurdle 2: Intensity of Impact",
    subtitle = "Negative values indicate lower, and positive values higher, ablated probabilities",
    # Using 'expression' renders a true mathematical Delta symbol on the axis
    x = expression(bold(Delta * " Probability (Ablated - Category Full Prompt)")),
    y = NULL
  ) +
  theme_minimal(base_size = 16) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 14, color = "gray30"),
    # Remove y-axis text on this plot since Panel A already has it
    axis.text.y = element_blank(), 
    panel.grid.minor = element_blank()
  )

# STITCH & EXPORT

# Combine using patchwork library
# This syntax puts Panel A on the left, Panel B on the right, and sets relative widths
final_plot <- p_freq + p_mag + plot_layout(widths = c(1, 1.5)) +
  plot_annotation(
    title = "Macro-Level Impact: Prompt Category Distributions (Global Evaluation)",
    theme = theme(plot.title = element_text(size = 18, face = "bold", hjust = 0.5))
  )

ggsave("figures/hurdle_evaluation_plot.png", final_plot, width = 16, height = 9, dpi = 300)


# 2. COSINE SIMILARITY

# Generate Plot (Cosine Similarity: Density Plot)

density_plot <- ggplot(categorised_data, aes(x = cosine_similarity, 
                                             fill = ablation_type, color = ablation_type)) +
  geom_density(alpha = 0.5) +
  theme_minimal(base_size = 14) +
  scale_fill_manual(values = c("single-word" = "#4C72B0", "paired-word" = "#C44E52")) +
  scale_color_manual(values = c("single-word" = "#4C72B0", "paired-word" = "#C44E52")) +
  labs(
    title = "Distribution of Semantic Drift",
    subtitle = "Comparing cosine similarity between single and paired-word ablations",
    x = "Cosine Similarity (Lower = Higher Drift)",
    y = "Density",
    fill = "Ablation Type",
    color = "Ablation Type"
  )
print(density_plot)

#Save file
ggsave("figures/semantic_drift_density.png", density_plot, width = 7, height = 10, 
       dpi = 300)

#3A. COSINE SIMILARITY: BOX PLOT

boxplot <- ggplot(categorised_data, aes(x = ablation_type, y = cosine_similarity, 
                                        fill = ablation_type)) +
  geom_boxplot(alpha = 0.7, outlier.size = 3, outlier.color = "black") +
  theme_minimal(base_size = 14) +
  scale_fill_manual(values = c("single-word" = "#4C72B0", "paired-word" = "#C44E52")) +
  labs(
    title = "Semantic Drift Variance",
    x = "Ablation Type",
    y = "Cosine Similarity",
    fill = "Ablation Type"
  ) +
  theme(legend.position = "none") # Hide legend since x-axis has the labels

print(boxplot)

#Save file
ggsave("figures/semantic_drift_boxplot_v.png", boxplot, width = 8, height = 10,
       dpi = 300)

# 3B. COSINE SIMILARITY: VIOLIN PLOT
violin_plot <- ggplot(categorised_data, aes(x = ablation_type, y = cosine_similarity, 
                                            fill = ablation_type)) +
  geom_violin(trim = TRUE, alpha = 0.6) +
  geom_boxplot(width = 0.15, fill = "white", alpha = 0.8, outlier.shape = NA) +
  theme_minimal(base_size = 14) +
  scale_fill_manual(values = c("single-word" = "#4C72B0", "paired-word" = "#C44E52")) +
  # FIX: Removed limits from here. Kept breaks.
  scale_y_continuous(breaks = seq(0, 1, by = 0.25)) + 
  # coord_cartesian now handles the zooming without dropping data
  coord_cartesian(ylim = c(0, 1.0)) + 
  labs(
    title = "Semantic Drift Variance",
    subtitle = "Density and statistical distribution of cosine similarities",
    x = "Ablation Type",
    y = "Cosine Similarity"
  ) +
  theme(legend.position = "none")

# Save the plot
ggsave("figures/semantic_drift_violin.png", plot = violin_plot, width = 8, 
       height = 6, dpi = 300)

# 3C. COSINE SIMILARITY: LOLLIPOP PLOT

# Isolate the 20 ablations that caused the most semantic drift (lowest similarity)
top_offenders <- categorised_data %>%
  arrange(cosine_similarity) %>%
  slice_head(n = 20) %>%
  # Reorder the targets so the lowest similarity is at the top of the graph
  mutate(plot_label = fct_reorder(plot_label, desc(cosine_similarity)))

lollipop_chart <- ggplot(top_offenders, aes(x = cosine_similarity, y = plot_label)) +
  
  # Anchor the segment at 1 (perfect similarity) to show the distance dropped
  geom_segment(aes(x = 1, xend = cosine_similarity, y = plot_label, 
                   yend = plot_label), color = "gray50", size = 1) +
  
  # The points represent the final ablated score
  geom_point(aes(color = ablation_type), size = 5) +
  
  theme_minimal(base_size = 14) +
  scale_color_manual(values = c("single-word" = "#4C72B0", "paired-word" = "#C44E52")) +
  
  # Set limits so the baseline of 1.0 is always visible
  scale_x_continuous(limits = c(min(top_offenders$cosine_similarity) - 0.05, 1.0)) +
  
  labs(
    title = "Top 20 Most Disruptive Variables",
    subtitle = "Length of the line represents total semantic drift away from the baseline (1.0)",
    x = "Cosine Similarity",
    y = NULL, # Removes the redundant y-axis label
    color = "Ablation Type"
  ) +
  
  theme(
    panel.grid.minor.y = element_blank(),
    panel.grid.major.y = element_blank() # Cleans up the background lines behind the lollipops
  )

# Save the plot
ggsave("figures/ranked_lollipop_chart.png", plot = lollipop_chart, width = 15, 
       height = 15, dpi = 300) #Delete I don't see how it's useful!!!!!!!!!

#3D. RANKED LOLLIPOP EXCLUDING LASSA MENTION
top_offenders2 <- categorised_data %>%
  filter(!ablated_word %in% c("Lassa", "Lassa_fever", "Lassa_Fever")) %>%
  arrange(cosine_similarity) %>%
  slice_head(n = 20) %>%
  # Reorder the targets so the lowest similarity is at the top of the graph
  mutate(plot_label = fct_reorder(plot_label, desc(cosine_similarity)))

lollipop_chart <- ggplot(top_offenders2, aes(x = cosine_similarity, y = plot_label)) +
  
  # Anchor the segment at 1 (perfect similarity) to show the distance dropped
  geom_segment(aes(x = 1, xend = cosine_similarity, y = plot_label, 
                   yend = plot_label), color = "gray50", size = 1) +
  
  # The points represent the final ablated score
  geom_point(aes(color = ablation_type), size = 5) +
  
  theme_minimal(base_size = 14) +
  scale_color_manual(values = c("single-word" = "#4C72B0", "paired-word" = "#C44E52")) +
  
  # Set limits so the baseline of 1.0 is always visible
  scale_x_continuous(limits = c(min(top_offenders$cosine_similarity) - 0.05, 1.0)) +
  
  labs(
    title = "Top 20 Most Disruptive Variables excluding mentions of 'Lassa'",
    subtitle = "Length of the line represents total semantic drift away from the baseline (1.0)",
    x = "Cosine Similarity",
    y = NULL, # Removes the redundant y-axis label
    color = "Ablation Type"
  ) +
  
  theme(
    panel.grid.minor.y = element_blank(),
    panel.grid.major.y = element_blank() # Cleans up the background lines behind the lollipops
  )

# Save the plot
ggsave("figures/ranked_lollipop_chart_0_lassa.png", plot = lollipop_chart, width = 15, 
       height = 15, dpi = 300) #Delete I don't see how it's useful!!!!!!!!!


# 3E. COSINE SIMILARITY: PROMPT CATEGORY DISTRIBUTION BOXPLOTS 

# 1. Order the Categories 
# This ensures Baseline is on the far left, followed by the rest of the categories for a clean visual
categorised_data$macro_category <- factor(
  categorised_data$macro_category,
  levels = c(
    "Baseline", "Geographical (1)", "Geographical (2)", "Species Named (3)", 
    "Presence (4)", "Epidemiological (5)", "Basic Habitat (6)", 
    "Breeding & Feeding (7)", "Breeding & Feeding (8)", 
    "Anthropogenic Commensalism (9)", "Endemic Range (10)", "Wider Endemic Range (11)",
    "Reservoir Niche (12)"
  )
)

# 2. Generate the Visualisation
category_plot <- ggplot(categorised_data, aes(x = macro_category, y = cosine_similarity, fill = macro_category)) +
  
  # The boxplot shows the statistical medians and quartiles
  geom_boxplot(alpha = 0.6, outlier.shape = NA) +
  
  # The jitter layer overlays every single ablation as a dot so you can see the actual spread
  geom_jitter(color = "black", size = 1.5, alpha = 0.4, width = 0.2) +
  
  theme_minimal(base_size = 14) +
  
  # Use an accessible color palette for the categories
  scale_fill_viridis_d(option = "turbo", alpha = 0.7) +
  
  # Set the limits based on your previous lollipop chart (lowest was ~0.43)
  coord_cartesian(ylim = c(0.4, 1.0)) +
  
  labs(
    title = "Macro-Level Semantic Drift by Prompt Category",
    subtitle = "Distribution of cosine similarities mapped to multi-prompt dictionary",
    x = "Prompt Category",
    y = "Cosine Similarity"
  ) +
  
  theme(
    # Angle the x-axis text so your specific category names do not overlap
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none" 
  )


ggsave("figures/macro_category_distribution.png", plot = category_plot, 
       width = 14, height = 8, dpi = 300) #Delete I don't see how it's useful!!!!!!!!!

# 4. COSINE SIMILARITY AND DELTA SCATTER PLOTS Delta tensors: Scatter plots)

# The Dual-Metric Join: Merging cosine similarity with spatial delta

# make categories available to master_synthesis, maybe a join?
master_synthesis <- word_category_extraction(master_synthesis)

#Correlation between semantic drift and hotspot difference
ggplot(master_synthesis, aes(x = cosine_similarity, y = worst_local_drop)) +
  geom_point(aes(color = macro_category), alpha = 0.5, size = 3)  +
  # Keep the global trend line independent of the category colors
  geom_smooth(method = "lm", color = "blue", linetype = "dashed", linewidth = 1, se = FALSE) +
  
  # Apply your universal colour dictionary
  scale_color_manual(
    name = "Macro Category",
    values = universal_category_colours
  ) +
  theme_minimal(base_size = 18) +
  labs(
    title = "Relationship Between Semantic Perturbation and Spatial Probability Shift",
    subtitle = "Evaluating the impact of term ablation on localised predictive outputs",
    x = "Semantic Similarity (Cosine Index)",
    y = "Minimum Local Spatial \u0394 (Ablated - Category Full-Prompt Probability)"
  ) +
  theme(
    plot.title = element_text(face = "bold", size = 18),
    plot.subtitle = element_text(color = "gray30", size = 14, margin = margin(b = 15)),
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 12),
    legend.text = element_text(size = 11))

#save plot
ggsave("figures/semantic_drift_scatter_1.png", width =14, height = 8, dpi = 300)

#correlation between both variables and r-squared
cor_test <- cor.test(master_synthesis$cosine_similarity, master_synthesis$worst_local_drop, method = "pearson")

r_val <- cor_test$estimate
r_squared <- r_val^2
p_val <- cor_test$p.value

# Print summary
cat(sprintf("Pearson r: %.4f\nR-squared: %.4f (%.2f%%)\np-value:   %.4e\n", 
            r_val, r_squared, r_squared * 100, p_val))

# 5. EXAMINING MODEL SPECIFICTY 

# Ensure Presence is treated as a factor so the discrete labels work properly
stratified_summary$Presence <- as.factor(stratified_summary$Presence)

ggplot(stratified_summary, aes(x = Presence, y = worst_local_drop, fill = Presence)) +
  geom_boxplot(alpha = 0.7, outlier.color = "darkred", outlier.alpha = 0.5) +
  theme_minimal() +
  scale_fill_manual(values = c("0" = "gray70", "1" = "darkred")) +
  # Rename the X-axis tick marks to reflect the true ecological subsets
  scale_x_discrete(labels = c("0" = "Uninfected Vector Niche\n(Mastomys only)", 
                              "1" = "Lassa Spillover Niche\n(Mastomys + Lassa)")) +
  labs(
    title = "Local Probability Shifts by Site Status",
    subtitle = "Comparing minimum ablation-associated shifts at presence and absence records",
    x = "Biological Ground Truth",
    y = "Minimum local probability shift"
  ) +
  # Keep the legend hidden since the X-axis is now fully descriptive
  theme(legend.position = "none") +
  scale_y_continuous(labels = scales::scientific)

ggsave("figures/model_specificity_boxplot.png") # something went wrong with the data

# 6. ROC-AUC VISUALISATIONS

# Clean Strings and Categorise the Data
categorised_local_deltas <- word_category_extraction(raw_deltas) 

# Calculate the reference ROC-AUC for each category's full prompt
category_baseline_auc <- categorised_local_deltas %>%
  group_by(macro_category, ablation_target) %>%
  summarise(
    category_full_prompt_auc = as.numeric(
      auc(roc(Presence, category_full_prompt_probability, quiet = TRUE))
    ),
    .groups = "drop"
  ) %>%
  distinct(macro_category, category_full_prompt_auc)

# Compare each word ablation with its own category's full-prompt ROC-AUC
ablated_words_auc <- categorised_local_deltas %>%
  filter(!is.na(ablated_word)) %>%
  group_by(macro_category, ablated_word) %>%
  summarise(
    ablated_auc = as.numeric(auc(roc(Presence, ablated_probability, quiet = TRUE))),
    .groups = "drop"
  ) %>%
  left_join(category_baseline_auc, by = "macro_category") %>%
  mutate(category_auc_drop = category_full_prompt_auc - ablated_auc) %>%
  arrange(desc(category_auc_drop))

# A. VISUALISATION: LOLLIPOP CHART (TOP 20)

# Filter and prep the data for plotting
plot_data_lollipop <- ablated_words_auc %>%
  slice_max(order_by = category_auc_drop, n = 20) %>%
  mutate(ablated_word = fct_reorder(ablated_word, category_auc_drop))

p_lollipop <- ggplot(plot_data_lollipop, aes(x = category_auc_drop, y = ablated_word, color = macro_category)) +
  geom_segment(aes(x = 0, xend = category_auc_drop, y = ablated_word, yend = ablated_word), linewidth = 1, color = "gray70") +
  geom_point(size = 8) +
  scale_color_manual(
    name = "Macro Category",
    values = universal_category_colours
  ) +
  
  # Force the bottom legend to wrap into 2 tidy rows so nothing is cut off
  guides(color = guide_legend(nrow = 2, byrow = TRUE)) +
  
  scale_x_continuous(expand = expansion(mult = c(0, 0.1))) +
  
  # Labels updated to reflect the new mathematical baseline
  labs(
    title = "Word Ablation: LE-SINR ROC-AUC Changes",
    subtitle = "Top 20 word ablations associated with the largest category-relative ROC-AUC decreases",
    x = "Category full-prompt ROC-AUC - ablated ROC-AUC",
    y = NULL 
  ) +
  
  theme_minimal() +
  theme(
    plot.title = element_text(face = "bold", size = 25),
    plot.subtitle = element_text(color = "gray30", size = 18, margin = margin(b = 18)), 
    axis.text.y = element_text(face = "bold", size = 18, color = "black"),
    axis.title.x = element_text(face = "bold", size = 20, margin = margin(t = 18)),
    axis.text.x = element_text(size = 16, color = "black"), 
    
    # Keep the legend at the bottom, but size the text so it fits comfortably
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 18),
    legend.text = element_text(size = 14), 
    
    panel.grid.major.y = element_blank() 
  )

# Save the plot with a wide enough canvas
ggsave("figures/top_20_roc_ablation_lollipop.png", plot = p_lollipop, width = 18, height = 10, dpi = 300, bg = "white")


# B. DUMBELL (TYPE OF LOLLIPOP) CHART: TOP 20 UNIQUE WORDS (USING ABLATED_WORDS_AUC)

# Identify the top 20 UNIQUE words causing the largest AUC drops
top_20_unique_words <- ablated_words_auc %>%
  group_by(ablated_word) %>%
  # Find the single worst AUC drop for each word across all its categories
  summarise(max_drop = max(category_auc_drop, na.rm = TRUE)) %>%
  arrange(desc(max_drop)) %>%
  slice_head(n = 20) %>%
  pull(ablated_word) # Extract just the list of the 20 words

# Filter the AUC dataset to include ALL category dots for those 20 words
top_20_data <- ablated_words_auc %>%
  filter(ablated_word %in% top_20_unique_words) %>%
  # Reorder the Y-axis so the word with the furthest dot is at the top
  mutate(ablated_word = fct_reorder(ablated_word, category_auc_drop, .fun = max))

# Build the Dumbell Chart
p_dumbell <- ggplot(top_20_data, aes(x = category_auc_drop, y = ablated_word, color = macro_category)) +
  
  geom_line(aes(group = ablated_word), color = "gray70", linewidth = 1)  +
  
  # Plot the colored dots with the larger size from the reference
  geom_point(size = 5) +
  
  # Map directly to our universal dictionary
  scale_color_manual(name = "Macro Category", values = universal_category_colours) +
  
  # Layout the legend nicely across two rows
  guides(color = guide_legend(nrow = 3, byrow = TRUE)) +
  
  # Force the lollipops to start exactly at the y-axis (0) with a little padding on the right
  scale_x_continuous(expand = expansion(mult = c(0.1, 0.1))) +
  
  # Labels and Titles
  labs(
    title = "Word Ablation: LE-SINR ROC-AUC Changes",
    subtitle = "Top 20 unique word ablations by largest category-relative ROC-AUC decrease",
    x = "Category full-prompt ROC-AUC - ablated ROC-AUC",
    y = NULL 
  ) +
  coord_cartesian(clip = "off") +
  # Apply the exact theme styling from the reference plot
  theme_minimal() +
  theme(
    plot.title = element_text(face = "bold", size = 25),
    plot.subtitle = element_text(color = "gray30", size = 18, margin = margin(b = 18)), 
    axis.text.y = element_text(face = "bold", size = 16, color = "black"),
    axis.title.x = element_text(face = "bold", size = 20, margin = margin(t = 18)),
    axis.text.x = element_text(size = 16, color = "black"), 
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 18),
    legend.text = element_text(size = 14), 
    panel.grid.major.y = element_blank(),
    panel.grid.minor.y = element_blank() # Kept this from your original to keep the background clean
    
  )

# Save the Plot
ggsave("figures/Top20_unique_ROC_AUC_Dumbell.png", p_dumbell, width = 16, height = 10, dpi = 300)

# C. VISUALISATION: FACETED ROC CURVES (SINGLE WORD VS CATEGORY BASELINE)

#Bring down the rest of the data handling for roc_auc!!!!

# Extract the six word ablations with the largest category-relative AUC drops
top_6_words <- ablated_words_auc %>% slice_max(category_auc_drop, n = 6)

ablated_coords <- data.frame()
category_baseline_coords <- data.frame()

for (i in 1:nrow(top_6_words)) {
  word <- top_6_words$ablated_word[i]
  category <- top_6_words$macro_category[i]
  
  # Calculate ROC for the SINGLE WORD ablation
  temp_df <- categorised_local_deltas %>%
    filter(ablated_word == word, macro_category == category)
  temp_roc <- roc(temp_df$Presence, temp_df$ablated_probability, quiet = TRUE)
  
  panel_label <- paste0("Ablated: ", word, "\n(", category, ")")
  
  temp_df_coords <- data.frame(
    FPR = 1 - temp_roc$specificities,
    TPR = temp_roc$sensitivities,
    panel_title = panel_label,
    macro_category = category # Added so ggplot can color it correctly
  )
  ablated_coords <- rbind(ablated_coords, temp_df_coords)
  
  # Calculate ROC for the category-matched full prompt (Black Line)
  category_df <- categorised_local_deltas %>% 
    filter(macro_category == category) %>%
    filter(ablation_target == first(ablation_target))
  
  if (nrow(category_df) == 0) {
    stop(paste("No category-matched full-prompt probabilities found for:", category))
  }
  
  cat_roc <- roc(category_df$Presence, category_df$category_full_prompt_probability, quiet = TRUE)
  
  temp_cat_coords <- data.frame(
    FPR = 1 - cat_roc$specificities,
    TPR = cat_roc$sensitivities,
    panel_title = panel_label
  )
  category_baseline_coords <- rbind(category_baseline_coords, temp_cat_coords)
}

# Lock panel order so the highest damage is first
ordered_labels <- paste0("Ablated: ", top_6_words$ablated_word, "\n(", top_6_words$macro_category, ")")
ablated_coords$panel_title <- factor(ablated_coords$panel_title, levels = ordered_labels)
category_baseline_coords$panel_title <- factor(category_baseline_coords$panel_title, levels = ordered_labels)

# Build the faceted plot
p_roc_panels <- ggplot() +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray50", linewidth = 1) +
  
  # The category-matched full-prompt reference
  geom_line(data = category_baseline_coords, aes(x = FPR, y = TPR), color = "black", linewidth = 1.2, alpha = 0.6) +
  
  # The Single Ablated Word (Mapped to the macro_category to link with universal colors)
  geom_line(data = ablated_coords, aes(x = FPR, y = TPR, color = macro_category), linewidth = 1.5) +
  
  facet_wrap(~ panel_title, ncol = 3) +
  
  # Map directly to our universal dictionary
  scale_color_manual(values = universal_category_colours) +
  
  labs(
    title = "ROC Curves: Category Full Prompt vs. Word Ablation",
    subtitle = "Black line = category full prompt | Coloured line = single word removed",
    x = "False Positive Rate (1 - Specificity)",
    y = "True Positive Rate (Sensitivity)"
  ) +
  theme_minimal(base_size = 26) +
  theme(
    plot.title = element_text(face = "bold", size = 25),
    plot.subtitle = element_text(color = "gray30", size = 24, margin = margin(b = 18)),
    plot.title.position = "plot",
    axis.title.x = element_text(face = "bold", size = 25, margin = margin(t = 18)),
    axis.title.y = element_text(face = "bold", size = 25, margin = margin(r = 18)),
    axis.text = element_text(size = 16, color = "black"),
    strip.text = element_text(face = "bold", size = 18, color = "black", margin = margin(b = 10, t = 10)),
    legend.position = "none", # Legend hidden since panels state the category
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "gray80", fill = NA, linewidth = 1)
  )

ggsave("figures/roc_category_collapse_panels.png", plot = p_roc_panels, width = 14, height = 9, dpi = 300, bg = "white")

#7. CONTINUOUS BOYCE INDEX (ecospat): CALCULATION & VISUALISATION

# Isolate the baseline predictions (First 162 rows)
baseline_data <- raw_deltas %>% 
  # Automatically filter for only the rows belonging to the very first ablation target
  filter(ablation_target == first(ablation_target)) %>% 
  select(Presence, baseline_probability)

# Prepare the two vectors required by ecospat.boyce()
fit_all <- baseline_data$baseline_probability                   # All 162 sites
obs_presences <- baseline_data %>% 
  filter(Presence == 1) %>% 
  pull(baseline_probability)                                    # Confirmed Lassa presence sites only

# Calculate the Continuous Boyce Index (CBI)
boyce_result <- ecospat.boyce(
  fit = fit_all,
  obs = obs_presences,
  nclass = 0, 
  PEplot = FALSE 
)

# Extract the single Boyce Index correlation metric (r_B) robustly
raw_cor <- if (!is.null(boyce_result$cor)) boyce_result$cor else boyce_result$Spearman.cor
cbi_score <- round(raw_cor, 3)
print(paste("Continuous Boyce Index (r_B):", cbi_score))

# Build a tidy dataframe from ecospat's output for plotting
boyce_plot_df <- data.frame(
  HS = boyce_result$HS,           # Habitat Suitability (X-axis moving window centers)
  PE_ratio = boyce_result$F.ratio # Predicted-to-Expected Ratio (Y-axis enrichment)
) %>%
  # Remove NA/NaN values that occur at extreme window edges
  filter(!is.na(PE_ratio) & !is.nan(PE_ratio))

# Build a ggplot2 Boyce Curve
p_boyce <- ggplot(boyce_plot_df, aes(x = HS, y = PE_ratio)) +
  
  # Reference Line: P/E Ratio = 1.0 (Random Chance Baseline)
  geom_hline(yintercept = 1.0, linetype = "dashed", color = "gray50", linewidth = 1.2) +
  
  # The Continuous Boyce Curve
  geom_line(color = "#377EB8", linewidth = 1.8) +
  geom_point(color = "#E41A1C", size = 3, alpha = 0.8) +
  
  # Clean labels including the calculated r_B metric in the subtitle
  labs(
    title = "Ecological Calibration: Continuous Boyce Curve",
    subtitle = paste0("Continuous Boyce Index (r_B) = ", cbi_score),
    x = "Predicted Probability / Habitat Suitability (HS)",
    y = "Predicted-to-Expected (P/E) Ratio"
  ) +
  
  # Publication minimal theme
  theme_minimal(base_size = 26) +
  theme(
    plot.title = element_text(face = "bold", size = 25),
    plot.subtitle = element_text(color = "gray30", size = 24, margin = margin(b = 18)),
    plot.title.position = "plot",
    axis.title.x = element_text(face = "bold", size = 24, margin = margin(t = 15)),
    axis.title.y = element_text(face = "bold", size = 24, margin = margin(r = 15)),
    axis.text = element_text(size = 14, color = "black"),
    
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "gray80", fill = NA, linewidth = 1)
  )

# Save the visualisation
ggsave("figures/baseline_boyce_curve.png", plot = p_boyce, width = 10, height = 8, dpi = 300, bg = "white")

# 8.PROMPT CATEGORY DELTA

# Prepare and Rank the Data
boxplot_data <- categorised_local_deltas %>%
  # Sort the categories based on their median impact score
  mutate(Category = reorder(macro_category, local_spatial_delta, FUN = median))

# Build the Visualisation
p_boxplot <- ggplot(boxplot_data, aes(x = local_spatial_delta, y = Category)) +
  
  # The Baseline (The most important line on the graph)
  # A thick, dashed vertical line at exactly 0.0 to separate Enhancers from Suppressors
  geom_vline(xintercept = 0, linetype = "dashed", color = "black", linewidth = 1) +
  
  # The Distributions
  # Draw the boxes. Alpha makes them slightly transparent so they don't look heavy
  geom_boxplot(aes(fill = Category), alpha = 0.7, outlier.shape = 21, 
               outlier.fill = "white", outlier.size = 2) +
  
  scale_x_continuous(
    breaks = c(-0.05, 0.0, 0.2, 0.4, 0.6), 
    limits = c(-0.05, NA), # 'NA' tells ggplot to automatically handle the upper limit
    expand = expansion(mult = c(0, 0.05)), # Keeps the zero-point anchored cleanly
    guide = guide_axis(check.overlap = TRUE)
  ) +
  
  # Formatting aesthetics
  scale_fill_manual(values = universal_category_colours, guide = "none") + # follow
  labs(
    title = "Macro-Level Impact: Prompt Category Distributions (at arha points)",
    subtitle = "Positive values indicate higher ablated than category full-prompt probabilities",
    x = "Δ Probability (Ablated - Category Full Prompt)",
    y = NULL # Remove the "Category" label since the y-axis text is self-explanatory
  ) +
  theme_minimal(base_size = 28) +
  theme(
    plot.title = element_text(face = "bold", size = 26),
    axis.text.y = element_text(face = "bold", size = 24),
    panel.grid.minor = element_blank(), # Cleans up background clutter
    plot.title.position = "plot"
    ) 

ggsave("figures/local_Category_Boxplot_.png", p_boxplot, width = 12, height = 8,
       dpi = 300)

# 9A. WORD SPECIFIC ABLATION VISUALISATIONS for SPATIAL DELTA - (Lollipop and dumbbell)

# Pull the FULL unique names for the top 20 to prevent data leaks
top_20_targets <- stratified_summary %>% 
  arrange(median_local_shift) %>% 
  
  # Keep only the first instance of each unique word so we don't count duplicates
  distinct(ablation_target) %>% 
  
  # Take the top 20 (which will now be 20 unique words instead of 20 rows)
  head(20) %>%
  
  pull(ablation_target)

# Filter the raw data using the full names, then create the clean words
top_20_raw_data <- raw_deltas %>% 
  filter(ablation_target %in% top_20_targets) %>%
  
  # custom function from functions.R to handle the text extraction automatically
  word_category_extraction() %>% 
  
  mutate(
    # Convert 0/1 to clear categorical text for the legend
    Presence = case_when(
      Presence == 1 ~ "Present",
      Presence == 0 ~ "Absent",
      TRUE ~ as.character(Presence)
    ),
    Presence = as.factor(Presence) 
  )

# Create a naming dictionary for the plot to use
# This maps the long ugly name to the clean short word
clean_y_labels <- setNames(top_20_raw_data$ablated_word, top_20_raw_data$ablation_target) #1st use _1

# Plot using the full name for the calculations, but the clean dictionary for the text
delta_jitter <- ggplot(top_20_raw_data, aes(
  x = local_spatial_delta, 
  
  # Group and sort by the UNIQUE full target name so math is accurate
  y = reorder(ablation_target, local_spatial_delta, FUN = function(x) -median(x, na.rm = TRUE))
)) +
  
  geom_jitter(aes(color = Presence), height = 0.2, alpha = 0.5, size = 4) +
  geom_boxplot(alpha = 0, color = "black", outlier.shape = NA, linewidth = 0.8) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray40", linewidth = 1) +
  
  theme_minimal() +
  labs(
    title = "Variance in Local Spatial Deltas",
    subtitle = "Word ablations with the largest median local probability shifts",
    x = "Ablated probability - category full-prompt probability",
    y = NULL,
    color = "Site Status"
  ) +
  
  scale_x_continuous(
    breaks = seq(-0.020, 0.025, by = 0.005),
    limits = c(-0.005, 0.025),
    expand = expansion(mult = c(0.1, 0.1)) 
  ) +
  
  # OVERWRITE the y-axis text with our clean naming dictionary
  scale_y_discrete(labels = clean_y_labels) +
  
  theme(
    plot.title = element_text(face = "bold", size = 20, hjust = 0),
    plot.subtitle = element_text(color = "gray30", size = 18, margin = margin(b = 18)), 
    axis.text.y = element_text(face = "bold", size = 10, color = "black"),
    axis.title.x = element_text(face = "bold", size = 15, margin = margin(t = 18)),
    axis.text.x = element_text(size = 16, color = "black"), 
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 10),
    legend.text = element_text(size = 11),
    panel.grid.minor = element_blank() 
  )

ggsave("figures/jitter_local_spatial_variance.png", plot = delta_jitter, height = 10
         , width = 15, dpi = 300) 

#9B. PLOT VARIANCE AS PRESENCE AND ABSENCE BOXPLOTS

# Calculate separate medians for Present and Absent sites
dumbbell_data <- top_20_raw_data %>%
  group_by(ablation_target, ablated_word, Presence) %>%
  summarize(median_delta = median(local_spatial_delta, na.rm = TRUE), .groups = "drop") %>%
  # Pivot so Present and Absent have their own columns
  pivot_wider(names_from = Presence, values_from = median_delta) 

# Create the dictionary for clean y-axis labels (from our previous step)
clean_y_labels <- setNames(dumbbell_data$ablated_word, dumbbell_data$ablation_target) #2nd use 

#VARIANCE LOCAL DELTA
p_variance <- ggplot(top_20_raw_data, aes(
  x = local_spatial_delta,
  
  # Order the y-axis by the overall median shift
  y = reorder(ablation_target, local_spatial_delta, FUN = function(x) -median(x, na.rm = TRUE)),
  
  #Filling by Presence automatically groups them side-by-side
  fill = Presence
)) +
  
  # The Boxplot Layer
  geom_boxplot(
    color = "black",          # Solid black outlines for crispness on a projector
    linewidth = 0.6,
    outlier.size = 2,         # Make outliers visible but not overwhelming
    outlier.alpha = 0.5       # Semi-transparent outliers to prevent them from looking like a solid block
  ) +
  scale_x_continuous(
    breaks = seq(-0.020, 0.040, by = 0.005),
    limits = c(-0.005, 0.035),
    expand = expansion(mult = c(0.1, 0.1)) 
  ) +
  # Baseline Reference Line
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray40", linewidth = 1) +
  
  # Aesthetics & Colors
  theme_minimal(base_size = 26) +
  scale_fill_manual(values = c("Absent" = "#00BFC4", "Present" = "#F8766D")) +
  
  # Overwrite the long run names with your clean short words
  scale_y_discrete(labels = clean_y_labels) +
  
  # Labels
  labs(
    title = "Variance in Local Spatial Deltas by Site Status",
    subtitle = "Local probability shifts at Lassa-positive vs. Lassa-negative records",
    x = "Local Spatial \u0394 (Ablated - Category Full-Prompt Probability)",
    y = NULL,
    fill = "Site Status"
  ) +
  
  theme(
    plot.title = element_text(face = "bold", size = 26, hjust = 0),
    plot.title.position = "plot",
    plot.subtitle = element_text(color = "gray30", size = 25, margin = margin(b = 14)),
    axis.text.y = element_text(face = "bold", size = 24, color = "black"),
    axis.title.x = element_text(face = "bold", size = 24, margin = margin(t = 12)),
    axis.text.x = element_text(size = 24, color = "black"),
    legend.position = "top",
    legend.title = element_text(face = "bold", size = 24, margin = margin(t = 12), hjust = 0),
    legend.text = element_text(size = 24),
    panel.grid.minor = element_blank()
  )

ggsave("figures/variance_local_delta_boxplot.png", plot = p_variance, width = 18, height = 10, dpi = 300 )
# OUTPUT: Only Outlier Points are Visible: The grey dots trailing beyond the
# whiskers are strictly statistical outliers

#9B. PR CURVE AND PR-AUC CALCULATION

# 1. Deduplicate to the 162 unique baseline sites
baseline_data <- raw_deltas %>%
  filter(ablation_target == first(ablation_target))

# 2. Separate continuous probabilities by true binary class
pos_preds <- baseline_data$baseline_probability[baseline_data$Presence == 1]
neg_preds <- baseline_data$baseline_probability[baseline_data$Presence == 0]

# 3. Compute PR curve, PR-AUC, and prevalence from the same 162 rows
pr_obj <- pr.curve(scores.class0 = pos_preds, scores.class1 = neg_preds, curve = TRUE)
pr_auc <- round(pr_obj$auc.integral, 3)
prevalence <- mean(baseline_data$Presence)

# 4. Format for ggplot2
pr_df <- data.frame(
  Recall = pr_obj$curve[, 1],
  Precision = pr_obj$curve[, 2]
)

pr_plot <- ggplot(pr_df, aes(x = Recall, y = Precision)) +
  geom_hline(yintercept = prevalence, linetype = "dashed", color = "gray50", linewidth = 1) +
  geom_line(color = "#377EB8", linewidth = 1.5) +
  labs(
    title = "Precision-Recall Curve: Viral Spillover vs. Uninfected Sites",
    subtitle = paste0("PR-AUC = ", pr_auc, " | Random Baseline (Prevalence) = ", round(prevalence, 3)),
    x = "Recall (Sensitivity)",
    y = "Precision (Positive Predictive Value)"
  ) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
  theme_minimal()

#save figure
ggsave("figures/precision_recall_plot.png", plot = pr_plot, width = 18, height = 10, dpi = 300 )
