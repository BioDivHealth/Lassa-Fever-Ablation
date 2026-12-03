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
source("functions.R")
# ==============================================================================
# 2. GLOBAL PARAMETERS & CONFIGURATION
# ==============================================================================

# Threshold used to distinguish map-level changes from negligible shifts.
noise_threshold <- 0.01

# Consistent colours for prompt categories.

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
# Global map deltas.
categorised_deltas_df <- read_csv("results/processed_global_deltas.csv")

# Embedding similarity and ablation metadata.
categorised_data <- read_csv("results/categorised_data.csv")

# Combined embedding and local-shift metrics.
master_synthesis <- read_csv("results/master_ablation_synthesis.csv")

# Presence-stratified local-shift summaries.
stratified_summary <- read_csv("results/arha_stratified_summary.csv") 

# Record-level local deltas.
raw_deltas <- read_csv("results/arha_all_local_deltas.csv")

# ==============================================================================
# 4. ANALYSIS & VISUALISATION
# ==============================================================================
# Global ablation visualisation: frequency and magnitude.

# Hurdle 1: proportion of map pixels affected beyond the noise threshold.
frequency_df <- categorised_deltas_df %>%
  group_by(macro_category) %>%
  summarize(
    total_pixels = n(),
    affected_pixels = sum(abs(global_delta) > noise_threshold),
    pct_affected = (affected_pixels / total_pixels) * 100,
    .groups = "drop"
  ) %>%
  arrange(pct_affected) %>%
  mutate(macro_category = factor(macro_category, levels = macro_category))

# Hurdle 2: assess impact magnitude only for observations affected beyond the
# scientific noise threshold, using the global delta exported by engineering script.
magnitude_df <- categorised_deltas_df %>%
  filter(abs(global_delta) > noise_threshold) %>%
  mutate(macro_category = factor(
    macro_category,
    levels = levels(frequency_df$macro_category)
  ))

# Panel A: Frequency Bar Chart
p_freq <- ggplot(frequency_df, aes(x = pct_affected, y = macro_category)) +
  geom_col(aes(fill = macro_category), color = "black", alpha = 0.8) +
  scale_fill_manual(values = universal_category_colours, guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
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
  coord_cartesian(xlim = c(-0.46, 0.46)) +
  labs(
    title = "Hurdle 2: Intensity of Impact",
    subtitle = "Negative values indicate lower, and positive values higher, ablated probabilities",
    x = expression(bold(Delta * " Probability (Ablated - Category Full Prompt)")),
    y = NULL
  ) +
  theme_minimal(base_size = 16) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 14, color = "gray30"),
    axis.text.y = element_blank(), 
    panel.grid.minor = element_blank()
  )

# Combine the frequency and magnitude panels.
final_plot <- p_freq + p_mag + plot_layout(widths = c(1, 1.5)) +
  plot_annotation(
    title = "Macro-Level Impact: Prompt Category Distributions (Global Evaluation)",
    theme = theme(plot.title = element_text(size = 18, face = "bold", hjust = 0.5))
  )

ggsave("figures/hurdle_evaluation_plot.png", final_plot, width = 16, height = 9, dpi = 300)


# 2. COSINE SIMILARITY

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
  theme(legend.position = "none")

print(boxplot)

ggsave("figures/semantic_drift_boxplot_v.png", boxplot, width = 8, height = 10,
       dpi = 300)

# 3B. COSINE SIMILARITY: VIOLIN PLOT
violin_plot <- ggplot(categorised_data, aes(x = ablation_type, y = cosine_similarity, 
                                            fill = ablation_type)) +
  geom_violin(trim = TRUE, alpha = 0.6) +
  geom_boxplot(width = 0.15, fill = "white", alpha = 0.8, outlier.shape = NA) +
  theme_minimal(base_size = 14) +
  scale_fill_manual(values = c("single-word" = "#4C72B0", "paired-word" = "#C44E52")) +
  scale_y_continuous(breaks = seq(0, 1, by = 0.25)) + 
  coord_cartesian(ylim = c(0, 1.0)) + 
  labs(
    title = "Semantic Drift Variance",
    subtitle = "Density and statistical distribution of cosine similarities",
    x = "Ablation Type",
    y = "Cosine Similarity"
  ) +
  theme(legend.position = "none")

ggsave("figures/semantic_drift_violin.png", plot = violin_plot, width = 8, 
       height = 6, dpi = 300)

# 3C. COSINE SIMILARITY: LOLLIPOP PLOT

# Select the 20 ablations with the lowest cosine similarity.
top_offenders <- categorised_data %>%
  arrange(cosine_similarity) %>%
  slice_head(n = 20) %>%
  mutate(plot_label = fct_reorder(plot_label, desc(cosine_similarity)))

lollipop_chart <- ggplot(top_offenders, aes(x = cosine_similarity, y = plot_label)) +
  
  geom_segment(aes(x = 1, xend = cosine_similarity, y = plot_label, 
                   yend = plot_label), color = "gray50", size = 1) +
  
  geom_point(aes(color = ablation_type), size = 5) +
  
  theme_minimal(base_size = 14) +
  scale_color_manual(values = c("single-word" = "#4C72B0", "paired-word" = "#C44E52")) +
  
  scale_x_continuous(limits = c(min(top_offenders$cosine_similarity) - 0.05, 1.0)) +
  
  labs(
    title = "Top 20 Most Disruptive Variables",
    subtitle = "Length of the line represents total semantic drift away from the baseline (1.0)",
    x = "Cosine Similarity",
    y = NULL,
    color = "Ablation Type"
  ) +
  
  theme(
    panel.grid.minor.y = element_blank(),
    panel.grid.major.y = element_blank()
  )

ggsave("figures/ranked_lollipop_chart.png", plot = lollipop_chart, width = 15, 
       height = 15, dpi = 300)

#3D. RANKED LOLLIPOP EXCLUDING LASSA MENTION
top_offenders2 <- categorised_data %>%
  filter(!ablated_word %in% c("Lassa", "Lassa_fever", "Lassa_Fever")) %>%
  arrange(cosine_similarity) %>%
  slice_head(n = 20) %>%
  mutate(plot_label = fct_reorder(plot_label, desc(cosine_similarity)))

lollipop_chart <- ggplot(top_offenders2, aes(x = cosine_similarity, y = plot_label)) +
  
  geom_segment(aes(x = 1, xend = cosine_similarity, y = plot_label, 
                   yend = plot_label), color = "gray50", size = 1) +
  
  geom_point(aes(color = ablation_type), size = 5) +
  
  theme_minimal(base_size = 14) +
  scale_color_manual(values = c("single-word" = "#4C72B0", "paired-word" = "#C44E52")) +
  
  scale_x_continuous(limits = c(min(top_offenders$cosine_similarity) - 0.05, 1.0)) +
  
  labs(
    title = "Top 20 Most Disruptive Variables excluding mentions of 'Lassa'",
    subtitle = "Length of the line represents total semantic drift away from the baseline (1.0)",
    x = "Cosine Similarity",
    y = NULL,
    color = "Ablation Type"
  ) +
  
  theme(
    panel.grid.minor.y = element_blank(),
    panel.grid.major.y = element_blank()
  )

# Add prompt categories for colour mapping.
master_synthesis <- word_category_extraction(master_synthesis)

# Relationship between cosine similarity and the minimum local probability shift.
ggplot(master_synthesis, aes(x = cosine_similarity, y = worst_local_drop)) +
  geom_point(aes(color = macro_category), alpha = 0.5, linewidth = 3)  +
  geom_smooth(method = "lm", color = "blue", linetype = "dashed", linewidth = 1, se = FALSE) +
  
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
    axis.title.y = element_text(size = 15, margin = margin(r = 8)),
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 12),
    legend.text = element_text(size = 11))

ggsave("figures/semantic_drift_scatter_1.png", width =14, height = 8, dpi = 300)

# Pearson correlation and corresponding R-squared.
cor_test <- cor.test(master_synthesis$cosine_similarity, master_synthesis$worst_local_drop, method = "pearson")

r_val <- cor_test$estimate
r_squared <- r_val^2
p_val <- cor_test$p.value

cat(sprintf("Pearson r: %.4f\nR-squared: %.4f (%.2f%%)\np-value:   %.4e\n", 
            r_val, r_squared, r_squared * 100, p_val))

# Compare record-level local shifts by Presence status.

specificity_plot_data <- raw_deltas %>%
  mutate(Presence = factor(Presence, levels = c(0, 1)))

p_specificity <- ggplot(
  specificity_plot_data,
  aes(x = Presence, y = local_spatial_delta, fill = Presence)
) +
  geom_boxplot(alpha = 0.7, outlier.color = "darkred", outlier.alpha = 0.5) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
  theme_minimal() +
  scale_fill_manual(values = c("0" = "gray70", "1" = "darkred")) +
  scale_x_discrete(labels = c("0" = "Uninfected Vector Niche\n(Mastomys only)", 
                              "1" = "Lassa Spillover Niche\n(Mastomys + Lassa)")) +
  labs(
    title = "Local Probability Shifts by Site Status",
    subtitle = "Record-level shifts across ablations, relative to category full prompts",
    x = "Biological Ground Truth",
    y = "Local probability shift (ablated - category full prompt)"
  ) +
  theme(legend.position = "none") +
  scale_y_continuous(labels = scales::label_number())

ggsave("figures/model_specificity_boxplot.png", plot = p_specificity, width = 10, height = 7, dpi = 300)

# Categorise the record-level local deltas.
categorised_local_deltas <- word_category_extraction(raw_deltas) 

# Calculate the reference ROC-AUC for each category's full prompt.
category_baseline_auc <- categorised_local_deltas %>%
  group_by(macro_category, ablation_target) %>%
  summarise(
    category_full_prompt_auc = as.numeric(
      auc(roc(Presence, category_full_prompt_probability, quiet = TRUE))
    ),
    .groups = "drop"
  ) %>%
  distinct(macro_category, category_full_prompt_auc)

# Compare each word ablation with its category-matched full-prompt ROC-AUC.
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

# A. Lollipop chart of the 20 largest category-relative ROC-AUC decreases.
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
  
  guides(color = guide_legend(nrow = 2, byrow = TRUE)) +
  
  scale_x_continuous(expand = expansion(mult = c(0, 0.1))) +
  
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
    
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 18),
    legend.text = element_text(size = 14), 
    
    panel.grid.major.y = element_blank() 
  )

ggsave("figures/top_20_roc_ablation_lollipop.png", plot = p_lollipop, width = 18, height = 10, dpi = 300, bg = "white")


# B. Dumbbell chart for the 20 words with the largest category-relative decreases.
top_20_unique_words <- ablated_words_auc %>%
  group_by(ablated_word) %>%
  summarise(max_drop = max(category_auc_drop, na.rm = TRUE)) %>%
  arrange(desc(max_drop)) %>%
  slice_head(n = 20) %>%
  pull(ablated_word)

# Retain category-specific results for the selected words.
top_20_data <- ablated_words_auc %>%
  filter(ablated_word %in% top_20_unique_words) %>%
  mutate(ablated_word = fct_reorder(ablated_word, category_auc_drop, .fun = max))

p_dumbell <- ggplot(top_20_data, aes(x = category_auc_drop, y = ablated_word, color = macro_category)) +
  geom_line(aes(group = ablated_word), color = "gray70", linewidth = 1)  +
  geom_point(size = 5) +
  scale_color_manual(name = "Macro Category", values = universal_category_colours) +
  guides(color = guide_legend(nrow = 3, byrow = TRUE)) +
  scale_x_continuous(expand = expansion(mult = c(0.1, 0.1))) +
  labs(
    title = "Word Ablation: LE-SINR ROC-AUC Changes",
    subtitle = "Top 20 unique word ablations by largest category-relative ROC-AUC decrease",
    x = "Category full-prompt ROC-AUC - ablated ROC-AUC",
    y = NULL 
  ) +
  coord_cartesian(clip = "off") +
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
    panel.grid.minor.y = element_blank()
    
  )

ggsave("figures/Top20_unique_ROC_AUC_Dumbell.png", p_dumbell, width = 16, height = 10, dpi = 300)

# C. Faceted ROC curves for selected ablations and category-matched references.

# Select the six ablations with the largest category-relative ROC-AUC decreases.
top_6_words <- ablated_words_auc %>% slice_max(category_auc_drop, n = 6)

ablated_coords <- data.frame()
category_baseline_coords <- data.frame()

for (i in 1:nrow(top_6_words)) {
  word <- top_6_words$ablated_word[i]
  category <- top_6_words$macro_category[i]
  
  # Calculate the ROC curve for the ablated prompt.
  temp_df <- categorised_local_deltas %>%
    filter(ablated_word == word, macro_category == category)
  temp_roc <- roc(temp_df$Presence, temp_df$ablated_probability, quiet = TRUE)
  
  panel_label <- paste0("Ablated: ", word, "\n(", category, ")")
  
  temp_df_coords <- data.frame(
    FPR = 1 - temp_roc$specificities,
    TPR = temp_roc$sensitivities,
    panel_title = panel_label,
    macro_category = category
  )
  ablated_coords <- rbind(ablated_coords, temp_df_coords)
  
  # Calculate the ROC curve for the category-matched full prompt.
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

# Order panels by category-relative ROC-AUC decrease.
ordered_labels <- paste0("Ablated: ", top_6_words$ablated_word, "\n(", top_6_words$macro_category, ")")
ablated_coords$panel_title <- factor(ablated_coords$panel_title, levels = ordered_labels)
category_baseline_coords$panel_title <- factor(category_baseline_coords$panel_title, levels = ordered_labels)

p_roc_panels <- ggplot() +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray50", linewidth = 1) +
  
  # Category-matched full-prompt reference.
  geom_line(data = category_baseline_coords, aes(x = FPR, y = TPR), color = "black", linewidth = 1.2, alpha = 0.6) +
  # Word-ablation curve.
  geom_line(data = ablated_coords, aes(x = FPR, y = TPR, color = macro_category), linewidth = 1.5) +
  facet_wrap(~ panel_title, ncol = 3) +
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
    legend.position = "none",
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "gray80", fill = NA, linewidth = 1)
  )

ggsave("figures/roc_category_collapse_panels.png", plot = p_roc_panels, width = 14, height = 9, dpi = 300, bg = "white")

#7. CONTINUOUS BOYCE INDEX (ecospat): CALCULATION & VISUALISATION

# Use one copy of each baseline record.
baseline_data <- raw_deltas %>% 
  filter(ablation_target == first(ablation_target)) %>% 
  select(Presence, baseline_probability)

fit_all <- baseline_data$baseline_probability
obs_presences <- baseline_data %>% 
  filter(Presence == 1) %>% 
  pull(baseline_probability)

boyce_result <- ecospat.boyce(
  fit = fit_all,
  obs = obs_presences,
  nclass = 0, 
  PEplot = FALSE 
)

raw_cor <- if (!is.null(boyce_result$cor)) boyce_result$cor else boyce_result$Spearman.cor
cbi_score <- round(raw_cor, 3)
print(paste("Continuous Boyce Index (r_B):", cbi_score))

boyce_plot_df <- data.frame(
  HS = boyce_result$HS,
  PE_ratio = boyce_result$F.ratio
) %>%
  filter(!is.na(PE_ratio) & !is.nan(PE_ratio))

p_boyce <- ggplot(boyce_plot_df, aes(x = HS, y = PE_ratio)) +
  
  # P/E ratio of 1 represents expected use under random selection.
  geom_hline(yintercept = 1.0, linetype = "dashed", color = "gray50", linewidth = 1.2) +
  
  geom_line(color = "#377EB8", linewidth = 1.8) +
  geom_point(color = "#E41A1C", size = 3, alpha = 0.8) +
  
  labs(
    title = "Ecological Calibration: Continuous Boyce Curve",
    subtitle = paste0("Continuous Boyce Index (r_B) = ", cbi_score),
    x = "Predicted Probability / Habitat Suitability (HS)",
    y = "Predicted-to-Expected (P/E) Ratio"
  ) +
  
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

ggsave("figures/baseline_boyce_curve.png", plot = p_boyce, width = 10, height = 8, dpi = 300, bg = "white")

# Local probability shifts grouped by prompt category.
boxplot_data <- categorised_local_deltas %>%
  mutate(Category = reorder(macro_category, local_spatial_delta, FUN = median))

p_boxplot <- ggplot(boxplot_data, aes(x = local_spatial_delta, y = Category)) +
  
  # Zero marks no probability change relative to the category full prompt.
  geom_vline(xintercept = 0, linetype = "dashed", color = "black", linewidth = 1) +
  
  geom_boxplot(aes(fill = Category), alpha = 0.7, outlier.shape = 21, 
               outlier.fill = "white", outlier.size = 2) +
  
  scale_x_continuous(
    breaks = c(-0.05, 0.0, 0.2, 0.4, 0.6), 
    limits = c(-0.05, NA),
    expand = expansion(mult = c(0, 0.05)),
    guide = guide_axis(check.overlap = TRUE)
  ) +
  
  scale_fill_manual(values = universal_category_colours, guide = "none") +
  labs(
    title = "Macro-Level Impact: Prompt Category Distributions (at arha points)",
    subtitle = "Positive values indicate higher ablated than category full-prompt probabilities",
    x = "Δ Probability (Ablated - Category Full Prompt)",
    y = NULL
  ) +
  theme_minimal(base_size = 28) +
  theme(
    plot.title = element_text(face = "bold", size = 26),
    axis.text.y = element_text(face = "bold", size = 24),
    panel.grid.minor = element_blank(),
    plot.title.position = "plot"
    ) 

ggsave("figures/local_Category_Boxplot_.png", p_boxplot, width = 12, height = 8,
       dpi = 300)

# 9A. Word-specific local probability shifts.

# Select 20 distinct ablation targets with the lowest median shifts.
top_20_targets <- stratified_summary %>% 
  arrange(median_local_shift) %>% 
  distinct(ablation_target) %>% 
  head(20) %>%
  pull(ablation_target)

top_20_raw_data <- raw_deltas %>% 
  filter(ablation_target %in% top_20_targets) %>%
  word_category_extraction() %>% 
  
  mutate(
    Presence = case_when(
      Presence == 1 ~ "Present",
      Presence == 0 ~ "Absent",
      TRUE ~ as.character(Presence)
    ),
    Presence = as.factor(Presence) 
  )

# Create labels that distinguish repeated ablated words by prompt category
jitter_labels <- top_20_raw_data %>%
  distinct(ablation_target, ablated_word, macro_category) %>%
  mutate(plot_label = paste0(ablated_word, " (", macro_category, ")"))
clean_y_labels <- setNames(jitter_labels$plot_label, jitter_labels$ablation_target)

# Keep ablation targets distinct in the data and use readable labels in the plot.
delta_jitter <- ggplot(top_20_raw_data, aes(
  x = local_spatial_delta, 
  
  y = reorder(ablation_target, local_spatial_delta, FUN = function(x) -median(x, na.rm = TRUE))
)) +
  
  geom_jitter(aes(color = Presence), height = 0.15, alpha = 0.25, size = 1.5) +
  geom_boxplot(alpha = 0, color = "black", outlier.shape = NA, linewidth = 0.8) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray40", linewidth = 1) +
  
  theme_minimal() +
  labs(
    title = "Local Probability Shifts for Selected Ablations",
    subtitle = "Selected ablations with the most negative median shifts; points show ARHA records",
    x = "Ablated probability - category full-prompt probability",
    y = NULL,
    color = "Site Status"
  ) +
  
  scale_x_continuous(
    breaks = scales::breaks_pretty(n = 8),
    expand = expansion(mult = c(0.02, 0.02))
  ) +
  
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

# 9B. Local-delta boxplots by Presence status.

dumbbell_data <- top_20_raw_data %>%
  group_by(ablation_target, ablated_word, Presence) %>%
  summarize(median_delta = median(local_spatial_delta, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = Presence, values_from = median_delta) 

# Use short word labels for the plot.
clean_y_labels <- setNames(dumbbell_data$ablated_word, dumbbell_data$ablation_target) #2nd use 

p_variance <- ggplot(top_20_raw_data, aes(
  x = local_spatial_delta,
  
  y = reorder(ablation_target, local_spatial_delta, FUN = function(x) -median(x, na.rm = TRUE)),
  
  fill = Presence
)) +
  
  geom_boxplot(
    color = "black",
    linewidth = 0.6,
    outlier.size = 2,
    outlier.alpha = 0.5
  ) +
  scale_x_continuous(
    breaks = scales::breaks_pretty(n = 8),
    expand = expansion(mult = c(0.02, 0.02))
  ) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray40", linewidth = 1) +
  
  theme_minimal(base_size = 26) +
  scale_fill_manual(values = c("Absent" = "#00BFC4", "Present" = "#F8766D")) +
  
  scale_y_discrete(labels = clean_y_labels) +
  
  labs(
    title = "Local Probability Shifts by Ablation and Site Status",
    subtitle = "Each shift is ablated minus category full-prompt probability",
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

# PR curve and PR-AUC.

# Use one copy of each baseline record.
baseline_data <- raw_deltas %>%
  filter(ablation_target == first(ablation_target))

pos_preds <- baseline_data$baseline_probability[baseline_data$Presence == 1]
neg_preds <- baseline_data$baseline_probability[baseline_data$Presence == 0]

# Calculate PR-AUC and prevalence from the same records.
pr_obj <- pr.curve(scores.class0 = pos_preds, scores.class1 = neg_preds, curve = TRUE)
pr_auc <- round(pr_obj$auc.integral, 3)
prevalence <- mean(baseline_data$Presence)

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


ggsave("figures/precision_recall_plot.png", plot = pr_plot, width = 18, height = 10, dpi = 300 )
