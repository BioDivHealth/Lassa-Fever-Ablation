---
title: "03_LE_SINR_report.qmd"
author: "Adeshola Okubena"
format: gfm
execute:
  echo: true
  warning: false
  message: false
  fig-width: 10
  fig-height: 7
---

# Le-SINR Report (R analysis)

## Load libraries and external functions


``` r
library(tidyverse)
library(ggplot2)
library(scales)
library(dplyr)
library(patchwork)
library(terra)
library(ggrepel)
library(forcats)
library(sf)
library(tools)
library(pROC)
library(PRROC)
library(ecospat)
library(stringr)
library(broom)
library(here)
source("functions.R")
```

## Global parameters and configuration


``` r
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
```

# Data Engineering

The script does the following:

1.  Load appropriate libraries
2.  Create the directories: results, data and figures
3.  Load .tif files from outputs (single word ablations) and outputs2 (multiple word ablations and stacks them
4.  Loads arha data
5.  Prepares data for global analysis: when LE-SINR's base performance is against 1000 pseudo-absence of random background points to assess how prompt categories are affected by their word ablation. To see what effects certain words have on spatial predictions in the form of continuous probability.
6.  The key to quantifying global analysis being the delta calculation. This quantifies the difference word ablations makes on initial probability of *M. natalensis* being at a location.
7.  Local analysis: is when the coordinates of LE-SINR's predictions are pulled out that correspond to the arha points, to see how the model's predictions align with the ground truth. For example in the arha data set *M. natalensis* can be LASV negative or positive. This point in the analysis allows the comparison at specific *M. natalensis* trapping locations. When at the trapping location *M. natalensis* is negative for LASV is negative does the model predictions score the probability for presence lower compared to at a location where *M. natalensis* is positivefor is the model's probability score higher.
8.  With this script the raw values of these local and global analysis can be extracted as well as the dispersion of the data, including median, interquartile range and the minimum of the delta (lowest absolute value of delta probability)
9.  Finally this information is saved as csv's for data analysis and statistical evaluation

Full code can be found in 02_ablation_data_engineering.R

## Load data


``` r
# Load the global metrics from the Python pipeline
global_metrics <- read_csv("data/ablation_metrics_summary.csv")

hotspot_failures <- read_csv("results/raw_hotspot_failures.csv")
all_extracted_results <- read_csv("results/arha_all_local_deltas.csv") #
stratified_summary <- read_csv("results/arha_stratified_summary.csv")
master_synthesis <- read_csv("results/master_ablation_synthesis.csv")
categorised_data <- read_csv("results/categorised_data.csv")
#Load the raw local deltas for roc-auc visualisations
raw_deltas <- read_csv("results/arha_all_local_deltas.csv")
categorised_deltas_df <- read_csv("results/processed_global_deltas.csv")
#| echo: true
```

# Statistical Evaluations

## Data Distribution (worst local drop)

For the local analysis, each ablated raster is compared at the ArHa records with the unablated full-prompt raster from the same prompt category. `local_spatial_delta` is calculated as the ablated probability minus that category-matched full-prompt probability. The separate `baseline_probability` column retains Base Text predictions for the baseline performance analyses below.


``` r
# histogram

master_synthesis %>%
  ggplot(aes(worst_local_drop)) +
  geom_histogram(color = "blue", fill = alpha("blue", 0.3), bins  = 30)+
  theme_minimal()+
  ggtitle("Worst local drop distribution") +
  ylab("Count")
```

![plot of chunk unnamed-chunk-4](05_le_sinr_report_files/figure-commonmark/unnamed-chunk-4-1.png)

The histogram suggests that the distribution of `worst_local_drop` is non-normal. Spearman's rank correlation assesses a monotonic association without requiring a linear relationship or normally distributed variables. It is used here to describe the rank association between cosine similarity and `worst_local_drop`.

## Calculate Spearman's correlation coefficient

The Spearman correlation describes whether higher cosine similarity tends to occur with higher or lower `worst_local_drop`; it does not by itself establish a causal effect.


``` r
drift_correlation <- cor(
  master_synthesis$cosine_similarity,
  master_synthesis$worst_local_drop,
  use = "complete.obs",
  method = "spearman" # Measures monotonic association without assuming linearity
)

print(paste("Spearman correlation (cosine similarity vs. minimum local shift):", round(drift_correlation, 4)))
```

```
## [1] "Spearman correlation (cosine similarity vs. minimum local shift): 0.2614"
```

The updated Spearman correlation (rho = 0.261) indicates a positive monotonic association between the two variables.

## Fit Linear Model (Cosine similarity and Local Spatial Delta)

This model assesses the association between cosine similarity to the category-matched full-prompt embedding and the most extreme local probability shift relative to that same category's full-prompt map, summarized by `worst_local_drop`.

This outcome focuses on an extreme local shift rather than an average shift, so it describes the largest observed local response and may be sensitive to extreme values.


``` r
# Fit a linear model for the minimum local probability shift
reliance_model <- lm(worst_local_drop ~ cosine_similarity, data = master_synthesis)

# View the formal statistical summary
summary(reliance_model)
```

```
##
## Call:
## lm(formula = worst_local_drop ~ cosine_similarity, data = master_synthesis)
##
## Residuals:
##       Min        1Q    Median        3Q       Max
## -0.133616 -0.007765  0.005804  0.011935  0.062649
##
## Coefficients:
##                   Estimate Std. Error t value Pr(>|t|)
## (Intercept)       -0.27721    0.03854  -7.192 1.99e-12 ***
## cosine_similarity  0.26619    0.03896   6.832 2.13e-11 ***
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
##
## Residual standard error: 0.02059 on 577 degrees of freedom
## Multiple R-squared:  0.07485,	Adjusted R-squared:  0.07324
## F-statistic: 46.68 on 1 and 577 DF,  p-value: 2.129e-11
```

Extract and combine table


``` r
# 1. Extract both tables
model_coefficients <- tidy(reliance_model)
model_statistics <- glance(reliance_model)

# 2. Stitch them together side-by-side
master_model_report <- cross_join(model_coefficients, model_statistics)

#3. View
print(master_model_report)
```

```
## # A tibble: 2 × 17
##   term   estimate std.error statistic.x p.value.x r.squared adj.r.squared  sigma
##   <chr>     <dbl>     <dbl>       <dbl>     <dbl>     <dbl>         <dbl>  <dbl>
## 1 (Inte…   -0.277    0.0385       -7.19  1.99e-12    0.0748        0.0732 0.0206
## 2 cosin…    0.266    0.0390        6.83  2.13e-11    0.0748        0.0732 0.0206
## # ℹ 9 more variables: statistic.y <dbl>, p.value.y <dbl>, df <dbl>,
## #   logLik <dbl>, AIC <dbl>, BIC <dbl>, deviance <dbl>, df.residual <int>,
## #   nobs <int>
```


``` r
# 3. Save as a single CSV
write_csv(master_model_report, "results/master_reliance_model_report.csv")
```

Cosine similarity had a positive, statistically significant association with `worst_local_drop` in this linear model (slope = 0.266, p < 0.001), but the model accounted for about 7.5% of the outcome's variation (adjusted R-squared = 0.073). Thus, cosine similarity alone is a weak linear predictor of this measure.

The low R-squared does not establish that the relationship is non-linear, or that token identity is more influential than embedding similarity. The scatterplot suggests that a straight line may not capture the full pattern; this would require a separate model comparison to assess.


``` r
ggplot(master_synthesis, aes(x = cosine_similarity, y = worst_local_drop)) +
  geom_point() +
  stat_smooth(method = "lm",
              col = "#C42126", se = FALSE, linewidth = 1) +
  labs(title = "Linear relationship between cosine similarity and minimum local probability shift",
       subtitle = "A linear fit captures only a small share of the variation")
```

![plot of chunk unnamed-chunk-9](05_le_sinr_report_files/figure-commonmark/unnamed-chunk-9-1.png)

The scatterplot shows substantial variation in `cosine_similarity` and `worst_local_drop`, including among observations with similarly high cosine similarity. This indicates that cosine similarity alone does not capture all variation in this outcome; it does not establish which other factors account for that variation.

## Paired Wilcoxon signed-rank test

A two-sided paired Wilcoxon signed-rank test was used to compare each ablation's `worst_local_drop` summary between Presence = 1 and Presence = 0. Each ablation contributes a summary to both groups, so the observations are paired by ablation.


``` r
stratified_summary$Presence <- as.factor(stratified_summary$Presence)

# Pair each ablation's Presence = 1 and Presence = 0 summaries
paired_spatial_summary <- stratified_summary %>%
  select(ablation_target, Presence, worst_local_drop) %>%
  pivot_wider(
    names_from = Presence,
    values_from = worst_local_drop,
    names_prefix = "Presence_"
  ) %>%
  drop_na(Presence_0, Presence_1)

# Compare paired summaries across presence and absence records
specificity_test <- wilcox.test(
  paired_spatial_summary$Presence_1,
  paired_spatial_summary$Presence_0,
  paired = TRUE
)

# Clean and save the results using broom
clean_specificity_test <- tidy(specificity_test)

print(clean_specificity_test)
```

```
## # A tibble: 1 × 4
##   statistic p.value   method                                         alternative
##       <dbl> <chr>     <chr>                                          <chr>
## 1    118023 < 2.2e-16 Wilcoxon signed rank test with continuity cor… two.sided
```

[Output]{.underline}

The paired two-sided test returned p < $2.2 \times 10^{-16}$.

This is evidence that the paired `worst_local_drop` summaries tend to differ between Presence = 1 and Presence = 0 records. It tests a difference in local probability shifts, not predictive accuracy.

The result indicates that local probability responses to ablation differed between these groups. It does not, by itself, demonstrate degraded ability to identify Lassa fever host habitats.


``` r
# Calculate median, IQR, and quartiles for the worst_local_drop by group
group_stats <- stratified_summary %>%
  group_by(Presence) %>%
  summarize(
    Median = median(worst_local_drop, na.rm = TRUE),
    IQR = IQR(worst_local_drop, na.rm = TRUE),
    Q1 = quantile(worst_local_drop, 0.25, na.rm = TRUE),
    Q3 = quantile(worst_local_drop, 0.75, na.rm = TRUE),
    Count = n()
  )

print(group_stats)
```

```
## # A tibble: 2 × 6
##   Presence   Median    IQR      Q1        Q3 Count
##   <fct>       <dbl>  <dbl>   <dbl>     <dbl> <int>
## 1 0        -0.0101  0.0321 -0.0331 -0.00109    579
## 2 1        -0.00655 0.0200 -0.0204 -0.000445   579
```

``` r
#the count is the number of ablations
```

These summaries describe the distribution of `worst_local_drop` in each group.

The median minimum signed shift was -0.0101 for Presence = 0 and -0.00655 for Presence = 1; the IQRs were 0.0321 and 0.0200, respectively. These are descriptive differences in the probability-shift summary.

These results describe local probability shifts relative to each category's full prompt. They should not be interpreted as a difference in predictive accuracy without a separate performance analysis.

# [Data visualisations]{.underline}

## Continuous Boyce Index


``` r
# Isolate the baseline predictions for all 161 ArHa trapping records
baseline_data <- raw_deltas %>%
  # Automatically filter for only the rows belonging to the very first ablation target
  filter(ablation_target == first(ablation_target)) %>%
  select(Presence, baseline_probability)

# Prepare the two vectors required by ecospat.boyce()
fit_all <- baseline_data$baseline_probability                   # All trapping records; repeated coordinates are retained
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
```

```
## [1] "Continuous Boyce Index (r_B): -0.504"
```

``` r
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
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(color = "gray30", size = 12, margin = margin(b = 12)),
    plot.title.position = "plot",
    axis.title.x = element_text(face = "bold", size = 12, margin = margin(t = 10)),
    axis.title.y = element_text(face = "bold", size = 12, margin = margin(r = 10)),
    axis.text = element_text(size = 10, color = "black"),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "gray80", fill = NA, linewidth = 1)
  )

# Save the visualisation
print(p_boyce)
```

![plot of chunk unnamed-chunk-12](05_le_sinr_report_files/figure-commonmark/unnamed-chunk-12-1.png)

• At the beginning of the curve the line represents a region in which the model predicts more presences by chance.

• Following that the curve dips below the dashed line, this shows that the model predicts fewer presences than expected by chance.

• Overall there is a negative sloping trend. This means that the model predicts high suitability where species is rarely found and low suitability where it actually lives.

## Precision Recall Curve


``` r
# 1. Select the baseline predictions for all ArHa trapping records
baseline_data <- raw_deltas %>%
  filter(ablation_target == first(ablation_target))

# 2. Separate continuous probabilities by true binary class
pos_preds <- baseline_data$baseline_probability[baseline_data$Presence == 1]
neg_preds <- baseline_data$baseline_probability[baseline_data$Presence == 0]

# 3. Compute PR curve, PR-AUC, and prevalence from the same trapping records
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

#show figure
print(pr_plot)
```

![plot of chunk unnamed-chunk-13](05_le_sinr_report_files/figure-commonmark/unnamed-chunk-13-1.png)

### Model performance on the precision-recall curve

On the 161 ArHa trapping records (representing 110 host records at 83 coordinates), the baseline model has a PR-AUC of **0.612**, below the positive-record prevalence of **0.702**. Because multiple trapping records can share a host or coordinate, these are record-weighted results rather than scores over 161 independent sites. Overall, the predicted probabilities weakly prioritise positive records over negative records: the model does not achieve strong precision while identifying positives.

The curve shows the trade-off directly. At recall around 0.5, precision is only about 0.6, meaning that many sites flagged positive at that operating point are false positives. Precision improves to roughly 0.7 when recall is high, but that is close to the prevalence reference ( \~70% of the dataset is positive for LASV) rather than a clear separation of positive from negative sites. The fluctuations at low recall also show that predictions for the highest-scored few sites are unstable.

Overall, the baseline predictions capture some positive sites, but do not distinguish spillover-positive locations from negative locations reliably in this sample.

## ROC-AUC Calculation


``` r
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
```


``` r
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
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(color = "gray30", size = 12, margin = margin(b = 12)),
    axis.text.y = element_text(face = "bold", size = 12, color = "black"),
    axis.title.x = element_text(face = "bold", size = 13, margin = margin(t = 12)),
    axis.text.x = element_text(size = 11, color = "black"),

    # Keep the legend at the bottom, but size the text so it fits comfortably
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 13),
    legend.text = element_text(size = 11),

    panel.grid.major.y = element_blank()
  )

print(p_lollipop)
```

![plot of chunk unnamed-chunk-15](05_le_sinr_report_files/figure-commonmark/unnamed-chunk-15-1.png)

``` r
# Save the plot with a wide enough canvas
#ggsave("figures/top_20_roc_ablation_lollipop.png", plot = p_lollipop, width = 18, height = 10, dpi = 300, bg = "white")
```

- ROC-AUC changes compare each word ablation with the full prompt from its own category.
- ROC-AUC summarizes a model's ability to rank presence records above absence records across thresholds.
- Category-relative ROC-AUC change is calculated as category full-prompt ROC-AUC minus ablated-prompt ROC-AUC; positive values indicate lower ROC-AUC after ablation, while negative values indicate higher ROC-AUC after ablation.
- These comparisons suggest that removing some words was associated with lower discrimination in this sample. They do not establish that the same words will have the same effects in other data or settings.


``` r
# C. DUMBELL (TYPE OF LOLLIPOP) CHART: TOP 20 UNIQUE WORDS (USING ABLATED_WORDS_AUC)

# Identify the top 20 unique words associated with the largest AUC drops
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
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(color = "gray30", size = 12, margin = margin(b = 12)),
    axis.text.y = element_text(face = "bold", size = 12, color = "black"),
    axis.title.x = element_text(face = "bold", size = 13, margin = margin(t = 12)),
    axis.text.x = element_text(size = 11, color = "black"),
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 12),
    legend.text = element_text(size = 10),
    panel.grid.major.y = element_blank(),
    panel.grid.minor.y = element_blank() # Kept this from your original to keep the background clean

  )

print(p_dumbell)
```

![plot of chunk unnamed-chunk-16](05_le_sinr_report_files/figure-commonmark/unnamed-chunk-16-1.png)

- Unique is means the first 20 unique mentions. Not including when a word is repeated over different categories like the prior plot.

- This plot tracks the words ordered by the largest drop in ROC-AUC on the right as well as the other categorical mentions of the word ablations and the impact they have on the ROC-AUC change value.

- The plotted ROC-AUC changes vary across categories: an ablation associated with a decrease in one category may be associated with a smaller decrease or an increase in another.

- A positive ROC-AUC change means full-prompt ROC-AUC was higher than ablated-prompt ROC-AUC in this evaluation. This is consistent with lower discrimination after that ablation, but does not by itself establish why the change occurred.

- A negative ROC-AUC change means ROC-AUC was higher after ablation in this evaluation. It does not establish that the removed word caused confusion or that the model gained "clarity."

- The same word can have different category-relative ROC-AUC changes in different prompt categories.

- These comparisons describe changes in discrimination on the evaluated ArHa records; they do not establish effects in other datasets or environments.

- A word's category-relative ROC-AUC change can differ across prompt categories. These results describe context-specific comparisons and do not establish why those differences occur.


``` r
# D. VISUALISATION: FACETED ROC CURVES (SINGLE WORD VS CATEGORY BASELINE)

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
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(color = "gray30", size = 11, margin = margin(b = 10)),
    plot.title.position = "plot",
    axis.title.x = element_text(face = "bold", size = 10, margin = margin(t = 8)),
    axis.title.y = element_text(face = "bold", size = 10, margin = margin(r = 8)),
    axis.text = element_text(size = 9, color = "black"),
    strip.text = element_text(face = "bold", size = 9, color = "black", margin = margin(b = 5, t = 5)),
    legend.position = "none", # Legend hidden since panels state the category
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "gray80", fill = NA, linewidth = 1)
  )

print(p_roc_panels)
```

![plot of chunk unnamed-chunk-17](05_le_sinr_report_files/figure-commonmark/unnamed-chunk-17-1.png)

This panel shows ROC curves for six selected word ablations with the largest category-relative ROC-AUC decreases.

This panel visually compares the ROC curves for each selected word ablation and its category-level reference. A curve below its reference over parts of the plot indicates lower true-positive rates at those false-positive rates, but the plot alone does not establish statistical significance. For `variation`, the ablated curve is lower over portions of the range; similar patterns appear for `feeder`, `seeds`, and `food`.

For each selected word, the coloured curve is compared with the full prompt from that word's category. Where one curve is above the other, it has higher true-positive rates at those false-positive rates. These curves are descriptive and do not by themselves establish statistical significance or explain the difference.

In the Anthropogenic Commensalism panel, the `Mastomys_Natalensis` ablation curve is below its category reference over much of the plotted range, consistent with lower discrimination in this evaluation. The result is specific to this sample and comparison; it does not establish that this token is universally critical to spatial predictive accuracy.


``` r
# Isolate the baseline predictions for all 161 ArHa trapping records
baseline_data <- raw_deltas %>%
  # Automatically filter for only the rows belonging to the very first ablation target
  filter(ablation_target == first(ablation_target)) %>%
  select(Presence, baseline_probability)

# Prepare the two vectors required by ecospat.boyce()
fit_all <- baseline_data$baseline_probability                   # All trapping records; repeated coordinates are retained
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
```

```
## [1] "Continuous Boyce Index (r_B): -0.504"
```

``` r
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
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(color = "gray30", size = 12, margin = margin(b = 12)),
    plot.title.position = "plot",
    axis.title.x = element_text(face = "bold", size = 12, margin = margin(t = 10)),
    axis.title.y = element_text(face = "bold", size = 12, margin = margin(r = 10)),
    axis.text = element_text(size = 10, color = "black"),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "gray80", fill = NA, linewidth = 1)
  )

# Save the visualisation
print(p_boyce)
```

![plot of chunk unnamed-chunk-18](05_le_sinr_report_files/figure-commonmark/unnamed-chunk-18-1.png)

• At the beginning of the curve the line represents a region in which the model predicts more presences by chance.

• Following that the curve dips below the dashed line, this shows that the model predicts fewer presences than expected by chance.

• Overall there is a negative sloping trend. This means that the model predicts high suitability where species is rarely found and low suitability where it actually lives.


``` r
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
    expand = expansion(mult = c(0, 0.05)) # Keeps the zero-point anchored cleanly
  ) +

  scale_x_continuous(guide = guide_axis(check.overlap = TRUE)) +

  # Formatting aesthetics
  scale_fill_manual(values = universal_category_colours, guide = "none") + # follow
  labs(
    title = "Macro-Level Impact: Prompt Category Distributions (at arha points)",
    subtitle = "Positive values indicate higher ablated than category full-prompt probabilities",
    x = "Δ Probability (Ablated - Category Full Prompt)",
    y = NULL # Remove the "Category" label since the y-axis text is self-explanatory
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    axis.text.y = element_text(face = "bold", size = 12),
    panel.grid.minor = element_blank(),
    plot.title.position = "plot"
  )

print(p_boxplot)
```

![plot of chunk unnamed-chunk-19](05_le_sinr_report_files/figure-commonmark/unnamed-chunk-19-1.png)

- **Predominantly positive shifts:** Many word ablations have positive local probability deltas relative to the baseline. This describes the direction of the measured changes and does not by itself indicate improved or worsened predictive performance.

- **Variation across categories:** The distributions of local probability changes vary across prompt categories, suggesting category-specific response patterns in these data. This does not by itself quantify predictive accuracy.

- **Variation in spread:** Some categories have wider distributions and longer tails of local probability changes. These plots alone cannot establish that the prompt categories suppress confidence in spatial mapping.

  # Conclusions

  LE-SINR's predicted probabilities changed after prompt ablations relative to the unablated full prompt from the same category, and the size and direction of those changes varied across words and prompt categories. These map changes alone do not show that a prompt improves predictive accuracy. In this ArHa sample, Base Text predictions showed limited discrimination between LASV-positive and LASV-negative trapping records (PR-AUC 0.612; positive-record prevalence 0.702). The regression and paired group comparison describe associations in this dataset; they do not establish that token identity is more influential than embedding similarity or that ablation degrades habitat identification.
