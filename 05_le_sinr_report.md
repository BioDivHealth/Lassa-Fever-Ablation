# 03_LE_SINR_report.qmd
Adeshola Okubena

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
3.  Load .tif files from outputs (single word ablations) and outputs2
    (multiple word ablations and stacks them
4.  Loads arha data
5.  Prepares data for global analysis: when LE-SINR’s base performance
    is against 1000 pseudo-absence of random background points to assess
    how prompt categories are affected by their word ablation. To see
    what effects certain words have on spatial predictions in the form
    of continuous probability.
6.  The key to quantifying global analysis being the delta calculation.
    This quantifies the difference word ablations makes on initial
    probability of *M. natalensis* being at a location.
7.  Local analysis: is when the coordinates of LE-SINR’s predictions are
    pulled out that correspond to the arha points, to see how the
    model’s predictions align with the ground truth. For example in the
    arha data set *M. natalensis* can be LASV negative or positive. This
    point in the analysis allows the comparison at specific *M.
    natalensis* trapping locations. When at the trapping location *M.
    natalensis* is negative for LASV is negative does the model
    predictions score the probability for presence lower compared to at
    a location where *M. natalensis* is positivefor is the model’s
    probability score higher.
8.  With this script the raw values of these local and global analysis
    can be extracted as well as the dispersion of the data, including
    median, interquartile range and the minimum of the delta (lowest
    absolute value of delta probability)
9.  Finally this information is saved as csv’s for data analysis and
    statistical evaluation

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

``` r
# histogram 

master_synthesis %>% 
  ggplot(aes(worst_local_drop)) +
  geom_histogram(color = "blue", fill = alpha("blue", 0.3), bins  = 30)+
  theme_minimal()+
  ggtitle("Worst local drop distribution") +
  ylab("Count")
```

![](05_le_sinr_report_files/figure-commonmark/unnamed-chunk-4-1.png)

This clearly shows a non-normal distribution of the worst local drop.
Spearman’s rank is non-parametric, not assuming normal distribution,
robust against outliers, therefore appropriate for measuring the
correlation between worst local drop and cosine similarity.

## Calculate Spearman’s correlation coefficient

As cosine similarity *increases* (meaning semantics remain mostly
intact), the probability inflation (spatial failure) becomes more
severe.

``` r
drift_correlation <- cor(
  master_synthesis$cosine_similarity, 
  master_synthesis$worst_local_drop, 
  use = "complete.obs", 
  method = "spearman" # Spearman handles non-linear ranking relationships well
)

print(paste("Correlation between Text Drift and Local Failure:", round(drift_correlation, 4)))
```

    [1] "Correlation between Text Drift and Local Failure: 0.442"

Output: indicates indicates a moderate-to-strong positive monotonic
relationship between two variables

## Fit Linear Model (Cosine similarity and Local Spatial Delta)

This shows how the ablation of a prompt (measured by cosine similarity)
effects the most extreme values in spatial delta. So the degree of which
the prompt ablation causes the most dramatic change in the continuous
probability at a location. The linear model quantifies to what extent
this occurs.

This measures to what extent word ablation has an impact on spatial
probabilities or alternatively the importance and magnitude physical
features of the environment affects the probability of estimating local
infected populations. This is because a smaller linear correlation could
indicate the environmental features of the LE-SINR model matter more
than the words given to the LLM in the model.

The most extreme values were focused on compared to an average because,
the individual impacts of word ablation are small in probability and
averaging would ‘mute’ the extreme values on both sides and bring it
toward zero.

``` r
# Fit a linear model predicting spatial failure based on text drift
reliance_model <- lm(worst_local_drop ~ cosine_similarity, data = master_synthesis)

# View the formal statistical summary
summary(reliance_model)
```

    Call:
    lm(formula = worst_local_drop ~ cosine_similarity, data = master_synthesis)

    Residuals:
          Min        1Q    Median        3Q       Max 
    -0.015572 -0.008679 -0.004612  0.010164  0.035870 

    Coefficients:
                      Estimate Std. Error t value Pr(>|t|)    
    (Intercept)       -0.09879    0.02057  -4.802 2.00e-06 ***
    cosine_similarity  0.11550    0.02080   5.554 4.26e-08 ***
    ---
    Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

    Residual standard error: 0.01099 on 577 degrees of freedom
    Multiple R-squared:  0.05075,   Adjusted R-squared:  0.0491 
    F-statistic: 30.85 on 1 and 577 DF,  p-value: 4.264e-08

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

    # A tibble: 2 × 17
      term   estimate std.error statistic.x p.value.x r.squared adj.r.squared  sigma
      <chr>     <dbl>     <dbl>       <dbl>     <dbl>     <dbl>         <dbl>  <dbl>
    1 (Inte…  -0.0988    0.0206       -4.80   2.00e-6    0.0507        0.0491 0.0110
    2 cosin…   0.116     0.0208        5.55   4.26e-8    0.0507        0.0491 0.0110
    # ℹ 9 more variables: statistic.y <dbl>, p.value.y <dbl>, df <dbl>,
    #   logLik <dbl>, AIC <dbl>, BIC <dbl>, deviance <dbl>, df.residual <int>,
    #   nobs <int>

``` r
# 3. Save as a single CSV
write_csv(master_model_report, "results/master_reliance_model_report.csv")
```

The R squared shows how well the model fits to the actual data. The
linear relationship between the worst local drop and cosine similarity
is weak, according to the the adjusted R square only ~5% of the cosine
similarity explains the worst local spatial failure.

Clearly a linear model can not encapsulate the relationship between
cosine similarity and worst local drop because the relationship between
them is non-linear

``` r
ggplot(master_synthesis, aes(x = worst_local_drop, y = cosine_similarity)) +
  geom_point() +
  stat_smooth(method = "lm",
              col = "#C42126", se = FALSE, linewidth = 1) +
  labs(title = "Linear relationship between worst local drop (spatial delta) and cosine similarity",
       subtitle = "Demostrates a non-linear relationship")
```

![](05_le_sinr_report_files/figure-commonmark/unnamed-chunk-9-1.png)

This demonstrates the most of the spatial delta from 0 to higher values
(0.06) is compressed into a higher cosine similarity with a very weak
linear relationship. Necessitating Spearman’s rank correlation.

## Wilcoxon rank-sum test

A Wilcoxon rank-sum test was conducted to compare the severity of
spatial degradation between verified vector hotspots (Presence == 1) and
*Mastomys Natalensis* environments (Presence == 0).

Non-parametric test hypothesis test that compares the two independent
samples. The alternative hypothesis here is that there is a difference
in the spatial degradation between LASV-positive *M. Natalensis*
(presence) and LASV-negative *M. Natalensis* (absence).

``` r
stratified_summary$Presence <- as.factor(stratified_summary$Presence)

# Run the Wilcoxon rank-sum test comparing the drops between hotspots (1) and background (0)
specificity_test <- wilcox.test(worst_local_drop ~ Presence, data = stratified_summary)

# Clean and save the results using broom
clean_specificity_test <- tidy(specificity_test)

print(clean_specificity_test)
```

    # A tibble: 1 × 4
      statistic      p.value method                                      alternative
          <dbl>        <dbl> <chr>                                       <chr>      
    1   207468. 0.0000000222 Wilcoxon rank sum test with continuity cor… two.sided  

<u>Output</u>

With a p-value is $2.22 \times 10^{-8}$, far below the standard
significance threshold of 0.05.

We confidently **reject the null hypothesis**. There is a highly
statistically significant difference in the `worst_local_drop` values
between your hotspots (`Presence = 1`) and the background
(`Presence = 0`).

The significant p-value confirms that ablation of does not cause a
uniform, global change in continuous probability delta. The impact of
text ablation differs depending on whether the place is at a confirmed
presence or absence site.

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

    # A tibble: 2 × 6
      Presence Median    IQR      Q1     Q3 Count
      <fct>     <dbl>  <dbl>   <dbl>  <dbl> <int>
    1 0        0.0138 0.0237 0.00842 0.0322   591
    2 1        0.0104 0.0188 0.00693 0.0257   591

``` r
#the count is the number of ablations
```

This summarises the fact that the spread of delta probability varies
between presence and absence sites.

Absence has a larger median, so all the middle of all data points causes
a larger difference in probability. Furthermore a larger interquartile
range, so the delta probability in absence causes a larger spread of
probability inflation.

The exact opposite can be said for median and IQR in presence. LE-SINR
inflates probability more and across a wider range at absence points
compared to presence.

# <u>Data visualisations</u>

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

    [1] "Continuous Boyce Index (r_B): -0.504"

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

![](05_le_sinr_report_files/figure-commonmark/unnamed-chunk-12-1.png)

• At the beginning of the curve the line represents a region in which
the model predicts more presences by chance.

• Following that the curve dips below the dashed line, this shows that
the model predicts fewer presences than expected by chance.

• Overall there is a negative sloping trend. This means that the model
predicts high suitability where species is rarely found and low
suitability where it actually lives.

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

![](05_le_sinr_report_files/figure-commonmark/unnamed-chunk-13-1.png)

### Model performance on the precision-recall curve

On the 161 ArHa trapping records (representing 110 host records at 83
coordinates), the baseline model has a PR-AUC of **0.612**, below the
positive-record prevalence of **0.702**. Because multiple trapping
records can share a host or coordinate, these are record-weighted
results rather than scores over 161 independent sites. Overall, the
predicted probabilities weakly prioritise positive records over negative
records: the model does not achieve strong precision while identifying
positives.

The curve shows the trade-off directly. At recall around 0.5, precision
is only about 0.6, meaning that many sites flagged positive at that
operating point are false positives. Precision improves to roughly 0.7
when recall is high, but that is close to the prevalence reference (
~70% of the dataset is positive for LASV) rather than a clear separation
of positive from negative sites. The fluctuations at low recall also
show that predictions for the highest-scored few sites are unstable.

Overall, the baseline predictions capture some positive sites, but do
not distinguish spillover-positive locations from negative locations
reliably in this sample.

## ROC-AUC Calculation

``` r
# Clean Strings and Categorise the Data
categorised_local_deltas <- word_category_extraction(raw_deltas) 

# Calculate the Single Global Baseline AUC
global_baseline_df <- categorised_local_deltas %>% 
  filter(macro_category == "Base Text") %>% 
  # Extract exactly one full set of points by grabbing the first target
  filter(ablation_target == first(ablation_target))

# Calculate the AUC using the pre-existing baseline_probability column
global_baseline_auc <- as.numeric(auc(roc(
  global_baseline_df$Presence,
  global_baseline_df$baseline_probability,
  quiet = TRUE
)))

#Calculate the Global AUC Drop for Every Word compared to its prompt category
ablated_words_auc <- categorised_local_deltas %>%
  filter(macro_category != "Base Text" & !is.na(ablated_word)) %>%
  group_by(macro_category, ablated_word) %>%
  summarise(
    ablated_auc = as.numeric(auc(roc(Presence, ablated_probability, quiet = TRUE))),
    .groups = "drop"
  ) %>%
  mutate(global_auc_drop = global_baseline_auc - ablated_auc) %>%
  arrange(desc(global_auc_drop))
```

``` r
# A. VISUALISATION: LOLLIPOP CHART (TOP 20)

# Filter and prep the data for plotting
plot_data_lollipop <- ablated_words_auc %>%
  slice_max(order_by = global_auc_drop, n = 20) %>%
  mutate(ablated_word = fct_reorder(ablated_word, global_auc_drop))

p_lollipop <- ggplot(plot_data_lollipop, aes(x = global_auc_drop, y = ablated_word, color = macro_category)) +
  geom_segment(aes(x = 0, xend = global_auc_drop, y = ablated_word, yend = ablated_word), linewidth = 1, color = "gray70") +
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
    title = "Feature Importance: LE-SINR Spatial Ablation",
    subtitle = "Top 20 words causing the largest drop in ROC-AUC when removed",
    x = "ROC-AUC change compared to Full Prompt",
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

![](05_le_sinr_report_files/figure-commonmark/unnamed-chunk-15-1.png)

``` r
# Save the plot with a wide enough canvas
#ggsave("figures/top_20_roc_ablation_lollipop.png", plot = p_lollipop, width = 18, height = 10, dpi = 300, bg = "white")
```

- The most impactful words according to the ROC-AUC drop are in the
  Breeding and Feeding category
- ROC-AUC is the ability of the model to distinguish presence from
  absence
- ROC change is measured by Inital(Full unablated prompt ROC-AUC) -
  Final(Ablated prompt ROC-AUC score)
- The ablation of these particular words especially the Breeding &
  Feeding category “damage” the model’s ability to distinguish presence
  from absence the most across the thresholds set my ROC-AUC

``` r
# C. DUMBELL (TYPE OF LOLLIPOP) CHART: TOP 20 UNIQUE WORDS (USING ABLATED_WORDS_AUC)

# Identify the top 20 UNIQUE words causing the largest AUC drops
top_20_unique_words <- ablated_words_auc %>%
  group_by(ablated_word) %>%
  # Find the single worst AUC drop for each word across all its categories
  summarise(max_drop = max(global_auc_drop, na.rm = TRUE)) %>%
  arrange(desc(max_drop)) %>%
  slice_head(n = 20) %>%
  pull(ablated_word) # Extract just the list of the 20 words

# Filter the AUC dataset to include ALL category dots for those 20 words
top_20_data <- ablated_words_auc %>%
  filter(ablated_word %in% top_20_unique_words) %>%
  # Reorder the Y-axis so the word with the furthest dot is at the top
  mutate(ablated_word = fct_reorder(ablated_word, global_auc_drop, .fun = max))

# Build the Dumbell Chart
p_dumbell <- ggplot(top_20_data, aes(x = global_auc_drop, y = ablated_word, color = macro_category)) +
  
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
    title = "Feature Importance: LE-SINR Spatial Ablation",
    subtitle = "Top 20 unique words causing the largest drop in ROC-AUC when removed",
    x = "ROC-AUC change compared to Full Prompt",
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

![](05_le_sinr_report_files/figure-commonmark/unnamed-chunk-16-1.png)

- Unique is means the first 20 unique mentions. Not including when a
  word is repeated over different categories like the prior plot.

- This plot tracks the words ordered by the largest drop in ROC-AUC on
  the right as well as the other categorical mentions of the word
  ablations and the impact they have on the ROC-AUC change value.

- This plot shows how ablation in one context can cause a steep drop in
  ROC-AUC, then another to a lesser extent or even an increase in
  ROC-AUC

- Positive change +ve ROC-AUC, means the Initial ROC-AUC was higher than
  the after the prompt ablation. Indicating that the word was in part
  responsible for helping the model distinguish between presence and
  absence, because when ablated its ability to do so dropped.

- Conversely Negative change -ve ROC-AUC means the Initial ROC-AUC was
  lower than after prompt ablation. This means the model’s ablilty to
  distinguish Presence from Absence increased after ablation. So in a
  way removing the word in that context, provided model ‘clarity’ that
  enhanced its ability to distinguish presence from absence.

- For example in the variation ablations, the highest drop in ROC-AUC is
  (0.166), when in the blue Breeding and Feeding category. But this same
  word ablation in the green Breeding and Feeding category lead to an
  increase in ROC-AUC after ablation (-0.202). Meaning that the ROC-AUC
  increased after word ablation.

- This trend can also be seen in “feeders”, “seeds”, and “food”
  ablation. Their positive change in ROC-AUC in the blue Breeding and
  Feeding category but the negative change in the green Breeding and
  Feeding category.

- “Species” word ablation is mentioned across every category and shows a
  diverse effect on the ROC-AUC when ablated. A positive change in
  ROC-AUC can be seen across categories like, Breeding and Feeding
  (green), Epidemiological, Wider Endemic Range, Anthropogenic
  Commensalism, Species Named, Basic Habitat, Geographical (brown),
  Reservoir Niche, Geographical (pink). However Presence and Breeding
  and Feeding (blue) show a positive change.

- The same word in one category could decrease ROC-AUC when ablated,
  showing the model ‘depended’ on it for distinguishing absence from
  presence. In another the ROC-AUC could increase in ablation, because
  in a way it ‘confused’ model predictions, so ablation provided better
  ‘clarity’.

``` r
# D. VISUALISATION: FACETED ROC CURVES (SINGLE WORD VS CATEGORY BASELINE)

#Bring down the rest of the data handling for roc_auc!!!!

# Match the number of trapping records used in the baseline evaluation
evaluation_record_count <- raw_deltas %>%
  filter(ablation_target == first(ablation_target)) %>%
  nrow()

# Extract the top 6 words from the calculated AUC drops
top_6_words <- ablated_words_auc %>% slice(1:6)

ablated_coords <- data.frame()
category_baseline_coords <- data.frame()

for (i in 1:nrow(top_6_words)) {
  word <- top_6_words$ablated_word[i]
  category <- top_6_words$macro_category[i]
  
  # Calculate ROC for the SINGLE WORD ablation
  temp_df <- categorised_local_deltas %>% filter(ablated_word == word) %>% slice_head(n = evaluation_record_count)
  temp_roc <- roc(temp_df$Presence, temp_df$ablated_probability, quiet = TRUE)
  
  panel_label <- paste0("Ablated: ", word, "\n(", category, ")")
  
  temp_df_coords <- data.frame(
    FPR = 1 - temp_roc$specificities,
    TPR = temp_roc$sensitivities,
    panel_title = panel_label,
    macro_category = category # Added so ggplot can color it correctly
  )
  ablated_coords <- rbind(ablated_coords, temp_df_coords)
  
  # Calculate ROC for the ENTIRE CATEGORY ablation (Black Line)
  category_df <- categorised_local_deltas %>% 
    filter(macro_category == category & is.na(ablated_word)) %>% 
    slice_head(n = evaluation_record_count)
  
  # STRICT ERROR: Throw a hard error if the full category TIFF wasn't processed
  if (nrow(category_df) == 0) {
    stop(paste("category .tif not found for:", category))
  }
  
  cat_roc <- roc(category_df$Presence, category_df$ablated_probability, quiet = TRUE)
  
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
  
  # The Category Baseline (Entire Category Removed)
  geom_line(data = category_baseline_coords, aes(x = FPR, y = TPR), color = "black", linewidth = 1.2, alpha = 0.6) +
  
  # The Single Ablated Word (Mapped to the macro_category to link with universal colors)
  geom_line(data = ablated_coords, aes(x = FPR, y = TPR, color = macro_category), linewidth = 1.5) +
  
  facet_wrap(~ panel_title, ncol = 3) +
  
  # Map directly to our universal dictionary
  scale_color_manual(values = universal_category_colours) +
  
  labs(
    title = "ROC-AUC Curve Panel: Entire Prompt Category and Corresponding Ablated Word",
    subtitle = "Grey Line = Full Prompt Category | Coloured Line = Single Word Removed",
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

![](05_le_sinr_report_files/figure-commonmark/unnamed-chunk-17-1.png)

This panel shows the ROC-AUC curve of six word ablations with the
highest ROC-AUC change.

This panel allows visual comparison of the full prompt’s ROC-AUC in each
category (grey line) compared its respective ablated word as the
coloured line (red or blue). This shows that when the word is ablated it
worsens the prompt ROC-AUC. For example in”variation” the full prompt is
around 0.5 but after ablation the blue line drops below this value
several times, performing worse than random chance. “Feeder’,”seeds” and
“food” exhibit this same trend.

However “species” ablations shown by the blue line shifts above the grey
full prompt curve between 0.35-1.00. This shift indicates performance
improvement because model achieved higher True Positive Rate without
corresponding increase in False Positives. This suggests that the word
could be acting as “statistical noise” degrading model’s spatial
predictions in this category. Despite this overall the ROC-AUC change is
0.126. Overall the severe predictive failure in the beginning of the
curve between the 0 and 0.35 false positive rate mathematically eclipses
the improvement in ROC-AUC seen from 0.35-1.00 FPR.

In the Anthroprogenic Commensalism panel. Before “Mastomys_Natalensis”
is ablated between 0.35 and 1.00 at FPR shows an increase in TPR rate,
not corresponding with an increased FPR. This shows a performance
increase so model with the full prompt is effective at distinguishing
true species presence compared to background absence. However when
“Mastomys_Natalensis” is ablated (red line) the ROC-AUC drops
significantly below the full prompt curve almost entirely across the
graph. This shows “Mastomys_Natalensis” word ablation caused a sever
loss in predictive accuracy. Meaning that this word is critical the
model’s spatial predictive accuracy.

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

    [1] "Continuous Boyce Index (r_B): -0.504"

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

![](05_le_sinr_report_files/figure-commonmark/unnamed-chunk-18-1.png)

• At the beginning of the curve the line represents a region in which
the model predicts more presences by chance.

• Following that the curve dips below the dashed line, this shows that
the model predicts fewer presences than expected by chance.

• Overall there is a negative sloping trend. This means that the model
predicts high suitability where species is rarely found and low
suitability where it actually lives.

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
    subtitle = "Boxes shifted right show probability inflation when semantic 
    constraints are removed",
    x = "Δ Probability (Ablated - Baseline)",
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

![](05_le_sinr_report_files/figure-commonmark/unnamed-chunk-19-1.png)

- **Universal Rightward Shift:** Ablating most words across categories
  drives the mean spatial probability in the positive direction,
  confirming universal probability inflation.

- **Varying Category Sensitivity:** Again, shows spatial predictions do
  not equally dependent on all text. Highly destabilised by the loss
  ablated words in  “Wider Endemic Range” and “Species Named.”

- **The Guardrail Effect:** Categories with the widest boxplots and
  longest tails actively suppress confidence in spatial mapping when
  present.

  # Conclusions

  LE-SINR’s predictions are sensitive to prompt wording, with the size
  and direction of changes varying across words and prompt categories.
  However, map changes alone do not show that a prompt improves
  predictive accuracy. In this ArHa sample, baseline predictions show
  limited discrimination between LASV-positive and LASV-negative
  trapping records (PR-AUC 0.612; positive-record prevalence 0.702).
