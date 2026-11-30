# Exploratory data analysis
Adeshola Okubena

## Load libraries

``` r
library(here)
library(terra)
library(tidyverse)
library(tools)
library(ggplot2)
library(scales)
library(ggrepel) 
library(umap)
library(dplyr)
library(stringr)
library(gridExtra)
library(patchwork)
library(grid)
```

## Load data

``` r
# 'here' starts at the project root, then looks inside the 'data' folder
arha_data <- read_csv(here("data", "arHa_m.nat_lassa_gt.csv")) 
arha_points <- vect(arha_data, geom = c("Longitude", "Latitude"), crs = "EPSG:4326")


# 'here' starts at the project root and looks directly at the output folders
dir_single <- here("outputs")
dir_paired <- here("outputs2")

all_tifs_single <- list.files(dir_single, pattern = ".*\\.tif$", full.names = TRUE)
all_tifs_paired <- list.files(dir_paired, pattern = ".*\\.tif$", full.names = TRUE)

#Load embeddings
raw_embeddings <- read_csv("data/master_embeddings_matrix.csv", col_names = FALSE)

#Load file names so PCA and UMAP points can be labelled by ablated word
file_order <- read_csv("data/pca_file_order.csv")
```

## Data transformation

``` r
# Use unique() to prevent duplicates if a file exists in both folders
all_tifs <- unique(c(all_tifs_single, all_tifs_paired))

# Split the files into Baselines and Ablations
full_prompt_files <- all_tifs[str_detect(all_tifs, "FULL_PROMPT")]
ablated_files <- all_tifs[!str_detect(all_tifs, "FULL_PROMPT")]

# Align the coordinate reference systems using the first baseline as a template
template_raster <- rast(full_prompt_files[1]) 
arha_points <- project(arha_points, crs(template_raster))
```

## Dynamic baseline extraction

Extract probabilities each .tif file. LE-SINR when prompted generated a
spatial map of species distribution that is estimated based on the word
embeddings that is given to the GritLM in the Architecture. Each map is
highlighted by intensity that corresponds with the probability score,
the more intense the colour the higher the probability the species
occurs in that area. This code below extracts these probabilities
quantitatively so that words important to the model’s confidence can be
highlighted among the principle components.

``` r
baseline_lookup <- purrr::map_dfr(full_prompt_files, function(fp_path) {
  
  # Load the specific category's full prompt map
  r <- rast(fp_path)
  vals <- terra::extract(r, arha_points)[, 2]
  
  # Extract the clean category name 
  cat_name <- str_remove(basename(fp_path), "_FULL_PROMPT\\.tif$")
  
  tibble(
    Row_ID = 1:nrow(arha_data),
    category = cat_name,
    baseline_probability = vals
  )
})
```

## Ablation batch processing

Extract the probabilities of ablated tif files at each arha point, then
calculate the delta. The delta is the probability difference between the
full prompt and the ablated file. This is to detect if ablating that
particular word increased the model’s confidence (negative change) or
constrained it (positive change)

``` r
all_extracted_results <- purrr::map_dfr(ablated_files, function(file_path) {
  
  current_raster <- rast(file_path)
  ablated_extracted <- terra::extract(current_raster, arha_points)[, 2]
  
  clean_target_name <- file_path_sans_ext(basename(file_path))
  
  # Figure out exactly which category this ablated map belongs to
  current_category <- str_remove(clean_target_name, "_dropped_.*$")
  
  # Pull the matching baseline probabilities from the lookup table
  matching_baselines <- baseline_lookup %>% 
    filter(category == current_category)
  
  temp_results <- arha_data %>%
    mutate(
      Row_ID = row_number(),
      ablated_probability = ablated_extracted,
      ablation_target = clean_target_name,
      category = current_category
    ) %>%
    # Join the correct baseline to these rows
    left_join(matching_baselines, by = c("Row_ID", "category")) %>%
    mutate(
      # Calculate the Delta 
      local_spatial_delta = ablated_probability - baseline_probability 
    )
  
  rm(current_raster, ablated_extracted)
  gc() 
  
  return(temp_results)
})

# Calculate median spatial metrics
global_metrics_fixed <- all_extracted_results %>%
  group_by(ablation_target) %>%
  summarise(
    median_spatial_delta = median(local_spatial_delta, na.rm = TRUE),
    worst_spatial_drop = min(local_spatial_delta, na.rm = TRUE),
    .groups = "drop"
  )
```

## PCA calculations and Data frame Merging (1)

Load the embeddings from the extract_embeddings.py script. Which was
used to convert the .pt tensor files of each word into a numpy array
that can be put into a csv. So that the value of the embeddings can be
used here to calculate the principle components and learn the words and
the groupings impacts on the variance from the ablation. Then file names
are matched to the embeddings so that ablated words can be highlighted
on the PCA plot.

``` r
#Load embeddings from csv into a matrix then calculate the principle compents
embeddings_matrix <- as.matrix(raw_embeddings)
pca_result <- prcomp(embeddings_matrix, center = TRUE, scale. = TRUE)
pca_data <- as.data.frame(pca_result$x[, 1:4]) #keep four PC's

# Attach filenames safely

colnames(file_order) <- "source_file" 
pca_data <- bind_cols(file_order, pca_data)

# Clean names to match spatial data
pca_data$clean_name <- basename(pca_data$source_file)
pca_data$clean_name <- gsub("^embedding_", "mastomys_", pca_data$clean_name)
pca_data$clean_name <- gsub("\\.pt$", "", pca_data$clean_name)

# Merge spatial and semantic datasets
pca_mapped <- inner_join(global_metrics_fixed, pca_data, by = c("ablation_target" = "clean_name"))
print(paste("Rows successfully matched:", nrow(pca_mapped)))
```

    [1] "Rows successfully matched: 571"

# PCA Visualisations (PC1+2) (1)

This allows the cleaned ablated word to be mapped to the PCA plot

``` r
pc1_var <- round(summary(pca_result)$importance[2,1] * 100, 1)
pc2_var <- round(summary(pca_result)$importance[2,2] * 100, 1)

# 1. Clean the labels using your data engineering logic
pca_mapped <- pca_mapped %>%
  mutate(
    # Physically split the string at "_dropped_" and grab the 2nd part
    ablated_word = word(ablation_target, 2, sep = "_dropped_"),
    # Clean the 2-digit prefix (replaces the leading numbers and underscore with nothing)
    ablated_word = str_replace(ablated_word, "^\\d{2}_", "")
  )

# 2. Define the threshold for highlighting (the lowest 5% of spatial drops)
worst_threshold <- quantile(pca_mapped$median_spatial_delta, 0.05, na.rm = TRUE)

final_plot <- ggplot(pca_mapped, aes(x = PC1, y = PC2, color = median_spatial_delta)) +
  geom_point(alpha = 0.8, size = 3) +
  
  # Highlight words that caused the most catastrophic spatial failures using the clean name
  geom_text_repel(
    data = filter(pca_mapped, median_spatial_delta <= worst_threshold),
    aes(label = ablated_word), # <--- Calls the perfectly clean word column
    size = 3.5,
    color = "black",        
    box.padding = 0.6,      
    max.overlaps = Inf      
  ) +
  
scale_color_gradient(
    low = "navy",        
    high = "darkorange",
    space = "Lab",
    guide = "colourbar",
    labels = scales::scientific, 
    name = "Median Spatial \u0394"
  ) +
  theme_minimal(base_size = 14) +
  labs(
    title = "PCA of Semantic Text Embeddings",
    subtitle = "Identifying semantic clusters that trigger spatial degradation (Top 5% words labelled)",
    x = paste0("Principal Component 1 (", pc1_var, "% variance)"),
    y = paste0("Principal Component 2 (", pc2_var, "% variance)")
  ) +
  theme(
    legend.position = "right",
    plot.title = element_text(face = "bold", size = 13)
  )

print(final_plot)
```

![](03_exploratory_data_analysis_files/figure-commonmark/unnamed-chunk-7-1.png)

### Save Plot

``` r
# Save the final fixed PCA plot
ggsave("figures/PCA_Semantic_Spatial_Fixed.png", final_plot, width = 12, height = 8, dpi = 300)
```

## Extract and clean embeddings of the first 5 PC’s (2)

``` r
# 1. Extract PC1 through PC5
pca_data2 <- as.data.frame(pca_result$x[, 1:5])

# 2. Attach filenames and clean target strings
colnames(file_order) <- "source_file"
pca_data2 <- bind_cols(file_order, pca_data2)

pca_data2$clean_name <- basename(pca_data$source_file)
pca_data2$clean_name <- gsub("^embedding_", "mastomys_", pca_data2$clean_name)
pca_data2$clean_name <- gsub("\\.pt$", "", pca_data$clean_name)

# 3. Inner join carries all 5 PCs safely into matched rows
pca_mapped <- inner_join(global_metrics_fixed, pca_data2, by = c("ablation_target" = "clean_name"))

# 4. Clean labels & set threshold
pca_mapped <- pca_mapped %>%
  mutate(
    ablated_word = word(ablation_target, 2, sep = "_dropped_"),
    ablated_word = str_replace(ablated_word, "^\\d{2}_", "")
  )

worst_threshold <- quantile(pca_mapped$median_spatial_delta, 0.05, na.rm = TRUE)

# 5. Extract variance percentages
pc_vars <- round(summary(pca_result)$importance[2, 1:5] * 100, 1)
```

## Plot Visualisation’s of the 5 first PC’s (2)

``` r
# 1. 
make_pca_panel <- function(x_col, y_col, x_num, y_num) {
  ggplot(pca_mapped, aes(x = .data[[x_col]], y = .data[[y_col]], color = median_spatial_delta)) +
    geom_point(alpha = 0.8, size = 2) +
    geom_text_repel(
      data = filter(pca_mapped, median_spatial_delta <= worst_threshold),
      aes(label = ablated_word),
      size = 2.8,
      color = "black",
      box.padding = 0.4,
      max.overlaps = Inf
    ) +
scale_color_gradient(
    low = "navy",        
    high = "darkorange",
    space = "Lab",
    labels = scales::scientific, 
    name = "Median Spatial \u0394",
    guide = guide_colorbar(
        direction = "horizontal",
        barwidth = unit(10, "cm"),
        barheight = unit(0.5, "cm"),
        title.position = "top",
        title.theme = element_text(size = 12, face = "bold"),
        label.theme = element_text(size = 10)
    )
    ) +
    theme_minimal(base_size = 11) +
    labs(
      x = paste0("PC", x_num, " (", pc_vars[x_num], "% var)"),
      y = paste0("PC", y_num, " (", pc_vars[y_num], "% var)")
    ) +
    theme(legend.position = "none") # Suppress on all individual panels
}

# 2. Generate the panels
p1 <- make_pca_panel("PC1", "PC2", 1, 2)
p2 <- make_pca_panel("PC2", "PC3", 2, 3)
p3 <- make_pca_panel("PC3", "PC4", 3, 4)
p4 <- make_pca_panel("PC4", "PC5", 4, 5)

# 3. Extract the single enlarged legend from an auxiliary plot
p_legend_source <- p1 + theme(legend.position = "bottom")
shared_legend <- cowplot::get_legend(p_legend_source)

# 4. Construct unified title banner
title_grob <- textGrob(
  "PCA of Semantic Text Embeddings\nIdentifying semantic clusters that trigger spatial degradation (Top 5% words labelled)",
  gp = gpar(fontface = c("bold", "plain"), fontsize = c(16, 12)),
  just = "center",
  vjust = 0.5
)

# 5. Assemble and save
grid_panels <- arrangeGrob(p1, p2, p3, p4, ncol = 2)

final_grid <- arrangeGrob(
  grid_panels,
  shared_legend,
  ncol = 1,
  heights = c(0.9, 0.1),
  top = title_grob
)

grid.newpage()
grid.draw(final_grid)
```

![](03_exploratory_data_analysis_files/figure-commonmark/unnamed-chunk-10-1.png)

``` r
print(final_grid)
```

    TableGrob (3 x 1) "arrange": 3 grobs
      z     cells    name                grob
    1 1 (2-2,1-1) arrange     gtable[arrange]
    2 2 (3-3,1-1) arrange   gtable[guide-box]
    3 3 (1-1,1-1) arrange text[GRID.text.254]

### Save Plot

``` r
ggsave("figures/PCA_4_Components_Grid.png", final_grid, width = 16, height = 12, dpi = 300)
```

~76% variance represented in PCA

### Notes on PCA

1.  The first 5 PC’s account for ~76% of variance in the data.
2.  The PyTorch embeddings separate the vocabulary into three distinct
    zones. The model processes these ecological descriptors,
    categorising the words into semantic groups before they are
    processed by LE-SINR for spatial prediction.
3.  This proves that the model sorts embeddings into semantic clusters
    rather than randomly processing ablated words.
4.  After Processing by LE-SINR majority of ablated words in the
    clusters have a 0 median spatial delta. However specific words like
    Lassa or Lassa Fever have a negative median spatial data.
5.  In most groups across Principal competent (PC1-5) Lassa or Lassa
    Fever are present in a cluster indicating how fundamental the word
    is in model confidence. The PC is often coloured as a dark violet or
    blue showing that when it is ablated the model’s probability
    decreases.

## PCA showing only extreme values (3)

``` r
ub <- 2e-02 #upperbound
lb <- -2e-02 #lowerbound

pca_mapped_thres <-pca_mapped %>%
  filter(median_spatial_delta > ub | median_spatial_delta < lb) #keep PCA's only within this threshold

# 1. Calculate symmetric colourbar limits so all 4 plots share identical scales
max_val <- max(abs(pca_mapped$median_spatial_delta), na.rm = TRUE)

# 2. Panel function (identical scale limits force patchwork to merge into 1 legend)
make_pca_panel <- function(x_col, y_col, x_num, y_num) {
  ggplot(pca_mapped_thres, aes(x = .data[[x_col]], y = .data[[y_col]], color = median_spatial_delta)) +
    geom_point(alpha = 0.8, size = 2) +
    geom_text_repel(
      aes(label = ablated_word),
      size = 3.5,
      color = "black",
      #force = label_force,
      #box.padding = label_box,
      #max.iter = max_iter,      
      point.padding = 0.5,
      segment.linewidth = 0.5,    
      min.segment.length = 0,
      max.overlaps = Inf
    ) +
    scale_color_gradient(
    low = "navy",        
    high = "darkorange",
    space = "Lab",
    labels = scales::scientific, 
    name = "Median Spatial \u0394",
    guide = guide_colorbar(
        direction = "horizontal",
        barwidth = unit(12, "cm"),
        barheight = unit(0.6, "cm"),
        title.position = "top",
        title.theme = element_text(size = 12, face = "bold"),
        label.theme = element_text(size = 10)
    )
    ) +
    labs(
      x = paste0("PC", x_num, " (", pc_vars[x_num], "% var)"),
      y = paste0("PC", y_num, " (", pc_vars[y_num], "% var)")
    ) +
    theme_minimal(base_size = 15) +
    theme(
      plot.margin = margin(28, 29, 28, 28)
    )
}

# 3. Create the 4 plots
p1 <- make_pca_panel("PC1", "PC2", 1, 2)
p2 <- make_pca_panel("PC2", "PC3", 2, 3)
p3 <- make_pca_panel("PC3", "PC4", 3, 4)
p4 <- make_pca_panel("PC4", "PC5", 4, 5)

# 4. Assemble flat (NO parentheses) to guarantee only ONE legend on the right
final_grid <- p1 + p2 + p3 + p4 +
  plot_layout(ncol = 2, guides = "collect") +
  plot_annotation(
    title = "PCA of Semantic Text Embeddings (Extreme values only)",
    subtitle = "Words with median spatial delta outside +/-0.02",
    theme = theme(
      plot.title = element_text(size = 13, face = "bold", margin = margin(t = 10, b = 5)),
      plot.subtitle = element_text(size = 11, color = "gray30", margin = margin(b = 20)),
      legend.position = "bottom",
      legend.box = "horizontal",
      plot.margin = margin(t = 15, r = 15, b = 30, l = 15)
    )
  )

print(final_grid)
```

![](03_exploratory_data_analysis_files/figure-commonmark/unnamed-chunk-12-1.png)

### Observations

1.  Filtering by threshold allows focus on non-zero word ablations. So
    the words that appear to make a downstream impact on spatial
    predictions of LE-SINR
2.  Notably Lassa and Lassa Fever’s negative median spatial value is
    joined by other words like countries and causes
3.  Now it is easier to see the words that cause probability inflation
    when ablated such as natalensis, rodents and countries
4.  Intrestingly countries can cause model confidence (-ve median
    spatial data) or probability inflation (+ve median spatial data)
    depending on the context.

### Save plot

``` r
# 5. Save with solid white canvas and ample room
ggsave(
  filename = "figures/PCA_4_Components_extreme.png",
  plot = final_grid,
  width = 14,
  height = 13,
  dpi = 300,
  bg = "white"
)
```

## Scree plot

``` r
pca_result.var<- pca_result$sdev^2

propve <- pca_result.var / sum(pca_result.var)

plot(propve, xlab = "Principal Component",
     ylab = "Proportion of Variance Explained",
     ylim = c(0, 1), type = "b", main = "Scree Plot")
```

![](03_exploratory_data_analysis_files/figure-commonmark/unnamed-chunk-14-1.png)

``` r
plot(propve, 
     xlab = "Principal Component", 
     ylab = "Proportion of Variance Explained", 
     ylim = c(0, 1), 
     xlim = c(1, 30), 
     type = "b", 
     pch = 19,        
     main = "Scree Plot (First 30 PCs)")
```

![](03_exploratory_data_analysis_files/figure-commonmark/unnamed-chunk-15-1.png)

- The first PC accounts for approximately 30% of the datasets variation
  on its own

- Between the fourth and fifth compent after which the variance flattens
  out to nearly zero

``` r
# 1. Calculate the cumulative sum of the variance
cumulative_variance <- cumsum(propve)

# 2. Plot the cumulative variance (zooming in on the first 50 components)
plot(
  cumulative_variance, 
  xlab = "Principal Component", 
  ylab = "Cumulative Proportion of Variance", 
  ylim = c(0, 1), 
  xlim = c(1, 80), # Adjust this depending on where your curve actually flattens
  type = "b", 
  pch = 19, 
  main = "Cumulative Variance Explained"
)

# 3. Add a horizontal dashed line at 90% (0.90) variance
abline(h = 0.90, col = "red", lty = 2, lwd = 2)
```

![](03_exploratory_data_analysis_files/figure-commonmark/unnamed-chunk-16-1.png)

``` r
# Optional: Add a line at 95% (0.95) variance
# abline(h = 0.95, col = "blue", lty = 2, lwd = 2)
```

- The cumulative curve crosses the 90% reference threshold (indicated by
  the red dashed line) at approximately the 10th principal component.

- Demonstrating that reducing the dataset down to just 10 dimensions
  would be sufficient to retain 90% of the original information of the
  full prompts. This would allow for significant dimensionality
  reduction without major data loss.

## Umap Projection and Mapping (1)

``` r
# 1. Configure and run UMAP
# n_neighbors controls how tightly it clusters. 15 is standard, but you can 
# drop it to 5 or 10 if you want to shatter the islands into smaller groups.
umap_config <- umap.defaults
umap_config$random_state <- 42 # Locks the shape so it doesn't spin on rerun
umap_config$n_neighbors <- 15  

umap_result <- umap(embeddings_matrix, config = umap_config)
# 2. Extract coordinates and attach filenames
umap_data <- as.data.frame(umap_result$layout)
colnames(umap_data) <- c("UMAP1", "UMAP2")

# Bind the file order like for PCA
colnames(file_order) <- "source_file"
umap_data <- bind_cols(file_order, umap_data)

# 3. Clean names and merge with spatial math
umap_data$clean_name <- basename(umap_data$source_file)
umap_data$clean_name <- gsub("^embedding_", "mastomys_", umap_data$clean_name)
umap_data$clean_name <- gsub("\\.pt$", "", umap_data$clean_name)

umap_mapped <- inner_join(global_metrics_fixed, umap_data, by = c("ablation_target" = "clean_name"))

# 4. Clean up labels using your exact string manipulation
umap_mapped <- umap_mapped %>%
  mutate(
    ablated_word = word(ablation_target, 2, sep = "_dropped_"),
    ablated_word = str_replace(ablated_word, "^\\d{2}_", "")
  )

# 5. The threshold for extreme text highlighting was 5%
worst_threshold_umap <- quantile(umap_mapped$median_spatial_delta, 0.05, na.rm = TRUE)
```

## Build UMAP visualisation (1)

``` r
p_umap <- ggplot(umap_mapped, aes(x = UMAP1, y = UMAP2, color = median_spatial_delta)) +
  geom_point(alpha = 0.8, size = 3) +
  
  geom_text_repel(
    data = filter(umap_mapped, median_spatial_delta <= worst_threshold_umap),
    aes(label = ablated_word),
    size = 3.5, 
    color = "black",        
    box.padding = 0.6,      
    max.overlaps = Inf      
  ) +
  
scale_color_gradient(
    low = "navy",        
    high = "darkorange",
    space = "Lab",
    guide = "colourbar",
    labels = scales::scientific, 
    name = "Median Spatial \u0394"
  ) +
  theme_minimal(base_size = 14) +
  labs(
    title = "UMAP of Semantic Text Embeddings",
    subtitle = paste("Revealing local semantic neighborhoods (n_neighbors =", umap_config$n_neighbors, ")"),
    x = "UMAP Dimension 1",
    y = "UMAP Dimension 2"
  ) +
  theme(
    legend.position = "right",
    plot.title = element_text(face = "bold", size = 13)
  )

print(p_umap)
```

![](03_exploratory_data_analysis_files/figure-commonmark/unnamed-chunk-18-1.png)

This plot shows the result of UMAP plotting of the standard n_neighbors
= 15. This shows that LE-SINR models based on the pytorch tensors have
grouped words into semantic neighbourhoods also based on non-linear
relationships. Furthermore the plot highlight two other data points:

1.  The labelled words represent the top 5% of words that had the
    largest median value (+/-) to highlight the most impactful words.
    Whether by the word increases model confidence (-ve) or suppresses
    model confidence (+ve)
2.  The intensity of blue/red indicates the further the spatial delta is
    from zero, indicating the word has a higher impact on model
    confidence whether its of suppression or enhancing. If ‘Lassa fever’
    is more red in one semantic neighbourhood it is more important to
    the model’s confidence with one group of words compared to the
    other.

### Save the plot

``` r
ggsave("figures/UMAP_Semantic_Spatial.png", p_umap, width = 12, height = 8, dpi = 300)

#Much easier to see the semantic neighbourhoods in the saved png
```

## UMAP showing only extremes (2)

``` r
#filter all umap projections, leaving only those within the threshold
umap_mapped_thres <- umap_mapped %>%
  filter(median_spatial_delta > ub | median_spatial_delta < lb)

p_umap2 <- ggplot(umap_mapped_thres, aes(x = UMAP1, y = UMAP2, color = median_spatial_delta)) +
  geom_point(alpha = 0.8, size = 3.5) +
  geom_text_repel(
    aes(label = ablated_word),
    size = 4.5,
    color = "black",
    box.padding = 0.4,
    max.overlaps = Inf,
    min.segment.length = 0
  ) +
scale_color_gradient(
    low = "navy",        
    high = "darkorange",
    space = "Lab",
    labels = scales::scientific, 
    name = "Median Spatial \u0394",
    guide = guide_colorbar(
        barheight = unit(8, "cm"),
        barwidth = unit(0.8, "cm"),
        title.position = "top",
        title.theme = element_text(size = 12, face = "bold"),
        label.theme = element_text(size = 10)
    )
) +
  theme_minimal(base_size = 13) +
  labs(
    title = "UMAP of Semantic Text Embeddings (values exceeding -2e-10 <x> 2e-10 threshold only)",
    subtitle = paste("Local semantic neighborhoods (n_neighbors =", umap_config$n_neighbors, ")"),
    x = "UMAP Dimension 1",
    y = "UMAP Dimension 2"
  ) +
  theme(
    legend.position = "right",
    plot.title = element_text(face = "bold", size = 13)
  )

print(p_umap2)
```

![](03_exploratory_data_analysis_files/figure-commonmark/unnamed-chunk-20-1.png)

### Save the plot

``` r
ggsave("figures/UMAP_SS_Extreme.png", p_umap2, width = 12, height = 8, dpi = 300)
```

### Notes on UMAP

1.  Smaller Groupings (Neighbourhoods) : UMAP splits the PCA
    macro-clusters into fine-scale neighborhoods, showing how the model
    captures very specific ecological concepts rather than just broad
    categories.

2.  Contextual “Lassa”: Because of paired ablations, “Lassa” appears
    across multiple clusters with varying colors, proving its impact
    heavily depends on the surrounding paired ecological context.
