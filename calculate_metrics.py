'''Calculate Metrics for Ablation Studies
Purpose: This script calculates cosine similarity and spatial delta metrics for ablation studies.
Context: It is designed to be run after the ablation studies have been executed, and it processes the outputs to generate a summary CSV file containing the metrics for each ablation target.
'''

import os
import torch
import torch.nn.functional as F
import rasterio
import numpy as np
import pandas as pd
from pathlib import Path

def calculate_cosine_similarity(baseline_pt, ablated_pt):
    """
    Loads two PyTorch tensors and calculates the cosine similarity.
    Returns a float representing the semantic similarity.
    """
    try:
        base_tensor = torch.load(baseline_pt, map_location=torch.device('cpu'))
        ablated_tensor = torch.load(ablated_pt, map_location=torch.device('cpu'))
        
        base_flat = base_tensor.flatten().unsqueeze(0)
        ablated_flat = ablated_tensor.flatten().unsqueeze(0)
        
        cos_sim = F.cosine_similarity(base_flat, ablated_flat)
        return cos_sim.item()
        
    except Exception as e:
        print(f"Error processing tensors {baseline_pt.name} and {ablated_pt.name}: {e}")
        return np.nan

def calculate_spatial_delta(baseline_tif, ablated_tif):
    """
    Loads two TIFF rasters and calculates the mean absolute delta.
    Safely handles NaN, None types, and dimension mismatches.
    """
    try:
        with rasterio.open(baseline_tif) as src_base, rasterio.open(ablated_tif) as src_ablated:
            base_array = src_base.read(1)
            ablated_array = src_ablated.read(1)
            
            # 1. Check for mismatched map sizes
            if base_array.shape != ablated_array.shape:
                print(f"Shape mismatch! Base: {base_array.shape}, Ablated: {ablated_array.shape} for {ablated_tif.name}")
                return np.nan
            
            # 2. Safely handle NoData masking (accounts for None and NaN)
            base_nodata = src_base.nodata
            ablated_nodata = src_ablated.nodata
            
            # Mask base array
            if base_nodata is None or np.isnan(base_nodata):
                base_mask = np.isnan(base_array)
            else:
                base_mask = (base_array == base_nodata)
                
            # Mask ablated array
            if ablated_nodata is None or np.isnan(ablated_nodata):
                ablated_mask = np.isnan(ablated_array)
            else:
                ablated_mask = (ablated_array == ablated_nodata)
                
            # Combine masks (True where data is valid in BOTH maps)
            valid_pixels = ~(base_mask | ablated_mask)
            
            # 3. Ensure we actually have data to calculate
            if not np.any(valid_pixels):
                print(f"Warning: No valid overlapping pixels found for {ablated_tif.name}. Check map extents.")
                return np.nan
            
            # 4. Calculate spatial delta
            delta_array = np.abs(base_array[valid_pixels] - ablated_array[valid_pixels])
            return float(np.mean(delta_array))
            
    except Exception as e:
        print(f"Error processing rasters for {ablated_tif.name}: {e}")
        return np.nan


def category_from_ablation(ablated_tif):
    """Return the category portion of a mastomys_*_dropped_*.tif filename."""
    prefix = "mastomys_"
    separator = "_dropped_"
    if not ablated_tif.stem.startswith(prefix):
        raise ValueError(f"Unexpected ablation raster name: {ablated_tif.name}")

    category, found, _ = ablated_tif.stem[len(prefix):].partition(separator)
    if not found or not category:
        raise ValueError(f"Cannot determine category from {ablated_tif.name}")
    return category


def index_category_baselines(outputs_path):
    """Index baseline rasters and embeddings in outputs/ by category."""
    baseline_tifs = {}
    for path in outputs_path.glob("mastomys_*_FULL_PROMPT.tif"):
        category = path.stem.removeprefix("mastomys_").removesuffix("_FULL_PROMPT")
        baseline_tifs[category] = path

    baseline_pts = {}
    for path in outputs_path.glob("embedding_*_FULL_PROMPT.pt"):
        category = path.stem.removeprefix("embedding_").removesuffix("_FULL_PROMPT")
        baseline_pts[category] = path

    return baseline_tifs, baseline_pts

def run_ablation_pipeline(outputs_dir, outputs2_dir, output_csv):
    """
    Matches each ablation to its category's FULL_PROMPT baseline and calculates metrics.
    """
    outputs_path = Path(outputs_dir)
    outputs2_path = Path(outputs2_dir)
    results = []

    baseline_tifs, baseline_pts = index_category_baselines(outputs_path)

    # 2. Process Single-Word Ablations (outputs folder)
    print("\nProcessing Single-Word Ablations...")
    for ablated_tif in outputs_path.glob("*.tif"):
        if "FULL_PROMPT" in ablated_tif.name:
            continue  

        category = category_from_ablation(ablated_tif)
        if category not in baseline_tifs or category not in baseline_pts:
            raise FileNotFoundError(
                f"Missing FULL_PROMPT baseline raster or embedding for category "
                f"'{category}' (needed by {ablated_tif.name})"
            )
        baseline_tif = baseline_tifs[category]
        baseline_pt = baseline_pts[category]

        pt_stem = ablated_tif.stem.replace("mastomys_", "embedding_")
        ablated_pt = outputs_path / f"{pt_stem}.pt"
        
        if ablated_pt.exists():
            print(f"Processing single: {ablated_tif.stem}")
            cos_sim = calculate_cosine_similarity(baseline_pt, ablated_pt)
            spatial_delta = calculate_spatial_delta(baseline_tif, ablated_tif)
            
            results.append({
                "ablation_target": ablated_tif.stem,
                "ablation_type": "single-word",
                "cosine_similarity": cos_sim,
                "mean_spatial_delta": spatial_delta
            })
        else:
            print(f"Skipping {ablated_tif.stem}: Missing {pt_stem}.pt")

    # 3. Process Paired-Word Ablations (outputs2 folder)
    print("\nProcessing Paired-Word Ablations...")
    for ablated_tif in outputs2_path.glob("*.tif"):
        category = category_from_ablation(ablated_tif)
        if category not in baseline_tifs or category not in baseline_pts:
            raise FileNotFoundError(
                f"Missing FULL_PROMPT baseline raster or embedding for category "
                f"'{category}' (needed by {ablated_tif.name})"
            )
        baseline_tif = baseline_tifs[category]
        baseline_pt = baseline_pts[category]

        pt_stem = ablated_tif.stem.replace("mastomys_", "embedding_")
        ablated_pt = outputs2_path / f"{pt_stem}.pt"
        
        if ablated_pt.exists():
            print(f"Processing paired: {ablated_tif.stem}")
            cos_sim = calculate_cosine_similarity(baseline_pt, ablated_pt)
            spatial_delta = calculate_spatial_delta(baseline_tif, ablated_tif)
            
            results.append({
                "ablation_target": ablated_tif.stem,
                "ablation_type": "paired-word",
                "cosine_similarity": cos_sim,
                "mean_spatial_delta": spatial_delta
            })
        else:
            print(f"Skipping {ablated_tif.stem}: Missing {pt_stem}.pt")

    # Save to DataFrame and export
    df_results = pd.DataFrame(results)
    
    if not df_results.empty:
        Path(output_csv).parent.mkdir(parents=True, exist_ok=True)
        df_results.to_csv(output_csv, index=False)
        print(f"\nPipeline complete. Results saved to {output_csv}")
    else:
        print("\nNo valid file pairs were processed.")

if __name__ == "__main__":
    OUTPUTS_DIRECTORY = "./outputs"
    OUTPUTS2_DIRECTORY = "./outputs2"
    OUTPUT_FILE = "./data/ablation_metrics_summary.csv"
    
    run_ablation_pipeline(OUTPUTS_DIRECTORY, OUTPUTS2_DIRECTORY, OUTPUT_FILE)