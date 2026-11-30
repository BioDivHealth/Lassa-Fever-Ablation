'''Purpose: This script is designed to grab all .pt files from two specified folders, sort them, and then export only the filenames to a CSV file. 
This is useful for keeping track of the order of files for PCA or other analyses.
Context: This script is a companion to extract_embeddings.py, which extracts embeddings from the .pt files.
And necessary for PCA analysis (in Exploratory data analysis.R), as it ensures that the order of files is preserved and can be referenced later.'''

import os
import glob
import pandas as pd
from pathlib import Path

# 1. Grab and sort the files exactly as we did before
ROOT_DIR = Path(__file__).resolve().parent
folder_1 = ROOT_DIR / "outputs"
folder_2 = ROOT_DIR / "outputs2"

files_1 = sorted(glob.glob(os.path.join(folder_1, "*.pt")))
files_2 = sorted(glob.glob(os.path.join(folder_2, "*.pt")))
all_files = files_1 + files_2

if not all_files:
    raise FileNotFoundError(
        f"No .pt embedding files found in {folder_1} or {folder_2}"
    )

# 2. Export ONLY the filenames to a CSV
df_names = pd.DataFrame({"file_path": all_files})
output_csv = ROOT_DIR / "data" / "pca_file_order.csv"
output_csv.parent.mkdir(parents=True, exist_ok=True)
df_names.to_csv(output_csv, index=False)

print(f"Exported {len(all_files)} filenames to CSV!")