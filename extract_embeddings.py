'''This script extracts embeddings from the .pt files in outputs and outputs2 files.
It uses pytorch to load the .pt files. stacks them into a single 2D array, and exports a clean,
flat CSV that Exploratory Data Analysis.R script can read. '''

# activate embeddings environment first: conda activate embeddings  
import os
import glob
import torch
import pandas as pd
from pathlib import Path

# 1. Define your two distinct folders
ROOT_DIR = Path(__file__).resolve().parent
folder_1 = ROOT_DIR / "outputs"
folder_2 = ROOT_DIR / "outputs2"


# 2. Grab and sort the files from both folders
# Sorting is important so they stay in a predictable order
files_1 = sorted(glob.glob(os.path.join(folder_1, "*.pt")))
files_2 = sorted(glob.glob(os.path.join(folder_2, "*.pt")))

# Combine the two lists of files sequentially 
all_files = files_1 + files_2

if not all_files:
    raise FileNotFoundError(
        f"No .pt embedding files found in {folder_1} or {folder_2}"
    )

print(f"Found {len(all_files)} total .pt files. Stacking...")

tensor_list = []

# 3. Loop through and load every file
for file_path in all_files:
    tensor = torch.load(file_path, map_location=torch.device('cpu'))
    
    # torch.cat() requires all tensors to have the same number of dimensions.
    # If your files are 1D vectors (e.g., [768]), this turns them into 
    # 2D rows (e.g., [1, 768]) so they can be neatly stacked.
    if tensor.dim() == 1:
        tensor = tensor.unsqueeze(0)
        
    tensor_list.append(tensor)

# ==============================================================================
# 4. THE JOIN: Use torch.cat()
# dim=0 tells PyTorch to join them vertically (row by row)
# ==============================================================================
embeddings_matrix = torch.cat(tensor_list, dim=0)

# 5. Export to CSV for R
# Convert the PyTorch tensor to a standard NumPy array, then to a pandas DataFrame
df = pd.DataFrame(embeddings_matrix.numpy())
output_csv = ROOT_DIR / "data" / "master_embeddings_matrix.csv"
output_csv.parent.mkdir(parents=True, exist_ok=True)
df.to_csv(output_csv, header=False, index=False)

print(f"Success! Final joined matrix shape: {embeddings_matrix.shape}")