#!/bin/bash -l
#SBATCH --partition=gpu
#SBATCH --job-name=Mastomys_Ablation
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --gres=gpu:1         
#SBATCH --mem=32G                 
#SBATCH --time=04:00:00           
#SBATCH --output=ablation_%j.log  

# ==========================================
# 1. INITIALISE ENVIRONMENT
# ==========================================
ENV_ROOT="${APPS:-/mnt/apps/users/aokubena}/deep_learning_env"

# Use -f to check if the file exists, instead of -x
if [ -f "$ENV_ROOT/bin/activate" ]; then
    source "$ENV_ROOT/bin/activate"
    PYTHON="$ENV_ROOT/bin/python"
elif command -v conda >/dev/null 2>&1 && conda activate "$ENV_ROOT" >/dev/null 2>&1; then
    PYTHON="$(command -v python)"
else
    echo "ERROR: Could not activate environment or locate Python at $ENV_ROOT"
    exit 1
fi

echo "Using python: $PYTHON"
"$PYTHON" --version

# ==========================================
# 2. NAVIGATE TO CODEBASE
# ==========================================
cd /mnt/shared/projects/nhm/Lassa_Project/LE-SINR_single_sw/ || {
    echo "Directory not found: /mnt/shared/projects/nhm/Lassa_Project/LE-SINR_single_sw/"
    exit 1
}

# ==========================================
# 3. EXECUTE BATCH JOB
# ==========================================
OUTPUT_DIR="/mnt/shared/projects/nhm/Lassa_Project/LE-SINR_single_sw/outputs2"
mkdir -p "$OUTPUT_DIR"

"$PYTHON" -u pw_le_sinr_ablation.py --op_path "$OUTPUT_DIR"
