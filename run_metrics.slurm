#!/bin/bash -l
#SBATCH --job-name=ablation_metrics
#SBATCH --output=metrics_job_%j.out
#SBATCH --error=metrics_job_%j.err
#SBATCH --time=04:00:00           
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4         
#SBATCH --mem=16G                 
#SBATCH --partition=gpu     
#SBATCH --gres=gpu:1              

# ==========================================
# 1. INITIALISE ENVIRONMENT
# ==========================================
ENV_ROOT="${APPS:-/mnt/apps/users/aokubena}/deep_learning_env"

if [ -f "$ENV_ROOT/bin/activate" ]; then
    source "$ENV_ROOT/bin/activate"
    PYTHON="$ENV_ROOT/bin/python"
elif command -v conda >/dev/null 2>&1 && conda activate "$ENV_ROOT" >/dev/null 2>&1; then
    PYTHON="$(command -v python)"
else
    echo "ERROR: Could not activate environment or locate Python at $ENV_ROOT"
    exit 1
fi

# ==========================================
# 2. NAVIGATE TO CODEBASE
# ==========================================
# Added explicit navigation to your project directory
cd /mnt/shared/projects/nhm/Lassa_Project/LE-SINR_single_sw/ || {
    echo "Directory not found!"
    exit 1
}

# ==========================================
# 3. EXECUTE METRICS
# ==========================================
echo "Starting ablation metrics calculation..."
"$PYTHON" calculate_metrics.py    # Updated to use the variable
echo "Calculation complete!"
