#!/bin/bash
# Rebuild both conda environments for the in-silico DMS benchmark.
# Envs live inside the project (path-based, not named) so they never collide with
# ~/.conda/envs/md_env, which belongs to the sibling MD project.
set -euo pipefail

P=/vast/projects/callab_procar_boyue/proCAR-DMS-modeling/insilico-dms
mkdir -p "$P/logs"

# ---- analysis env: stats, plotting, the benchmark itself -------------------
conda create -y -p "$P/envs/dms" -c conda-forge \
    python=3.11 numpy pandas scipy matplotlib seaborn statsmodels \
    scikit-learn biopython tqdm \
    > "$P/logs/conda_dms.log" 2>&1

# ---- ML env: ESM-2, ThermoMPNN, ProteinMPNN -------------------------------
# CPU torch on purpose: the whole workload is 114 point mutations on a 31-residue
# peptide. CUDA would add version-matching risk for zero gain. Switch to a CUDA
# wheel only if the 2048 insertion variants are ever scored in bulk.
E="$P/envs/ml"
conda create -y -p "$E" -c conda-forge python=3.11 pip > "$P/logs/conda_ml.log" 2>&1
"$E/bin/pip" install --no-input torch --index-url https://download.pytorch.org/whl/cpu \
    >> "$P/logs/conda_ml.log" 2>&1
"$E/bin/pip" install --no-input numpy pandas scipy biopython tqdm omegaconf \
    torchmetrics pytorch-lightning fair-esm matplotlib \
    >> "$P/logs/conda_ml.log" 2>&1
echo "ML ENV DONE" >> "$P/logs/conda_ml.log"

# ---- repos (weights are bundled in the ThermoMPNN repo) --------------------
[ -d "$P/03_thermompnn/ThermoMPNN" ] || \
    git clone --depth 1 https://github.com/Kuhlman-Lab/ThermoMPNN.git "$P/03_thermompnn/ThermoMPNN"
[ -d "$P/05_topology/tmhmm.py" ] || \
    git clone --depth 1 https://github.com/dansondergaard/tmhmm.py.git "$P/05_topology/tmhmm.py"

# ---- system modules (no install needed) ------------------------------------
#   module load rosetta/3.14     RosettaMP + franklin2019/2021/2023.wts
#   module load pymol/3.1.0      ideal-helix construction
echo "done. envs at $P/envs/{dms,ml}"
