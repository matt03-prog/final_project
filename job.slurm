#!/bin/bash
# ==============================================================================
# Script SLURM per eseguire la simulazione LBM sul cluster
# Uso:
#   make submit          (compila, crea logs/ e invia il job)
#   oppure manualmente:
#   mkdir -p logs && sbatch job.slurm
# ==============================================================================

#SBATCH --job-name=lbm_sim
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:30:00

# Partizione del cluster (std e' la partizione di default su questo cluster)
#SBATCH --partition=std

# Decommenta e imposta solo se il cluster richiede anche un account specifico
##SBATCH --account=NOME_ACCOUNT

set -euo pipefail

# Se sul cluster usi i moduli, decommenta il modulo del compilatore usato in compilazione
# module load gcc

# Pronto nel caso aggiungessi OpenMP in futuro
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"

echo "=========================================="
echo "Job ID      : ${SLURM_JOB_ID:-locale}"
echo "Nodo        : $(hostname)"
echo "Directory   : $(pwd)"
echo "CPU allocate: ${OMP_NUM_THREADS}"
echo "Inizio      : $(date)"
echo "=========================================="

if [ ! -x "./simulazione" ]; then
    echo "Errore: eseguibile ./simulazione non trovato. Esegui prima 'make'." >&2
    exit 1
fi

./simulazione

echo "=========================================="
echo "Fine        : $(date)"
echo "=========================================="
