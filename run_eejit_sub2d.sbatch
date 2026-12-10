#!/bin/sh
# TEMPLATE: do not sbatch this file directly. Use: bash new_run.sh [-a] [-v <name>]
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --gpus-per-task=1
#SBATCH --threads-per-core=1
#SBATCH --gres=gpu
#SBATCH --partition=gpu6000
#SBATCH --nodes=1
#SBATCH -o job.%N.%j.%x.out  # STDOUT
#SBATCH -e job.%N.%j.%x.err  # STDERR
#SBATCH --job-name __JOB_NAME__
#SBATCH -t 06:00:00   # v0.422 (4.4 Myr) took 1h14; a 30-day limit blocks backfill on gpu6000
#SBATCH --mem-per-gpu=20G


# Eejit:
# There is 4GB of memory per core. Only if this is not submittingcient
# ntasks-per-node should be reduced.

# -- How to run other things --
# - execute script, once *c and *t3c are ok -
# source modload_eejit.sh
# make 
# sbatch run_lab_eejit.sbatch
#
#
# - or get an interactive job: OLD ETH -
# salloc -p fichtner_compute -t 10:00:00 -N 1 --mem=30GB
# than to run on allocated compute node (i.s.o. login node) use:
# srun -n 1 gdb ./i2stm       (-T 2)
# Note if you get comments about time limit than you are not in the
# sallocated terminal


module purge
module load development
# Loads needed modules for cpu, but also loads a default julia binary
module load dev2024
# Julia of whoever ran new_run.sh (filled in by new_run.sh). See onboarding docs on how to install julia
export PATH="__JULIA_BIN_DIR__:$PATH"
module load CUDA/12.5 # on gpu nodes

export JULIA_SSL_NO_VERIFY_HOSTS="*"
export OPENSSL_DIR=""
export JULIA_PKG_PRECOMPILE_AUTO=0

echo "Job Configuration:"
echo "==================="
echo "Job ID: $SLURM_JOB_ID"
echo "Job Name: $SLURM_JOB_NAME"
echo "CPUs per Task: $SLURM_CPUS_PER_TASK"
echo "Threads per Core: $SLURM_THREADS_PER_CORE"
echo "Tasks per Node: $SLURM_NTASKS_PER_NODE"
echo "OMP_NUM_THREADS: $OMP_NUM_THREADS"
echo "==================="
echo ""

echo "Running on hosts: $SLURM_NODELIST"
echo "Current working directory is `pwd`"

echo "  submitting the first job: `date` "

# Enable below to enforce recompiling. Useful if you changed something in the JR fork and want to guarantee a reset
# rm -rf "${JULIA_DEPOT_PATH%%:*}"/compiled/v1.*/JustRelax*
export UCX_ERROR_SIGNALS=""

# Spawns two processes. The run folder (holding the copied driver files and
# Project/Manifest.toml) is filled in by new_run.sh
julia -t 2 --project=./__RUN_DIR__ ./__RUN_DIR__/Subduction2D.jl
# julia --project=. ./old_versions/justrelax/v0.8.0/original/Subduction2D_DYREL.jl
# julia --project=. ./old_versions/justrelax/v0.6.1/base_v0.370_newvelbox/Subduction2D.jl
# julia --project=../JustRelax.jl/miniapps/. ../JustRelax.jl/miniapps/DYREL3D/subduction/Subduction3D_DYREL.jl
echo "  first job finished: `date` "
