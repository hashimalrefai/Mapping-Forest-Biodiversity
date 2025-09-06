#!/bin/bash
#SBATCH -p gpu-common
#SBATCH --gres=gpu:5000_ada
#SBATCH --exclusive
#SBATCH --mem=32G
#SBATCH -c 10
#SBATCH -o slurm.out
#SBATCH -e slurm.err
#SBATCH --gres=gpu:5000_ada
conda init
conda activate envs/mapping
python segmentation.py
