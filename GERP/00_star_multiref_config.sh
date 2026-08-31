#!/bin/bash

################################################################################
#
#  STAR Protocol Multi-Reference Configuration
#  9-species Hypoplectrus study with all pairwise reference comparisons
#
################################################################################

# Base paths
export PROJECT_BASE="/home/paiges/scratch/Hamlets/GERP_test1"
export SPECIES_FASTA_DIR="${PROJECT_BASE}/phyps2e_fasta_cleanup/species_fastas"
export TREE_FILE="${PROJECT_BASE}/Phylogenetic_Trees/Hypoplectrus_species.nwk"

# STAR output structure
export STAR_OUT_BASE="${PROJECT_BASE}/STAR_multiref_analysis"
export STAR_WORK_DIR="${STAR_OUT_BASE}/working"
export STAR_RESULTS_DIR="${STAR_OUT_BASE}/results"
export STAR_LOGS_DIR="${STAR_OUT_BASE}/slurm_logs"

# 9 reference species (array)
declare -a REFERENCE_SPECIES=(
  "pue:Hypoplectrus_puella"
  "uni:Hypoplectrus_unicolor"
  "ind:Hypoplectrus_indigo"
  "nig:Hypoplectrus_nigricans"
  "gut:Hypoplectrus_guttavarius"
  "abe:Hypoplectrus_aberrans"
  "gem:Hypoplectrus_gemma"
  "gum:Hypoplectrus_gummigutta"
  "chl:Hypoplectrus_chlorurus"
)

# 9 query species (all species, to be aligned against each reference)
declare -a QUERY_SPECIES=(
  "pue:Hypoplectrus_puella"
  "uni:Hypoplectrus_unicolor"
  "ind:Hypoplectrus_indigo"
  "nig:Hypoplectrus_nigricans"
  "gut:Hypoplectrus_guttavarius"
  "abe:Hypoplectrus_aberrans"
  "gem:Hypoplectrus_gemma"
  "gum:Hypoplectrus_gummigutta"
  "chl:Hypoplectrus_chlorurus"
)

# Tool paths
export GERP_BIN="${PROJECT_BASE}/gerp/GERPplusplus/gerpcol"
export BWA_MODULE="bwa/0.7.17"
export SAMTOOLS_MODULE="samtools/1.22.1"
export MODULE_STACK="StdEnv/2023"

# SLURM defaults
export SLURM_ACCOUNT="def-barrett"
export SLURM_CORES_ALIGN="10"
export SLURM_CORES_GERP="4"
export SLURM_TIME_INDEX="24:00:00"
export SLURM_TIME_QUERY="6-00:00:00"
export SLURM_TIME_ASSEMBLE="02:00:00"
export SLURM_MEM_INDEX="48G"
export SLURM_MEM_QUERY="32G"
export SLURM_MEM_ASSEMBLE="8G"
export SLURM_QUERY_ARRAY_CONCURRENCY="3"

# GERP settings (from existing config)
export GERP_SUB_RATE="0.037"
export GERP_RANDOM_SEED="2.06"

# Number of scaffolds in Hypoplectrus (for MFA assembly; adjust if needed)
export NUM_SCAFFOLDS="34"

# Notification
export NOTIFY_EMAIL="paige.smallman@mail.mcgill.ca"
