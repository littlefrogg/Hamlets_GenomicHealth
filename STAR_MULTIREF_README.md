# STAR Multi-Reference Protocol Implementation

## Overview

This implementation runs the STAR protocol 9 times, each with a different *Hypoplectrus* species as the reference genome. Each reference is split into an index job, nine query-specific alignment jobs, and one assembly job so the heavy work runs in parallel without repeating the reference index.

## Workflow

### Phase 1: STAR Alignment (11 jobs per reference)
**Script:** `run_star_multiref.sh`

For each of 9 reference species:
1. Index reference FASTA once with `bwa index`
2. Align all 9 query species in parallel using `bwa mem` → `samtools`
3. Generate per-scaffold FASTA files for each species
4. Assemble multi-species FASTA (MFA) files per scaffold

**Output structure:**
```
STAR_multiref_analysis/
  working/
    STAR_pue_ref/         # For Hypoplectrus_puella as reference
      reference.fas
      Control_queries.tsv
      run_star_pue_index.slurm
      run_star_pue_pue.slurm
      run_star_pue_uni.slurm
      ... (one alignment job per query species)
      run_star_pue_assemble.slurm
      Hypoplectrus_puella/         # Aligned species directories
        Hypoplectrus_puella_Scaffold0, Scaffold1, ...
      Hypoplectrus_unicolor/
        Hypoplectrus_unicolor_Scaffold0, Scaffold1, ...
      ... (7 more query species)
    STAR_uni_ref/         # For Hypoplectrus_unicolor as reference
      ...
    ... (7 more reference species)
  
  results/
    STAR_pue_ref/
      Scaffold0_GERP_formatted.mfa
      Scaffold1_GERP_formatted.mfa
      ... (34 scaffold MFA files)
    STAR_uni_ref/
      ... (34 scaffold MFA files)
    ... (7 more reference species, 34 MFAs each)
```

**Run:**
```bash
cd /home/paiges/scratch/Hamlets/GERP_test1/Job_Scripts
bash run_star_multiref.sh
```

This will submit 27 SLURM jobs total: 9 index jobs, 9 query arrays, and 9 assembly jobs. Each query array fans out to 9 species with a small concurrency limit.

### Phase 2: GERP Analysis (sequential/parallel)
**Script:** `run_star_multiref_gerp.sh`

After all alignment jobs complete:
1. For each of 9 reference species
2. Run `gerpcol` on each scaffold's MFA file
3. Convert `.rates` output to `.rs_scores.tsv`

**Output structure:**
```
STAR_multiref_analysis/
  05_GERP_RS_multiref/
    gerp_pue_ref/
      Scaffold0.rs_scores.tsv
      Scaffold0.log
      Scaffold1.rs_scores.tsv
      ... (34 scaffolds)
    gerp_uni_ref/
      ... (34 scaffolds)
    ... (7 more reference species)
```

**Run:**
```bash
cd /home/paiges/scratch/Hamlets/GERP_test1/Job_Scripts
bash run_star_multiref_gerp.sh
```

This runs sequentially on the login node (can be parallelized with SLURM if needed).

### Phase 3: RS Score Aggregation & Analysis
**Script:** `run_star_aggregate_rs.sh`

1. Collect mean RS scores for each species across all reference frames
2. Create comparison matrix (species × reference)
3. Compute median and mean RS per species (consensus genetic load)
4. Rank species by genetic load

**Output structure:**
```
STAR_multiref_analysis/
  08_RS_Analysis/
    species_genetic_load_by_reference.tsv
      Columns: species | mean_rs_to_pue | mean_rs_to_uni | ... | median_rs | mean_rs
      Rows: one per species
    species_ranked_by_genetic_load.tsv
      Ranked list with median RS and rank order
```

**Run:**
```bash
cd /home/paiges/scratch/Hamlets/GERP_test1/Job_Scripts
bash run_star_aggregate_rs.sh
```

## Key Parameters

**Configuration file:** `00_star_multiref_config.sh`

| Parameter | Default | Purpose |
|-----------|---------|---------|
| `GERP_SUB_RATE` | 0.037 | Neutral substitution rate for GERP |
| `GERP_RANDOM_SEED` | 2.06 | Random seed for reproducibility |
| `NUM_SCAFFOLDS` | 34 | Number of scaffolds in reference genome |
| `SLURM_CORES_ALIGN` | 10 | CPUs for bwa mem alignment |
| `SLURM_TIME_INDEX` | 24:00:00 | Max runtime for reference indexing |
| `SLURM_TIME_QUERY` | 6-00:00:00 | Max runtime for each query alignment |
| `SLURM_TIME_ASSEMBLE` | 02:00:00 | Max runtime for MFA assembly |
| `SLURM_MEM_INDEX` | 48G | Memory for reference indexing |
| `SLURM_MEM_QUERY` | 32G | Memory for each query alignment |
| `SLURM_MEM_ASSEMBLE` | 8G | Memory for MFA assembly |

## Data Interpretation

### RS Score Meanings
- **RS = 0.187** (default neutral rate): baseline, no constraint
- **RS > 0.187**: constrained (conservation signal)
- **RS < 0.187**: accelerated evolution (positive selection)

### Genetic Load Interpretation
- Higher **median RS across all references** = more deleterious mutations (high load)
- Lower **median RS across all references** = fewer deleterious mutations (low load)
- **Rank = 1** = highest genetic load (most constrained/deleterious mutations)
- **Rank = 9** = lowest genetic load

### Why 9 References?
Using all 9 species as references removes bias from choosing a single "central" reference. If a species has high RS across all reference frames, it truly has high genetic load relative to all others.

## Example Result Interpretation

If the output table shows:
```
species    median_rs_across_refs   rank
nig        0.198                    1     <- Highest load
abe        0.195                    2
chl        0.191                    3
...
gem        0.176                    9     <- Lowest load
```

This means *Hypoplectrus nigricans* has the highest genetic load (more deleterious mutations relative to neutral), while *Hypoplectrus gemma* has the lowest.

## Troubleshooting

### Phase 1: Alignment jobs fail
- Check SLURM logs in `$STAR_LOGS_DIR`
- Verify modules are available: `module spider bwa`, `module spider samtools`
- Ensure FASTAs in `species_fastas/` are readable

### Phase 2: GERP runs fail
- Check `gerp_*_ref/*.log` files for errors
- Verify tree file exists and is correctly formatted
- Ensure gerpcol binary is executable

### Phase 3: Aggregation produces "NA" values
- Verify RS files were produced in Phase 2
- Check file naming: should be `Scaffold*_GERP_formatted.mfa` → `Scaffold*.rs_scores.tsv`

## Next Steps (Optional)

1. **Detailed analysis per species**: Extract detailed RS tracks (position-level data) for species with high/low load
2. **Functional annotation**: Map constrained/accelerated regions to genes using GFF
3. **Population comparison**: Compare genetic load within vs. between species from different island populations
4. **Comparative genomics**: Identify gene categories enriched in high-load or low-load species

## File Locations

- Config: `/home/paiges/scratch/Hamlets/GERP_test1/Job_Scripts/00_star_multiref_config.sh`
- Scripts: `/home/paiges/scratch/Hamlets/GERP_test1/Job_Scripts/run_star_multiref*.sh`
- Species FASTAs: `/home/paiges/scratch/Hamlets/GERP_test1/phyps2e_fasta_cleanup/species_fastas/`
- Tree: `/home/paiges/scratch/Hamlets/GERP_test1/Phylogenetic_Trees/Hypoplectrus_species.nwk`
- Output root: `/home/paiges/scratch/Hamlets/GERP_test1/STAR_multiref_analysis/`
