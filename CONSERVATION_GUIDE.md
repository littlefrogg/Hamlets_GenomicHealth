---
title: "CONSERVATION_GUIDE.md"
output: html_document
date: "2026-08-27"
---

```{r setup, include=FALSE}
knitr::opts_chunk$set(echo = TRUE)
```

# Phase 2.5: Conservation Resource Generation Guide

Generate conservation metrics + ancestral allele BED for hamlet species.

**Fish** (467-fish whole-genome alignment) — Using external GERP analysis

---

## ✅ Reference correction (2026-08-27)

Earlier versions of this guide (and `01_fish_build_cactus_seqfile.sh`) used
**`phyps2e_all.fas`** as the hamlet-side genome for the Cactus alignment.
This has been confirmed incorrect: `phyps2e_all.fas` uses per-sample contig
names, not chromosome names, and does not match the coordinate system your
variant calls (`phyps2e_all.vcf`) or annotation (`HP.annotation.named.gff`)
actually use.

**The correct hamlet reference for this pipeline is `Hpue_genome_unmasked_01.fasta`**
— confirmed directly from `phyps2e_all.vcf`'s embedded GATK command-line
header (`--reference .../Hpue_genome_unmasked_01.fasta`), whose `LG01`–`LG17`+
contig names match `HP.annotation.named.gff` exactly. See
`EXECUTION_GUIDE.md`'s Phase 0.5 for the full investigation.

**Every step below that references `phyps2e_all.fas` must use
`Hpue_genome_unmasked_01.fasta` instead** — this has been updated throughout
this guide. If you are working from an older copy of
`01_fish_build_cactus_seqfile.sh`, check its seqfile-generation logic before
running it.

---

| Pipeline | Reference               | Conservation                | Ancestral         | Time 
| **Fish** | Danio rerio (zebrafish) | GERP (external) or halStats | From 467-fish HAL | 72–96h

## Fish Pipeline (467-Fish Whole-Genome Alignment)

### Overview (Fish)

Create ancestral allele BED + conservation metrics using **467-fish whole-genome HAL alignment**:
- **Reference**: Danio rerio (zebrafish)
- **Composition**: 464 teleosts + 3 outgroup (coelacanth, bichir, spotted gar)
- **Conservation**: External GERP analysis (running separately) OR lightweight halStats
- **Hamlet-side genome**: `Hpue_genome_unmasked_01.fasta` (corrected — see note above)

**Location**: `/home/paiges/scratch/Hamlets/scripts/PhyloP/my_PhyloP_scripts/conservation/`

**Total time**: ~72–96 hours compute + ~12–48 hours download
- Download 467-fish HAL: ~12–48h (login node, ~500 GB)
- Cactus alignment (hamlets + zebrafish): ~48h (compute)
- Ancestral extraction: ~12h (compute)
- Conservation stats: ~12h (compute)

**Key difference from mammalian**: No pre-computed phyloP bigWig exists for fish. You're using:
- **Option A** (chosen): halStats (fast placeholder) + external GERP analysis
- **Option B**: Full GERP computation from HAL (more involved, higher quality)

---

### Step-by-Step Execution (Fish)

#### **Step 0: Download 467-Fish HAL** (~12–48 hours, login node only)

**Script**: `00_fish_download_hal.sh`
**Location**: Login node (internet access required)
**Walltime**: ~24–48 hours
**Resources**: 1 CPU, network bandwidth
**Size**: ~500 GB

**Run**:
```bash
cd /home/paiges/scratch/Hamlets/scripts/PhyloP/my_PhyloP_scripts/conservation
bash 00_fish_download_hal.sh
```

**What it downloads**:
- 467-fish whole-genome HAL from CNSA → `467-bony-fish.hal`

**Expected output**:
```
467-bony-fish.hal (~500 GB)
```

**Monitor**:
```bash
watch -n 60 'du -sh /home/paiges/scratch/Hamlets/scripts/PhyloP/my_PhyloP_scripts/conservation/467-bony-fish.hal'
```

---

#### **Step 1: Build Cactus Seqfile** (Trivial, seconds)

**Script**: `01_fish_build_cactus_seqfile.sh`
**Walltime**: <1 minute
**Resources**: 1 CPU, <1 GB memory

**Run** (can run while download proceeds):
```bash
bash 01_fish_build_cactus_seqfile.sh
```

**What it does**: Creates 2-leaf Cactus seqfile:
- Hamlet reference (`Hpue_genome_unmasked_01.fasta` — **not** `phyps2e_all.fas`; see correction note above)
- Zebrafish reference (Danio rerio)

**Before running**, confirm the script's hamlet-genome path variable points at
`Hpue_genome_unmasked_01.fasta`, and that this file is indexed:
```bash
module load samtools
samtools faidx /path/to/Hpue_genome_unmasked_01.fasta
```

**Prerequisites**:
- `Hpue_genome_unmasked_01.fasta` indexed (see above)
- Zebrafish reference FASTA (download if needed; script will guide you)

**Expected output**:
```
cactus_fish/seqfile.txt
cactus_fish/seqfile_with_paths.txt
```

**If zebrafish reference not available**:
```bash
# Download GRCz11 reference (recommended)
cd /home/paiges/scratch/Hamlets/scripts/PhyloP/my_PhyloP_scripts/conservation
wget -q ftp://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/002/035/GCF_000002035.6_GRCz11/GCF_000002035.6_GRCz11_genomic.fna.gz
gunzip GCF_000002035.6_GRCz11_genomic.fna.gz
ln -s GCF_000002035.6_GRCz11_genomic.fna danio_rerio_ref.fa
# Then re-run seqfile builder
```

---

#### **Step 2: Run Cactus Alignment** (~48 hours, compute node)

**Script**: `02_fish_run_cactus.sh`
**Walltime**: 72 hours (conservative)
**Resources**: 16 CPUs, 64 GB memory
**Depends on**: Step 1 (seqfile) + Step 0 (HAL downloaded)

**Prerequisites**:
- ✓ `467-bony-fish.hal` exists (from Step 0)
- ✓ `cactus_fish/seqfile.txt` exists (from Step 1), pointing at `Hpue_genome_unmasked_01.fasta`
- ✓ `Hpue_genome_unmasked_01.fasta` indexed

**Run** (after downloads complete):
```bash
sbatch 02_fish_run_cactus.sh
```

**Monitor**:
```bash
squeue -u paiges | grep cactus_fish
tail -f cactus_fish_*.log
```

**Expected output** (~20–30 GB):
```
cactus_fish/cactus_fish.hal
```

---

#### **Step 3: Extract Ancestral Alleles** (~12 hours, compute node)

**Script**: `03_fish_extract_ancestral_alleles.sh`
**Walltime**: 12 hours
**Resources**: 8 CPUs, 32 GB memory
**Depends on**: Step 2 (Cactus HAL complete)

**Prerequisites**:
- ✓ `cactus_fish/cactus_fish.hal` exists

**Run** (after Cactus completes):
```bash
sbatch 03_fish_extract_ancestral_alleles.sh
```

**Expected output** (~500 MB–1 GB):
```
/home/paiges/scratch/Hamlets/ancestral_alleles_fish.bed.gz
/home/paiges/scratch/Hamlets/ancestral_alleles_fish.bed.gz.tbi
```

**Verify**:
```bash
zcat /home/paiges/scratch/Hamlets/ancestral_alleles_fish.bed.gz | head -5
```

**Sanity check the coordinate system matches your annotated VCF** (chromosome
names should be `LG01`, `LG02`, etc., matching `phyps2e_all.vcf` and the GFF —
not per-sample contig names):
```bash
zcat /home/paiges/scratch/Hamlets/ancestral_alleles_fish.bed.gz | cut -f1 | sort -u | head
```

---

#### **Step 4: Extract Conservation Stats** (~12 hours, compute node)

**Script**: `04_fish_extract_halstats.sh`
**Walltime**: 12 hours
**Resources**: 8 CPUs, 32 GB memory
**Depends on**: Step 0 (HAL downloaded)

**Note**: This creates **placeholder conservation scores** (halStats lightweight approach).
For **definitive GERP scores**, integrate with your external GERP analysis.

**Run** (can run in parallel with Step 3):
```bash
sbatch 04_fish_extract_halstats.sh
```

**Expected output** (~1–5 GB):
```
/home/paiges/scratch/Hamlets/conservation_fish_halstats.bed.gz
/home/paiges/scratch/Hamlets/conservation_fish_halstats.bed.gz.tbi
```

**Important**: The script includes instructions for replacing placeholder scores with external GERP results:
```bash
# After external GERP analysis:
#   1. hal2maf 467-bony-fish.hal --refGenome Danio_rerio > fish_alignment.maf
#   2. Run PHAST GERP on MAF
#   3. Convert GERP scores to bigWig/BED format
#   4. Update conservation_fish_halstats.bed.gz with actual GERP scores
```

---

### Full Fish Pipeline Execution Timeline

| Step | Script | Walltime | Dependencies | Status |
|------|--------|----------|--------------|--------|
| 0 | `00_fish_download_hal.sh` | 24–48h | None | **Start first** |
| 1 | `01_fish_build_cactus_seqfile.sh` | <1m | None (uses `Hpue_genome_unmasked_01.fasta`) | Can run in parallel |
| 2 | `02_fish_run_cactus.sh` | 48h | Step 0 + Step 1 | **Can run after Step 1** |
| 3 | `03_fish_extract_ancestral_alleles.sh` | 12h | Step 2 | **Run after Step 2** |
| 4 | `04_fish_extract_halstats.sh` | 12h | Step 0 | **Can run in parallel** |

**Optimal timeline**:
1. **Day 0**: Start Step 0 (download, overnight)
2. **Day 0**: Run Step 1 (seqfile, trivial)
3. **Day 1**: Start Step 2 (Cactus, ~48h)
4. **Day 1**: If Step 0 done, start Steps 3 + 4 (in parallel with Step 2)
5. **Day 3**: All done; ready for Phase 4

---

### Outputs Summary (Fish)

After fish Phase 2.5 completion:

| Output File | Size | Location | Used by |
|-------------|------|----------|---------|
| `ancestral_alleles_fish.bed.gz` | ~500 MB | `/home/paiges/scratch/Hamlets/` | Phase 4 |
| `ancestral_alleles_fish.bed.gz.tbi` | ~10 MB | `/home/paiges/scratch/Hamlets/` | Phase 4 |
| `conservation_fish_halstats.bed.gz` | ~1–5 GB | `/home/paiges/scratch/Hamlets/` | Phase 5 (placeholder) |
| `conservation_fish_halstats.bed.gz.tbi` | ~10 MB | `/home/paiges/scratch/Hamlets/` | Phase 5 (placeholder) |

**Verify outputs**:
```bash
ls -lh /home/paiges/scratch/Hamlets/ancestral_alleles_fish.bed.gz*
ls -lh /home/paiges/scratch/Hamlets/conservation_fish_halstats.bed.gz*
```

---

### After Fish Phase 2.5: Integration with Main Pipeline

Once fish Phase 2.5 is complete, you'll have:
- **Ancestral alleles** (fish-based, on `Hpue_genome_unmasked_01.fasta` coordinates)
- **Conservation scores** (placeholder halStats or external GERP)

**To use in main pipeline**:

1. Update [Phase 4](04_polarize_ancestral.sh) to use fish ancestral BED:
   ```bash
   # Modify script to point to:
   ANCESTRAL_BED="/home/paiges/scratch/Hamlets/ancestral_alleles_fish.bed.gz"
   ```

2. Update [Phase 5](05_annotate_phylop.sh) to use fish conservation:
   ```bash
   # Modify script to point to:
   PHYLOP_FILE="/home/paiges/scratch/Hamlets/conservation_fish_halstats.bed.gz"  # or GERP after external analysis
   ```

3. Run Phases 4–8 normally

---

## Troubleshooting Phase 2.5

### Generic Troubleshooting

**Download fails or hangs**
- **Cause**: Network interruption or server slowdown
- **Fix**: Re-run download script; it will resume from where it stopped

**Cactus fails: "Cannot load HAL"**
- **Cause**: HAL incomplete or corrupted
- **Fix**: Verify download fully completed; re-download if needed

**Cactus very slow (>48h)**
- **Cause**: Reference phylogenetic distance or queue delays
- **Fix**: Increase walltime to 72h; adjust `#SBATCH --time=72:00:00` in script

**Ancestral BED / conservation output uses unexpected chromosome names**
- **Cause**: Seqfile was built against the wrong hamlet FASTA (e.g. leftover
  `phyps2e_all.fas` reference from an older version of
  `01_fish_build_cactus_seqfile.sh`)
- **Fix**: Confirm Step 1's seqfile references `Hpue_genome_unmasked_01.fasta`;
  re-run Steps 1–4 if not. Downstream phases (4, 5) will silently misalign
  variant coordinates with conservation scores if this is wrong — there is no
  loud failure, just wrong output, so verify chromosome names explicitly (see
  Step 3's sanity check above) rather than assuming success from exit codes alone.

### Fish-Specific Troubleshooting

**Zebrafish reference not available**
- **Cause**: Not pre-downloaded
- **Fix**: Download GRCz11:
  ```bash
  cd /home/paiges/scratch/Hamlets/scripts/PhyloP/my_PhyloP_scripts/conservation
  wget ftp://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/002/035/GCF_000002035.6_GRCz11/GCF_000002035.6_GRCz11_genomic.fna.gz
  gunzip *.fna.gz
  ln -s GCF_000002035.6_GRCz11_genomic.fna danio_rerio_ref.fa
  ```

**Conservation scores all zeros or placeholder (0.5)**
- **Cause**: Using halStats placeholder pending external GERP
- **Fix**: Complete external GERP analysis, then update conservation_fish_halstats.bed.gz with actual scores

**Ancestral extraction shows missing chromosomes**
- **Cause**: Alignment gaps in fish HAL for those regions
- **Fix**: Check `ancestral_alleles_fish.bed.gz` coverage; gaps are expected where assembly is poor

---

## Reference: Fish Pipeline Citation

467-bony-fish alignment:
- Reference-free whole-genome alignment via Cactus v2.1.1
- Zebrafish (Danio rerio) as reference genome
- 464 teleost species + 3 outgroup (coelacanth, bichir, spotted gar)
- Source: CNSA (Chinese National Sequence Archive)
- `ftp://ftp.cngb.org/pub/CNSA/data5/CNP0004661/Other/467-Bony-fish.hal`

Hamlet reference (2026-08-27 correction): `Hpue_genome_unmasked_01.fasta` —
confirmed as the GATK calling reference for `phyps2e_all.vcf`, and matches
`HP.annotation.named.gff`'s chromosome naming (`LG01`–`LG17`+).

Reference: Eric's Notes

The conservation workflow is adapted from the Eric's caribou analysis. Key differences for hamlets:
- **Smaller genome**: Cactus alignment may run faster
- **Fewer scaffolds**: Array jobs may not need all 37 chromosome slots
- **Assembly quality**: If hamlets reference has gaps, ancestral coverage may be lower

See `/home/paiges/scratch/Hamlets/scripts/PhyloP/eric_pipeline/conservation/README.md` for full details.
