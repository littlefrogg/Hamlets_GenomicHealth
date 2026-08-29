---
title: "EXECUTION_GUIDE.md"
output: html_document
date: "2026-08-27"
---

```{r setup, include=FALSE}
knitr::opts_chunk$set(echo = TRUE)
```

# Genetic Load — Execution Guide

Complete walkthrough for running 8 phases of genetic health analysis on hamlet species.
Genetic Load, Rxy

---

## ✅ RESOLVED (2026-08-27): Reference/annotation mismatch

Phase 2 (SnpEff DB build) originally failed with `FATAL ERROR: Most Exons do
not have sequences!`. Root cause, confirmed via the `phyps2e_all.vcf` GATK
header:

- `HP.annotation.named.gff` was built by Marc Höppner against the **puella
  hamlet reference genome** published on Dryad as part of the
  inter-chromosomal coupling paper.
- `phyps2e_all.fas` is **not** that reference — its sequence names
  (`13310puequi`, `PL17_101maybel`, ...) are per-sample contig IDs from the
  raw assembly/genotyping pipeline, not chromosome names, so there was never
  a GFF for it.
- **The VCF's own GATK command-line header confirms the actual calling
  reference**: `--reference /gss/work/haex1482/phylo2/2_genotyping/ref/HP_genome_unmasked_01.fasta`,
  with `##contig` lines (`LG01`, `LG02`, ... `LG17`+) matching
  `HP.annotation.named.gff`'s chromosome names exactly.

**Resolution**: use `HP_genome_unmasked_01.fasta` — not `phyps2e_all.fas` —
as the reference FASTA for Phase 2 (SnpEff DB build) and Phase 2.5
(conservation/Cactus alignment). No liftover or re-calling of variants is
needed; `phyps2e_all.vcf`'s coordinates already sit on this assembly.

**Before rebuilding, confirm the file you have really is byte-for-byte this
reference** (filenames can silently drift between "Hpue" and "HP"):
```bash
# Sequence names should match the VCF's LG01, LG02, ... exactly
grep '>' /home/paiges/scratch/Hamlets/HP_genome_unmasked_01.fna | head -20

# LG01 length must be exactly 25890264 (from the VCF header) — anything else
# means this isn't the same assembly version
module load samtools
samtools faidx /home/paiges/scratch/Hamlets/HP_genome_unmasked_01.fna
grep -P '^LG01\t' /home/paiges/scratch/Hamlets/HP_genome_unmasked_01.fna.fai
```

See **Phase 0.5** below for the full record of this investigation.

---

## Dependency Graph

```
Phase 1: FASTA index ✅
    ↓
Phase 0.5: Reference reconciliation ✅ RESOLVED — use HP_genome_unmasked_01.fasta
    ↓
    ├─→ Phase 2: SnpEff DB (6–8 h)
    │       ↓
    │   Phase 3: SnpEff annotate (3–4 h)
    │       ↓
    │   Phase 4: Polarize AA             ←┐
    │                                     │
    └─→ Phase 2.5: Conservation (72–96 h) ┘
            ↓
        Phase 5: Annotate phyloP (2–4 h)
            ↓
        Phase 6: Calculate load (1–2 h)
            ↓
        Phase 7: Rxy (2–4 h)
            ↓
        Phase 8: Summary & comparison (2–4 h)
```

## Execution Phases

### **Phase 1: FASTA Indexing** ✅
**Status**: Complete — `.fai` file exists

```bash
module load samtools
samtools faidx /home/paiges/scratch/Hamlets/phyps2e_all.fas
```

---

### **Phase 0.5: Reference Reconciliation** ✅ RESOLVED
**Goal**: Confirm which reference `phyps2e_all.vcf` was actually called against,
and get a FASTA + GFF pair with matching sequence names in place.
**Status**: Resolved — VCF's own GATK header names the calling reference directly

**What was checked**: `phyps2e_all.vcf`'s embedded `GATKCommandLine` headers
(from `CombineGVCFs` and `SelectVariants`) record
`--reference /gss/work/haex1482/phylo2/2_genotyping/ref/HP_genome_unmasked_01.fasta`,
and the VCF's `##contig` lines (`LG01`, `LG02`, ... `LG17`+) match
`HP.annotation.named.gff`'s chromosome names exactly. This is Branch A (simple
fix, no re-calling/liftover needed) — see the header comparison in the
resolved-issue note above for the exact log excerpt.

**Remaining verification before Phase 2 re-run** (confirm the file you have
is exactly this reference, not a differently-processed copy with the same name):
```bash
grep '>' /path/to/HP_genome_unmasked_01.fasta | head -20
module load samtools
samtools faidx /path/to/HP_genome_unmasked_01.fasta
grep -P '^LG01\t' /path/to/HP_genome_unmasked_01.fasta.fai
# Expect: LG01    25890264    ...  (must match the VCF header exactly)
```

**Outcome record:**
```
[x] VCF contig names checked — result: LG01–LG17+, matches GFF
[x] VCF GATK header reference path checked — result: HP_genome_unmasked_01.fasta
[x] Branch confirmed: A (simple fix — same reference, no liftover/re-calling needed)
[ ] LG01 length verified against local HP_genome_unmasked_01.fasta copy: _______________
[ ] Local file path staged for Phase 2 FASTA=: _______________
```

Run on Narval:

cd /home/paiges/scratch/Hamlets

# 1. Build the accession -> LG name mapping table (from the files you already made)
paste ncbi_accn_lengths_top.tsv vcf_lg_lengths.tsv | awk -F'\t' '{print $1"\t"$3}' > accn_to_LG_map.tsv
head accn_to_LG_map.tsv
wc -l accn_to_LG_map.tsv   # should equal N (your VCF's contig count)

# Clean non-breaking spaces and convert all whitespace between columns to a single tab
tr '\240' ' ' < accn_to_LG_map.tsv | awk '{print $1"\t"$2}' > accn_to_LG_map.clean.tsv

# Verify the first line structure
head -n 2 accn_to_LG_map.clean.tsv

# 2. Rename FASTA headers using the mapping. Only sequences present in the
#    map are kept — thousands of small unplaced scaffolds beyond LG01-LG~24
#    aren't in your GFF/VCF anyway, so dropping them keeps the SnpEff DB lean.
awk -F'\t' '
  NR==FNR { 
    map[$1] = $2
    next 
  }
  /^>/ {
    # Extract just the accession ID (first token after >)
    split(substr($1, 2), id, " ")
    accn = id[1]
    
    if (accn in map) {
      print ">" map[accn]
      keep = 1
    } else {
      keep = 0
    }
    next
  }
  keep { print }
' accn_to_LG_map.clean.tsv HP_genome_unmasked_01.fna > HP_genome_unmasked_01.LGrenamed.fna

# 3. Sanity check: header count should match your mapping table's line count
grep -c '^>' HP_genome_unmasked_01.LGrenamed.fna
wc -l accn_to_LG_map.tsv

# 4. Confirm the actual header names look right
grep '^>' HP_genome_unmasked_01.LGrenamed.fna | head -5
grep '^>' HP_genome_unmasked_01.LGrenamed.fna | tail -5

# 5. Re-index the renamed FASTA
module load samtools
samtools faidx HP_genome_unmasked_01.LGrenamed.fna

# 6. Final check: LG01 length in the new .fai should still be 25890264
grep -P '^LG01\t' HP_genome_unmasked_01.LGrenamed.fna.fai
---

### **Phase 2: Build SnpEff Database** (~6–8 hours) — ready to re-run
**Goal**: Create custom SnpEff database from GFF annotation
**Status**: Previously failed (`FATAL ERROR: Most Exons do not have sequences!`)
— root cause was the reference mismatch, now resolved (Phase 0.5). Two changes
needed before re-running:

1. **Reference FASTA**: change `02_build_snpeff_db.sh`'s `FASTA=` variable from
   `phyps2e_all.fas` to the confirmed path of `HP_genome_unmasked_01.fasta`.
2. **Missing `build` step**: the version of `02_build_snpeff_db.sh` that
   produced the original failure staged the FASTA/GTF and wrote
   `snpeff.config`, but **never actually invoked `snpEff build`** — it printed
   "Complete" without building the database. Confirm the current script
   includes:
   ```bash
   module load snpeff/5.2
   SNPEFF_JAR="${EBROOTSNPEFF}/snpEff.jar"
   cd "${OUTPUT_DIR}"   # snpeff.config's data.dir is relative — must run from here
   java -Xmx28g -jar "${SNPEFF_JAR}" build -gtf22 -v \
       -c "${OUTPUT_DIR}/snpeff.config" -dataDir "${OUTPUT_DIR}" "${DB_NAME}"
   ```
   and bump `#SBATCH --mem` well above the old `32G` — the reference and
   parsed GTF need to fit in memory simultaneously during build.

**Run**:
```bash
cd /home/paiges/scratch/Hamlets/scripts/PhyloP/my_PhyloP_scripts
chmod +x 02_build_snpeff_db.sh
sbatch 02_build_snpeff_db.sh
```

**Monitor**:
```bash
squeue -j <job_id>
tail -f snpeff_db_build_<job_id>.log
```

**Expected output**:
- `/home/paiges/scratch/Hamlets/snpeff_data/Hypoplectrus_custom/genes.gtf`
- `/home/paiges/scratch/Hamlets/snpeff_data/Hypoplectrus_custom/sequences.fa`
- `/home/paiges/scratch/Hamlets/snpeff_data/Hypoplectrus_custom/snpEffectPredictor.bin` ← **verify this exists**; its absence is what caused the Phase 3 failure last time
- `/home/paiges/scratch/Hamlets/snpeff_data/snpeff.config`

**Verify build actually succeeded (don't just trust the log's "Complete" banner):**
```bash
ls -la /home/paiges/scratch/Hamlets/snpeff_data/Hypoplectrus_custom/snpEffectPredictor.bin
```

---

### **Phase 2.5: Conservation Prep** (~72–96 hours, runs in parallel)
**Goal**: Generate phyloP/GERP conservation scores + ancestral allele BED
**Status**: Requires external resources (467-fish HAL, Cactus, HAL tools)
**Scripts**: Located in `/home/paiges/scratch/Hamlets/scripts/PhyloP/my_PhyloP_scripts/conservation/`

**See**: [CONSERVATION_GUIDE.md](./CONSERVATION_GUIDE.md) for detailed instructions

✅ **Reference now settled** (Phase 0.5): the Cactus seqfile (Step 1 of the
conservation guide) must use `HP_genome_unmasked_01.fasta` as the
hamlet-side genome for alignment — **not** `phyps2e_all.fas`, which the
original conservation guide referenced. This has been updated in
CONSERVATION_GUIDE.md. Using the wrong FASTA here would compute the
ancestral-allele BED and conservation scores against coordinates that don't
match your Phase 3/4 annotated VCF, silently breaking Phase 4's polarization.

**Order of steps**: see CONSERVATION_GUIDE.md.

**Critical**: Phase 2.5 **must complete before Phase 4** can start, and must
use the same reference coordinate system as Phase 2/3.

---

### **Phase 3: SnpEff Annotation** (~3–4 hours, depends on Phase 2)
**Goal**: Add functional impact (ANN field) to VCF
**Status**: Blocked on Phase 2
**Script**: `03_annotate_snpeff.sh`

**Prerequisites**:
- ✓ Phase 0.5 resolved
- ✓ Phase 2 complete, **including verified `snpEffectPredictor.bin`**
- ✓ Verify the SnpEff module and jar are available:
  ```bash
  module spider snpeff
  module load snpeff
  echo "$EBROOTSNPEFF"
  ls -lh "$EBROOTSNPEFF/snpEff.jar"
  java -version
  ```
- Note: this script writes intermediate files to `$SLURM_TMPDIR` (fixed from
  an earlier version that used node-local `/tmp`, which vanished on job
  failure and hid the real error).

**Run** (after Phase 2 log shows the build actually produced
`snpEffectPredictor.bin`):
```bash
sbatch 03_annotate_snpeff.sh
```

**Expected output**:
- `/home/paiges/scratch/Hamlets/phyps2e_all.snpeff.vcf.gz` (Tier-C VCF)
- `/home/paiges/scratch/Hamlets/phyps2e_all.snpeff.vcf.gz.tbi`

**QC**:
```bash
# Check annotation rate
zcat /home/paiges/scratch/Hamlets/phyps2e_all.snpeff.vcf.gz | \
    grep -v '^#' | head -5 | grep 'ANN='
```

---

### **Phase 4: Polarize Ancestral Alleles** (~1–2 hours, depends on Phase 2.5 + Phase 3)
**Goal**: Add AA field (ancestral vs. derived alleles)
**Status**: Ready to submit (after Phase 3 + Phase 2.5 complete, same reference)
**Script**: `04_polarize_ancestral.sh`

**Prerequisites**:
- ✓ Phase 3 complete (SnpEff annotation)
- ✓ Phase 2.5 complete (ancestral BED file), **using the same reference
  coordinate system as Phase 3**
- Verify ancestral file exists:
  ```bash
  ls -lh /home/paiges/scratch/Hamlets/ancestral_alleles.bed.gz
  ```

**Run**:
```bash
sbatch 04_polarize_ancestral.sh
```

**Expected output**:
- `/home/paiges/scratch/Hamlets/phyps2e_all.snpeff.ancestral.vcf.gz`
- `/home/paiges/scratch/Hamlets/phyps2e_all.snpeff.ancestral.vcf.gz.tbi`

---

### **Phase 5: Annotate phyloP** (~2–4 hours, depends on Phase 2.5 + Phase 4)
**Goal**: Add phyloP conservation scores (per-chromosome, 2-stage)
**Status**: Ready to submit (after Phase 4 + Phase 2.5 complete)
**Script**: `05_annotate_phylop.sh`

**Prerequisites**:
- ✓ Phase 4 complete (ancestral polarization)
- ✓ Phase 2.5 complete (phyloP bigWig)
- Verify phyloP file exists:
  ```bash
  ls -lh /home/paiges/scratch/Hamlets/phyloP_mRanTar1.bw
  ```

**Run**:
```bash
sbatch 05_annotate_phylop.sh
```

**Note**: This script uses `bigWigAverageOverBed` (UCSC tools); may be slow on large VCFs. Consider running with extended walltime if needed.

For Phase 3, the cluster `snpeff` module is used via `java -jar "$EBROOTSNPEFF/snpEff.jar"`; no container image is needed.

**Expected output**:
- `/home/paiges/scratch/Hamlets/phyps2e_all.snpeff.ancestral.phylop.vcf.gz` (Tier-D VCF)
- `/home/paiges/scratch/Hamlets/phyps2e_all.snpeff.ancestral.phylop.vcf.gz.tbi`

**QC**:
```bash
# Check phyloP field present
zcat /home/paiges/scratch/Hamlets/phyps2e_all.snpeff.ancestral.phylop.vcf.gz | \
    grep -v '^#' | head -5 | cut -f8
```

---

### **Phase 6: Calculate Genetic Load** (~1–2 hours, depends on Phase 5)
**Goal**: Compute per-species load metrics stratified by impact + conservation
**Status**: Ready to submit (after Phase 5 complete)
**Script**: `06_calculate_load.sh`

**Prerequisites**:
- ✓ Phase 5 complete (Tier-D VCF with ANN, AA, PHYLOP fields)
- ✓ R with tidyverse + vcfR packages installed

**Run**:
```bash
sbatch 06_calculate_load.sh
```

**Expected outputs** (in `/home/paiges/scratch/Hamlets/genetic_load/`):
- `genetic_load_per_population.csv` — species-level summary
- `genetic_load_per_sample.csv` — individual load metrics
- `genetic_load_per_sample_stratum.csv` — per-sample, per-stratum breakdown
- `variant_strata_counts.csv` — variant class distributions
- `load_summary.txt` — text summary

**QC**:
```bash
head /home/paiges/scratch/Hamlets/genetic_load/genetic_load_per_population.csv
```

---

### **Phase 7: Rxy Analysis** (~2–4 hours, depends on Phase 5, OPTIONAL)
**Goal**: Compute Rxy (conservation-weighted impact metric) per stratum
**Status**: Optional; can skip if time-constrained
**Scripts**: `07_rxy_analysis.sh`, `07_rxy_normalize.sh`
**Note**: Not yet written; implement if needed

**Run** (after Phase 6):
```bash
sbatch 07_rxy_analysis.sh
```

---

### **Phase 8: Summary & Comparison** (~2–4 hours, depends on Phase 6 + existing analyses)
**Goal**: Merge load + Rxy + pi/Tajima's D/Ho/He/ROH into cross-species table
**Status**: Not yet written; will implement after Phase 6 outputs available
**Script**: `08_summary_comparison.R`

**Run** (after Phase 6):
```bash
Rscript 08_summary_comparison.R
```

**Expected outputs**:
- `hamlet_genetic_health_summary.csv` — one row per species, all metrics
- Figures (boxplots, violin plots, heatmaps)

---

**Critical path (longest chain)**:
- Phase 1 → Phase 0.5 ✅ → Phase 2 → Phase 3 → Phase 4 → Phase 5 → Phase 6 → Phase 8
- **Sequential compute**: ~20 hours
- **Wall time**: ~4–5 days from here (Phase 2.5 runs in parallel with Phases 2–3)

---

## Container & Module Requirements

| Phase | Container/Module | Status |
|-------|------------------|--------|
| 1 | `samtools` | ✓ Available on Narval |
| 2 | `snpeff` module (`module load snpeff/5.2`) | ✓ Available on Narval |
| 3 | `snpeff` module | Same as Phase 2 |
| 4 | `bcftools` | ✓ Available on Narval |
| 5 | `ucsc-tools`, `bcftools` | Check availability |
| 6 | `R` + `tidyverse`, `vcfR` | Install if needed: `install.packages("vcfR")` |
| 7 | `Python` | For Rxy calculation |
| 8 | `R` + `tidyverse` | Same as Phase 6 |

**Verify**:
```bash
module load snpeff/5.2 && echo "$EBROOTSNPEFF" && ls "$EBROOTSNPEFF/snpEff.jar"
command -v bigWigAverageOverBed
module avail bcftools
module avail r
```

---

## Troubleshooting

### Phase 2 fails: "FATAL ERROR: Most Exons do not have sequences!"
- **Cause**: GFF chromosome names and FASTA sequence names don't match. This
  happened when `phyps2e_all.fas` (per-sample contig names) was used instead
  of `HP_genome_unmasked_01.fasta` (the actual GATK calling reference,
  `LG01`-style names matching the GFF) — see the resolved-issue note above.
- **Fix**: Confirm `02_build_snpeff_db.sh`'s `FASTA=` variable points to
  `HP_genome_unmasked_01.fasta`. If this error recurs with that reference in
  place, re-run the Phase 0.5 verification checks (sequence names, LG01 length)
  to rule out a mismatched copy of the file.

### Phase 2 fails silently / Phase 3 can't find `snpEffectPredictor.bin`
- **Cause**: An earlier version of `02_build_snpeff_db.sh` staged the FASTA/GTF
  and wrote `snpeff.config` but never called `snpEff build` — it declared
  success without building the actual database
- **Fix**: Confirm the current version of `02_build_snpeff_db.sh` includes the
  `snpEff build` invocation, and confirm `snpEffectPredictor.bin` exists after
  it runs (see Phase 2 verification step above)

### Phase 3 fails: exit 255, empty `.err`, dies in ~3 seconds
- **Cause**: Intermediate files were being written to node-local `/tmp`, which
  is not guaranteed available/writable and disappears with the node on failure,
  hiding the real error
- **Fix**: Confirmed fixed — script now uses `$SLURM_TMPDIR` and writes its
  error-capture file to persistent scratch instead of `/tmp`

### Phase 5 fails: "bigWigAverageOverBed not found"
- **Cause**: UCSC tools container not available
- **Fix**: Load bedtools as fallback or build container

### Phase 6 R errors
- **Cause**: Missing packages
- **Fix**: Install in R console:
  ```r
  install.packages("vcfR")
  ```

---

## Next Steps After Completion

1. **Review Phase 8 outputs**: Cross-species comparison tables + figures
2. **Compare with existing metrics**: Align with pi, Tajima's D, Ho/He, ROH analyses
3. **Publication-ready plots**: Create summary figures for paper
4. **Supplementary data**: Archive Tier-D VCF + load tables

---

## Questions?

Refer back to `/home/paiges/scratch/Hamlets/scripts/PhyloP/my_PhyloP_scripts/planA.md` for the full technical specifications.
