---
title: "EXECUTION_GUIDE.md"
output: html_document
last updated: "2026-11-30"
---
# **Genetic Load — Execution Guide**
scripts in LOAD_scripts folder

# Starting Inputs

**phyps2e_all.vcf.gz**
- Includes samples from all 20 Hypoplectrus species
- 2 TB
- 24 Chromosomes + mitochondrial (LG01, LG02…) + 4397 Contigs

**HP_genome_unmasked_01.fasta** 
- GCA_900610375.1 from NCBI
- Reference genome for Hypoplectrus puella 
- Made version Hpue_genome_unmasked_01.fna to match vcf contig/chromosome names

**HP.annotation.named.gff**
- Annotation for Hypoplectrus puella 
- built by Marc Höppner against the above puella reference genome (GCA_900610375.1)
- Matches vcf contig/chromosome names

**467-bony-fish.hal**
- Reference-free whole-genome alignment via Cactus v2.1.1
- 464 teleost species + 3 outgroup (coelacanth, bichir, spotted gar)
- Source: CNSA (Chinese National Sequence Archive)
- ~500 GB
- Same Hypoplectrus puella (GCA_900610375.1) already aligned inside this!! (but UXGA style accession names)

**accn_to_LG_map.tsv**
- Map UXGA style names from 467-bony-fish.hal to LG/Contig names in phyps2e_all.vcf.gz

**pruned_10species_tree.nwk**
- TimeTree.org newick file with branch lengths in Myr
- Hypoplectrus_puella, Serranus_cabrilla (sister taxon, Serranidae), Plectropomus_leopardus, Cephalopholis_sonnerati, Chromileptes_altivelis, Epinephelus_akaara, Epinephelus_lanceolatus, Epinephelus_coioides, Epinephelus_fuscoguttatus (Epinephelidae relatives), Lethrinus_olivaceus (more distant outgroup)

**populations_template.tsv**
- Maps sample names to species and locations
- ex: 62263pueala pue	puella	ala	Alacranes Reef

# **Analysis Pipeline**

### **1. Samtools Indexing**
**INPUT**: phyps2e_all.vcf

**OUTPUT**: phyps2e_all.fas.fai

```bash
module load samtools
samtools faidx path/to/phyps2e_all.vcf
```

### **2. Find Parent Node** for *Hypoplectrus puella* and *Serranus cabrilla*
**INPUT**: 467-bony-fish.hal 

**OUTPUT**: "Fish10K_Anc_138"

```bash
module load StdEnv/2023 gcc/12.3 intel/2025.2.0 xml-libxml/2.0208 hdf5/1.14.6 flexiblas/3.4.5 blis/2.0
source path/to/cactus/cactus_env/bin/activate

HAL_467 = path/to/467-bony-fish.hal

halStats --tree "${HAL_467}" | tr ',' '\n' | grep -B2 -A2 "Hypoplectrus_puella"

# Full genome list and tree string — confirm Hypoplectrus_puella's
# immediate ancestor and sibling (Serranus_cabrilla), and note the ancestor
# node name: (Hypoplectrus_puella:1,Serranus_cabrilla:1)Fish10K_Anc_138)
```

### **3. Export MAF**
**INPUT**: 467-bony-fish.hal

**OUTPUT**: hamlet_conservation.maf

**script**: `01_fish_hal2maf_export.sh`

- Export a Multiple Alignment Format (MAF) with Hypoplectrus puella and some relatives from the 467-bony-fish.hal to lower compute cost
- same 9 relative species in pruned_10species_tree.nwk
- runs without ‘--noDupes’ flag so paralogous regions can both produce reference rows so one isn’t chosen arbitrarily 
- reports fraction of blocks affected (12.28% skipped for paralogy) 


### **4. Convert MAF to MFA**
**INPUT**: hamlet_conservation.maf

**OUTPUT**: scaffold MFAs (ex. UXGA01000001.1_GERP_formatted.mfa)

**script**: `02_fish_maf_to_scaffold_mfa.sh` and `maf_to_mfa.py`
- Converts hamlet_conservation.maf to a MFA file that gerpcol can use
- Indexes output by HP_genome_unmasked_01.fasta reference genome coordinates (UXGA scaffold names)
- Based on Protocol for genetic load analysis in caribou using a modified genomic evolutionary rate profiling (Taylor et al. 2025) 
- Drops alignment columns where focal species has a gap (an insertion in another species with no corresponding hamlet position)
- Focal species (Hypoplectrus_puella) is excluded from MFA alignment to avoid bias

### **5. Run GERP++**
**INPUT**: phyps2e_all.snpeff.vcf.gz, pruned_10species_tree.nwk, scaffold MFAs

**OUTPUT**: RS scores tables for each scaffold (ex. UXGA01000001.1.rs_scores.tsv)
- Processed 5147 scaffolds 
- Skipped 494 (only 1 or 2 taxa aligned)
- scored scaffolds cover 601136787 of 612290098 bp (98.2%)

**script**: `03_fish_run_gerpcol.sh`
- uses modified gerpcol function from Protocol for genetic load analysis in caribou using a modified genomic evolutionary rate profiling (Taylor et al. 2025)
- Prints genomic position and specified outgroup alleles per score directly in output table so you can keep track of which site each RS score belongs to
- Using (Liu et al. 2016; Helmkampf et al. 2025) mutation rate of 3.7 × 10-8 /generation in stickleback; GERP needs /year rate, so assuming generation time 2.2 years = 1.85 × 10-8 


### **6. GERP to BED**
**INPUT**: RS scores tables for each scaffold (ex. UXGA01000001.1.rs_scores.tsv), accn_to_LG_map.tsv

**OUTPUT**: conservation_fish.bed.gz

**script**: `04_fish_gerp_to_bed.sh`
- Convert per-scaffold gerpcol outputs into one BED with LG names
- Drops rows where RS_score is 1 (Taylor et al. 2025) identify as missing-data placeholder
- Double check that positions ascend within scaffold and mapped chromosomes are not split between blocks

### **7. SnpEff database**
**INPUT**: HP_genome_unmasked_01.fasta

**OUTPUT**: genes.gtf, sequences.fa, snpEffectPredictor.bin, snpeff.config

**script**: `02_build_snpeff_database.sh`
- Adapted from Eric Wootton's code 
- Create custom database from HP.annotation.named.gff

### **8. SnpEff Annotation**
**INPUT**: phyps2e_all.vcf, genes.gtf, sequences.fa, snpEffectPredictor.bin, snpeff.config


**OUTPUT**: phyps2e_all.snpeff.vcf.gz

**script**: `03_annotate_snpeff.sh`
- Add functional impact (ANN field) to VCF with HIGH/LOW/SYNONYMOUS impact classes


### **9. Extract Ancestral Alleles**
**INPUT**: phyps2e_all.snpeff.vcf.gz, 467-bony-fish.hal, accn_to_LG_map.tsv

**OUTPUT**: ancestral_alleles_fish.bed.gz

**script**: `Fish_ancestral_via_halliftover.sh`
- get reconstructed ancestral alleles for variant positions in the Hypoplectrus puella genome using cactus
- Restricted to variant positions in phyps2e_all.snpeff.vcf instead of whole genome - faster and invariant positions not needed for below Polarize Ancestral Alleles step 
- (hal uses UXGA names, vcf uses LG names) accn_to_LG_map.tsv translates


### **10. Annotate Ancestral Alleles**
**INPUT**: phyps2e_all.snpeff.vcf.gz, ancestral_alleles_fish.bed.gz

**OUTPUT**: phyps2e_all.snpeff.ancestral.vcf.gz

**script**: `04_polarize_ancestral.sh`
- Add ancestral vs derived (AA field) to VCF
- uses bcftools annotate to extract AA field from ancestral_alleles_fish.bed.gz


### **11. Annotate GERP scores**
**INPUT**: phyps2e_all.snpeff.ancestral.vcf.gz, conservation_fish.bed.gz

**OUTPUT**: phyps2e_all.snpeff.ancestral.gerp.vcf.gz

**script**: `05_annotate_gerp.sh`
- Add rejected-substitution scores to VCF
- uses bcftools annotate to extract GERP_RS scores from conservation_fish.bed.gz 

### **12. Summarize Genetic Load**
**INPUT**: phyps2e_all.snpeff.ancestral.gerp.vcf.gz, populations_template.tsv 

**OUTPUT**: 
- genetic_load_per_population.csv - species-level totals 
  - (ex. puella moderate_conserved_het_count = 847685)
- genetic_load_per_sample.csv - individual-level totals
  - (ex. 13310puequi rare_hom_count = 6832)
- genetic_load_per_sample_stratum.csv - per-sample, per-stratum breakdown
  - (ex. 13310puequi HIGH rare_hom_count = 30)
- variant_strata_counts.csv - variant class distributions
  - (total number of variant sites in HIGH stratum = 36179)
- load_summary.txt - text summary of methods 


**script**: `06_calculate_load.sh` and `calculate_load.py`
- Python helper script handles streaming the VCF without loading it into memory

- For each variant, extract ANN, AA, GERP_RS, genotypes
- Stratify by: SnpEff impact classes + GERP_RS threshold
- GERP_RS threshold set to 2
- Strata: High, Moderate_Conserved, Moderate_Other, Low, Modifier, Unannotated
- Count derived het/hom per sample/stratum/population
