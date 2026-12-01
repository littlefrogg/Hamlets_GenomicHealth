#!/usr/bin/env python3
"""Stream a SnpEff/GERP VCF into genetic-load summary tables."""

import csv
import gzip
import os
import sys
from collections import defaultdict

IMPACT_ORDER = {"HIGH": 0, "MODERATE": 1, "LOW": 2, "MODIFIER": 3}
STRATA = ("HIGH", "MODERATE_CONSERVED", "MODERATE_OTHER", "LOW", "MODIFIER", "UNANNOTATED")


def open_text(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, "r")


def parse_populations(path):
    rows = []
    with open(path, newline="") as handle:
        for raw in handle:
            if not raw.strip() or raw.startswith("#"):
                continue
            fields = raw.rstrip("\n").split("\t")
            if len(fields) < 5:
                fields = raw.split()
            if len(fields) < 5 or fields[0].lower() == "sample":
                continue
            rows.append({"sample": fields[0], "species_code": fields[1],
                         "species_name": fields[2], "location_code": fields[3],
                         "location_name": " ".join(fields[4:])})
    return rows


def parse_info(info):
    values = {}
    for item in info.split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            values[key] = value
    return values


def impact_for_alt(ann, alt_index):
    best = None
    for record in ann.split(",") if ann and ann != "." else ():
        fields = record.split("|")
        if len(fields) < 3:
            continue
        try:
            allele_index = alt_index.index(fields[0])
        except ValueError:
            continue
        impact = fields[2].upper()
        if impact not in IMPACT_ORDER:
            continue
        candidate = (IMPACT_ORDER[impact], impact)
        if best is None or candidate[0] < best[0]:
            best = candidate
    return best[1] if best else "UNANNOTATED"


def genotype_alleles(value):
    gt = value.split(":", 1)[0]
    if gt in (".", "./.", ".|.") or "." in gt:
        return []
    alleles = []
    for token in gt.replace("|", "/").split("/"):
        if token.isdigit():
            alleles.append(int(token))
    return alleles


def write_csv(path, header, rows):
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=header)
        writer.writeheader()
        writer.writerows(rows)


def main():
    if len(sys.argv) != 6:
        raise SystemExit("usage: calculate_load.py VCF POP_FILE OUTPUT_DIR GERP_THRESHOLD RARE_DAF")
    vcf_path, pop_path, output_dir, threshold_text, rare_text = sys.argv[1:]
    threshold = float(threshold_text)
    rare_daf = float(rare_text)
    os.makedirs(output_dir, exist_ok=True)
    populations = parse_populations(pop_path)
    pop_by_sample = {row["sample"]: row for row in populations}
    if not populations:
        raise SystemExit("ERROR: no population rows found")
    if len(pop_by_sample) != len(populations):
        raise SystemExit("ERROR: duplicate sample names in population table")

    sample_names = []
    sample_meta = []
    sample_indices = []
    sample_counts = defaultdict(lambda: {"het_count": 0, "hom_count": 0, "rare_het_count": 0, "rare_hom_count": 0, "total_derived_alleles": 0})
    sample_strata = defaultdict(lambda: defaultdict(lambda: {"het_count": 0, "hom_count": 0, "rare_het_count": 0, "rare_hom_count": 0, "derived_alleles": 0}))
    species_counts = defaultdict(lambda: defaultdict(int))
    variant_counts = defaultdict(int)
    total_variants = 0
    annotated_variants = 0
    gerp_variants = 0
    aa_variants = 0
    missing_samples = []

    with open_text(vcf_path) as handle:
        for line in handle:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                fields = line.rstrip("\n").split("\t")
                sample_names = fields[9:]
                for index, sample in enumerate(sample_names):
                    if sample not in pop_by_sample:
                        missing_samples.append(sample)
                    else:
                        sample_indices.append(index)
                        sample_meta.append(pop_by_sample[sample])
                        sample_counts[sample]  # initialize
                if missing_samples:
                    raise SystemExit("ERROR: VCF samples missing from population table: " + ", ".join(missing_samples[:10]))
                if len(sample_indices) != len(sample_names):
                    raise SystemExit("ERROR: population table does not cover all VCF samples")
                continue
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 10:
                continue
            total_variants += 1
            ref, alts = fields[3], fields[4].split(",")
            info = parse_info(fields[7])
            ann = info.get("ANN", "")
            aa = info.get("AA", "").upper().split(",")[0]
            try:
                gerp = float(info["GERP_RS"])
                gerp_variants += 1
            except (KeyError, ValueError):
                gerp = None
            if aa and aa != ".":
                aa_variants += 1
            impacts = [impact_for_alt(ann, [alt]) for alt in alts]
            if any(impact != "UNANNOTATED" for impact in impacts):
                annotated_variants += 1

            allele_counts = [0] * (len(alts) + 1)
            genotypes = []
            for sample_field in fields[9:]:
                alleles = genotype_alleles(sample_field)
                genotypes.append(alleles)
                for allele in alleles:
                    if allele < len(allele_counts):
                        allele_counts[allele] += 1
            total_called = sum(allele_counts)
            alt_freqs = [(count / total_called if total_called else 0.0) for count in allele_counts[1:]]

            derived = set()
            if aa and aa != "." and len(aa) == 1:
                # Allele 0 is REF; include it when the ancestral base is ALT.
                if ref.upper() != aa:
                    derived.add(0)
                for index, alt in enumerate(alts, 1):
                    if alt.upper() != aa:
                        derived.add(index)
            allele_freqs = [allele_counts[0] / total_called if total_called else 0.0] + alt_freqs
            rare_by_allele = {index: (allele_freqs[index] <= rare_daf) for index in derived}

            site_seen = set()
            for sample, meta, alleles in zip(sample_names, sample_meta, genotypes):
                derived_alleles = [allele for allele in alleles if allele in derived]
                if not derived_alleles:
                    continue
                # SnpEff ANN describes ALT alleles. A derived REF allele has
                # no direct ANN consequence in this VCF, so keep it explicit
                # as UNANNOTATED rather than accidentally indexing impacts[-1].
                impact_names = [impacts[allele - 1] if allele > 0 else "UNANNOTATED"
                                for allele in derived_alleles]
                impact = min(impact_names, key=lambda value: IMPACT_ORDER.get(value, 99))
                if impact == "MODERATE":
                    stratum = "MODERATE_CONSERVED" if gerp is not None and gerp >= threshold else "MODERATE_OTHER"
                elif impact in STRATA:
                    stratum = impact
                else:
                    stratum = "UNANNOTATED"
                is_het = len(set(alleles)) > 1
                is_hom = len(alleles) >= 2 and len(set(alleles)) == 1
                is_rare = all(rare_by_allele.get(allele, False) for allele in derived_alleles)
                record = sample_strata[sample][stratum]
                record["het_count"] += int(is_het)
                record["hom_count"] += int(is_hom)
                record["rare_het_count"] += int(is_het and is_rare)
                record["rare_hom_count"] += int(is_hom and is_rare)
                record["derived_alleles"] += len(derived_alleles)
                sample_counts[sample]["total_derived_alleles"] += len(derived_alleles)
                if is_rare:
                    sample_counts[sample]["rare_het_count"] += int(is_het)
                    sample_counts[sample]["rare_hom_count"] += int(is_hom)
                site_seen.add(stratum)
            for stratum in site_seen:
                variant_counts[stratum] += 1

    if not sample_names:
        raise SystemExit("ERROR: VCF header did not contain samples")

    sample_rows = []
    stratum_rows = []
    for sample, meta in zip(sample_names, sample_meta):
        totals = sample_counts[sample]
        sample_rows.append({"sample": sample, "species_name": meta["species_name"], **totals})
        for stratum in STRATA:
            values = sample_strata[sample][stratum]
            stratum_rows.append({"sample": sample, "species_name": meta["species_name"], "stratum": stratum, **values})

    species_rows = []
    for species in sorted({meta["species_name"] for meta in sample_meta}):
        members = [row for row in sample_rows if row["species_name"] == species]
        row = {"species_name": species, "n_samples": len(members)}
        for key in ("total_derived_alleles", "rare_het_count", "rare_hom_count"):
            row[key] = sum(int(member[key]) for member in members)
        for stratum in STRATA:
            subset = [r for r in stratum_rows if r["species_name"] == species and r["stratum"] == stratum]
            row[f"{stratum.lower()}_het_count"] = sum(r["het_count"] for r in subset)
            row[f"{stratum.lower()}_hom_count"] = sum(r["hom_count"] for r in subset)
        species_rows.append(row)

    variant_rows = [{"stratum": stratum, "variant_sites_with_derived_calls": variant_counts[stratum]} for stratum in STRATA]
    write_csv(output_dir + "/genetic_load_per_sample.csv", list(sample_rows[0]), sample_rows)
    write_csv(output_dir + "/genetic_load_per_sample_stratum.csv", list(stratum_rows[0]), stratum_rows)
    write_csv(output_dir + "/genetic_load_per_population.csv", list(species_rows[0]), species_rows)
    write_csv(output_dir + "/variant_strata_counts.csv", ["stratum", "variant_sites_with_derived_calls"], variant_rows)
    with open(output_dir + "/load_summary.txt", "w") as handle:
        handle.write("=== Genetic Load Summary ===\n")
        handle.write(f"VCF: {vcf_path}\nVariants processed: {total_variants}\n")
        handle.write(f"Variants with ANN impact: {annotated_variants}\n")
        handle.write(f"Variants with GERP_RS: {gerp_variants}\nVariants with AA: {aa_variants}\n")
        handle.write(f"Samples: {len(sample_names)}\nSpecies: {len(species_rows)}\n")
        handle.write(f"GERP_RS threshold: {threshold}\nRare DAF cutoff: {rare_daf}\n")
    print(f"Processed {total_variants} variants; wrote {len(sample_rows)} sample rows and {len(species_rows)} species rows")


if __name__ == "__main__":
    main()
