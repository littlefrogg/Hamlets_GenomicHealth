#!/usr/bin/env python3
"""Stream per-sample QC metrics from a VCF and join Phase 6 derived counts."""

import csv
import gzip
import sys
from collections import Counter


def open_text(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, "r")


def read_populations(path):
    populations = {}
    with open(path) as handle:
        for line_number, raw in enumerate(handle, 1):
            line = raw.strip().lstrip("#").strip()
            if not line:
                continue
            fields = line.split()
            if fields[0].lower() == "sample":
                continue
            if len(fields) < 5:
                raise SystemExit(
                    f"ERROR: Expected at least 5 population fields at {path}:{line_number}"
                )
            sample = fields[0]
            if sample in populations:
                raise SystemExit(f"ERROR: Duplicate population sample: {sample}")
            populations[sample] = {
                "species_name": fields[2],
            }
    if not populations:
        raise SystemExit(f"ERROR: No population rows found in {path}")
    return populations


def read_derived_counts(path):
    derived_counts = {}
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle)
        required = {"sample", "total_derived_alleles"}
        if not required.issubset(reader.fieldnames or []):
            raise SystemExit(
                f"ERROR: {path} must contain columns: sample, total_derived_alleles"
            )
        for row in reader:
            sample = row["sample"]
            if sample in derived_counts:
                raise SystemExit(f"ERROR: Duplicate load row for sample: {sample}")
            try:
                count = int(row["total_derived_alleles"])
            except (TypeError, ValueError):
                raise SystemExit(
                    f"ERROR: Invalid total_derived_alleles for sample {sample!r}"
                )
            if count < 0:
                raise SystemExit(
                    f"ERROR: Negative total_derived_alleles for sample {sample!r}"
                )
            derived_counts[sample] = count
    return derived_counts


def main():
    if len(sys.argv) != 5:
        raise SystemExit(
            "usage: checking_samples.py VCF POPULATIONS LOAD_CSV OUTPUT_CSV"
        )
    vcf_path, populations_path, load_path, output_path = sys.argv[1:]
    populations = read_populations(populations_path)
    derived_counts = read_derived_counts(load_path)

    sample_names = []
    sample_metrics = {}
    total_sites = 0

    with open_text(vcf_path) as handle:
        for line_number, line in enumerate(handle, 1):
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                columns = line.rstrip("\n").split("\t")
                sample_names = columns[9:]
                if not sample_names:
                    raise SystemExit("ERROR: VCF header contains no samples")
                missing_populations = [s for s in sample_names if s not in populations]
                missing_load = [s for s in sample_names if s not in derived_counts]
                if missing_populations:
                    raise SystemExit(
                        "ERROR: VCF samples missing from population table: "
                        + ", ".join(missing_populations[:10])
                    )
                if missing_load:
                    raise SystemExit(
                        "ERROR: VCF samples missing from load table: "
                        + ", ".join(missing_load[:10])
                    )
                sample_metrics = {
                    sample: {
                        "depth_sum": 0,
                        "depth_count": 0,
                        "missing_calls": 0,
                        "called_genotypes": 0,
                        "heterozygous_genotypes": 0,
                    }
                    for sample in sample_names
                }
                continue
            if line.startswith("#"):
                continue
            if not sample_names:
                raise SystemExit("ERROR: VCF data encountered before #CHROM header")

            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9 + len(sample_names):
                raise SystemExit(
                    f"ERROR: VCF column count mismatch at line {line_number}"
                )
            total_sites += 1
            format_keys = fields[8].split(":")
            gt_index = format_keys.index("GT") if "GT" in format_keys else None
            dp_index = format_keys.index("DP") if "DP" in format_keys else None

            for sample, sample_field in zip(sample_names, fields[9:]):
                values = sample_field.split(":")
                metrics = sample_metrics[sample]
                if dp_index is not None and dp_index < len(values):
                    try:
                        depth = int(values[dp_index])
                    except ValueError:
                        depth = None
                    if depth is not None and depth >= 0:
                        metrics["depth_sum"] += depth
                        metrics["depth_count"] += 1

                gt = values[gt_index] if gt_index is not None and gt_index < len(values) else "."
                alleles = gt.replace("|", "/").split("/")
                if not alleles or any(not allele.isdigit() for allele in alleles):
                    metrics["missing_calls"] += 1
                    continue
                metrics["called_genotypes"] += 1
                if len(set(alleles)) > 1:
                    metrics["heterozygous_genotypes"] += 1

    if not sample_names:
        raise SystemExit("ERROR: VCF header did not contain samples")
    if total_sites == 0:
        raise SystemExit("ERROR: VCF contains no variant/site records")

    with open(output_path, "w", newline="") as handle:
        columns = (
            "sample",
            "species_name",
            "mean_depth",
            "missingness_pct",
            "heterozygosity_pct",
            "total_derived_alleles",
        )
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        for sample in sample_names:
            metrics = sample_metrics[sample]
            writer.writerow(
                {
                    "sample": sample,
                    "species_name": populations[sample]["species_name"],
                    "mean_depth": (
                        metrics["depth_sum"] / metrics["depth_count"]
                        if metrics["depth_count"]
                        else ""
                    ),
                    "missingness_pct": 100 * metrics["missing_calls"] / total_sites,
                    "heterozygosity_pct": (
                        100 * metrics["heterozygous_genotypes"]
                        / metrics["called_genotypes"]
                        if metrics["called_genotypes"]
                        else ""
                    ),
                    "total_derived_alleles": derived_counts[sample],
                }
            )

    sample_sizes = Counter(populations[sample]["species_name"] for sample in sample_names)
    print(
        f"Processed {total_sites} VCF records across {len(sample_names)} samples "
        f"and {len(sample_sizes)} species; wrote {output_path}"
    )


if __name__ == "__main__":
    main()
