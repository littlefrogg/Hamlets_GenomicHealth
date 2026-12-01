#!/usr/bin/env python3
"""
Convert a hal2maf-derived MAF into one gerpcol-ready MFA file per reference
scaffold, excluding the focal species from the alignment rows (per Taylor
et al. 2025 STAR Protocols methodology).

Output rows are indexed by REFERENCE (focal species) coordinates: columns
where the reference has a gap (an insertion in some other species, with no
corresponding reference position) are dropped entirely, since GERP scores
are defined per reference-genome site, not per raw alignment column.

Assumes hal2maf emitted blocks in reference-coordinate order, grouped by
scaffold (the normal behavior for a single --refGenome whole-genome
export) — scaffolds are buffered one at a time and flushed to disk when
the next block refers to a different scaffold, rather than holding the
whole genome in memory at once. If blocks for one scaffold are ever
non-contiguous (unexpected), this script detects and reports it rather
than silently producing a corrupted file.
"""

import argparse
import sys
from pathlib import Path


def parse_maf_blocks(maf_path):
    """Yield one block at a time as a list of 's' line tuples:
    (src, start, size, strand, src_size, text)."""
    block = []
    with open(maf_path) as fh:
        for line in fh:
            if line.startswith("a"):
                if block:
                    yield block
                block = []
            elif line.startswith("s"):
                fields = line.split()
                # s src start size strand srcSize text
                _, src, start, size, strand, src_size, text = fields
                block.append((src, int(start), int(size), strand, int(src_size), text))
        if block:
            yield block


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--maf", required=True, help="Input MAF file (from hal2maf)")
    ap.add_argument("--focal-species", required=True,
                     help="Species name to EXCLUDE from output MFA rows (e.g. Hypoplectrus_puella)")
    ap.add_argument("--out-dir", required=True, help="Directory for per-scaffold .mfa output files")
    args = ap.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    current_scaffold = None          # UXGA accession of scaffold currently buffered
    current_length = None            # total reference length for this scaffold
    buffers = {}                     # species_name -> bytearray, length == current_length, filled with b'-'
    seen_scaffolds = set()           # to detect non-contiguous blocks for the same scaffold
    n_blocks_total = 0
    n_blocks_no_focal = 0
    n_empty_scaffolds = [0]          # scaffolds with no outgroup rows at all (no file written)
    n_blocks_ambiguous_focal = 0     # blocks with >1 focal-species row (paralogy) — skipped, not guessed at

    def flush_scaffold():
        """Write out the current scaffold's buffered rows as an MFA file."""
        if current_scaffold is None:
            return
        if not buffers:
            # only focal-species rows ever appeared for this scaffold: nothing to score
            n_empty_scaffolds[0] += 1
            return
        out_path = out_dir / f"{current_scaffold}_GERP_formatted.mfa"
        with open(out_path, "wb") as out_fh:
            for species, seq in buffers.items():
                out_fh.write(f">{species}\n".encode())
                out_fh.write(bytes(seq))
                out_fh.write(b"\n")
        print(f"  Wrote {out_path} ({len(buffers)} species, {current_length} bp)", file=sys.stderr)

    for block in parse_maf_blocks(args.maf):
        n_blocks_total += 1

        # Find the focal species' row(s) in this block — it defines the
        # reference coordinate frame. The hal2maf export used to produce
        # hamlet_conservation.maf did NOT use --noDupes, so a block can
        # legitimately contain MORE THAN ONE focal-species row when a
        # paralogous region of the hamlet genome aligns to the same
        # outgroup locus. Picking one arbitrarily risks anchoring
        # coordinates to the wrong (paralogous) copy and silently
        # scrambling positions — so any block with >1 focal row is
        # skipped entirely and counted, not guessed at. If this count is
        # large, consider regenerating the MAF with --noDupes added to
        # 01_fish_hal2maf_export.sh, which eliminates this class of block
        # at the source rather than discarding data here.
        focal_rows = []
        other_rows = []
        for (src, start, size, strand, src_size, text) in block:
            # src is "Species.SequenceAccession" — split on first dot only
            # isn't safe if accessions contain dots (they do: UXGA...1),
            # so split on the species prefix we already know.
            if src.startswith(args.focal_species + "."):
                focal_rows.append((src, start, size, strand, src_size, text))
            else:
                other_rows.append((src, start, size, strand, src_size, text))

        if len(focal_rows) == 0:
            n_blocks_no_focal += 1
            continue
        if len(focal_rows) > 1:
            n_blocks_ambiguous_focal += 1
            continue

        focal_row = focal_rows[0]

        focal_src, focal_start, focal_size, focal_strand, focal_src_size, focal_text = focal_row
        scaffold_accn = focal_src.split(".", 1)[1]

        if scaffold_accn != current_scaffold:
            # New scaffold starting — flush the previous one first
            if current_scaffold is not None:
                flush_scaffold()
            if scaffold_accn in seen_scaffolds:
                print(f"WARNING: scaffold {scaffold_accn} reappeared non-contiguously — "
                      f"output for this scaffold may be incomplete/incorrect. Check hal2maf "
                      f"block ordering.", file=sys.stderr)
            seen_scaffolds.add(scaffold_accn)
            current_scaffold = scaffold_accn
            current_length = focal_src_size
            buffers = {src.split(".", 1)[0]: bytearray(b"-" * current_length)
                       for (src, _, _, _, _, _) in other_rows}
            # Note: buffers dict is rebuilt per scaffold from whichever
            # species happen to appear in the FIRST block of that scaffold.
            # A species absent from the first block but present later in
            # the same scaffold would be missed — guard below adds it
            # on demand instead.

        # Ensure every species seen anywhere in this scaffold has a buffer,
        # even if it wasn't present in the scaffold's first block
        for (src, _, _, _, _, _) in other_rows:
            species = src.split(".", 1)[0]
            if species not in buffers:
                buffers[species] = bytearray(b"-" * current_length)

        # Walk the focal row's text alongside each other row's text,
        # column by column. Only advance the reference position counter
        # on non-gap focal columns; skip columns where focal has a gap
        # (an insertion in some other species with no reference position).
        ref_pos = focal_start  # 0-based, matches MAF start convention
        for col_idx, focal_char in enumerate(focal_text):
            if focal_char == "-":
                continue  # no corresponding reference position; drop this column
            for (src, start, size, strand, src_size, text) in other_rows:
                species = src.split(".", 1)[0]
                other_char = text[col_idx] if col_idx < len(text) else "-"
                buffers[species][ref_pos] = ord(other_char)
            ref_pos += 1

    # Flush the last scaffold
    flush_scaffold()

    print(f"{n_empty_scaffolds[0]} scaffolds had no outgroup alignment rows and were not written.", file=sys.stderr)
    print(f"Done. {n_blocks_total} blocks processed, {n_blocks_no_focal} had no focal-species row "
          f"(skipped), {n_blocks_ambiguous_focal} had multiple focal-species rows / paralogy "
          f"(skipped to avoid coordinate ambiguity).", file=sys.stderr)
    if n_blocks_no_focal > 0:
        print(f"WARNING: {n_blocks_no_focal} blocks were skipped for lacking a focal-species row. "
              f"This is unexpected for a --refGenome export — investigate before trusting output.",
              file=sys.stderr)
    if n_blocks_ambiguous_focal > 0:
        pct = 100 * n_blocks_ambiguous_focal / n_blocks_total if n_blocks_total else 0
        print(f"NOTE: {n_blocks_ambiguous_focal} blocks ({pct:.2f}% of total) were skipped due to "
              f"paralogous duplicate focal-species rows (hal2maf was run without --noDupes). If this "
              f"fraction is non-trivial, consider regenerating hamlet_conservation.maf with --noDupes "
              f"added to 01_fish_hal2maf_export.sh rather than accepting this data loss.",
              file=sys.stderr)


if __name__ == "__main__":
    main()