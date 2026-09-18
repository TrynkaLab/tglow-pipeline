#!/usr/bin/env python

"""QC Tab 4 helper: pick the N most cell-dense fields to render before/after decon
comparisons for.

Reads object_features (same per-plate directory layout calculate_scaling_factors.py
and the QC report already read, via tglow.qc.io.load_measurements - one row per
segmented cell) and counts cells per (plate, well, field), then writes N rows to a
TSV. Decon's effect is hard to judge on a sparse or empty field, which is what a
content-blind sample of wells regularly lands on, so density is the selection
criterion here.

Two constraints on top of a plain top-N, both deterministic (no RNG, so -resume
stays stable):
  - one field per well - the densest one. N samples spread over N wells say more
    about the run than N fields of the same unusually dense well.
  - round-robin across plates - every plate contributes its densest well before
    any plate contributes its second, so the samples span the run rather than
    clustering on whichever plate happened to be densest overall.

Under registration the plate column holds the *reference* plate (finalize stages
with --plate <ref> --plate_merge <qry>, see processes/finalize.nf), which is exactly
the plate qc_decon_samples needs to stage from - see subworkflows/qc_report.nf for
how the query plates are joined back on.

Consumed by gamma/processes/qc.nf's qc_decon_samples, which renders each selected
(plate, well, field) as a side-by-side before/after PNG per channel (see
make_decon_before_after.py) for Tab 4's clickable example viewers.
"""

import argparse
import logging

import pandas as pd

from tglow.qc.io import load_measurements

logging.basicConfig(format='%(asctime)s %(message)s')
log = logging.getLogger(__name__)
log.setLevel(logging.DEBUG)

# row/col aren't used downstream (qc_decon_samples stages by plate/well/field), but
# are carried for parity with debris_samples.tsv and to make the published TSV
# readable on its own.
KEY_COLUMNS = ["plate", "row", "col", "well", "field"]
OUTPUT_COLUMNS = KEY_COLUMNS + ["n_cells"]


def select_decon_samples(object_features, n):
    """The n most cell-dense fields, one per well, round-robin across plates.

    Ties are broken on plate/well/field so the result doesn't depend on parquet
    read order or on pandas' sort stability.
    """
    if object_features.empty:
        return pd.DataFrame(columns=OUTPUT_COLUMNS)

    counts = (
        object_features
        .groupby(KEY_COLUMNS, dropna=False)
        .size()
        .reset_index(name="n_cells")
        .sort_values(["n_cells", "plate", "well", "field"], ascending=[False, True, True, True])
    )

    # keep=first on an already density-sorted frame = the densest field of each well
    per_well = counts.drop_duplicates(subset=["plate", "well"], keep="first")

    # cumcount over the density-sorted rows is each well's density rank within its
    # plate, so sorting on it first interleaves the plates
    per_well = per_well.assign(plate_rank=per_well.groupby("plate").cumcount())
    spread = per_well.sort_values(["plate_rank", "n_cells", "plate", "well"], ascending=[True, False, True, True])

    return spread.head(n)[OUTPUT_COLUMNS].reset_index(drop=True)


def main():
    parser = argparse.ArgumentParser(description="Select the N most cell-dense fields for the Tab 4 decon comparisons.")
    parser.add_argument("--input", required=True, help="Directory of per-plate subdirs holding object_features.parquet (as produced by measure_intensity + stage_as_plate)")
    parser.add_argument("--n", type=int, default=10, help="Number of fields to select")
    parser.add_argument("--output", required=True, help="Output TSV path")
    args = parser.parse_args()

    try:
        # only the keys are needed - counting rows per field doesn't touch the
        # per-cell features, which are the bulk of object_features' width
        object_features = load_measurements(args.input, "object_features", columns=KEY_COLUMNS)
    except RuntimeError as exc:
        log.warning(f"{exc} - writing an empty decon sample list")
        object_features = pd.DataFrame(columns=KEY_COLUMNS)

    samples = select_decon_samples(object_features, args.n)
    samples.to_csv(args.output, sep="\t", index=False)
    log.info(f"Wrote {len(samples)} decon samples across {samples['plate'].nunique() if len(samples) else 0} plates to {args.output}")


if __name__ == "__main__":
    main()
