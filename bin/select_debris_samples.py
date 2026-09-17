#!/usr/bin/env python

"""QC Tab 7 helper: pick the top-N highest-debris images per channel, for the
"untrustworthy" ("no debris"), "uncertain" and "trustworthy" ("debris") classes.

Reads image_features (same per-plate directory layout calculate_scaling_factors.py
and the QC report already read, via tglow.qc.io.load_measurements) and, for every
channel with a ch<N>__debris_percentage column, writes the N rows with the highest
debris_percentage (or, for "untrustworthy", the highest threshold_mean_ratio) in
each class to a TSV - plate/row/col/well/field identify the image,
channel/sample_class/debris_percentage say why it was picked.

All three classes mirror tab_debris.py's module docstring (see there for the full
three-way split): "untrustworthy" (threshold_mean_ratio < debris_min_ratio - the
threshold is too close to the background mean to trust debris_percentage at all,
so this class is ranked by ratio descending instead - the borderline "maybe
actually fine" cases just below the trust boundary, useful for sanity-checking
where debris_min_ratio is set), "uncertain" (threshold_mean_ratio >=
debris_min_ratio AND debris_percentage >= debris_max_pct) and "trustworthy"
(threshold_mean_ratio >= debris_min_ratio AND debris_percentage < debris_max_pct),
both ranked by debris_percentage descending - "trustworthy" surfaces the
highest-debris images that still passed, useful for sanity-checking how dirty a
"clean" image can still be right at the threshold boundary. A run with no
qualifying images for a channel/class yields zero samples for it rather than N.

Consumed by gamma/processes/qc.nf's qc_debris_samples, which re-renders each
selected (plate, row, col, well, field, channel, sample_class) as a debris-mask
overlay PNG (see make_debris_overlay.py) for Tab 7's clickable example viewers.
"""

import argparse
import logging
import re

import pandas as pd

from tglow.qc.io import load_measurements

logging.basicConfig(format='%(asctime)s %(message)s')
log = logging.getLogger(__name__)
log.setLevel(logging.DEBUG)

CHANNEL_COLUMN_RE = re.compile(r"^ch(\d+)__debris_percentage$")

# Not "class" - every Groovy object has an implicit .class property, so a CSV
# column literally named "class" would be shadowed the same way a process input
# named "channel" is shadowed by Nextflow's own top-level `channel` binding (see
# processes/qc.nf's qc_debris_samples).
OUTPUT_COLUMNS = ["channel", "sample_class", "plate", "row", "col", "well", "field", "debris_percentage", "threshold_mean_ratio"]

CLASS_UNCERTAIN = "uncertain"
CLASS_TRUSTWORTHY = "trustworthy"
CLASS_UNTRUSTWORTHY = "untrustworthy"


def select_debris_samples(image_features, n, debris_max_pct, debris_min_ratio):
    """Top n rows per (channel, class), concatenated into one long dataframe.

    "untrustworthy" is ranked by threshold_mean_ratio descending rather than
    debris_percentage - its whole point is that the ratio is too low to trust the
    percentage, so the percentage isn't a meaningful ranking criterion there.
    """
    channels = sorted(
        int(m.group(1)) for col in image_features.columns for m in [CHANNEL_COLUMN_RE.match(col)] if m
    )

    rows = []
    for channel in channels:
        pct_col = f"ch{channel}__debris_percentage"
        ratio_col = f"ch{channel}__threshold_mean_ratio"

        if ratio_col not in image_features.columns:
            continue

        df = image_features[["plate", "row", "col", "well", "field", pct_col, ratio_col]].dropna(subset=[pct_col, ratio_col])
        trustworthy_ratio_df = df[df[ratio_col] >= debris_min_ratio]
        untrustworthy_ratio_df = df[df[ratio_col] < debris_min_ratio]

        classes = [
            (CLASS_UNTRUSTWORTHY, untrustworthy_ratio_df, ratio_col),
            (CLASS_UNCERTAIN, trustworthy_ratio_df[trustworthy_ratio_df[pct_col] >= debris_max_pct], pct_col),
            (CLASS_TRUSTWORTHY, trustworthy_ratio_df[trustworthy_ratio_df[pct_col] < debris_max_pct], pct_col),
        ]

        for sample_class, class_df, sort_col in classes:
            top = class_df.sort_values(sort_col, ascending=False).head(n)

            for _, row in top.iterrows():
                rows.append({
                    "channel": channel,
                    "sample_class": sample_class,
                    "plate": row["plate"],
                    "row": row["row"],
                    "col": row["col"],
                    "well": row["well"],
                    "field": row["field"],
                    "debris_percentage": row[pct_col],
                    "threshold_mean_ratio": row[ratio_col],
                })

    return pd.DataFrame(rows, columns=OUTPUT_COLUMNS)


def main():
    parser = argparse.ArgumentParser(description="Select the top-N highest-debris images per channel.")
    parser.add_argument("--input", required=True, help="Directory of per-plate subdirs holding image_features.parquet (as produced by measure_intensity + stage_as_plate)")
    parser.add_argument("--n", type=int, default=10, help="Number of highest-debris images to select per channel")
    parser.add_argument("--debris_max_pct", type=float, default=10.0, help="Max ch<N>__debris_percentage for an image to count as clean - only images above this are eligible as debris examples")
    parser.add_argument("--debris_min_ratio", type=float, default=2.0, help="Min ch<N>__threshold_mean_ratio for the threshold to be trustworthy - only images at or above this are eligible as debris examples")
    parser.add_argument("--output", required=True, help="Output TSV path")
    args = parser.parse_args()

    try:
        image_features = load_measurements(args.input, "image_features")
    except RuntimeError as exc:
        log.warning(f"{exc} - writing an empty debris sample list")
        image_features = pd.DataFrame(columns=["plate", "row", "col", "well", "field"])

    samples = select_debris_samples(image_features, args.n, args.debris_max_pct, args.debris_min_ratio)
    samples.to_csv(args.output, sep="\t", index=False)
    class_counts = dict(samples["sample_class"].value_counts()) if len(samples) else {}
    log.info(f"Wrote {len(samples)} debris samples {class_counts} across {samples['channel'].nunique() if len(samples) else 0} channels to {args.output}")


if __name__ == "__main__":
    main()
