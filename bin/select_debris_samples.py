#!/usr/bin/env python

"""QC Tab 7 helper: pick the top-N highest-debris images per channel.

Reads image_features (same per-plate directory layout calculate_scaling_factors.py
and the QC report already read, via tglow.qc.io.load_measurements) and, for every
channel with a ch<N>__debris_percentage column, writes the N rows with the highest
debris_percentage to a TSV - plate/row/col/well/field identify the image,
channel/debris_percentage say why it was picked.

Only rows that actually count as "with debris" under the same criteria Tab 7's
summary table uses (threshold_mean_ratio >= debris_min_ratio AND debris_percentage >
debris_max_pct - a low ratio means the threshold is too close to the background mean
to trust debris_percentage either way, so it can't count as "with debris" even if
debris_percentage also happens to be high) are eligible - an image that's within the
configured thresholds isn't a debris example just because it's the least-clean of a
clean batch, so a run with no qualifying images for a channel yields zero samples for
it rather than N.

Consumed by gamma/processes/qc.nf's qc_debris_samples, which re-renders each
selected (plate, row, col, well, field, channel) as a debris-mask overlay PNG
(see make_debris_overlay.py) for Tab 7's clickable example viewer.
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

OUTPUT_COLUMNS = ["channel", "plate", "row", "col", "well", "field", "debris_percentage"]


def select_debris_samples(image_features, n, debris_max_pct, debris_min_ratio):
    """Top n "with debris" rows by debris_percentage for each channel, concatenated into one long dataframe.

    "With debris" mirrors tab_debris.build_debris_summary_table: threshold_mean_ratio
    >= debris_min_ratio (the threshold is trustworthy) AND debris_percentage >
    debris_max_pct. Channels with no threshold_mean_ratio column can't clear the
    trust check at all, so they never contribute any samples.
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
        df = df[(df[ratio_col] >= debris_min_ratio) & (df[pct_col] > debris_max_pct)]

        top = df.sort_values(pct_col, ascending=False).head(n)

        for _, row in top.iterrows():
            rows.append({
                "channel": channel,
                "plate": row["plate"],
                "row": row["row"],
                "col": row["col"],
                "well": row["well"],
                "field": row["field"],
                "debris_percentage": row[pct_col],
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
    log.info(f"Wrote {len(samples)} debris samples across {samples['channel'].nunique() if len(samples) else 0} channels to {args.output}")


if __name__ == "__main__":
    main()
