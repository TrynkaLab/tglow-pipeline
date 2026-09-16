#!/usr/bin/env python

"""QC Tab 7 helper: pick the top-N highest-debris images per channel.

Reads image_features (same per-plate directory layout calculate_scaling_factors.py
and the QC report already read, via tglow.qc.io.load_measurements) and, for every
channel with a ch<N>__debris_percentage column, writes the N rows with the highest
debris_percentage to a TSV - plate/row/col/well/field identify the image,
channel/debris_percentage say why it was picked.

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


def select_debris_samples(image_features, n):
    """Top n rows by debris_percentage for each channel, concatenated into one long dataframe."""
    channels = sorted(
        int(m.group(1)) for col in image_features.columns for m in [CHANNEL_COLUMN_RE.match(col)] if m
    )

    rows = []
    for channel in channels:
        pct_col = f"ch{channel}__debris_percentage"
        df = image_features[["plate", "row", "col", "well", "field", pct_col]].dropna(subset=[pct_col])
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
    parser.add_argument("--output", required=True, help="Output TSV path")
    args = parser.parse_args()

    try:
        image_features = load_measurements(args.input, "image_features")
    except RuntimeError as exc:
        log.warning(f"{exc} - writing an empty debris sample list")
        image_features = pd.DataFrame(columns=["plate", "row", "col", "well", "field"])

    samples = select_debris_samples(image_features, args.n)
    samples.to_csv(args.output, sep="\t", index=False)
    log.info(f"Wrote {len(samples)} debris samples across {samples['channel'].nunique() if len(samples) else 0} channels to {args.output}")


if __name__ == "__main__":
    main()
