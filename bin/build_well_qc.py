#!/usr/bin/env python

"""Build a per-well QC table from measure_intensity's parquet output.

One row per well, carrying the measured value behind each check plus a single
qc_verdict. Intended as the machine-readable companion to the QC report's plots -
something a downstream analysis can filter on without reading the HTML.

Five checks, each contributing at most its own consequence:

- n_cells (FAIL below --min_cells_per_well): a well with too few segmented cells,
  whatever the reason - seeding, focus, or segmentation.
- pct_registered (FAIL below --min_pct_registered): the share of that well's cells whose
  registration correlation clears --registration_threshold in every matching column, the
  same rule filter_registration_correlation applies when selecting cells for scaling.
  Left blank, and not counted, when the run has no registration columns at all.
- pct_low_ch<N> (WARN above --max_pct_low_signal): the share of cells whose
  ch<N>__<stat> sits below --min_signal_ratio times their own field's
  ch<N>__background_mean. Per channel, because stains differ in how far above background
  they are expected to sit. Deliberately warn-only: a dim channel is frequently
  legitimate (a marker genuinely absent in that well), so it is worth surfacing but not
  worth failing a well over.
- missing_cycles (FAIL when set): the cycle plates of the well's registration group it
  was not imaged in. Such a well cannot be registered, so it silently drops out of the
  pipeline's channel joins - this makes that visible. Needs --well_index, and
  --registration_manifest for the cycle groups.
- not_measured (FAIL): a well set up to be processed in every cycle that has no
  measurements, e.g. a task that failed under an ignore errorStrategy. Needs --well_index.

qc_verdict takes the worst consequence across the checks: blacklisted > fail > warn >
pass. Blacklisted wells come from the blacklist file rather than the measurements - they
were excluded before anything was measured - so they carry no metrics.
"""

import argparse
import logging
import re

import numpy as np
import pandas as pd

from tglow.qc.io import load_measurements
from tglow.qc.aggregate import load_blacklist
from tglow.qc.registration import registration_correlation_columns

logging.basicConfig(format='%(asctime)s %(message)s')
log = logging.getLogger(__name__)
log.setLevel(logging.DEBUG)

KEY = ["plate", "well"]
FIELD_KEY = ["plate", "well", "field"]

CHANNEL_BACKGROUND_RE = re.compile(r"^ch(\d+)__background_mean$")

# Worst-consequence ordering - a well takes the highest-ranked outcome any check produced.
VERDICT_RANK = {"pass": 0, "warn": 1, "fail": 2, "blacklisted": 3}


def parse_skip_channels(value):
    """Parse --skip_channels ('1,3' or a NO_X placeholder/blank) into a set of ints."""
    if not value or str(value).strip().lower() in {"", "none", "na", "null"}:
        return set()
    return {int(v.strip()) for v in str(value).split(",") if v.strip()}


def background_channels(image_df, skip_channels):
    """Channels that have a background_mean column and were not skipped."""
    channels = sorted(
        int(m.group(1))
        for col in image_df.columns
        for m in [CHANNEL_BACKGROUND_RE.match(col)]
        if m
    )
    return [c for c in channels if c not in skip_channels]


def compute_cell_counts(cell_df, image_df):
    """Per-well cell counts, over every well that was imaged.

    Seeded from image_df so a well that was imaged but segmented nothing appears with
    n_cells=0 rather than dropping out of the table entirely - that is exactly the case
    the cell-count check exists to catch.
    """
    wells = image_df[["plate", "row", "col", "well"]].drop_duplicates()
    counts = cell_df.groupby(KEY).size().rename("n_cells").reset_index()
    out = wells.merge(counts, on=KEY, how="left")
    out["n_cells"] = out["n_cells"].fillna(0).astype(int)
    return out


def compute_pct_registered(cell_df, pattern, threshold):
    """Per-well percentage of cells clearing the registration threshold in every column.

    Returns None when the run carries no registration columns, which is how a
    single-cycle run is told apart from one where every cell failed.
    """
    corr_cols = registration_correlation_columns(cell_df, pattern)
    if not corr_cols:
        return None

    passes = cell_df[corr_cols].ge(threshold).all(axis=1)
    pct = (cell_df.assign(_passes=passes).groupby(KEY)["_passes"].mean() * 100).rename("pct_registered")
    return pct.reset_index()


def compute_pct_low_signal(cell_df, image_df, channels, stat, min_ratio):
    """Per-well, per-channel percentage of cells whose signal sits near their field's background.

    The comparison is per field, not per well or per plate: background varies field to
    field, so a cell is judged against the background actually measured in the image it
    came from.
    """
    if not channels:
        return None

    bg_cols = [f"ch{c}__background_mean" for c in channels]
    bg = image_df[FIELD_KEY + bg_cols].drop_duplicates(subset=FIELD_KEY)
    merged = cell_df.merge(bg, on=FIELD_KEY, how="left", suffixes=("", "_bg"))

    out = merged[KEY].drop_duplicates()
    for channel in channels:
        signal_col, bg_col = f"ch{channel}__{stat}", f"ch{channel}__background_mean"
        if signal_col not in merged.columns:
            log.warning(f"channel {channel}: no {signal_col} column - skipping its intensity check")
            continue

        # A missing or non-positive background can't support a ratio, so those cells are
        # excluded from both sides of the percentage rather than counted as low signal.
        usable = merged[bg_col].notna() & (merged[bg_col] > 0) & merged[signal_col].notna()
        low = usable & (merged[signal_col] < min_ratio * merged[bg_col])

        # Summed per well rather than averaged through a groupby.apply, so the denominator
        # is the usable cells only - a well with no usable background lands as NaN, which
        # assign_verdicts then ignores instead of reading as 0% low signal.
        agg = merged.assign(_low=low, _usable=usable).groupby(KEY)[["_low", "_usable"]].sum()
        pct = (100.0 * agg["_low"] / agg["_usable"].replace(0, np.nan)) \
            .rename(f"pct_low_ch{channel}").reset_index()
        out = out.merge(pct, on=KEY, how="left")

    return out


def assign_verdicts(table, low_signal_cols, min_cells, min_pct_registered, max_pct_low_signal):
    """Worst-consequence verdict per well, plus a qc_flags column naming what tripped.

    A check whose value is NaN (not measurable for that well) contributes nothing - it
    neither fails nor warns - so a single-cycle run isn't penalised for having no
    registration data.
    """
    verdicts, flags = [], []

    for _, row in table.iterrows():
        if row.get("blacklisted", False):
            verdicts.append("blacklisted")
            flags.append("blacklisted")
            continue

        row_flags, worst = [], "pass"

        missing_cycles = row.get("missing_cycles", "")
        if isinstance(missing_cycles, str) and missing_cycles:
            row_flags.append(f"missing_cycle:{missing_cycles}")
            worst = "fail"
        elif not row.get("measured", True):
            row_flags.append("not_measured")
            worst = "fail"

        # Blank for a well with no measurements - covered by the flags above
        if pd.notna(row["n_cells"]) and row["n_cells"] < min_cells:
            row_flags.append(f"n_cells<{min_cells}")
            worst = "fail"

        pct_reg = row.get("pct_registered", np.nan)
        if pd.notna(pct_reg) and pct_reg < min_pct_registered:
            row_flags.append(f"pct_registered<{min_pct_registered}")
            worst = "fail"

        for col in low_signal_cols:
            value = row.get(col, np.nan)
            if pd.notna(value) and value > max_pct_low_signal:
                row_flags.append(f"{col}>{max_pct_low_signal}")
                if VERDICT_RANK["warn"] > VERDICT_RANK[worst]:
                    worst = "warn"

        verdicts.append(worst)
        flags.append(";".join(row_flags))

    table["qc_flags"] = flags
    table["qc_verdict"] = verdicts
    return table


def load_well_index(path):
    """<plate> <well> per well set up to be processed (setup's well_index.tsv, no header)."""
    return pd.read_csv(path, sep="\t", header=None, names=KEY, dtype=str).drop_duplicates()


def load_cycle_groups(path, plates):
    """Reference plate -> [reference plate, query plates...], one group per registration manifest row.

    Without a registration manifest every plate is its own single-cycle group.
    """
    if path is None:
        return {p: [p] for p in plates}

    reg = pd.read_csv(path, sep="\t", dtype=str)
    return {r.reference_plate: [r.reference_plate] + r.query_plates.split(",") for r in reg.itertuples()}


def compute_expected_wells(well_index, groups, blacklist):
    """Every well expected in the table, keyed by reference plate, with the cycles it is missing from.

    Measurements carry the reference plate, so a well is reported under it whichever
    cycle it is missing from. Blacklisted wells count as present - they were filtered
    out at setup rather than missing from disk, and are reported as blacklisted anyway.
    """
    present = set(map(tuple, well_index[KEY].values)) | set(map(tuple, blacklist[KEY].values))

    rows = []
    for ref, cycles in groups.items():
        for well in sorted({w for p, w in present if p in cycles}):
            missing = [p for p in cycles if (p, well) not in present]
            rows.append({"plate": ref, "well": well, "missing_cycles": ",".join(missing)})

    return pd.DataFrame(rows, columns=KEY + ["missing_cycles"])


def add_row_col(df):
    """Fill blank row/col from the well name (e.g. "B07"), for wells that never reached the measurements."""
    parsed = df["well"].str.extract(r"^([A-Za-z]+)(\d+)$")
    df["row"] = df["row"].fillna(parsed[0]) if "row" in df else parsed[0]
    df["col"] = df["col"].fillna(pd.to_numeric(parsed[1], errors="coerce")) if "col" in df else pd.to_numeric(parsed[1], errors="coerce")
    return df


def add_expected_wells(table, expected):
    """Outer-join the expected wells, so a well missing from the measurements still gets a row."""
    table = table.assign(measured=True).merge(expected, on=KEY, how="outer")
    table["measured"] = table["measured"].fillna(False).astype(bool)
    table["missing_cycles"] = table["missing_cycles"].fillna("")
    return add_row_col(table)


def add_blacklisted_wells(table, blacklist):
    """Append a row per blacklisted well, since those never reached the measurements."""
    if blacklist.empty:
        table["blacklisted"] = False
        return table

    table = table.copy()
    known = set(map(tuple, table[KEY].values))
    table["blacklisted"] = [tuple(v) in set(map(tuple, blacklist[KEY].values)) for v in table[KEY].values]

    missing = [row for row in blacklist[KEY].itertuples(index=False) if tuple(row) not in known]
    if missing:
        # row/col aren't in the blacklist file; recover them from the well name
        extra = add_row_col(pd.DataFrame(missing, columns=KEY))
        extra["blacklisted"] = True
        table = pd.concat([table, extra], ignore_index=True)

    return table


def main():
    parser = argparse.ArgumentParser(description="Build a per-well QC TSV from measure_intensity parquet output.")
    parser.add_argument("--input", required=True, help="Directory of per-plate subdirs holding object_features/image_features parquet")
    parser.add_argument("--output", required=True, help="Output TSV path")
    parser.add_argument("--blacklist", default=None, help="rn_blacklist.tsv (<plate> <well>, no header), or a NO_X placeholder")
    parser.add_argument("--well_index", default=None, help="<plate> <well> (no header) of every well set up to be processed. Enables the missing_cycle/not_measured checks")
    parser.add_argument("--registration_manifest", default=None, help="Registration manifest, giving the cycle plates of each reference plate for the missing_cycle check")
    parser.add_argument("--min_cells_per_well", type=int, default=50, help="FAIL a well with fewer segmented cells than this")
    parser.add_argument("--min_pct_registered", type=float, default=25.0, help="FAIL a well when fewer than this percent of its cells clear the registration threshold")
    parser.add_argument("--registration_threshold", type=float, default=0.6, help="Minimum registration correlation a cell must meet in every matching column")
    parser.add_argument("--registration_feature_pattern", default="registration_corr", help="Substring identifying per-channel-pair registration correlation columns")
    parser.add_argument("--min_signal_ratio", type=float, default=1.5, help="A cell counts as low signal when its intensity is below this multiple of its own field's background")
    parser.add_argument("--max_pct_low_signal", type=float, default=25.0, help="WARN a well when more than this percent of its cells are low signal in any checked channel")
    parser.add_argument("--signal_stat", default="median", help="Per-cell statistic compared against the field background (e.g. median, mean)")
    parser.add_argument("--skip_channels", default=None, help="Comma-separated 0-indexed channels to leave out of the intensity check (e.g. brightfield, where 'above background' isn't meaningful)")
    args = parser.parse_args()

    cell_df = load_measurements(args.input, "object_features")
    image_df = load_measurements(args.input, "image_features")

    skip_channels = parse_skip_channels(args.skip_channels)
    channels = background_channels(image_df, skip_channels)
    if skip_channels:
        log.info(f"Intensity check skipping channel(s) {sorted(skip_channels)}; checking {channels}")

    table = compute_cell_counts(cell_df, image_df)

    pct_reg = compute_pct_registered(cell_df, args.registration_feature_pattern, args.registration_threshold)
    if pct_reg is None:
        log.info("No registration correlation columns found - pct_registered left blank")
        table["pct_registered"] = np.nan
    else:
        table = table.merge(pct_reg, on=KEY, how="left")

    low_signal = compute_pct_low_signal(cell_df, image_df, channels, args.signal_stat, args.min_signal_ratio)
    if low_signal is not None:
        table = table.merge(low_signal, on=KEY, how="left")

    low_signal_cols = [c for c in table.columns if c.startswith("pct_low_ch")]

    blacklist = load_blacklist(args.blacklist) if args.blacklist else pd.DataFrame(columns=KEY)

    if args.well_index:
        well_index = load_well_index(args.well_index)
        groups = load_cycle_groups(args.registration_manifest, sorted(well_index["plate"].unique()))
        table = add_expected_wells(table, compute_expected_wells(well_index, groups, blacklist))

    table = add_blacklisted_wells(table, blacklist)
    # Int64 so wells with no measurements stay blank rather than being written as floats
    table[["n_cells", "col"]] = table[["n_cells", "col"]].astype("Int64")

    table = assign_verdicts(table, low_signal_cols, args.min_cells_per_well,
                            args.min_pct_registered, args.max_pct_low_signal)

    # Verdict up front, then the metrics behind it - channels in numeric order (ch2 before ch10)
    low_signal_cols = sorted(low_signal_cols, key=lambda c: int(c.removeprefix("pct_low_ch")))
    cols = ["plate", "row", "col", "well", "n_cells", "qc_verdict", "qc_flags", "missing_cycles", "pct_registered"] + low_signal_cols
    table = table[[c for c in cols if c in table.columns]].sort_values(["plate", "row", "col"])
    table.to_csv(args.output, sep="\t", index=False, float_format="%.2f")

    summary = table["qc_verdict"].value_counts().to_dict()
    log.info(f"Wrote {len(table)} wells to {args.output}: {summary}")


if __name__ == "__main__":
    main()
