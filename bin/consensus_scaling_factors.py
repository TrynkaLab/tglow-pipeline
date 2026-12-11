#!/usr/bin/env python

"""Pool this batch's scaling_index.tsv with one or more previous batches' and recompute
the scaling factors over the combined plate set.

Makes the output dynamic range comparable across batches: the factors produced here are
exactly the ones a single run of calculate_scaling_factors over all the pooled plates
would have produced. See scaling_reference_plan.md for the derivation.

The short version. calculate_scaling_factors computes, per channel:

    plate_offset[p] = plate_feature_mean[p] / m        m = min over that batch's plates
    base_scale      = max_p(max_scale_plate[p] / plate_offset[p]) = m * k
    scale_factor[p] = base_scale * plate_offset[p]

where k = max_p(max_scale_plate[p] / plate_feature_mean[p]) is the batch's saturation per
unit control brightness. base_scale therefore factorises into an intrinsic part (k) and a
per-batch anchor (m), which is why taking a min/median/max of base_scale across batches is
meaningless - each value carries a different anchor. Recomputing k and m over the pooled
plates instead is well defined, and reproduces a combined run exactly.

Every per-plate quantity involved (max_scale_plate, plate_feature_mean) is computed from
that plate alone and is unchanged by pooling; only the min and the outer max are global.
So pooling the tables is equivalent to pooling the underlying measurements, and this
script needs nothing but scaling_index.tsv - no parquet, no channel_map, no controls.
"""

import argparse
import logging

import numpy as np
import pandas as pd

from tglow.qc.warning_log import WarningLog

logging.basicConfig(format='%(asctime)s %(message)s')
log = logging.getLogger(__name__)
log.setLevel(logging.DEBUG)

# Columns every input scaling_index.tsv must carry for the pooled recompute to be possible.
REQUIRED_COLS = ["channel", "ref_plate", "max_scale_plate"]

# channel_map columns that must agree between sources for a channel (see
# validate_map_coherence). Only the ones that actually change what gets pooled are listed:
# - dynamic_range_feature decides whether max_scale_plate is a measurement or the 1.0
#   "not scaled" placeholder
# - plate_offset_feature decides whether plate_feature_mean exists at all
# - skip_plate_offsets is read across the pooled rows by channel_has_offsets, so one
#   source setting it would drop every source's offsets for that channel
# skip_scaling is deliberately absent: it only forces the final factor to 1.0 in the batch
# that sets it, leaving that batch's measurements perfectly valid to pool. The sigmoid_*
# columns are absent for the same reason - the sigmoid is carried over from the current
# batch untouched and never pooled.
FEATURE_COLS = ["dynamic_range_feature", "plate_offset_feature", "skip_plate_offsets"]

# Stands in for "this channel_map left the column blank" when comparing sources, so that
# set-in-one-batch/unset-in-another registers as the disagreement it is rather than being
# dropped by a dropna().
UNSET = "<unset>"

# Copied unchanged from the current batch - the sigmoid is fit in raw intensity units and
# is independent of scale_factor, so pooling does not touch it.
SIGMOID_COLS = ["sigmoid_bias", "sigmoid_slope", "sigmoid_tol", "sigmoid_x1", "sigmoid_x2",
                "sigmoid_slope_mean", "sigmoid_bias_mean"]


def _to_bool(val):
    """Same permissive coercion calculate_scaling_factors uses for channel_map booleans."""
    if pd.isna(val):
        return False
    if isinstance(val, (bool, np.bool_)):
        return bool(val)
    if isinstance(val, (int, float, np.integer, np.floating)):
        return bool(val)
    return str(val).strip().lower() in {"true", "t", "1", "yes", "y"}


def load_scaling_index(path, source):
    """Load one scaling_index.tsv, tagged with the source label used in diagnostics."""
    df = pd.read_csv(path, sep="\t")

    missing = [c for c in REQUIRED_COLS if c not in df.columns]
    if missing:
        raise ValueError(f"{path} is missing required columns: {missing}")

    # Join key across batches. Written as an int by calculate_scaling_factors, but read
    # back as str on both sides so an int64/object mismatch between files can't silently
    # produce an empty join.
    df["channel"] = df["channel"].astype(str)
    df["source"] = source
    return df


def validate_map_coherence(pool):
    """Hard-error unless every source describes each channel the same way.

    Pooling is a claim that these batches are directly comparable, which only holds if the
    channel_map behind each index agreed. Two ways it can fail, both rejected here:

    - Different features. k = max_scale_plate / plate_feature_mean is a ratio of two
      specific measured features, so sources that measured different ones are not
      describing the same quantity.
    - Scaled in one batch, not in another. calculate_scaling_factors writes
      max_scale_plate=1.0 for a channel with no dynamic_range_feature - a "not scaled"
      sentinel, not a saturation point, and larger than any real one (a quantile over
      uint_max). Pooling it would let a batch that skipped the channel win the max and
      silently unscale it everywhere.

    Each source's value is compared with unset as its own state, since "set here, blank
    there" is exactly the disagreement a dropna() would hide. Within one source every plate
    row of a channel carries the same channel_map value, so first() is representative.
    """
    for channel, rows in pool.groupby("channel"):
        for col in FEATURE_COLS:
            if col not in rows.columns:
                continue

            by_source = rows.groupby("source")[col].first()

            if col.startswith("skip_"):
                normed = by_source.map(_to_bool).astype(str)
            else:
                normed = by_source.where(by_source.notna(), UNSET).astype(str)

            if normed.nunique() > 1:
                raise ValueError(
                    f"channel {channel}: sources disagree on {col} ({normed.to_dict()}) - these "
                    f"indices were produced by different channel_maps and are not comparable. "
                    f"Pool only batches whose channel_map agrees, or recompute them all with the "
                    f"same map"
                )


def validate_offset_mode(pool, warnings):
    """Hard-error when sources disagree on how their plate means were estimated.

    offset_mode is run-level (calculate_scaling_factors --offset_mode): "well" takes a
    two-stage mean over control wells, "cell" pools every control cell. The two produce
    systematically different plate_feature_mean values on the same data, so k values
    derived under different modes are not comparable and must not be pooled.

    An index written before offset_mode existed has no such column; that is warned about
    rather than rejected, since there is nothing to compare it against - but it does mean
    the pool cannot be verified.
    """
    if "offset_mode" not in pool.columns:
        warnings.warn(
            "no offset_mode column in any index - these were written before the plate-mean "
            "estimator was recorded, so it cannot be verified that they were pooled consistently",
            category="offset_mode_unknown",
        )
        return

    modes = pool["offset_mode"].dropna().unique()
    if len(modes) > 1:
        by_source = pool.dropna(subset=["offset_mode"]).groupby("source")["offset_mode"].first().to_dict()
        raise ValueError(
            f"sources disagree on offset_mode ({by_source}) - plate means estimated per-well and "
            f"per-cell are not comparable, so these indices cannot be pooled. Recompute them all "
            f"with the same sc_offset_mode"
        )

    missing = sorted(set(pool["source"]) - set(pool.dropna(subset=["offset_mode"])["source"]))
    if missing:
        warnings.warn(
            f"source(s) {missing} have no offset_mode recorded (written before it was tracked) - "
            f"assuming they match the rest ('{modes[0]}'), which cannot be verified",
            category="offset_mode_unknown",
        )


def channel_has_offsets(rows):
    """True when this channel has real control-derived plate offsets to re-anchor.

    False for dynamic-range-only mode (no controls, so plate_feature_mean is never set)
    and for skip_plate_offsets channels, where calculate_scaling_factors forces
    plate_offset=1.0. Both keep plate_offset=1.0 here too - re-anchoring a channel whose
    offsets were deliberately disabled would silently reintroduce them.
    """
    if "plate_feature_mean" not in rows.columns:
        return False
    if "skip_plate_offsets" in rows.columns and rows["skip_plate_offsets"].map(_to_bool).any():
        return False
    return rows["plate_feature_mean"].notna().any()


def compute_channel_consensus(rows, warnings):
    """Pooled k/m for one channel, plus the per-plate k diagnostics.

    Returns (base_scale, m_overall, k_overall, k_current, has_offsets, per_plate).
    m_overall cancels out of scale_factor entirely (base_scale * plate_feature_mean/m ==
    k * plate_feature_mean) and is retained only so the reported base_scale/plate_offset
    split stays exact and comparable across batches.

    Every pooled row is a real measurement: validate_map_coherence has already rejected any
    pool mixing a channel that one batch scaled and another did not.
    """
    channel = rows["channel"].iloc[0]
    has_offsets = channel_has_offsets(rows)

    if has_offsets:
        usable = rows[rows["max_scale_plate"].notna() & rows["plate_feature_mean"].notna()
                      & (rows["plate_feature_mean"] > 0)]
        if usable.empty:
            warnings.warn(
                f"channel {channel}: no plate has both max_scale_plate and plate_feature_mean set - "
                f"falling back to dynamic-range-only pooling for this channel",
                category="no_usable_offset_rows", channel=channel,
            )
            has_offsets = False

    per_plate = rows.copy()

    if has_offsets:
        per_plate["k"] = per_plate["max_scale_plate"] / per_plate["plate_feature_mean"]
        k_overall = per_plate["k"].max()
        m_overall = per_plate.loc[per_plate["plate_feature_mean"] > 0, "plate_feature_mean"].min()
        base_scale = m_overall * k_overall

        current = per_plate[per_plate["source"] == "current"]
        k_current = current["k"].max() if not current.empty else np.nan
    else:
        per_plate["k"] = np.nan
        k_overall = np.nan
        m_overall = np.nan
        base_scale = per_plate["max_scale_plate"].max()

        current = per_plate[per_plate["source"] == "current"]
        k_current = np.nan

    return base_scale, m_overall, k_overall, k_current, has_offsets, per_plate


def build_consensus(current, references, warnings):
    """Recompute scale_factor for the current batch's plates over the pooled plate set.

    The output keeps the current batch's rows and columns - only base_scale, plate_offset
    and scale_factor are recomputed, plus the provenance columns. Reference rows are
    pooled for the k/m aggregation and then discarded; they belong to other batches and
    are not being rescaled here.
    """
    pool = pd.concat([current] + references, ignore_index=True)
    validate_map_coherence(pool)
    validate_offset_mode(pool, warnings)

    out = current.copy()
    out["base_scale_local"] = out.get("base_scale", np.nan)

    ref_channels = set(pd.concat(references, ignore_index=True)["channel"]) if references else set()
    diagnostics = []

    for channel in out["channel"].unique():
        rows = pool[pool["channel"] == channel]
        mask = out["channel"] == channel

        if channel not in ref_channels:
            warnings.warn(
                f"channel {channel}: not present in any reference index - its scale comes from "
                f"this batch alone, so it is not pooled with the other batches",
                category="channel_not_in_references", channel=channel,
            )

        base_scale, m_overall, k_overall, k_current, has_offsets, per_plate = compute_channel_consensus(rows, warnings)

        # The current batch raising the pooled maximum is exactly the condition "this batch
        # is brighter per unit control than anything in the reference set", i.e. the batches
        # are not in a comparable range.
        if has_offsets and pd.notna(k_current) and pd.notna(k_overall) and np.isclose(k_current, k_overall):
            other = per_plate[per_plate["source"] != "current"]["k"].max()
            if pd.notna(other) and k_current > other:
                # Info, not a warning: some plate always sets the pooled maximum, and this is
                # the expected outcome for the brightest batch. Still worth surfacing, since it
                # means the references' scale moved.
                warnings.info(
                    f"channel {channel}: this batch sets the pooled scale (k={k_current:.6g} vs "
                    f"{other:.6g} across the references) - it is brighter per unit control than any "
                    f"reference batch, so the consensus has shifted to accommodate it",
                    category="raised_k_overall", channel=channel,
                )

        out.loc[mask, "base_scale"] = base_scale
        out.loc[mask, "k_overall"] = k_overall
        out.loc[mask, "k_current"] = k_current
        out.loc[mask, "m_overall"] = m_overall
        out.loc[mask, "n_sources"] = per_plate["source"].nunique()
        out.loc[mask, "base_scale_source"] = "consensus" if channel in ref_channels else "local"

        if has_offsets:
            out.loc[mask, "plate_offset"] = out.loc[mask, "plate_feature_mean"] / m_overall
        else:
            out.loc[mask, "plate_offset"] = 1.0

        out.loc[mask, "scale_factor"] = out.loc[mask, "base_scale"] * out.loc[mask, "plate_offset"]

        per_plate = per_plate.assign(k_overall=k_overall, sets_scale=per_plate["k"] == k_overall)
        diagnostics.append(per_plate)

    # A channel that was deliberately not scaled stays unscaled - same rule, and same
    # ordering, as apply_skip_scaling in calculate_scaling_factors.
    if "skip_scaling" in out.columns:
        out.loc[out["skip_scaling"].map(_to_bool), "scale_factor"] = 1.0

    out["scale_factor"] = out["scale_factor"].fillna(1.0)

    for channel in ref_channels - set(out["channel"]):
        warnings.warn(
            f"channel {channel}: present in the references but not in this batch - ignored, "
            f"the current batch's channels determine the output",
            category="channel_not_in_current", channel=channel,
        )

    diagnostics = pd.concat(diagnostics, ignore_index=True) if diagnostics else pd.DataFrame()
    return out, diagnostics


def check_channel_names(pool, warnings):
    """Warn when the same channel index carries different names between batches.

    The join key is the channel index, so a channel layout that shifted between batches
    would pool the wrong plates together. Names are not unique (several channel_map rows
    can share one), so this is a warning rather than an error.
    """
    if "name" not in pool.columns:
        return

    for channel, rows in pool.groupby("channel"):
        names = rows["name"].dropna().unique()
        if len(names) > 1:
            by_source = rows.groupby("source")["name"].first().to_dict()
            warnings.warn(
                f"channel {channel}: sources disagree on the channel name ({by_source}) - "
                f"the channel layout may have changed between batches",
                category="channel_name_mismatch", channel=channel,
            )


def _write_channel_value_file(scaling_index, column, path):
    """Write '<plate>_ch<channel>=<value>' tokens, space separated on one line.

    Byte-identical in format to calculate_scaling_factors' own writer - rescale_images.py
    parses this, so the consensus output has to be a drop-in replacement.
    """
    valid = scaling_index[scaling_index[column].notna()]
    tokens = (
        valid["ref_plate"].astype(str)
        + "_ch"
        + valid["channel"].astype(str)
        + "="
        + valid[column].astype(str)
    )
    with open(path, "w") as fh:
        fh.write(" ".join(tokens))


def write_outputs(consensus, diagnostics, output_dir):
    consensus = consensus.drop(columns=["source"], errors="ignore")
    consensus.to_csv(f"{output_dir}/scaling_index.tsv", sep="\t", index=True, index_label="scaling_key")
    _write_channel_value_file(consensus, "scale_factor", f"{output_dir}/scaling_factors.txt")

    cols = [c for c in ["source", "ref_plate", "channel", "name", "max_scale_plate",
                        "plate_feature_mean", "k", "k_overall", "sets_scale"]
            if c in diagnostics.columns]
    diagnostics[cols].to_csv(f"{output_dir}/consensus_diagnostics.tsv", sep="\t", index=False)


def main():
    parser = argparse.ArgumentParser(
        description="Pool this batch's scaling_index.tsv with previous batches' and recompute "
                    "the scaling factors over the combined plate set."
    )
    parser.add_argument("--current", required=True, help="This batch's scaling_index.tsv")
    parser.add_argument("--references", required=True, nargs="+", help="One or more previous batches' scaling_index.tsv")
    parser.add_argument("--output", required=True, help="Output directory")
    args = parser.parse_args()

    warnings = WarningLog("consensus_scaling_factors")

    current = load_scaling_index(args.current, "current")

    # Labelled by content, not filename: Nextflow stages the references as ref1.tsv,
    # ref2.tsv, ... to dodge the basename collision (every one of them is really called
    # scaling_index.tsv), so the filename carries no provenance. Each file's own ref_plate
    # column does.
    references = []
    for path in args.references:
        df = load_scaling_index(path, path)
        plates = sorted(df["ref_plate"].astype(str).unique())
        label = ",".join(plates[:3]) + ("..." if len(plates) > 3 else "")
        df["source"] = label
        references.append(df)
        log.info(f"Loaded reference {path}: {len(plates)} plate(s) [{label}]")

    check_channel_names(pd.concat([current] + references, ignore_index=True), warnings)

    consensus, diagnostics = build_consensus(current, references, warnings)

    write_outputs(consensus, diagnostics, args.output)
    warnings.write(f"{args.output}/scaling_warnings.tsv")
    log.info("Done")


if __name__ == "__main__":
    main()
