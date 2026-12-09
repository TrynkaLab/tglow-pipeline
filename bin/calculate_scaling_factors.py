#!/usr/bin/env python

"""Calculate per-plate/per-channel scaling factors and sigmoid soft-threshold
parameters from cell- and image-level intensity feature parquet files.

Python translation of scaling_script.r. See scaling_script.md for the input
format this expects (per-plate parquet directories - produced by measure_intensity
+ stage_as_plate - instead of a tglow object, channel map and control list as
input files instead of being baked into the tglow object).
"""

import argparse
import logging
import re

import numpy as np
import pandas as pd

from tglow.utils.tglow_utils import sigmoid_params
from tglow.qc.registration import filter_registration_correlation
from tglow.qc.io import load_measurements
from tglow.qc.warning_log import WarningLog

logging.basicConfig(format='%(asctime)s %(message)s')
log = logging.getLogger(__name__)
log.setLevel(logging.DEBUG)


def _warn(warnings, message, category="general", channel=None):
    """Route a warning through the WarningLog when one is in play, else just log it.

    Keeps every function below usable standalone (tests, a REPL) without having to
    construct a WarningLog first - the logging behavior is identical either way, the
    WarningLog just additionally records it for scaling_warnings.tsv.
    """
    if warnings is None:
        log.warning(message)
    else:
        warnings.warn(message, category=category, channel=channel)

REQUIRED_CHANNEL_MAP_COLS = [
    "channel",
    "name",
    "dynamic_range_feature",
    "plate_offset_feature",
    "sigmoid_lower_feature",
    "sigmoid_upper_feature",
    "sigmoid_lower_quantile",
    "sigmoid_upper_quantile",
    "control_population",
]

# Quantile (0-1) taken across a plate's control images of sigmoid_lower_feature/
# sigmoid_upper_feature to give the sigmoid's x1/x2. Required columns, but only need
# a value on rows that actually fit a sigmoid.
SIGMOID_QUANTILE_COLS = ["sigmoid_lower_quantile", "sigmoid_upper_quantile"]

# Optional channel_map columns; missing entirely or blank per-row both default to False.
TRUE_VALUES = {"true", "t", "1", "yes", "y"}

# Spellings of "not set" in a hand-written channel_map. Kept in step with
# update_channel_map.py's is_unset, which blanks these before writing the resolved
# map - repeated here because a channel_map can also reach this script unresolved,
# and because lowercase "none"/"na" survive pd.read_csv's default na_values as
# literal strings rather than arriving as NaN.
UNSET_VALUES = {"", "none", "na", "n/a", "nan", "null"}

# Columns copied wholesale by sigmoid_from_channel - the fitted curve plus the
# quantiles it was fit from, so the QC report can still draw it (tab_scaling
# needs sigmoid_x2 to set the curve's x-range).
SIGMOID_COPY_COLS = ["sigmoid_bias", "sigmoid_slope", "sigmoid_tol", "sigmoid_x1", "sigmoid_x2"]


def _to_bool(val):
    """Best-effort coercion of a channel_map cell to bool, defaulting missing/NaN to False."""
    if pd.isna(val):
        return False
    if isinstance(val, (bool, np.bool_)):
        return bool(val)
    if isinstance(val, (int, float, np.integer, np.floating)):
        return bool(val)
    return str(val).strip().lower() in TRUE_VALUES


def load_channel_map(path):
    """Load the channel map TSV and drop any ref_plate/plate columns.

    Expects update_channel_map's output, where `channel` is already a final
    index and the *_feature columns are already qualified with it
    (ch<N>__<stat>) - they are used here as literal column names.

    The channel map describes one reference plate/cycle's channel layout
    (effectively channel_indices.tsv), extended with the dynamic_range_feature/
    plate_offset_feature/sigmoid_lower_feature/sigmoid_upper_feature/
    control_population columns. It gets broadcast onto every real plate found
    in the data by build_scaling_index, so any ref_plate/plate/cycle columns it
    carries in from channel_indices.tsv (or from an unresolved channel_map) are
    dropped here (R: channel.map.orig[,-c(1,2)]).

    Three optional per-channel boolean columns are also recognized (missing
    entirely, or blank per row, both default to False):
    - skip_scaling: force scale_factor=1 for this channel regardless of what
      dynamic_range_feature/plate_offset_feature would otherwise compute.
    - skip_sigmoid: omit this channel from sigmoid_bias.txt/sigmoid_slope.txt
      entirely, regardless of whether sigmoid_lower_feature/upper are set
      (e.g. brightfield, where dynamic-range scaling is still measured but a
      sigmoid threshold isn't meaningful) - rescale_images.py already applies
      plain unweighted scaling to any channel missing from those files.
    - skip_plate_offsets: ignore the control-derived plate_offset for this
      channel (forced to 1 for every plate) -- the channel is still scaled to
      its measured dynamic range, just without cross-plate relative
      adjustment. plate_feature_mean/plate_ncells are still computed/reported.

    One further optional column, sigmoid_from_channel, names another
    channel_map row (by its `name`) whose fitted sigmoid this channel should
    borrow -- see apply_sigmoid_from_channel.

    sigmoid_lower_quantile/sigmoid_upper_quantile (required columns, 0-1) set
    which quantile of sigmoid_lower_feature/sigmoid_upper_feature across a
    plate's control images becomes the sigmoid's x1/x2 (e.g. 0.95 and 0.5 for
    the q95/median used previously). They may be blank on rows that don't fit
    a sigmoid; compute_sigmoid_params errors if a fitting row leaves them unset.
    """
    channel_map = pd.read_csv(path, sep="\t")

    missing = [c for c in REQUIRED_CHANNEL_MAP_COLS if c not in channel_map.columns]
    if missing:
        raise ValueError(f"channel_map is missing required columns: {missing}")

    for col in SIGMOID_QUANTILE_COLS:
        channel_map[col] = [_parse_quantile(v, col, name) for v, name in zip(channel_map[col], channel_map["name"])]

    channel_map = channel_map.drop(columns=["ref_plate", "plate", "cycle"], errors="ignore")
    return channel_map


def _parse_quantile(val, col, name):
    """A channel_map quantile cell as a float in [0, 1], or NaN when unset."""
    if pd.isna(val) or str(val).strip().lower() in UNSET_VALUES:
        return np.nan

    try:
        q = float(val)
    except ValueError:
        raise ValueError(f"channel_map row '{name}': {col} '{val}' is not a number - expected a quantile between 0 and 1 (e.g. 0.5 for the median)")

    if not 0 <= q <= 1:
        raise ValueError(f"channel_map row '{name}': {col} {q} is outside 0-1 - expected a quantile (e.g. 0.95, not 95)")
    return q


CHANNEL_COLUMN_RE = re.compile(r"^ch(\d+)__(.+)$")


def build_dynamic_range_channel_map(cell_df, q1):
    """Auto-build a channel_map for dynamic-range-only scaling (no channel_map/controls given).

    measure_intensity writes ch{N}__{stat} columns (N 0-indexed over the final,
    cycle-merged channel count - see channel_indices.tsv), so channel N maps
    directly to channel_indices' 0-indexed `channel`. Only dynamic_range_feature is
    populated; plate_offset_feature/sigmoid_lower_feature/sigmoid_upper_feature/
    control_population are left blank, which makes compute_plate_offsets fall
    back to plate_offset=1.0 and compute_sigmoid_params omit every channel from
    sigmoid_bias.txt/sigmoid_slope.txt without ever touching the (absent)
    controls data.
    """
    channels = sorted({
        int(m.group(1))
        for col in cell_df.columns
        for m in [CHANNEL_COLUMN_RE.match(col)]
        if m
    })

    if not channels:
        raise RuntimeError("No ch<N>__<stat> columns found in the object features - cannot auto-build a channel_map")

    rows = []
    for n in channels:
        feature = f"ch{n}__{q1}"
        if feature not in cell_df.columns:
            raise RuntimeError(
                f"--q1 '{q1}' requested but column '{feature}' is not present for channel {n} "
                f"(available stats: {sorted(m.group(2) for col in cell_df.columns for m in [CHANNEL_COLUMN_RE.match(col)] if m and int(m.group(1)) == n)})"
            )
        rows.append({
            "channel": n,
            "name": f"ch{n}",
            "dynamic_range_feature": feature,
            "plate_offset_feature": np.nan,
            "sigmoid_lower_feature": np.nan,
            "sigmoid_upper_feature": np.nan,
            "sigmoid_lower_quantile": np.nan,
            "sigmoid_upper_quantile": np.nan,
            "control_population": np.nan,
        })

    return pd.DataFrame(rows)


def get_feature_series(df, feature):
    """Extract a single feature column as a dense 1D array."""
    return df[feature].to_numpy()


def resolve_image_feature(image_df, feature, debris_min_ratio, debris_max_pct, skip_debris_removal):
    """Per-row select `feature` or its '_dbrm' (debris-removed) variant, based on that row's own debris QC.

    Debris-removed variants only exist on image_df (see
    measure_intensity_features_with_debris.build_image_features_wide) - cell-level
    features have no such variant, so this is only used for sigmoid_lower_feature/
    sigmoid_upper_feature, never dynamic_range_feature/plate_offset_feature.

    The channel checked is the one embedded in `feature`'s own column name (e.g.
    "ch2__background_mean" checks ch2__threshold_mean_ratio/debris_percentage),
    not necessarily the channel_map row's `channel` - so a channel that
    cross-references another channel's background is evaluated against that
    referenced channel's own debris metrics.

    Falls back to the bare feature (matching the pre-existing behavior) when
    skip_debris_removal is set, when no _dbrm variant exists for this feature,
    when the referenced channel's QC columns are missing, or on a per-row basis
    when that row's QC values are NaN.
    """
    bare = get_feature_series(image_df, feature)

    if skip_debris_removal:
        return bare

    dbrm_feature = f"{feature}_dbrm"
    m = CHANNEL_COLUMN_RE.match(feature)
    if dbrm_feature not in image_df.columns or m is None:
        return bare

    ratio_col = f"ch{m.group(1)}__threshold_mean_ratio"
    pct_col = f"ch{m.group(1)}__debris_percentage"
    if ratio_col not in image_df.columns or pct_col not in image_df.columns:
        return bare

    # Strictly below debris_max_pct, matching the QC report's debris tab, where an image at
    # debris_max_pct already counts as "unusually high debris"
    passes = (image_df[ratio_col] >= debris_min_ratio) & (image_df[pct_col] < debris_max_pct)
    return np.where(passes.fillna(False).to_numpy(), image_df[dbrm_feature].to_numpy(), bare)


def build_scaling_index(channel_map, plates):
    """Cross join channel_map x plates, indexed by '<plate>-<channel>'."""
    scaling_index = pd.concat(
        [channel_map.assign(ref_plate=plate) for plate in plates],
        ignore_index=True,
    )
    scaling_index.index = scaling_index["ref_plate"].astype(str) + "-" + scaling_index["channel"].astype(str)
    return scaling_index


def compute_dynamic_range(scaling_index, channel_map, cell_df, plate_col, q2, uint_max):
    """Per channel: total and per-plate quantile(q2) of the dynamic-range feature (R lines 147-168).

    dynamic_range_feature comes straight from measure_intensity's raw pixel-intensity
    columns (e.g. ch{N}__max) - dividing by uint_max here brings it onto the 0-1 scale
    scale_factor needs to be on, since rescale_stack_inplace's `stack /= factor` has no
    rescale-back-up step afterward: a raw, un-normalized scale_factor would collapse
    the image to ~0 once divided and rounded back to uint16.
    """
    plates_series = cell_df[plate_col].astype(str)

    for _, ch_row in channel_map.iterrows():
        channel = ch_row["channel"]
        feature = ch_row["dynamic_range_feature"]
        mask = scaling_index["channel"] == channel

        if pd.isna(feature):
            scaling_index.loc[mask, "max_scale_total"] = 1.0
            scaling_index.loc[mask, "max_scale_plate"] = 1.0
            continue

        values = get_feature_series(cell_df, feature)
        df = pd.DataFrame({"plate": plates_series.values, feature: values})

        scaling_index.loc[mask, "max_scale_total"] = df[feature].quantile(q2) / uint_max

        per_plate_q = df.groupby("plate")[feature].quantile(q2) / uint_max
        for plate in scaling_index.loc[mask, "ref_plate"].unique():
            if plate in per_plate_q.index:
                key = f"{plate}-{channel}"
                scaling_index.loc[key, "max_scale_plate"] = per_plate_q[plate]

    return scaling_index


def load_controls(path):
    """Load the <plate> <well> <control_type> controls TSV."""
    controls = pd.read_csv(path, sep="\t", dtype={"plate": str, "well": str})
    required = ["plate", "well", "control_type"]
    missing = [c for c in required if c not in controls.columns]
    if missing:
        raise ValueError(f"controls file is missing required columns: {missing}")
    return controls


def _merge_controls(obs, controls, plate_col, control_type=None):
    """Inner-merge controls onto obs via plate+well, returning only matching (control) rows.

    Preserves obs's original row index (merge() would otherwise reset it),
    since callers use this index to select back into the source feature dataframe.

    obs is expected to already carry a "well" column (e.g. "A01") - measure_intensity's
    parquet output always includes one, so no row/col reconstruction is needed here.

    controls may be None (no --controls given at all) - returns an empty result,
    same as a control_type that matches nothing.

    control_type, when given, is a regex matched against controls' control_type
    column with fullmatch (the whole value must match, not just a substring) -
    this is how each channel's channel_map control_population selects its own
    subset of control wells, and lets one channel reference multiple control
    types via alternation (e.g. "pos_control|neg_control"). None means no
    restriction (every row in `controls` counts) - used when a channel's
    control_population is blank, so existing channel_maps that don't set it
    keep today's behavior. A plain literal value (no regex metacharacters) is
    just an exact match, same as before.
    """
    if controls is None:
        return pd.DataFrame(index=pd.Index([]))

    df = obs.copy()
    df["plate"] = df[plate_col].astype(str)
    df["_obs_index"] = df.index

    if control_type is None:
        cur_controls = controls
    else:
        try:
            re.compile(control_type)
        except re.error as exc:
            raise ValueError(f"channel_map control_population '{control_type}' is not a valid regex: {exc}") from exc
        cur_controls = controls[controls["control_type"].astype(str).str.fullmatch(control_type)]

    merged = df.merge(cur_controls, on=["plate", "well"], how="inner", suffixes=(None, "_control"))
    merged = merged.set_index("_obs_index")
    return merged


def _controls_by_population(obs, controls, plate_col):
    """Return a memoized per-control_population _merge_controls lookup.

    Each channel_map row's control_population selects its own subset of
    control wells (NaN/blank means "every row in controls", matching
    _merge_controls' control_type=None) - memoized since multiple channels
    commonly share the same population.
    """
    cache = {}

    def get(control_population):
        key = None if pd.isna(control_population) else control_population
        if key not in cache:
            cache[key] = _merge_controls(obs, controls, plate_col, control_type=key)
        return cache[key]

    return get


def apply_skip_plate_offsets(scaling_index, channel_map):
    """Force plate_offset=1 for channels flagged skip_plate_offsets=True.

    The channel still gets scaled to its dynamic range (dynamic_range_feature),
    just without the cross-plate relative adjustment derived from control means.
    """
    if "skip_plate_offsets" not in channel_map.columns:
        return scaling_index

    for _, ch_row in channel_map.iterrows():
        if _to_bool(ch_row.get("skip_plate_offsets")):
            mask = scaling_index["channel"] == ch_row["channel"]
            scaling_index.loc[mask, "plate_offset"] = 1.0

    return scaling_index


def compute_plate_means(cur_df, feature, offset_mode, min_cells_per_well, channel, warnings):
    """Per-plate mean of `feature` over that channel's control cells.

    Returns (plate_means, ncells, nwells), each a Series indexed by plate.

    offset_mode="cell" pools every control cell on the plate - a flat mean, which is
    implicitly weighted by each well's cell count. This is the original behavior and is
    left bit-for-bit unchanged (no min_cells_per_well filtering), so it still reproduces
    pre-existing scaling factors exactly.

    offset_mode="well" (the default) averages within each control well first, then across
    well means. The well is the experimental unit - control_list defines controls per well -
    so cells within a well are pseudoreplicates rather than independent samples of the
    plate's brightness. Whenever real well-to-well variation exists (seeding density, edge
    effects, pipetting, position - i.e. always, in practice) the two-stage mean is the
    lower-variance estimator, and the gap widens as cell counts become unequal: the flat
    mean's between-well variance term is sum(n_w^2)/sum(n_w)^2, minimised only at equal
    n_w, where the two-stage version pins it at 1/n_wells. A single dense well can
    otherwise dominate a plate's mean, which feeds straight into plate_offset and, through
    k = max_scale_plate/plate_feature_mean, into the pooled cross-batch scale - where
    k_overall is a max, so one unstable plate sets the scale for every batch in the pool.

    The one regime where the flat mean wins is wells being genuinely exchangeable, since
    then cell-count weighting is the correct weighting and averaging well means throws
    information away. min_cells_per_well closes the matching failure mode - a well with a
    handful of cells otherwise carries the same weight as one with thousands.
    """
    valid = cur_df.dropna(subset=[feature])

    if valid.empty:
        empty = pd.Series(dtype=float)
        return empty, empty, empty

    if offset_mode == "cell":
        return (valid.groupby("plate")[feature].mean(),
                valid.groupby("plate").size(),
                valid.groupby("plate")["well"].nunique())

    well_stats = valid.groupby(["plate", "well"])[feature].agg(["mean", "size"])

    sparse = well_stats[well_stats["size"] < min_cells_per_well]
    if not sparse.empty:
        _warn(warnings,
              f"channel {channel}: dropped {len(sparse)} control well(s) with fewer than "
              f"{min_cells_per_well} cells from the plate offset mean "
              f"({sorted(f'{p}:{w}' for p, w in sparse.index)})",
              category="sparse_control_wells", channel=channel)

    kept = well_stats[well_stats["size"] >= min_cells_per_well]

    dropped_plates = set(well_stats.index.get_level_values("plate")) - set(kept.index.get_level_values("plate"))
    for plate in sorted(dropped_plates):
        _warn(warnings,
              f"channel {channel}: plate {plate} has no control well with at least "
              f"{min_cells_per_well} cells - it gets no plate offset (defaults to 1.0)",
              category="no_usable_control_wells", channel=channel)

    if kept.empty:
        empty = pd.Series(dtype=float)
        return empty, empty, empty

    # ncells counts only the cells that actually contributed, so it stays consistent with
    # the estimate it describes (identical to the old number whenever nothing was dropped).
    return (kept.groupby("plate")["mean"].mean(),
            kept.groupby("plate")["size"].sum(),
            kept.groupby("plate").size())


def compute_plate_offsets(scaling_index, channel_map, cell_df, controls, plate_col, warnings=None,
                          offset_mode="well", min_cells_per_well=10):
    """Per channel: plate offsets from control-cell means (R lines 173-224).

    controls is the raw <plate> <well> <control_type> dataframe (or None) -
    each channel's control_population selects its own subset of control
    wells to average, rather than every channel sharing one global set.

    offset_mode/min_cells_per_well control how each plate's mean is estimated -
    see compute_plate_means.
    """
    controls_for = _controls_by_population(cell_df, controls, plate_col)

    for _, ch_row in channel_map.iterrows():
        channel = ch_row["channel"]
        feature = ch_row["plate_offset_feature"]
        mask = scaling_index["channel"] == channel

        if pd.isna(feature):
            scaling_index.loc[mask, "plate_feature_mean"] = np.nan
            scaling_index.loc[mask, "plate_offset"] = 1.0
            continue

        control_population = ch_row.get("control_population")
        controls_merged = controls_for(control_population)

        if controls_merged.empty and controls is not None and not pd.isna(control_population):
            _warn(warnings, f"channel {channel}: no control wells match control_population pattern '{control_population}'",
                  category="no_control_wells", channel=channel)

        values = get_feature_series(cell_df, feature)
        cur_df = pd.DataFrame({
            "plate": cell_df[plate_col].astype(str).values,
            # Needed for the well-level two-stage mean. measure_intensity's parquet always
            # carries a well column (see _merge_controls), which is what the controls join
            # above matched on, so it is guaranteed present here.
            "well": cell_df["well"].astype(str).values,
            feature: values,
        }, index=cell_df.index).loc[controls_merged.index]

        plate_means, ncells, nwells = compute_plate_means(
            cur_df, feature, offset_mode, min_cells_per_well, channel, warnings)

        # A plate with no plate mean falls back to plate_offset = 1.0 below, i.e. it is treated
        # as the dimmest plate. compute_plate_means already warns for plates whose control wells
        # were all too sparse; warn here for the plates it never saw, so wrong scaling is never
        # silent. Not for skip_plate_offsets channels, where 1.0 is the intended value
        if not _to_bool(ch_row.get("skip_plate_offsets")):
            pop_desc = "" if pd.isna(control_population) else f" (control_population '{control_population}')"
            plates_with_controls = set(cur_df["plate"])
            plates_with_values = set(cur_df.dropna(subset=[feature])["plate"])
            for plate in sorted(set(scaling_index.loc[mask, "ref_plate"].astype(str)) - set(plate_means.index)):
                if plate not in plates_with_controls:
                    reason = f"has no control wells{pop_desc}"
                elif plate not in plates_with_values:
                    reason = f"has control wells{pop_desc}, but none of their cells have a value for {feature}"
                else:
                    continue  # sparse control wells, already warned by compute_plate_means
                _warn(warnings,
                      f"channel {channel}: plate {plate} {reason} - plate offset defaults to 1.0, "
                      f"so it is scaled as the dimmest plate",
                      category="no_control_wells_for_plate", channel=channel)

        if plate_means.empty:
            continue

        plate_offset = plate_means / plate_means.min()

        for plate, mean_val in plate_means.items():
            key = f"{plate}-{channel}"
            scaling_index.loc[key, "plate_feature_mean"] = mean_val
            scaling_index.loc[key, "plate_offset"] = plate_offset[plate]
            scaling_index.loc[key, "plate_ncells"] = ncells.get(plate, 0)
            scaling_index.loc[key, "plate_nwells"] = nwells.get(plate, 0)

    # Stamped on every row so a scaling_index.tsv is self-describing: k values computed
    # under different estimators are not comparable, so consensus_scaling_factors refuses
    # to pool indices whose offset_mode disagrees.
    scaling_index["offset_mode"] = offset_mode

    # If plate_offset is NA (no control cells for that plate/channel), default to 1
    scaling_index["plate_offset"] = scaling_index["plate_offset"].fillna(1.0)

    # skip_plate_offsets: keep plate_feature_mean/plate_ncells (still measured/reported),
    # but ignore the offset when deriving the scale factor below -- each plate's scale
    # factor then reflects only its own dynamic range, with no cross-plate adjustment.
    scaling_index = apply_skip_plate_offsets(scaling_index, channel_map)

    # Normalize the base plate scale
    scaling_index["max_scale_plate_norm"] = scaling_index["max_scale_plate"] / scaling_index["plate_offset"]

    # Base scale: highest normalized saturation point per channel
    for channel in scaling_index["channel"].unique():
        mask = scaling_index["channel"] == channel
        scaling_index.loc[mask, "base_scale"] = scaling_index.loc[mask, "max_scale_plate_norm"].max()

    scaling_index["scale_factor"] = scaling_index["base_scale"] * scaling_index["plate_offset"]
    scaling_index["scale_factor"] = scaling_index["scale_factor"].fillna(1.0)

    return scaling_index


def apply_skip_scaling(scaling_index, channel_map):
    """Force scale_factor=1 (no scaling applied) for channels flagged skip_scaling=True.

    Overrides whatever was computed from dynamic_range_feature/plate_offset_feature,
    for channels (e.g. brightfield) that get measured like any other channel but
    should not have a scale factor applied.
    """
    if "skip_scaling" not in channel_map.columns:
        return scaling_index

    for _, ch_row in channel_map.iterrows():
        if _to_bool(ch_row.get("skip_scaling")):
            mask = scaling_index["channel"] == ch_row["channel"]
            scaling_index.loc[mask, "scale_factor"] = 1.0

    return scaling_index


def compute_sigmoid_params(scaling_index, channel_map, image_df, controls, plate_col, sigmoid_tol,
                            skip_sigmoid=False, debris_min_ratio=2.0, debris_max_pct=10.0, skip_debris_removal=False,
                            warnings=None, sigmoid_inputs=None):
    """Per channel: fit sigmoid bias/slope from control-image lower/upper quantiles (R lines 236-292).

    sigmoid_inputs, when given, is a list that each fitted channel's per-image
    lower/upper values (exactly what x1/x2 are the quantiles of) get appended to,
    for sigmoid_inputs.tsv and the QC report's density plots.

    The fitted bias/slope are in RAW intensity units, because that's what they
    get applied to: rescale_stack_inplace evaluates sigmoid(stack[channel], ...)
    against the stack's own uint16 pixel values. measure_intensity reports raw
    pixel values too, so the quantiles below are used as-is.

    Deliberately NOT scaled by uint_max, unlike the R original (scaling_script.r
    line 278). There the same features came from CellProfiler, which normalizes
    images to 0-1, so the multiply converted them back to raw units; porting it
    to measure_intensity's already-raw columns inflated x1/x2 by 65535x, which
    put the whole curve far to the right of any real pixel value - the weight
    pinned at ~tol for every intensity, making `stack /= (weight * (factor - 1) + 1)`
    divide by ~1 and silently leaving every sigmoid channel unscaled.

    uint_max is still used for the cell-level dynamic range (compute_dynamic_range),
    which does need the 0-1 conversion - see its docstring.

    controls is the raw <plate> <well> <control_type> dataframe (or None) -
    each channel's control_population selects its own subset of control
    wells, rather than every channel sharing one global set.

    skip_sigmoid (global, from --skip_sigmoid) omits every channel from
    sigmoid_bias.txt/sigmoid_slope.txt regardless of sigmoid_lower_feature/
    upper - the per-channel channel_map `skip_sigmoid` column still works
    independently of this for finer-grained control.

    Channels that are omitted this way are left as NaN in the sigmoid_bias/
    sigmoid_slope columns rather than given a fabricated "always ~1" curve -
    _write_channel_value_file drops NaN rows, and rescale_images.py already
    treats a channel missing from those files as plain unweighted scaling, so
    the net effect is identical without writing numbers that look like a real
    fit.

    sigmoid_lower_feature/upper_feature are resolved per-row through
    resolve_image_feature: an image's debris-removed ("_dbrm") variant is used
    whenever that image's own debris_min_ratio/debris_max_pct QC passes for the
    referenced channel, falling back to the bare feature otherwise -
    skip_debris_removal forces the bare feature unconditionally (see
    resolve_image_feature's docstring).
    """
    # Ensure the columns exist even if every channel below is omitted (e.g. no
    # channel_map given at all), so downstream .isna()/_write_channel_value_file
    # calls don't KeyError on a never-created column.
    scaling_index["sigmoid_bias"] = scaling_index.get("sigmoid_bias", np.nan)
    scaling_index["sigmoid_slope"] = scaling_index.get("sigmoid_slope", np.nan)

    controls_for = _controls_by_population(image_df, controls, plate_col)

    for _, ch_row in channel_map.iterrows():
        channel = ch_row["channel"]
        lower_feature = ch_row["sigmoid_lower_feature"]
        upper_feature = ch_row["sigmoid_upper_feature"]
        mask = scaling_index["channel"] == channel

        if skip_sigmoid or pd.isna(lower_feature) or _to_bool(ch_row.get("skip_sigmoid")):
            # No feature set, or sigmoid explicitly disabled (e.g. brightfield):
            # leave sigmoid_bias/slope unset for this channel - see docstring.
            continue

        lower_quantile = ch_row["sigmoid_lower_quantile"]
        upper_quantile = ch_row["sigmoid_upper_quantile"]
        if pd.isna(lower_quantile) or pd.isna(upper_quantile):
            raise ValueError(f"channel {channel} ('{ch_row['name']}') fits a sigmoid but sigmoid_lower_quantile/sigmoid_upper_quantile "
                             f"are not both set (got {lower_quantile}/{upper_quantile}) - set them, or set skip_sigmoid")

        control_population = ch_row.get("control_population")
        controls_merged = controls_for(control_population)

        if controls_merged.empty and controls is not None and not pd.isna(control_population):
            _warn(warnings, f"channel {channel}: no control wells match control_population pattern '{control_population}'",
                  category="no_control_wells", channel=channel)

        lower_values = resolve_image_feature(image_df, lower_feature, debris_min_ratio, debris_max_pct, skip_debris_removal)
        upper_values = resolve_image_feature(image_df, upper_feature, debris_min_ratio, debris_max_pct, skip_debris_removal)

        cur_df = pd.DataFrame({
            "plate": image_df[plate_col].astype(str).values,
            "lower": lower_values,
            "upper": upper_values,
        }, index=image_df.index).loc[controls_merged.index]

        if sigmoid_inputs is not None:
            rows = cur_df.assign(channel=channel)
            for col in ["well", "field"]:
                if col in image_df.columns:
                    rows[col] = image_df.loc[cur_df.index, col].values
            sigmoid_inputs.append(rows)

        # Raw intensity units - see this function's docstring on why uint_max isn't applied.
        lower_q = cur_df.groupby("plate")["lower"].quantile(lower_quantile)
        upper_q = cur_df.groupby("plate")["upper"].quantile(upper_quantile)

        for plate in lower_q.index:
            x1 = lower_q[plate]
            x2 = upper_q.get(plate, np.nan)
            if pd.isna(x1) or pd.isna(x2):
                continue

            key = f"{plate}-{channel}"
            scaling_index.loc[key, "sigmoid_x1"] = x1
            scaling_index.loc[key, "sigmoid_x2"] = x2

            # x2 <= x1 puts the background at or above the foreground, giving an inverted curve
            # (or a division by zero at equality) - a bad fit, left unset for fill_missing_sigmoid
            if x2 <= x1:
                continue

            par = sigmoid_params(x1, x2, tol=sigmoid_tol)
            scaling_index.loc[key, "sigmoid_bias"] = par["bias"]
            scaling_index.loc[key, "sigmoid_slope"] = par["slope"]
            scaling_index.loc[key, "sigmoid_tol"] = par["tol"]

    return scaling_index


def _sigmoid_source_name(ch_row):
    """A channel_map row's sigmoid_from_channel as a stripped name, or None when unset.

    Unset covers the UNSET_VALUES sentinels as well as NaN - otherwise "none" is
    taken as a channel name, matches nothing, and the row is rejected as pointing
    at a channel that does not exist.
    """
    val = ch_row.get("sigmoid_from_channel")
    if pd.isna(val):
        return None

    text = str(val).strip()
    return None if text.lower() in UNSET_VALUES else text


def apply_sigmoid_from_channel(scaling_index, channel_map, skip_sigmoid=False, warnings=None):
    """Copy another channel's fitted sigmoid onto every channel setting sigmoid_from_channel.

    sigmoid_from_channel names another channel_map row by its `name` column.
    That row's sigmoid is copied per plate, so each plate keeps its own curve.

    This exists for mask-derived channels (the `N:in`/`N:ex` rows split out of a
    masking channel - see update_channel_map): everything outside the mask is
    zeroed, so their background is essentially zero and sigmoid_lower_feature
    has nothing meaningful to measure. Borrowing the source channel's curve
    gives them a sensible soft threshold instead of a fit on an empty background.

    Only the sigmoid is borrowed (SIGMOID_COPY_COLS) - scale_factor,
    plate_offset, base_scale and the max_scale_* columns are untouched, so the
    channel is still scaled to its own measured dynamic range.

    A row may also set sigmoid_lower_feature/sigmoid_upper_feature; that fit
    runs first and is then overwritten, i.e. sigmoid_from_channel wins.
    Chaining (pointing at a channel that itself borrows) is rejected - point
    every borrower at the original.
    """
    if skip_sigmoid or "sigmoid_from_channel" not in channel_map.columns:
        return scaling_index

    # compute_sigmoid_params only creates sigmoid_tol/x1/x2 implicitly, inside its
    # per-plate loop, so they are absent entirely when nothing was fitted.
    for col in SIGMOID_COPY_COLS:
        scaling_index[col] = scaling_index.get(col, np.nan)

    channels_by_name = channel_map.groupby("name")["channel"].apply(list)
    sources_by_name = {row["name"]: _sigmoid_source_name(row) for _, row in channel_map.iterrows()}

    for _, ch_row in channel_map.iterrows():
        source_name = _sigmoid_source_name(ch_row)
        if source_name is None:
            continue

        channel = ch_row["channel"]

        if _to_bool(ch_row.get("skip_sigmoid")):
            raise ValueError(f"channel {channel} sets both sigmoid_from_channel='{source_name}' and skip_sigmoid=true")
        if source_name == ch_row["name"]:
            raise ValueError(f"channel {channel} sigmoid_from_channel='{source_name}' references itself")
        if source_name not in channels_by_name.index:
            raise ValueError(
                f"channel {channel} sigmoid_from_channel='{source_name}' is not a channel_map name "
                f"(available: {sorted(channels_by_name.index)})"
            )
        if len(channels_by_name[source_name]) > 1:
            raise ValueError(
                f"channel {channel} sigmoid_from_channel='{source_name}' is ambiguous: "
                f"{len(channels_by_name[source_name])} channel_map rows share that name"
            )
        if sources_by_name.get(source_name) is not None:
            raise ValueError(
                f"channel {channel} sigmoid_from_channel='{source_name}' points at a channel that itself "
                f"borrows a sigmoid - chaining is not supported, reference the original channel instead"
            )

        source_channel = channels_by_name[source_name][0]
        copied = 0

        for plate in scaling_index.loc[scaling_index["channel"] == channel, "ref_plate"].unique():
            source_key = f"{plate}-{source_channel}"
            if source_key not in scaling_index.index:
                continue
            scaling_index.loc[f"{plate}-{channel}", SIGMOID_COPY_COLS] = scaling_index.loc[source_key, SIGMOID_COPY_COLS].to_numpy()
            copied += int(pd.notna(scaling_index.loc[source_key, "sigmoid_slope"]))

        if copied:
            log.info(f"channel {channel}: using channel {source_channel} ('{source_name}') sigmoid on {copied} plate(s)")
        else:
            _warn(warnings, f"channel {channel}: sigmoid_from_channel='{source_name}' has no fitted sigmoid on any plate, nothing to copy",
                  category="sigmoid_source_unfitted", channel=channel)

    return scaling_index


def fill_missing_sigmoid(scaling_index, warnings=None):
    """Hotfix: fill missing sigmoid slope/bias with the mean of the channel's fitted plates (R lines 294-307).

    Only channels with at least one fitted plate are filled, so a channel deliberately left
    unfitted (no sigmoid features, skip_sigmoid, dynamic-range-only scaling) stays NaN and is
    dropped from sigmoid_bias.txt/sigmoid_slope.txt as intended. Filled plates are warned about
    under two categories: sigmoid_inverted for a fit that came out inverted (x2 <= x1, see
    compute_sigmoid_params - a bad fit), and sigmoid_filled_from_mean for a plate with no fit at
    all, typically because it has no control samples.
    """
    slope = scaling_index["sigmoid_slope"]
    if "sigmoid_x1" in scaling_index.columns and "sigmoid_x2" in scaling_index.columns:
        inverted = slope.isna() & (scaling_index["sigmoid_x2"] <= scaling_index["sigmoid_x1"])
    else:
        inverted = pd.Series(False, index=scaling_index.index)

    for channel in scaling_index["channel"].unique():
        channel_mask = scaling_index["channel"] == channel
        fitted = channel_mask & slope.notna()
        bad = channel_mask & inverted

        if bad.any():
            plates = sorted(scaling_index.loc[bad, "ref_plate"].astype(str))
            outcome = ("using the mean of the channel's other plates instead" if fitted.any()
                       else "no plate has a usable fit, so this channel gets plain unweighted scaling")
            _warn(warnings,
                  f"channel {channel}: inverted sigmoid (x2 <= x1, background quantile at or above the "
                  f"foreground median) on plate(s) {plates} - {outcome}",
                  category="sigmoid_inverted", channel=channel)

        if fitted.any():
            selector = channel_mask & slope.isna()

            # Missing for any other reason than an inverted fit - no control samples on that plate
            unfitted = selector & ~inverted
            if unfitted.any():
                plates = sorted(scaling_index.loc[unfitted, "ref_plate"].astype(str))
                _warn(warnings,
                      f"channel {channel}: no sigmoid fit on plate(s) {plates}, likely missing control "
                      f"samples - using the mean of the channel's fitted plates instead",
                      category="sigmoid_filled_from_mean", channel=channel)

            scaling_index.loc[selector, "sigmoid_slope"] = scaling_index.loc[fitted, "sigmoid_slope"].mean()
            scaling_index.loc[selector, "sigmoid_bias"] = scaling_index.loc[fitted, "sigmoid_bias"].mean()

    return scaling_index


def compute_channel_medians(scaling_index):
    """Per-channel median sigmoid slope/bias, broadcast to all plates of that channel (R lines 309-318)."""
    for channel in scaling_index["channel"].unique():
        mask = scaling_index["channel"] == channel
        scaling_index.loc[mask, "sigmoid_slope_mean"] = scaling_index.loc[mask, "sigmoid_slope"].median()
        scaling_index.loc[mask, "sigmoid_bias_mean"] = scaling_index.loc[mask, "sigmoid_bias"].median()

    return scaling_index


def _write_channel_value_file(scaling_index, column, path):
    """Write '<plate>_ch<channel>=<value>' tokens, space separated on one line (R lines 322-334).

    Rows where `column` is NaN (e.g. a channel omitted from sigmoid fitting -
    see compute_sigmoid_params) are dropped rather than serialized as the
    literal string "nan", so the file only ever contains real values - it may
    end up empty, which rescale_images.py already treats the same as every
    channel being absent (plain unweighted scaling).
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


SIGMOID_INPUT_COLS = ["plate", "channel", "well", "field", "lower", "upper"]


def write_sigmoid_inputs(sigmoid_inputs, output_dir):
    """Write the per-image lower/upper values behind each plate's x1/x2 (one row per control image per fitted channel).

    Always written, header-only when no channel fit a sigmoid, so the file exists whenever this step ran.
    """
    if sigmoid_inputs:
        df = pd.concat(sigmoid_inputs, ignore_index=True)
    else:
        df = pd.DataFrame(columns=SIGMOID_INPUT_COLS)
    df = df.reindex(columns=SIGMOID_INPUT_COLS)
    df.to_csv(f"{output_dir}/sigmoid_inputs.tsv", sep="\t", index=False)


def write_outputs(scaling_index, output_dir):
    scaling_index.to_csv(f"{output_dir}/scaling_index.tsv", sep="\t", index=True, index_label="scaling_key")
    _write_channel_value_file(scaling_index, "scale_factor", f"{output_dir}/scaling_factors.txt")
    _write_channel_value_file(scaling_index, "sigmoid_bias", f"{output_dir}/sigmoid_bias.txt")
    _write_channel_value_file(scaling_index, "sigmoid_slope", f"{output_dir}/sigmoid_slope.txt")


def main():
    parser = argparse.ArgumentParser(
        description="Calculate per-plate/per-channel scaling factors and sigmoid parameters "
                    "from cell- and image-level intensity feature parquet files."
    )
    parser.add_argument("--input", required=True, help="Directory of per-plate subdirs, each holding that plate's object_features.parquet/image_features.parquet (as produced by measure_intensity + stage_as_plate)")
    parser.add_argument("--channel_map", default=None, help="TSV describing the channel layout, extended with dynamic_range_feature/plate_offset_feature/sigmoid_lower_feature/sigmoid_upper_feature/sigmoid_lower_quantile/sigmoid_upper_quantile/control_population columns. If omitted, a dynamic-range-only channel_map is auto-built from --q1")
    parser.add_argument("--controls", default=None, help="TSV with <plate> <well> <control_type> columns. If omitted, plate-offset correction is skipped (plate_offset=1.0 for every channel/plate)")
    parser.add_argument("--output", required=True, help="Output directory")
    parser.add_argument("--q1", default=None, help="Per-cell/image feature stat suffix (e.g. 'q99.9999') used to auto-build a channel_map's dynamic_range_feature when --channel_map is omitted")
    parser.add_argument("--q2", type=float, default=0.99, help="Quantile (0-1) used for dynamic range")
    parser.add_argument("--skip_sigmoid", action="store_true", help="Skip sigmoid fitting globally and apply the raw scale factor (dynamic range * plate offset) instead")
    parser.add_argument("--sigmoid_tol", type=float, default=1e-3, help="Sigmoid tolerance for scale_lower/upper fit")
    parser.add_argument("--skip_debris_removal", action="store_true", help="Always use the bare (non-debris-removed) image feature for sigmoid fitting, ignoring debris_min_ratio/debris_max_pct")
    parser.add_argument("--debris_min_ratio", type=float, default=2.0, help="Minimum ch<N>__threshold_mean_ratio for an image to use that channel's _dbrm feature variant in sigmoid fitting")
    parser.add_argument("--debris_max_pct", type=float, default=10.0, help="ch<N>__debris_percentage must be below this for an image to use that channel's _dbrm feature variant in sigmoid fitting")
    parser.add_argument("--uint_max", type=int, default=65535, help="Max value of the raw intensity range, used to put the cell-level dynamic range on a 0-1 scale. Does not apply to the sigmoid fit, which stays in raw intensity units")
    parser.add_argument("--offset_mode", choices=["well", "cell"], default="well",
                        help="How each plate's control mean is estimated for the plate offset. 'well' (default) "
                             "averages within each control well then across wells - the well is the experimental "
                             "unit, so this is the lower-variance estimator whenever wells differ. 'cell' pools "
                             "every control cell, implicitly weighting by cell count (the original behaviour)")
    parser.add_argument("--min_cells_per_well", type=int, default=10,
                        help="Control wells with fewer cells than this are dropped from the plate offset mean. "
                             "Only applies to --offset_mode well, where a sparse well would otherwise carry the "
                             "same weight as a dense one")
    parser.add_argument("--plate_col", default="plate")
    parser.add_argument("--registration_threshold", type=float, default=0.6, help="Minimum registration correlation an object's matching columns must all meet to be kept")
    parser.add_argument("--registration_feature_pattern", default="registration_corr", help="Substring used to find per-channel-pair registration correlation columns in object_features")
    args = parser.parse_args()

    # Collected alongside the normal logging and written to scaling_warnings.tsv, so the
    # QC report can surface them next to the factors instead of them dying in .command.err.
    warnings = WarningLog("calculate_scaling_factors")

    cell_df = load_measurements(args.input, "object_features")
    image_df = load_measurements(args.input, "image_features")

    cell_df = filter_registration_correlation(cell_df, args.registration_feature_pattern, args.registration_threshold)

    if args.channel_map is not None:
        channel_map = load_channel_map(args.channel_map)
    else:
        if not args.q1:
            raise RuntimeError("--q1 is required when --channel_map is omitted (dynamic-range-only mode)")
        channel_map = build_dynamic_range_channel_map(cell_df, args.q1)

    # controls stays None when --controls is omitted - compute_plate_offsets
    # then falls back to plate_offset=1.0, and compute_sigmoid_params's
    # control-quantile merge comes back empty, leaving sigmoid_bias/slope
    # unset (omitted from sigmoid_bias.txt/sigmoid_slope.txt) for every
    # channel, even one with plate_offset_feature/sigmoid_lower_feature set
    # in an explicit channel_map.
    controls = load_controls(args.controls) if args.controls is not None else None

    plates = sorted(set(cell_df[args.plate_col].astype(str)) | set(image_df[args.plate_col].astype(str)))
    log.info(f"Found {len(plates)} plates: {plates}")

    scaling_index = build_scaling_index(channel_map, plates)

    scaling_index = compute_dynamic_range(scaling_index, channel_map, cell_df, args.plate_col, args.q2, args.uint_max)

    # Each channel's control_population picks its own subset of control wells
    # from `controls` (blank population means every control well counts).
    scaling_index = compute_plate_offsets(scaling_index, channel_map, cell_df, controls, args.plate_col, warnings,
                                           args.offset_mode, args.min_cells_per_well)
    scaling_index = apply_skip_scaling(scaling_index, channel_map)

    sigmoid_inputs = []
    scaling_index = compute_sigmoid_params(scaling_index, channel_map, image_df, controls, args.plate_col, args.sigmoid_tol,
                                            args.skip_sigmoid, args.debris_min_ratio, args.debris_max_pct, args.skip_debris_removal,
                                            warnings, sigmoid_inputs)

    # Before fill_missing_sigmoid, so a borrowing channel inherits its source's exact
    # per-plate NaN pattern and the mean-fill hotfix below then treats the two identically
    # (same channel mean), rather than warning about a channel that was never fitted.
    scaling_index = apply_sigmoid_from_channel(scaling_index, channel_map, args.skip_sigmoid, warnings)

    scaling_index = fill_missing_sigmoid(scaling_index, warnings)
    scaling_index = compute_channel_medians(scaling_index)

    write_outputs(scaling_index, args.output)
    write_sigmoid_inputs(sigmoid_inputs, args.output)
    warnings.write(f"{args.output}/scaling_warnings.tsv")
    log.info("Done")


if __name__ == "__main__":
    main()
