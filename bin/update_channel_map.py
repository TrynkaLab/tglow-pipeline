#!/usr/bin/env python

"""Resolve a channel_map's cycle/original-channel numbering into final indices.

A user-authored channel_map (see calculate_scaling_factors.py) names channels
by imaging cycle plus the original, per-plate channel number the main manifest
uses - rather than the final, cycle-merged index the finalized
images actually use. This script resolves that against `finalize`'s own
channel_indices.tsv (the authoritative record of cycle-merge and mask
inclusive/exclusive ordering - see
tglow-core's ProcessedImageProvider.build_channel_index) and produces:

- updated_channel_map.tsv: the same channel_map, with `channel` replaced by
  the resolved final 0-indexed id and each *_feature column qualified with
  that channel (`max` -> `ch4__max`) - what calculate_scaling_factors.py and
  build_dynamic_range_channel_map already expect.
- intensity_mask.txt: a ready-to-use `--intensity-mask` value for
  measure_intensity_features_with_debris.py, covering every final channel
  (not just the ones named in channel_map - missing ones default to "cell").
- measure_intensity_extra_args.txt: a ready-to-use string of
  `--ref-nucl-channel/--qry-nucl-channel` flags for the
  same script, resolved from the manifest's cp_nucl_channel and (if given)
  the registration manifest's reference/query plate pairing.

channel_map's `channel` column accepts a plain original channel number (e.g.
"3"), or that number suffixed with ":in"/":ex" (e.g. "3:in") to reference the
inclusive/exclusive channel demultiplexed from masking channel 3. A `cycle`
column says which imaging cycle each row's channel number belongs to - 1 is
the reference cycle, 2 the first merged query cycle, and so on, matching
channel_indices.tsv's own `cycle` column. An optional `measure_in` column
(`cell` or `nucleus`, default `cell`) drives --intensity-mask; blank or an
UNSET_VALUES sentinel means `cell`, so a channel that is neither measured nor
scaled can be written as "none" straight across the row.

The four *_feature columns name just the measured statistic (`max`,
`background_mean`, ...). Since measure_intensity writes its measurements as
ch<final>__<stat> columns, and the final index isn't knowable up front, each
value is prefixed with its own row's resolved channel here. Writing a value
out in full (`ch0__background_mean`) opts out, which is how a row points at
another channel's feature on purpose - see prefix_feature.

Every optional column accepts the UNSET_VALUES sentinels ("none", "na", ...)
as spellings of blank, matching validateInputs.nf's own BLANKISH check, and
all of them are written out as a real NA - both this script's consumers test
these columns with pd.isna().

Keying the channel_map by cycle rather than by plate is what lets one map cover
a whole run: with several independent reference-plate groups (e.g. one per
imaging batch) every group has its own cycle 1, cycle 2, ..., so a single set
of rows resolves for all of them. build_channel_lookups checks the groups
actually agree on the resulting final indices rather than assuming it.

Scope: any number of merged query plates per reference-plate group - each
query cycle's registration channel is resolved and passed as a
comma-separated --qry-nucl-channel list, so measure_intensity reports one
ch{ref}_ch{qry}__registration_corr column per query cycle. A run can still
have multiple independent reference-plate groups (e.g. one per imaging
batch) - --channel_indices accepts one channel_indices.tsv per group, and
every group is required to resolve to the *same* ref channel and query
channel list, since these are only ever passed to measure_intensity once for
the whole run (applied globally to every well regardless of group).

All reference-plate groups in a run must share the same channel/mask layout -
the same requirement calculate_scaling_factors.py's channel_map makes (one
channel_map is broadcast across every plate). Cycle keying means a mismatch is
caught here rather than silently mis-assigning a channel.
"""

import argparse
import logging
import re

import pandas as pd

logging.basicConfig(format='%(asctime)s %(message)s')
log = logging.getLogger(__name__)
log.setLevel(logging.DEBUG)

REQUIRED_CHANNEL_MAP_COLS = [
    "cycle",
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

# Numeric columns passed through unchanged, apart from an unset value becoming a real NA.
# calculate_scaling_factors.py parses and range-checks them.
QUANTILE_COLS = [
    "sigmoid_lower_quantile",
    "sigmoid_upper_quantile",
]

NO_REGISTRATION_MANIFEST = "NO_REGISTRATION_MANIFEST"
NO_CHANNEL_MAP = "NO_CHANNEL_MAP"

# Columns naming a measured intensity feature, qualified with the row's own resolved
# channel by prefix_feature below.
FEATURE_COLS = [
    "dynamic_range_feature",
    "plate_offset_feature",
    "sigmoid_lower_feature",
    "sigmoid_upper_feature",
]

# Columns naming something (a control population, another channel_map row) rather than
# a measured feature. They are never channel-qualified, but an unset value still has to
# reach the updated map as a real NA - both consumers in calculate_scaling_factors.py
# test them with pd.isna(), and a literal "none" is a name that matches nothing.
NAME_COLS = [
    "control_population",
    "sigmoid_from_channel",
]

CHANNEL_PREFIX_RE = re.compile(r"^ch\d+__")


def parse_channel_ref(value):
    """Parse a channel_map `channel` cell into (orig_channel, suffix).

    "2" -> (2, None); "2:in" -> (2, "in"); "2:ex" -> (2, "ex"). Both the
    manifest convention and channel_indices.tsv are 0-indexed, so orig_channel
    is returned unchanged.
    """
    parts = str(value).split(":")

    if len(parts) == 1:
        orig_channel, suffix = parts[0], None
    elif len(parts) == 2:
        orig_channel, suffix = parts
        suffix = suffix.strip().lower()
        if suffix not in {"in", "ex"}:
            raise ValueError(f"Invalid channel suffix '{suffix}' in '{value}'. Expected ':in' or ':ex'.")
    else:
        raise ValueError(f"Invalid channel spec '{value}'. Expected 'N', 'N:in', or 'N:ex'.")

    return int(orig_channel), suffix


# Spellings of "not set" in a hand-written manifest/channel_map cell. Mirrors
# validateInputs.nf's BLANKISH/SENTINEL, which is what the Nextflow-side checks already
# accept, minus "false" - a channel deliberately named "false" is far-fetched, but
# silently reading it as "unset" is worse than the inconsistency.
UNSET_VALUES = {"", "none", "na", "n/a", "nan", "null"}


def is_unset(value):
    """True for a manifest cell meaning 'not set' - blank, NaN, or an UNSET_VALUES sentinel."""
    return value is None or pd.isna(value) or str(value).strip().lower() in UNSET_VALUES


def norm_key(value, key_col):
    """Normalize a lookup key so channel_map and channel_indices spellings compare equal.

    Cycle numbers are normalized through int (so "1", 1 and 1.0 all key the
    same); plate names are left alone beyond stripping, since a plate could
    legitimately be named something like "01".
    """
    text = str(value).strip()
    if key_col != "cycle":
        return text
    try:
        return str(int(float(text)))
    except ValueError:
        raise ValueError(f"cycle must be a whole number (1 = the reference cycle), got '{text}'") from None


def _put(lookup, key, value, key_col):
    """Insert into a lookup, erroring when an existing entry disagrees.

    Keys collide across reference-plate groups when keying by cycle - every
    group has its own cycle 1, cycle 2, ... - and that is the point: one
    channel_map is broadcast across every group, so they have to agree on which
    final channel a given cycle/channel pair means. Plate keys never collide,
    so this is a no-op for those.
    """
    if lookup.setdefault(key, value) != value:
        ref = f"{key_col} {key[0]} channel {key[1]}" + (f":{key[2]}" if len(key) > 2 else "")
        raise ValueError(
            f"channel_indices.tsv files disagree on the final channel for {ref}: "
            f"{lookup[key]} vs {value}. Every reference-plate group must share the same "
            f"channel/mask layout for one channel_map to cover the whole run."
        )


def build_channel_lookups(channel_indices, key_col="cycle"):
    """Build (base_lookup, mask_lookup) from a channel_indices.tsv dataframe.

    key_col is "cycle" for resolving channel_map rows, or "plate" for resolving
    the manifests' own nucleus channels (which name plates, not cycles).

    base_lookup[(key, orig_channel)] -> final channel id, for genuine cycle
    channels (orig_channel is that channel's raw, per-plate index).

    mask_lookup[(key, base_final_channel, "in"|"ex")] -> final channel id,
    for the synthetic inclusive/exclusive rows appended after masking. Their
    own `orig_channel` is the base channel's *final* id, not a raw per-plate
    index (see ProcessedImageProvider.build_channel_index) - keyed here off
    that instead so callers only ever deal in raw-per-plate or final ids.
    """
    is_mask_row = channel_indices["name"].str.contains("mask inclusive|mask exclusive", regex=True)

    base_lookup = {}
    for row in channel_indices.loc[~is_mask_row].itertuples():
        _put(base_lookup, (norm_key(getattr(row, key_col), key_col), int(row.orig_channel)), int(row.channel), key_col)

    mask_lookup = {}
    for row in channel_indices.loc[is_mask_row].itertuples():
        suffix = "in" if "inclusive" in row.name else "ex"
        _put(mask_lookup, (norm_key(getattr(row, key_col), key_col), int(row.orig_channel), suffix), int(row.channel), key_col)

    return base_lookup, mask_lookup


def resolve_final_channel(key_value, orig_channel, suffix, base_lookup, mask_lookup, key_col="cycle"):
    """Resolve a (cycle-or-plate, orig_channel[, suffix]) reference to a final channel id."""
    key_value = norm_key(key_value, key_col)
    key = (key_value, orig_channel)
    if key not in base_lookup:
        raise ValueError(
            f"channel_map references {key_col} '{key_value}' channel {orig_channel}, "
            f"which was not found in channel_indices.tsv. Available channels for "
            f"{key_col} '{key_value}': {sorted(c for (k, c) in base_lookup if k == key_value)}"
        )

    base_final = base_lookup[key]

    if suffix is None:
        return base_final

    mask_key = (key_value, base_final, suffix)
    if mask_key not in mask_lookup:
        raise ValueError(
            f"channel_map references {key_col} '{key_value}' channel {orig_channel}:{suffix}, "
            f"but that channel is not configured for masking (no matching "
            f"'mask {'inclusive' if suffix == 'in' else 'exclusive'}' row in channel_indices.tsv)."
        )

    return mask_lookup[mask_key]


def prefix_feature(value, final_channel):
    """Qualify a bare feature stat with the row's own resolved channel: 'max' -> 'ch4__max'.

    measure_intensity writes its per-channel measurements as ch<final>__<stat>
    columns, so the channel_map only has to name the stat - the channel is
    whatever that row already resolved to, which the user can't know up front
    (cycle 2's channel 1 might be final channel 4).

    A value that is already qualified (matches ch<N>__) is left alone. That
    keeps this idempotent, and still lets a row deliberately point at a
    *different* channel's feature - e.g. giving a mask-derived channel the
    unmasked channel's background, which resolve_image_feature in
    calculate_scaling_factors.py explicitly supports.

    An unset value (blank, or the "none"/"na" sentinels - see is_unset) is
    written out as a genuine NA rather than prefixed. calculate_scaling_factors
    tests these columns with pd.isna() to mean "this channel opts out of that
    step", and "ch4__none" is a truthy name for a measurement column that
    doesn't exist - lowercase "none" isn't one of pd.read_csv's default
    na_values, so it survives the round trip as a literal string.
    """
    if is_unset(value):
        return pd.NA

    text = str(value).strip()
    if CHANNEL_PREFIX_RE.match(text):
        return value

    return f"ch{final_channel}__{text}"


def apply_feature_prefixes(updated, final_channels):
    """Qualify every FEATURE_COLS value in place with its row's resolved channel."""
    for col in [c for c in FEATURE_COLS if c in updated.columns]:
        updated[col] = [prefix_feature(v, ch) for v, ch in zip(updated[col], final_channels)]

    return updated


def load_channel_map(path):
    channel_map = pd.read_csv(path, sep="\t", dtype={"cycle": str, "channel": str})

    missing = [c for c in REQUIRED_CHANNEL_MAP_COLS if c not in channel_map.columns]
    if missing:
        if "cycle" in missing and "plate" in channel_map.columns:
            raise ValueError(
                "channel_map has a 'plate' column but no 'cycle' column - channel_map rows are now "
                "keyed by imaging cycle (1 = the reference cycle, 2 = the first merged query cycle, ...) "
                "rather than by plate name, so one map covers every reference-plate group in the run. "
                "Rename the column and replace each plate name with its cycle number."
            )
        raise ValueError(f"channel_map is missing required columns: {missing}")

    # Normalize the name-like columns up front so the written map carries NAs rather
    # than the "none" sentinel - prefix_feature does the same for FEATURE_COLS.
    for col in [c for c in NAME_COLS + QUANTILE_COLS if c in channel_map.columns]:
        channel_map[col] = [pd.NA if is_unset(v) else str(v).strip() for v in channel_map[col]]

    if "measure_in" not in channel_map.columns:
        channel_map["measure_in"] = "cell"

    # Goes through is_unset rather than a bare fillna so the UNSET_VALUES sentinels are
    # honored here too, like every other optional column. A channel that isn't measured or
    # scaled at all is naturally written as "none" straight across the row, and a literal
    # "none" is not NaN - it would survive fillna and then fail the cell/nucleus check
    # below. Unset means the default, "cell": measure_in only picks which mask the pixels
    # are averaged over, so there is no meaningful "no mask" option to map "none" onto.
    channel_map["measure_in"] = [
        "cell" if is_unset(v) else str(v).strip().lower() for v in channel_map["measure_in"]
    ]

    invalid_measure_in = sorted(set(channel_map["measure_in"]) - {"cell", "nucleus"})
    if invalid_measure_in:
        raise ValueError(f"channel_map measure_in must be 'cell' or 'nucleus', got: {invalid_measure_in}")

    return channel_map


def resolve_channel_map(channel_map, base_lookup, mask_lookup):
    """Resolve every row's (cycle, channel) into a final channel id.

    Returns (updated_channel_map, final_channel_by_row) - the second is used
    separately to build the --intensity-mask string.
    """
    final_channels = []
    for row in channel_map.itertuples():
        orig_channel, suffix = parse_channel_ref(row.channel)
        final_channels.append(resolve_final_channel(row.cycle, orig_channel, suffix, base_lookup, mask_lookup))

    duplicates = pd.Series(final_channels)[pd.Series(final_channels).duplicated()].unique()
    if len(duplicates) > 0:
        raise ValueError(f"channel_map resolves multiple rows to the same final channel(s): {sorted(duplicates)}")

    updated = channel_map.drop(columns=["cycle", "measure_in"]).copy()
    updated["channel"] = final_channels
    updated = apply_feature_prefixes(updated, final_channels)

    measure_in_by_channel = dict(zip(final_channels, channel_map["measure_in"]))
    return updated, measure_in_by_channel


def build_intensity_mask(channel_indices, measure_in_by_channel):
    """Build a ready-to-use --intensity-mask string covering every final channel."""
    all_channels = sorted(int(c) for c in channel_indices["channel"].unique())
    return ",".join(f"{c}:{measure_in_by_channel.get(c, 'cell')}" for c in all_channels)


def resolve_nucl_channels(manifest_path, manifest_registration_path, plate_lookup):
    """Resolve --ref-nucl-channel/--qry-nucl-channel final ids.

    Returns (ref_final, [qry_final, ...]) - one query channel per merged query
    cycle, in registration manifest order. measure_intensity requires a valid
    channel for both, so this always returns something usable rather than
    refusing - it runs on every pipeline configuration, registration or not.

    With a registration manifest: resolves EVERY row (one per independent
    reference-plate group) using that row's OWN reference_channel/
    query_channels, pairing each query plate with its query channel - the
    channel actually used to align that cycle to the reference, and
    the right proxy for whether registration held (measure_intensity's
    corr_registration purpose). Deliberately not each plate's cp_nucl_channel -
    a query plate's cp_nucl_channel is routinely "none" (segmentation only
    runs on the reference plate when registration is used), so that would
    fail on the normal case, not just an edge case. Groups with no finalized wells
    (absent from channel_indices) are skipped with a warning. Every group must resolve
    to the same ref channel and query channel list, since measure_intensity
    only ever gets one global set for the whole run - errors clearly, naming
    the groups, if they disagree.

    Without one: there is no second cycle to register against, so the pair is
    a self-correlation whatever it points at. Every plate that names a
    cp_nucl_channel is resolved (plates with "none", and plates missing from
    channel_indices, are skipped), they must agree for the same one-global-pair
    reason as above, and a run where no plate names one falls back to channel 0
    with a warning. Any number of plates is fine - without registration each is
    its own single-cycle group, so there's nothing to disambiguate.
    """
    if manifest_registration_path is None:
        manifest = pd.read_csv(manifest_path, sep="\t", dtype=str)

        resolved_by_plate = {}
        for _, row in manifest.iterrows():
            plate = row["plate"]
            value = row["cp_nucl_channel"]

            # cp_nucl_channel=none is normal (Cellpose without a nucleus channel), so
            # skip the plate rather than failing the whole step - only a run where no
            # plate at all names one falls through to the default below.
            if is_unset(value):
                continue

            # A plate can be absent from channel_indices (e.g. every well filtered out),
            # which is not a reason to stop measure_intensity from running.
            if (norm_key(plate, "plate"), int(value)) not in plate_lookup:
                log.warning(
                    f"Plate '{plate}' has no channel_indices entry for cp_nucl_channel {value} - "
                    f"ignoring it when resolving --ref-nucl-channel/--qry-nucl-channel"
                )
                continue

            resolved_by_plate[plate] = resolve_final_channel(plate, int(value), None, plate_lookup, {}, key_col="plate")

        distinct = set(resolved_by_plate.values())
        if len(distinct) > 1:
            raise ValueError(
                f"Plates resolve to different nucleus channel final indices: {resolved_by_plate} - "
                f"measure_intensity only supports one global --ref-nucl-channel/--qry-nucl-channel "
                f"pair for the whole run, which requires every plate to share the same channel layout."
            )

        if not distinct:
            log.warning(
                "No plate in the manifest names a cp_nucl_channel, and there is no registration "
                "manifest to read a reference_channel from - defaulting --ref-nucl-channel/"
                "--qry-nucl-channel to channel 0. Without registration this is a self-correlation "
                "either way, so the registration_corr column is a constant that "
                "filter_registration_correlation keeps regardless."
            )
            return 0, [0]

        final = distinct.pop()
        return final, [final]

    manifest_registration = pd.read_csv(manifest_registration_path, sep="\t", dtype=str)

    if manifest_registration.empty:
        raise ValueError("Registration manifest is empty.")

    # Plates with at least one finalized well - only these have channel_indices entries
    plates_with_channels = {k for (k, _) in plate_lookup}

    resolved_by_ref_plate = {}
    for _, row in manifest_registration.iterrows():
        ref_plate = row["reference_plate"]

        # A whole group can be absent from channel_indices when every one of its wells was
        # filtered out (e.g. none imaged in every cycle), which is not a reason to stop
        # measure_intensity running on the groups that do have wells
        if norm_key(ref_plate, "plate") not in plates_with_channels:
            log.warning(
                f"Reference plate '{ref_plate}' has no channel_indices entries (no wells were finalized) - "
                f"ignoring its group when resolving --ref-nucl-channel/--qry-nucl-channel"
            )
            continue

        query_plates = [p.strip() for p in row["query_plates"].split(",")]
        query_channels = [c.strip() for c in row["query_channels"].split(",")]

        # validateInputs.nf already enforces this, but a silent zip() truncation
        # would drop a cycle's registration QC without any error
        if len(query_plates) != len(query_channels):
            raise ValueError(
                f"Registration manifest row for reference plate '{ref_plate}' lists "
                f"{len(query_plates)} query plates but {len(query_channels)} query channels."
            )

        ref_final = resolve_final_channel(ref_plate, int(row["reference_channel"]), None, plate_lookup, {}, key_col="plate")
        qry_finals = tuple(resolve_final_channel(qry_plate, int(qry_channel), None, plate_lookup, {}, key_col="plate")
                           for qry_plate, qry_channel in zip(query_plates, query_channels))
        resolved_by_ref_plate[ref_plate] = (ref_final, qry_finals)

    if not resolved_by_ref_plate:
        raise ValueError("No registration group has channel_indices entries - no wells were finalized in any group.")

    distinct_pairs = set(resolved_by_ref_plate.values())
    if len(distinct_pairs) > 1:
        raise ValueError(
            f"Registration groups resolve to different (ref, qry) nucleus channel final indices: "
            f"{resolved_by_ref_plate} - measure_intensity only supports one global "
            f"--ref-nucl-channel/--qry-nucl-channel set for the whole run, which requires every "
            f"reference-plate group to share the same channel layout."
        )

    ref_final, qry_finals = distinct_pairs.pop()
    return ref_final, list(qry_finals)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--channel_map", required=True, help="User channel_map TSV (cycle + original channel numbering).")
    parser.add_argument("--channel_indices", required=True, nargs="+",
                         help="One or more finalize channel_indices.tsv files - one per independent reference-plate group.")
    parser.add_argument("--manifest", required=True, help="Raw rn_manifest TSV.")
    parser.add_argument("--manifest_registration", required=True,
                         help=f"Raw rn_manifest_registration TSV, or '{NO_REGISTRATION_MANIFEST}' if not used.")
    parser.add_argument("--output_channel_map", default="updated_channel_map.tsv")
    parser.add_argument("--output_intensity_mask", default="intensity_mask.txt")
    parser.add_argument("--output_extra_args", default="measure_intensity_extra_args.txt")
    args = parser.parse_args()

    # One file per independent reference-plate group, concatenated. channel_map rows
    # are keyed by cycle, which every group shares, so a single map resolves for all of
    # them - build_channel_lookups errors if the groups disagree on a final index. The
    # manifests name plates rather than cycles, so nucleus-channel resolution gets its
    # own plate-keyed lookup off the same concatenated table.
    channel_indices = pd.concat(
        [pd.read_csv(p, sep="\t", dtype={"plate": str, "ref_plate": str}) for p in args.channel_indices],
        ignore_index=True,
    )
    base_lookup, mask_lookup = build_channel_lookups(channel_indices, key_col="cycle")
    plate_lookup, _ = build_channel_lookups(channel_indices, key_col="plate")

    # measure_intensity always runs (even with no scaling/channel_map requested), so this
    # has to produce a usable --intensity-mask/--ref-nucl-channel/--qry-nucl-channel even
    # when there's no channel_map at all - everything just defaults to "cell".
    if args.channel_map.split("/")[-1] == NO_CHANNEL_MAP:
        measure_in_by_channel = {}
        open(args.output_channel_map, "w").close()
        log.info(f"No channel_map given - wrote an empty {args.output_channel_map}")
    else:
        channel_map = load_channel_map(args.channel_map)
        updated_channel_map, measure_in_by_channel = resolve_channel_map(channel_map, base_lookup, mask_lookup)
        updated_channel_map.to_csv(args.output_channel_map, sep="\t", index=False)
        log.info(f"Wrote {args.output_channel_map}")

    intensity_mask = build_intensity_mask(channel_indices, measure_in_by_channel)
    with open(args.output_intensity_mask, "w") as f:
        f.write(intensity_mask)
    log.info(f"Wrote {args.output_intensity_mask}: {intensity_mask}")

    manifest_registration_path = None
    if args.manifest_registration.split("/")[-1] != NO_REGISTRATION_MANIFEST:
        manifest_registration_path = args.manifest_registration

    ref_nucl_channel, qry_nucl_channels = resolve_nucl_channels(args.manifest, manifest_registration_path, plate_lookup)

    # Unquoted on purpose: intensity.nf substitutes this whole file unquoted
    # (`$(cat $extra_args)`) so the flags split into separate argv entries, and
    # literal quote characters would otherwise pass straight through into
    # argparse's value.
    extra_args = (
        f"--ref-nucl-channel {ref_nucl_channel} "
        f"--qry-nucl-channel {','.join(str(c) for c in qry_nucl_channels)}"
    )
    with open(args.output_extra_args, "w") as f:
        f.write(extra_args)
    log.info(f"Wrote {args.output_extra_args}: {extra_args}")


if __name__ == "__main__":
    main()
