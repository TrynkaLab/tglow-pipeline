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
  the resolved final 0-indexed id - what calculate_scaling_factors.py and
  build_dynamic_range_channel_map already expect.
- intensity_mask.txt: a ready-to-use `--intensity-mask` value for
  measure_intensity_features_with_debris.py, covering every final channel
  (not just the ones named in channel_map - missing ones default to "cell").
- measure_intensity_extra_args.txt: a ready-to-use string of
  `--ref-nucl-channel/--qry-nucl-channel/--display-percentile` flags for the
  same script, resolved from the manifest's cp_nucl_channel and (if given)
  the registration manifest's reference/query plate pairing.

channel_map's `channel` column accepts a plain original channel number (e.g.
"3"), or that number suffixed with ":in"/":ex" (e.g. "3:in") to reference the
inclusive/exclusive channel demultiplexed from masking channel 3. A `cycle`
column says which imaging cycle each row's channel number belongs to - 1 is
the reference cycle, 2 the first merged query cycle, and so on, matching
channel_indices.tsv's own `cycle` column. An optional `measure_in` column
(`cell` or `nucleus`, default `cell`) drives --intensity-mask.

Keying the channel_map by cycle rather than by plate is what lets one map cover
a whole run: with several independent reference-plate groups (e.g. one per
imaging batch) every group has its own cycle 1, cycle 2, ..., so a single set
of rows resolves for all of them. build_channel_lookups checks the groups
actually agree on the resulting final indices rather than assuming it.

Scope: at most one merged query plate PER reference-plate group is supported
(measure_intensity_features_with_debris.py's CLI only accepts a single
--ref-nucl-channel/--qry-nucl-channel pair, applied globally to every well
regardless of group) - a registration manifest row with more than one query
plate is an error. A run can still have multiple independent reference-plate
groups (e.g. one per imaging batch) - --channel_indices accepts one
channel_indices.tsv per group, and every group is required to resolve to the
*same* (ref, qry) nucleus channel pair, since that pair is only ever passed
to measure_intensity once for the whole run.

All reference-plate groups in a run must share the same channel/mask layout -
the same requirement calculate_scaling_factors.py's channel_map makes (one
channel_map is broadcast across every plate). Cycle keying means a mismatch is
caught here rather than silently mis-assigning a channel.
"""

import argparse
import logging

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
    "control_population",
]

NO_REGISTRATION_MANIFEST = "NO_REGISTRATION_MANIFEST"
NO_CHANNEL_MAP = "NO_CHANNEL_MAP"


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

    if "measure_in" not in channel_map.columns:
        channel_map["measure_in"] = "cell"
    channel_map["measure_in"] = channel_map["measure_in"].fillna("cell").str.strip().str.lower()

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

    measure_in_by_channel = dict(zip(final_channels, channel_map["measure_in"]))
    return updated, measure_in_by_channel


def build_intensity_mask(channel_indices, measure_in_by_channel):
    """Build a ready-to-use --intensity-mask string covering every final channel."""
    all_channels = sorted(int(c) for c in channel_indices["channel"].unique())
    return ",".join(f"{c}:{measure_in_by_channel.get(c, 'cell')}" for c in all_channels)


def resolve_nucl_channels(manifest_path, manifest_registration_path, plate_lookup):
    """Resolve --ref-nucl-channel/--qry-nucl-channel final ids.

    With a registration manifest: resolves EVERY row (one per independent
    reference-plate group) using that row's OWN reference_channel/
    query_channels - the channel actually used to align the two cycles, and
    the right proxy for whether registration held (measure_intensity's
    corr_registration purpose). Deliberately not each plate's cp_nucl_channel -
    a query plate's cp_nucl_channel is routinely "none" (segmentation only
    runs on the reference plate when registration is used), so that would
    fail on the normal case, not just an edge case. Every group must resolve
    to the same (ref_final, qry_final) pair, since measure_intensity only
    ever gets one global pair for the whole run - errors clearly, naming the
    groups, if they disagree.

    Without one: both resolve from the single manifest plate's
    cp_nucl_channel (a self-correlation, since there's no second cycle to
    register against, and no registration row to read a channel from) -
    errors if the manifest has more than one plate, or that plate's
    cp_nucl_channel is "none".
    """
    if manifest_registration_path is None:
        manifest = pd.read_csv(manifest_path, sep="\t", dtype=str)
        plates = manifest["plate"].unique()
        if len(plates) != 1:
            raise ValueError(
                f"No registration manifest was given, but the manifest lists {len(plates)} plates "
                f"({sorted(plates)}) - without registration there's no way to tell measure_intensity "
                f"which single plate's images it's measuring. Provide a registration manifest, or a "
                f"manifest with exactly one plate."
            )

        plate = plates[0]
        value = manifest.iloc[0]["cp_nucl_channel"]
        if value is None or str(value).strip().lower() == "none":
            raise ValueError(
                f"Plate '{plate}' has cp_nucl_channel=none in the manifest - a nucleus channel is "
                f"required to resolve --ref-nucl-channel/--qry-nucl-channel when there's no "
                f"registration manifest to read a reference_channel from instead."
            )

        final = resolve_final_channel(plate, int(value), None, plate_lookup, {}, key_col="plate")
        return final, final

    manifest_registration = pd.read_csv(manifest_registration_path, sep="\t", dtype=str)

    if manifest_registration.empty:
        raise ValueError("Registration manifest is empty.")

    resolved_by_ref_plate = {}
    for _, row in manifest_registration.iterrows():
        ref_plate = row["reference_plate"]
        query_plates = [p.strip() for p in row["query_plates"].split(",")]
        query_channels = [c.strip() for c in row["query_channels"].split(",")]

        if len(query_plates) != 1:
            raise ValueError(
                f"Only a single merged query cycle is supported for measure_intensity, but the "
                f"registration manifest's row for reference plate '{ref_plate}' lists "
                f"{len(query_plates)} query plates: {query_plates}."
            )

        qry_plate = query_plates[0]
        ref_channel = int(row["reference_channel"])
        qry_channel = int(query_channels[0])

        ref_final = resolve_final_channel(ref_plate, ref_channel, None, plate_lookup, {}, key_col="plate")
        qry_final = resolve_final_channel(qry_plate, qry_channel, None, plate_lookup, {}, key_col="plate")
        resolved_by_ref_plate[ref_plate] = (ref_final, qry_final)

    distinct_pairs = set(resolved_by_ref_plate.values())
    if len(distinct_pairs) > 1:
        raise ValueError(
            f"Registration groups resolve to different (ref, qry) nucleus channel final indices: "
            f"{resolved_by_ref_plate} - measure_intensity only supports one global "
            f"--ref-nucl-channel/--qry-nucl-channel pair for the whole run, which requires every "
            f"reference-plate group to share the same channel layout."
        )

    return distinct_pairs.pop()


def build_display_percentile(channel_indices, default_percentile=99.9):
    all_channels = sorted(int(c) for c in channel_indices["channel"].unique())
    return ",".join(f"{c}:{default_percentile}" for c in all_channels)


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

    ref_nucl_channel, qry_nucl_channel = resolve_nucl_channels(args.manifest, manifest_registration_path, plate_lookup)
    display_percentile = build_display_percentile(channel_indices)

    # No quotes around display_percentile: intensity.nf substitutes this whole file
    # unquoted (`$(cat $extra_args)`) so --ref-nucl-channel/--qry-nucl-channel/
    # --display-percentile split into separate argv entries - display_percentile
    # itself has no spaces (comma-separated channel:percentile pairs), so it
    # doesn't need protecting, and literal quote characters would otherwise pass
    # straight through into argparse's value.
    extra_args = (
        f"--ref-nucl-channel {ref_nucl_channel} "
        f"--qry-nucl-channel {qry_nucl_channel} "
        f"--display-percentile {display_percentile}"
    )
    with open(args.output_extra_args, "w") as f:
        f.write(extra_args)
    log.info(f"Wrote {args.output_extra_args}: {extra_args}")


if __name__ == "__main__":
    main()
