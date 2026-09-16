# Example manifests

A worked example for a 2-cycle run with nucleus/cytoplasm demultiplexing on
one channel, tying together `manifest.tsv`, `manifest_registration.tsv`,
`channel_map.tsv`, and `control_list.tsv` in this directory.

## The setup

- **Cycle 1** (`P1`, the reference plate): 3 channels - `DAPI` (0), `GFP` (1), `RFP` (2).
- **Cycle 2** (`P2`, merged in via `manifest_registration.tsv`): 3 channels - `DAPI2` (0), `GFP2` (1), `RFP2` (2).
- `P1`'s `DAPI` channel is masked (`mask_channels=0` in `manifest.tsv`), so it gets
  split into an inclusive (nuclear) and exclusive (cytoplasmic) signal.

`finalize` merges cycles in registration order, then appends mask
inclusive/exclusive channels last (see
`ProcessedImageProvider.build_channel_index` in tglow-core), giving 8 final
channels:

| final channel | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|---|---|---|
| source | P1 DAPI | P1 GFP | P1 RFP | P2 DAPI2 | P2 GFP2 | P2 RFP2 | P1 DAPI mask-in | P1 DAPI mask-ex |

## `manifest.tsv`

The core manifest - one row per plate/cycle. Channel numbers here are
0-indexed and **original to that plate** (pre-registration, pre-merge) -
the same convention `channel_map.tsv` uses. `cp_nucl_channel=0` on both
plates says `DAPI`/`DAPI2` are each plate's nucleus channel (used by
Cellpose, and by `update_channel_map.py` to resolve
`--ref-nucl-channel`/`--qry-nucl-channel` for measure_intensity's
registration-correlation QC). `mask_channels=0` on `P1` enables the
inclusive/exclusive split on `DAPI`.

## `manifest_registration.tsv`

Merges `P2` onto `P1` as cycle 2, aligning on each plate's channel 0 (`DAPI`/`DAPI2`).

## `channel_map.tsv`

Drives both `calculate_scaling_factors` (`dynamic_range_feature`/
`plate_offset_feature`/`sigmoid_lower_feature`/`sigmoid_upper_feature`/
`control_population`) and `measure_intensity`'s `--intensity-mask`
(`measure_in`). `channel` is
expressed the same way the manifest does - plate + original channel number -
not the final merged index; `update_channel_map` (see
`gamma/processes/scaling.nf`) resolves that against `finalize`'s own
`channel_indices.tsv` before either downstream step runs. `0:in`/`0:ex`
reference the inclusive/exclusive channels demultiplexed from masking
channel 0. Only channels that actually need scaling/a non-default mask need
a row here - `GFP2`/`RFP2`/`RFP` are left out and simply default to
`measure_in=cell`, excluded from scaling.

Resolving this channel_map against the setup above produces:

```
channel  name              dynamic_range_feature  ...  (was: plate  channel)
1        GFP               max                    (P1, channel 1)
6        DAPI_nuclear       max                    (P1, channel 0:in)
7        DAPI_cytoplasmic   max                    (P1, channel 0:ex)
4        GFP_cycle2         max                    (P2, channel 1)
```

and an `--intensity-mask` of `0:cell,1:cell,2:cell,3:cell,4:cell,5:cell,6:nucleus,7:cell`
(every other final channel defaults to `cell`) and
`--ref-nucl-channel 0 --qry-nucl-channel 3` (both plates' `DAPI` channels,
resolved to their final indices).

## `control_list.tsv`

Wells used as `negctrl`/`posctrl` controls, referenced by `channel_map.tsv`'s
`control_population` column - used to derive plate offsets and fit the
sigmoid soft-threshold.

`control_population` is a regex, fullmatched against `control_type` - a
plain value like `negctrl` is just an exact match, but e.g. `negctrl|posctrl`
would pool both control types into one channel's plate-offset/sigmoid
calculation. When both `sc_channel_map` and `sc_control_list` are set, every
non-blank `control_population` is checked at pipeline start against the
control list's actual `control_type` values - a typo (or a pattern with
zero matches) fails the run immediately, rather than silently falling back
to `plate_offset=1.0` deep inside `calculate_scaling_factors`.

## Using these files

```
--rn_manifest docs/examples/manifest.tsv
--rn_manifest_registration docs/examples/manifest_registration.tsv
--sc_channel_map docs/examples/channel_map.tsv
--sc_control_list docs/examples/control_list.tsv
```
