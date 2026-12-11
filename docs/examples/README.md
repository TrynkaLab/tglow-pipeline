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

Both example plates come from a PerkinElmer export (`index_xml`). For a
plate imaged on a Nikon, add the optional `nd2_dir` column, set `index_xml`
to `none` and point `nd2_dir` at the folder of the plate's ND2 files - one
file per well, with the fields as XY points named `<well>_<NNNN>`
(e.g. `F10_0000`). Files whose points don't name a well, such as PSF bead
stacks, get pseudowells `A01`, `A02`, ... in file order, with a warning and
the mapping in the plate's `pseudowells.tsv`. Rows of PerkinElmer plates set
`nd2_dir` to `none`:

```
plate	index_xml	ff_channels	cp_nucl_channel	cp_cell_channel	dc_psfs	mask_channels	nd2_dir
P1	/path/to/P1/Images/Index.xml	0	0	1	none	0	none
N1	none	0	0	1	none	none	/path/to/NikonExports/N1
```

Channel numbers of ND2 plates follow the order in the ND2 files; `stage`
names them `ch0 - <name>`, `ch1 - <name>`, ... (see the plate's
`acquisition_info.txt`).

## `manifest_registration.tsv`

Merges `P2` onto `P1` as cycle 2, aligning on each plate's channel 0 (`DAPI`/`DAPI2`).

## `channel_map.tsv`

Drives both `calculate_scaling_factors` (`dynamic_range_feature`/
`plate_offset_feature`/`sigmoid_lower_feature`/`sigmoid_upper_feature`/
`sigmoid_lower_quantile`/`sigmoid_upper_quantile`/`control_population`) and `measure_intensity`'s `--intensity-mask`
(`measure_in`). `channel` is the original, per-plate channel number the
manifest uses - not the final merged index - and `cycle` says which imaging
cycle it belongs to: `1` is the reference cycle, `2` the first merged query
cycle, and so on. `update_channel_map` (see `gamma/processes/scaling.nf`)
resolves the pair against `finalize`'s own `channel_indices.tsv` before either
downstream step runs.

Keying by cycle rather than by plate is what lets one map cover a whole run.
A run with three independent reference-plate groups (say `P1-c1`+`P1-c2`,
`P2-c1`+`P2-c2`, `P3-c1`+`P3-c2`) still needs only the rows below: every group
has its own cycle 1 and cycle 2, so they all resolve the same way, and
`calculate_scaling_factors` then fits its own scale factor and sigmoid for
each merged plate. `update_channel_map` errors if the groups turn out not to
share a channel layout.

The four `*_feature` columns name just the measured statistic - `max`,
`background_mean` and so on. `measure_intensity` writes its measurements as
`ch<final>__<stat>` columns, and the final index isn't knowable when you write
the map, so `update_channel_map` prefixes each value with its own row's
resolved channel: `max` on cycle 2's channel 1 becomes `ch4__max`. Writing a
value out in full (`ch0__background_mean`) opts out, which is how a row points
at a *different* channel's feature on purpose. Leaving one blank opts the
channel out of that step.

Anywhere in the channel_map, an optional column can be left blank or written
as `none`/`na`/`n/a`/`null` - the same sentinels the pipeline's startup checks
accept. `update_channel_map` resolves all of them to an empty cell, so a blank
`*_feature` column doesn't become a `ch4__none` column that doesn't exist, and
a blank `sigmoid_from_channel` isn't looked up as a channel named `none`.

`sigmoid_lower_feature`/`sigmoid_upper_feature` bracket the soft threshold:
the sigmoid reaches a fixed tolerance (`1e-3`) at the lower value and `1 - 1e-3` at the
upper one, so pixels below the lower are left unscaled and pixels above the
upper get the full scale factor. They want "top of the background" and "where
signal starts" respectively - here `background_q75` (upper quartile of the
cell-free region) and `otsu_log` (Otsu threshold on log-transformed pixels,
more robust than plain `otsu` on skewed fluorescence intensities). Both are
fitted in raw intensity units, per plate, across that channel's
`control_population` images.

`sigmoid_lower_quantile`/`sigmoid_upper_quantile` (required columns, 0-1) set
how those per-image values are summarised across a plate's control images: the
lower point is that quantile of `sigmoid_lower_feature`, the upper point that
quantile of `sigmoid_upper_feature`. Here `0.95` and `0.5` - the 95th percentile
of the background level, so nearly every control image's background stays
below the curve, and the median of the signal onset. A higher lower quantile
protects more of the background from scaling; a lower upper quantile brings
the full scale factor in earlier. Rows that don't fit a sigmoid (blank
`sigmoid_lower_feature`, `skip_sigmoid`, or borrowing one via
`sigmoid_from_channel`) can leave both blank.

`0:in`/`0:ex`
reference the inclusive/exclusive channels demultiplexed from masking
channel 0. Only channels that actually need scaling/a non-default mask need
a row here - `GFP2`/`RFP2`/`RFP` are left out and simply default to
`measure_in=cell`, excluded from scaling.

`sigmoid_from_channel` names another row (by its `name`) whose fitted sigmoid
this channel should borrow, per plate. The mask inclusive/exclusive rows use
it here: masking zeroes everything outside the mask, so their background is
essentially zero and `sigmoid_lower_feature` has nothing meaningful to
measure - both leave the sigmoid features blank and take `DAPI`'s curve
instead. Only the sigmoid is borrowed; each channel is still scaled to its
own measured dynamic range. Note this is why `DAPI` itself needs a row.

Resolving this channel_map against the setup above produces:

```
channel  name              dynamic_range_feature  sigmoid_from_channel  (was: cycle  channel)
1        GFP               ch1__max                                     (cycle 1, channel 1)
0        DAPI              ch0__max                                     (cycle 1, channel 0)
6        DAPI_nuclear      ch6__max               DAPI                  (cycle 1, channel 0:in)
7        DAPI_cytoplasmic  ch7__max               DAPI                  (cycle 1, channel 0:ex)
4        GFP_cycle2        ch4__max                                     (cycle 2, channel 1)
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
