# Version 0.2.1 (11-12-2026)

## Breaking changes
- **Removed the `ff_channels` parameter**, which silently disabled flatfield estimation. Use the manifest's `ff_channels` column instead.
- **Finalize and everything after it re-run once** on the first `-resume` after upgrading (its cache now tracks flatfield files). `storeDir` steps are reused.
- **`cpr_plugins` now defaults to `null`**; the old default path never existed. Pass `--cpr_plugins` explicitly if you use plugins. CellProfiler re-runs once on `-resume`.

## New features
- **Nikon ND2 input for `stage`.** Stage a plate from a folder of ND2 files (one per well) using the new optional `nd2_dir` manifest column, with `index_xml` set to `none`. Files without well names (e.g. PSF bead stacks) are assigned pseudowells.
- `stage` validates the manifest at startup (skip with `rn_skip_checks`).
- Field matrices now tolerate slightly irregular grids (`--grid_tolerance`), as found in Nikon data.

## Installation & dependencies
- Launcher now uses Nextflow `26.11.0-edge`.
- Requires tglow-core 0.2.1.

## Fixes
- PSF estimation is more robust on low-SNR bead images.
- Deconvolution: clij2-fft failures now fail the task instead of silently storing a constant image. Existing outputs are not re-checked.
- Changed flatfields are now picked up on `-resume`.
- Scaling: plates without usable control wells no longer silently get `plate_offset = 1.0`.
- CellProfiler aggregation skips child objects without a parent column instead of failing the plate.
- Self-staged images: `.ome.tif` is now read, and wells missing from a cached manifest trigger a warning.
- 1536-well plates now work.
- `dc_psfs = none` with `dc_run = true` is rejected at startup instead of silently dropping the plate.
- `cp_nucl_channel = none` no longer crashes segmentation.
- `stage`: any `index_xml` file name is accepted, `rn_manifest_well` takes a comma-separated list, and `rn_container` is used.
- Slurm config is now an example (`conf/examples/slurm.config`, use with `-c`) and no longer breaks GPU jobs.
- Smaller QC report and scaling consistency fixes; parameter schema and `--help` brought up to date.

## Minor changes
Require tglow-core 0.2.1.
- QC report: per-plate registration heatmap, and warnings when failed wells contributed to scaling factors.
- `scaling_warnings.tsv` has a new `level` column (`warning` / `info`).

# Version 0.2.0 (08-12-2026)

## Breaking changes
Existing manifests and channel maps must be updated before running this version.

- **Channels are now 0-indexed everywhere.** Subtract 1 from every channel value in:
  - the main manifest (`ff_channels`, `cp_nucl_channel`, `cp_cell_channel`, `dc_psfs`, `mask_channels`)
  - the registration manifest (`reference_channel`, `query_channels`)
  - `sc_channel_map`'s `channel` column and the `ff_channels` param

  Output columns (`ch<N>__stat` in parquet files and the QC report) follow the same numbering.
- **`sc_channel_map`: `plate` column renamed to `cycle`.** It now takes a cycle number (`1` = reference, `2` = first query cycle, ...) instead of a plate name, so a single map covers every reference-plate group. `update_channel_map` checks that all groups share the same channel layout.
- **`sc_channel_map`: new required columns `sigmoid_lower_quantile` and `sigmoid_upper_quantile`** (0-1). To reproduce previous results, set them to `0.95` and `0.5` on rows that fit a sigmoid. Other rows can leave them blank.
- **Manifest:** PSFs are now given as `<channel>=<path>`. Removed the `dc_channels` and `channels` columns. Renamed `bp_channels` to `ff_channels`.
- **`-entry` removed** (not supported in Nextflow 26.04+). Use `--workflow` instead.
- **Parameter prefixes renamed:** `bp_` → `ff_` (flatfield), `tg_` → `rn_` (run), and scaling parameters now use `sc_`. See [Parameters](#parameters).

## Major changes

### Scaling
- Scaling workflow reworked so it runs in a single pipeline run instead of two.
- **Cross-batch consensus** (`sc_reference_scaling_index`): pass one or more previous batches' `scaling_index.tsv` and the scaling factors are recomputed over all pooled plates, giving the same result as one run over every plate. This keeps dynamic range comparable between batches. Outputs go to `rr__scaling/consensus`, along with a `consensus_diagnostics.tsv`.
- **`rn_stop_after_scaling_factors`** stops the run once scaling factors exist and skips rescale, cellcrops and CellProfiler. The QC report is still produced. Combined with the option above, you can characterise each batch cheaply and then re-run against the other batches.
- **Plate offsets are now averaged per well, then across wells** (`sc_offset_mode="well"`), so a single dense well no longer dominates. Wells with fewer than `sc_offset_min_cells_per_well` (default 10) cells are dropped. Use `sc_offset_mode="cell"` for the old behaviour. Consensus refuses to pool indices that used different modes.
- `sc_channel_map` changes:
  - `*_feature` columns now take just the statistic (e.g. `max`); `update_channel_map` adds the channel prefix. A full name (e.g. `ch0__background_mean`) still works for pointing at another channel.
  - New optional `sigmoid_from_channel` column reuses another row's sigmoid. Useful for `:in`/`:ex` masked channels, where the background is zeroed.
- `update_channel_map` no longer needs a registration manifest. Without one, it uses the plates' `cp_nucl_channel` (which must agree), falling back to channel 0 with a warning.
- New outputs: `scaling_warnings.tsv` (also shown in the QC report) and `sigmoid_inputs.tsv`, which shows the values behind each plate's sigmoid fit as densities in the QC report's Scaling factors tab.

### QC
- **New per-well QC table** (`rr__qc/well_qc.tsv`, plus a Well QC tab in the report) with a single verdict per well: blacklisted > fail > warn > pass. Checks:
  - cell count below `qc_min_cells_per_well` → fail
  - % of cells passing registration below `qc_min_pct_registered` → fail
  - % of cells with signal near background above `qc_max_pct_low_signal` → warn (per channel, using `qc_signal_stat`; exclude channels like brightfield with `qc_intensity_skip_channels`)
  - well missing from a cycle plate (`missing_cycle`) or never measured (`not_measured`) → fail. These wells were previously dropped silently.

### Flatfields
- POLY fits now use one value per spatial bin (`ff_bin_stat`, default `mean`) pooled across all training images. This fits better and uses far less memory. Related options: `ff_bin_size`, `ff_bin_trim`, `ff_bin_min_pixels`. Use `ff_bin_stat="none"` for the old behaviour.
- New `ff_threshold_mode` (default `otsu_log`) replaces the old Otsu/4 threshold, which let in too much background on dim signal. Use `"otsu"` for the old behaviour.
- New `ff_seed` (default 42) makes flatfields reproducible. Set it to null for unseeded sampling.

### General
- Supports Nextflow 26.04 and its strict syntax, which required substantial refactoring.
- Input files are now validated.
- **Output caching:** processes downstream of finalize now use `publishDir` (folders prefixed `rr__`, symlinked to the workdir), so they re-run when their inputs change. Cellpose, decon, images, flatfields and registration still use `storeDir` and must be deleted manually to force a re-run.
- CellProfiler features are published as one parquet file per plate.
- `measure_intensity` and the QC debris overlays now work in full 3D mode. `object_features` gains `centroid_z`, and `area` is a voxel count for 3D input.
- Removed the outdated subcell workflow.

### Installation & dependencies
- Single conda environment via `environment.yml`.
- Python 3.11, CellProfiler 5.0 (pinned to 5.0.0.dev690), Nextflow 26.04.
- Migrated from AICSImageIO to bioio.
- basicpy is now optional (only needed for `ff_mode=BASICPY`).

## Bugfixes
- `index_images` and `index_cellcrops` no longer re-trigger unnecessarily.
- Cellcrops:
  - per-cell channel correlations are now correct. With a nuclear mask they were inflated by background pixels; without one they were always NaN.
  - no longer skips the last cell in each field.
  - no longer truncates irregular cells. Crops now always contain the whole cell, so they can be larger, and `diameter` reports the crop side length.
- `-stub-run` works again.

## Minor changes
- Plates are renamed during staging to their manifest name.
- Cellcrops are written as one parquet file per well, and indexed into a single parquet file.
- `measure_intensity` adds cell-level `q25`/`q75`. The QC intensity tab now defaults to median.
- Stage workflow writes a field matrix showing the spatial layout of fields.
- Added a stub-run test script.
- Added a Sanger CUB cluster config and updated the farm22 GPU queue.
- `manifest.version` in `nextflow.config` (currently `0.2.0`) is shown in the QC report footer. Bump it by hand on releases.
- Code cleanup and removal of deprecated scripts.

## Parameters
**Added**
- `--workflow`: selects which workflow to run
- `cpr_publish_features_per_well` (default `false`), `sc_publish_unscaled` (default `true`): control what gets published
- `cpr_run_concat` (default `true`), `cpr_merge_strategy`, `cpr_parent_col`, `cpr_child_pattern`: per-plate CellProfiler aggregation
- `sc_skip_debris_removal` (default `false`). By default, sigmoid fitting now uses the debris-removed feature when an image passes debris QC.
- `sc_debris_max_pct`, `sc_debris_min_ratio`, `sc_debris_method` (default `Otsu_log`), `sc_cellmask_expansion` (default `0`)
- `qc_n_sample_debris` (default `10`), `qc_label` (default `normal`), `qc_decon_crop_pct` (default `25`)
- Scaling, QC and flatfield parameters described above

**Removed**
- Subcell parameters, `cp_cell_power`, `cp_nucl_power`, `rn_dummy_mode`, `rn_threshold`, `cp_dont_post_process`
- `executor.poolSize` from the LSF config

## Documentation
- Now hosted on trynkalab.github.io instead of the wiki.
- Fixed docs that didn't match actual behaviour.


# Version pre X
Was not keeping a changelog at this time.
