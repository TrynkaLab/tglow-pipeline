# Unreleased

## Breaking changes
- **Removed the `ff_channels` parameter.** Setting it silently switched flatfield estimation off, and the override never built valid inputs. Set flatfield channels per plate with the manifest's `ff_channels` column instead. Passing `--ff_channels` is now rejected at startup as an unrecognised parameter.

- **Finalize re-runs once on the first `-resume` after upgrading.** Finalize (and `finalize_and_cellprofiler`) now also key their cache on the files inside the flatfield folders (see Fixes), which changes the cache key of every existing finalize task. Everything after finalize re-runs too; `storeDir` steps (flatfields, decon, masks, registration) are reused.

- **`cpr_plugins` now defaults to `null` (no plugins).** The old default, `$projectDir/bin/cellprofiler/plugins`, never existed. If you keep plugins there, pass `--cpr_plugins` explicitly. A `cpr_plugins` path that doesn't exist is now a startup error instead of a warning. CellProfiler tasks re-run once on the first `-resume` after upgrading, because `--plugins-directory` is no longer in their command.

## New features
- **Nikon ND2 input for `stage`.** A plate can now be staged from a folder of Nikon NIS-Elements ND2 files, one file per well, with the fields as XY points named `<well>_<NNNN>` (e.g. `F10_0000`). Add the optional `nd2_dir` column to the manifest, set it to the plate's folder (or a glob), and set `index_xml` to `none`; PerkinElmer plates set `nd2_dir` to `none`. Manifests without the column work as before.
  - `prepare_manifest_nd2` reads only the metadata of every ND2 file in the folder (a couple of seconds per multi-GB file, nothing is staged) and writes the same `manifest.tsv`, `Index.json` and `acquisition_info.txt` as for a PerkinElmer plate, plus `nd2_metadata.json` with each file's full metadata (instrument settings, stage positions and times of every frame). The manifest's last column is the well's ND2 file.
  - `fetch_raw_nd2` splits one well's ND2 file into `<plate>/<row>/<col>/<field>.ome.tiff` (CZYX, fields 1-based) plus `CHECKSUMS.txt`, reading one field at a time. Channels are named `ch0 - <name>`, `ch1 - <name>`, ... (0-based).
  - Staging fails on an unreadable ND2 file (e.g. an incomplete copy), a file whose points aren't named `<well>_<NNNN>` or span several wells, a well in two files, and files that disagree on channels, image size, planes or pixel size. Plate type isn't stored in ND2 files; `acquisition_info.txt` says so. Plate timings are in UTC.
  - ND2 files whose points don't name a well (e.g. single-position PSF bead stacks) get a pseudowell, `A01`, `A02`, ... in file order (wrapping to `B01` after `A24`), with a warning in the log. The plate's `pseudowells.tsv` maps each pseudowell to its ND2 file; it's always written, with just the header when every file named its well.
  - `stage` routes wells by their source (an `.nd2` file or an index xml), so `rn_manifest_well` works for ND2 plates too.
  - `ff_mode PE` with an ND2 plate that has `ff_channels` is a startup error: ND2 files store no flatfields.
  - **Requires the next tglow-core release** (`NikonND2Parser`, `NikonND2Reader`, and the `nd2` package as a new dependency).
- `stage` now checks the manifest at startup: every plate needs exactly one of `index_xml` / `nd2_dir`, it must exist, and a plate may only be listed once. Skipped with `rn_skip_checks`.
- `parse_fieldmatrix.py`: field positions within `--grid_tolerance` (default 0.1) of the image width are now one grid row / column. Nikon point grids sit a few µm off exact, which gave one row and column per field. PerkinElmer grids are exact, so their field matrices are unchanged.

## Installation & dependencies
- The `tglow-pipeline` launcher now loads Nextflow `26.11.0-edge` (`module load HGI/common/nextflow/26.11.0-edge`, `NXF_VER=26.11.0-edge`) instead of 26.04.0. If you run with your own Nextflow installation, change both lines in the launcher.
- Requires tglow-core 0.2.1 (`environment.yml` pins `tglow-core==0.2.1`).

## Fixes
- Deconvolution: when clij2-fft fails inside its native code (e.g. it can't create an OpenCL context, which prints `Runtime error: ret returned -9999 ...`), the task now fails and is retried. Before, clij2-fft returned its starting guess, a constant image, and the task stored it as a success. A deconvolved channel that comes back constant from a non-constant input, or with NaN/inf values, now raises an error. Decon outputs written before this fix are not re-checked: delete affected wells from `rn_decon_dir` by hand.
- Changed flatfields are now picked up by finalize on `-resume`. Previously, on the LSF profiles (`cache 'lenient'`), a regenerated or hand-replaced flatfield kept the old results silently. The QC report's flatfield tab is refreshed in the same cases.
- A scaled plate with no control wells no longer gets `plate_offset = 1.0` silently. If it is missing from `sc_control_list` altogether, the run now fails at startup (when any channel uses plate offsets). If its control wells match no `control_population`, or their cells have no value for the feature, a `no_control_wells_for_plate` warning goes to `scaling_warnings.tsv`.
- CellProfiler aggregation: a child object without a `Parent_cell` (`cpr_parent_col`) column, such as an accidentally exported `cell_raw`, is now skipped with a warning instead of failing the whole plate. A per-plate summary lists the skipped objects and wells. If no child object has the column, the plate still fails, because `cpr_parent_col` is then most likely wrong.
- Self-staged image folders (`rn_image_dir` without `stage`): images ending in `.ome.tif` are now read as well as `.ome.tiff`. **Requires the next tglow-core release**; with tglow-core 0.2.0 only `.ome.tiff` is read, as before.
- 1536-well plates (rows Z and AA–AF) now work in `stage` and `run_pipeline`. Before, any well in row Z or later failed in staging, indexing and every step that converts well ids to rows. **Requires tglow-core 0.2.1**, where the fix is.
- Self-staged image folders: wells with images on disk that are missing from the plate's cached `manifest.tsv` (e.g. added after the first run) now get a startup warning that names them and says how to re-index.
- QC report, Scaling factors tab: with `sc_autoscale` plus manual `sc_scale_slope` / `sc_scale_bias`, the tab now warns that the sigmoid curves it draws are the fitted ones, not the manual ones applied to the images. The manual file names are listed in the tab's settings.
- Scaling and the QC report now agree on the debris boundary. An image with `debris_percentage` exactly at `sc_debris_max_pct` no longer counts as clean for sigmoid fitting (it was already "unusually high debris" in the QC report).
- `qc_decon_samples` now uses `qc_label` like the other QC processes. It used `sc_label` before; both default to `normal`.
- The `rn_conda_env` and `cpr_conda_env` defaults in the parameter schema (shown by `--help`) now match `nextflow.config`.
- The Slurm config is now an example, `conf/examples/slurm.config`, used with `-c` rather than as a profile (`-profile slurm` never existed). It now overrides the LSF queues and GPU `clusterOptions` from `conf/processes.config`, which made Slurm GPU jobs fail on submit.
- `prepare_manifest` and `parse_fieldmatrix` (`stage`) now use `rn_container`, like the other processes. Before, with Conda disabled they ran without any environment unless `process.container` was set.
- `stage` now accepts a comma-separated list of `rn_manifest_well` files, like `run_pipeline`.
- Parameter descriptions (`--help` and the Parameters page) brought up to date: `rn_cache_images`, `cp_run`, `dc_clip_max` (formula no longer garbled), `qc_plate_format`, `rn_manifest_well` (file format), `qc_run`. QC report tabs are now referred to by name instead of number.
- `workflow` is now marked as required in the parameter schema and `--help`.
- `stage`: `index_xml` files no longer need to be named `Index.xml` / `Index.idx.xml`. Other names (e.g. `P1_Index.xml`) used to fail `prepare_manifest` on a missing output.
- With `dc_run = true`, a plate with `dc_psfs = none` is now rejected at startup. Before, the plate was silently dropped from segmentation and finalize (or, with registration, finalize waited forever). Deconvolution can't be skipped per plate; to deconvolve only some channels, list just those in `dc_psfs`.
- `cp_nucl_channel = none` no longer crashes segmentation; Cellpose runs without a nucleus channel as documented. The stub run covers this with `STUB_NO_NUCL=1 ./stub_run.sh`.

## Minor changes
These need tglow-core 0.2.1, where the QC report code is.
- QC report, Registration tab: a heatmap per plate shows the percentage of each well's cells that pass registration QC (`sc_registration_thresh`), on a fixed 0–100% scale.
- QC report, Scaling factors tab: wells marked `fail` in the Well QC table that still contributed to the scaling factors are now listed as warnings: `qc_failed_wells_used` for wells whose registered cells went into the dynamic range, and `qc_failed_control_wells` for control wells used to fit the sigmoid. Control wells used only for the plate offset are covered by the first warning but not named as controls.
- `consensus_scaling_factors`: "this batch sets the pooled scale" (`raised_k_overall`) is now an INFO note instead of a warning. It is the expected result for the brightest batch. `scaling_warnings.tsv` has a new `level` column (`warning` or `info`), and the QC report's warnings panel shows the level and only uses warning styling when something is an actual warning.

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
