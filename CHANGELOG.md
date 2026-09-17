
# Version X (Date)


## Major changes:

SCALING ONLY WORKS WITH 2 CYCLES ATM

### General changes
- Reworked the scaling workflow, which should now be broadly automated rather than relying on two pipeline runs
- Updated syntax to support the latest Nextflow (26.04), which enforces strict syntax by default; required a lot of refactoring
- Added a validation routine for input files
- Moved processes downstream of finalize from storeDir to publishDir. Folders that are populated this way (i.e. their contents are symlinked back to the cached files in the workdir, rather than being independent copies) are prefixed with `rr__`. This means these will now be re-run if their input changes. Old caching style is maintained for cellpose, decon, images, flatfields and registration, so these will still need to manually be removed to force a rerun. 
- Removed the subcell workflow, it was out of date
- Cellprofiler features now published as parquet files aggregated per plate (when cpr_no_zip=false (default))

### Breaking changes
- Channel numbering is now 0-indexed everywhere, replacing a previous mix of conventions (1-indexed manifests/`channel_map`/`ch<N>__` output columns vs. 0-indexed internal state). Affected: the main manifest's `ff_channels`/`cp_nucl_channel`/`cp_cell_channel`/`dc_psfs`/`mask_channels` columns, the registration manifest's `reference_channel`/`query_channels`, `sc_channel_map`'s `channel` column, the `ff_channels` override param, and every `ch<N>__stat` output column (object_features/image_features parquet, QC report labels/columns). Existing manifests/channel_maps must be updated (subtract 1 from every channel value) before re-running against this version.

### Installation & dependencies
- Eased install process, added enviroment.yml, now support a single enviroment
- Updated to Python 3.11
- Updated cellprofiler to 5.0, nightly build (pinned to 5.0.0.dev690 for stability)
- Migrated from AICSimageio to bioio
- Updated to Nextflow 26.04

### Input & parameter changes
- Dropped `-entry` (no longer supported by NF > 26.04), added `--workflow` to control which workflow gets executed
- Changed how PSFs are specified in the manifest, now in `<channel>=<path>` format; dropped `dc_channels` as it is no longer needed
- Dropped `channels` column in manifest, it wasn't used
- Several configurations have been renamed, please see the parameters header below.


## Bugfixes
- Fixed index_images & index_cellcrops re-triggering unnecessarily due to `.last()`; now uses a fingerprint-based approach that checks modification times without needing to stage every input file
- Fixed the QC report's debris tab (Tab 7) recomputing its sample overlay images from the final rescaled images whenever scaling ran as a separate pass (the default, `sc_scale_in_finalize=false`) instead of the unscaled images `measure_intensity` actually measured - the recomputed debris mask could look wildly different (e.g. covering most of the image) from the reported debris_percentage, since thresholding is sensitive to the rescaled pixel values. The overlay now always reads the same images that were measured.

## Minor changes:
- Plates are now automatically renamed during staging to the plate name provided in the manifest, instead of the name from the PE index file
- Updated flatfield fitting to drop the requirement for a basicpy install
- Fixed `-stub-run` to fire properly after recent updates
- Added a script to perform a stub run, useful for testing that the wiring is working properly
- Updated the cellcrops process to produce a single parquet file per field instead of one CSV per field
- Cellcrop indexing now aggregates into a single parquet file instead of a CSV
- Added new configuration for the Sanger CUB cluster
- Updated the GPU queue for the Sanger farm22 cluster
- Renamed the manifest parameter `bp_channels` to `ff_channels`
- General code cleanup, removed deperacted scripts and comments
- By default, per well cellprofiler is not added to publishDir
- Unscaled images can optionally be skipped in publishDir
- Added creation of field matrix to stage workflow detailling how fields are organized spatially
- Reworked the QC report's debris tab (Tab 7): per-channel sortable summary table (aggregated across plates) classifying every image into "untrustworthy" (threshold too close to background to trust), "trustworthy" (reliable threshold, acceptable debris level), or "uncertain/high debris" (reliable threshold but unusually high debris fraction), plus mean threshold/background, a parameter side table, and two clickable viewers per channel - highest-debris "uncertain" examples, and highest-debris "trustworthy" examples (the dirtiest images that still passed, for sanity-checking the threshold boundary)
- `measure_intensity` now also computes `ch<N>__q25`/`ch<N>__q75` at the cell level (25th/75th percentile intensity); the QC report's intensity tab (Tab 5) gained q25/q75 as feature options and now defaults to median instead of min
- Added a `manifest.version` to `nextflow.config` (currently `0.2.0`) - read at runtime via `workflow.manifest.version` and shown in the QC report footer. Bump this by hand on meaningful releases; there's no automated tagging yet

## Parameters:
- Added `--workflow`
- Added `--cpr_publish_features_per_well` (default `false`) to make staging of well level CellProfiler feature outputs (`rr__features/cellprofiler`) optional
- Added `--sc_publish_unscaled` (default `true`) to make staging of the unscaled processed images (`rr__processed_images/unscaled`) optional
- Added `--cpr_run_concat` (default `true`), `--cpr_merge_strategy`, `--cpr_parent_col` and `--cpr_child_pattern` to control the new per-plate CellProfiler aggregation step (`rr__features/cellprofiler_concat`)
- Added `--sc_skip_debris_removal` (default `false`) to force sigmoid fitting to always use the bare (non-debris-removed) image feature; `calculate_scaling_factors` now automatically prefers an image's debris-removed (`_dbrm`) feature variant for sigmoid fitting whenever that image's own debris QC passes `sc_debris_min_ratio`/`sc_debris_max_pct`
- Added  `sc_debris_max_pct`/`sc_debris_min_ratio` (Scaling section)
- Added `--qc_n_sample_debris` (default `10`) - number of highest-debris example images shown per channel in Tab 7
- Added `--qc_label` (default `normal`) - resource label for the QC report's own processes, replacing a hardcoded `tiny` label that was undersized once real images/masks are loaded (debris sample selection/rendering, report assembly)
- Added `--qc_decon_crop_pct` (default `25`) - center-crops Tab 4's before/after decon images to this % of the original width/height, since decon's effect is often too subtle to see in a full, shrunk-to-thumbnail field

- Removed subcell parameters
- `sc_` prefix now used for scaling parameters
- `bp_` prefix (basicpy) renamed to `ff_` (flatfield)
- `tg_` prefix (tglow) renamed to `rn_` (run); applies to `tg_conda_env` and `tg_container`
- Removed `cp_cell_power`, `cp_nucl_power`, `rn_dummy_mode`, `rn_threshold` and `cp_dont_postprocess` options
- Removed `executor.poolSize` from the LSF definition
- Removed `dc_channels` from the manifest

## Documentation:
- Fixed small documentation issues that didn't match actual behaviour
- Documentation hosted on trynkalab.github.io instead of wiki


# Version pre X
Was not keeping a changelog at this time