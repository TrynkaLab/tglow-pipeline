#  pipeline parameters



## Pipeline



| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `workflow` | Which entry workflow to run: 'stage' (fetch raw data from NFS and recode into the OME file structure) or 'run_pipeline' (the main processing pipeline). Replaces the old `-entry` CLI flag, which is no longer supported under Nextflow's strict syntax parser. | `string` |  | True |  |
| `rn_skip_checks` | Skip parameter checks, useful for testing | `boolean` | False |  |  |
| `rn_manifest` | Core manifest set ff_channels to none to not run basicpy set cp_cell_channel to none to not run cellpose set cp_nucl_channel to none to run cellpose without a nucleus channel If a registration manifest is provided, only reference plates will be run through cellpose. dc_psfs is a comma-separated list of <0-indexed channel>=<path> pairs, e.g. 0=psf1.tif,3=psf4.tif <plate> <index_xml> <ff_channels> <cp_nucl_channel> <cp_cell_channel> <dc_psfs> <mask_channels> [<nd2_dir>]. index_xml is the plate's PerkinElmer Index.xml; for a plate imaged on a Nikon set index_xml to none and nd2_dir (optional column) to the folder of its ND2 files, one file per well with the fields as XY points named <well>_<NNNN> (e.g. F10_0000). A plate takes one of the two, the other is none. ND2 files whose points don't name a well (e.g. PSF stacks) get pseudowells A01, A02, ... in file order, listed in the plate's pseudowells.tsv. ND2 plates store no flatfields, so ff_mode PE can't be used for them. | `string` |  | True |  |
| `rn_blacklist` | Well level manifest (blacklist), supply path to file. Specifying which wells to ignore. This is useful to deal with edgecases in a plate or single stain controls etc. you don't want to analyze. Leave at null to ignore. <plate> <well> plate1 A09 plate2 A09 plate2 D12 | `string` |  |  |  |
| `sc_control_list` | Controls file used by calculate_scaling_factors (sc_autoscale) to derive plate offsets and sigmoid bias/slope from control wells. <plate> <well> <control_type> plate1 A10 controlA plate1 B10 controlA plate1 D11 controlB. Optional - if null, plate-offset correction is skipped (dynamic-range-only scaling). Requires sc_channel_map to also be set when provided. | `string` |  |  |  |
| `sc_channel_map` | Channel map TSV, also used by measure_intensity for --intensity-mask. Columns: cycle, channel, name, dynamic_range_feature, plate_offset_feature, sigmoid_lower_feature, sigmoid_upper_feature, sigmoid_lower_quantile, sigmoid_upper_quantile, control_population, measure_in (optional skip_scaling/skip_sigmoid/skip_plate_offsets booleans and sigmoid_from_channel too). channel is the ORIGINAL per-plate channel number (matching the main manifest's own convention, 0-indexed) - not the final cycle-merged index - optionally suffixed ':in'/':ex' to reference the inclusive/exclusive channel demultiplexed from masking that channel. cycle says which imaging cycle a row's channel belongs to - 1 is the reference cycle, 2 the first merged query cycle, and so on, matching channel_indices.tsv's cycle column. Keying by cycle rather than plate means one channel_map covers every reference-plate group in a run (each group has its own cycle 1, cycle 2, ...); update_channel_map errors if the groups do not share a channel layout. measure_in is 'cell' or 'nucleus' (default 'cell'), and drives which mask measure_intensity averages that channel's pixels over. control_population is a regex fullmatched against sc_control_list's control_type column (e.g. 'pos_control\|neg_control' to pool two control types for one channel) - blank means every control well counts; if both sc_channel_map and sc_control_list are set, every non-blank control_population is validated at pipeline start to match at least one control_type, failing fast on typos. sigmoid_from_channel names another channel_map row by its name column, whose fitted sigmoid this channel reuses per plate instead of fitting its own - intended for the ':in'/':ex' mask channels, where masking zeroes the background so sigmoid_lower_feature has nothing to measure; only the sigmoid is borrowed, the scale factor still comes from this channel's own dynamic range. The four *_feature columns name just the measured statistic (max, background_mean, ...) - update_channel_map prefixes each with its own row's resolved channel, since measure_intensity writes its measurements as ch<final>__<stat> columns and the final index isn't knowable when you write the map (cycle 2 channel 1's 'max' becomes 'ch4__max'). Writing a value out in full (ch0__background_mean) opts out, so a row can point at another channel's feature on purpose. update_channel_map resolves channel/cycle into final indices against finalize's channel_indices.tsv before calculate_scaling_factors/measure_intensity run. Optional - if null, a dynamic-range-only channel_map is auto-built from sc_autoscale_q1 for scaling, and every channel defaults to measure_in=cell. | `string` |  |  |  |
| `rn_manifest_well` | Well-level manifest(s): which wells of which plates to run. A comma-separated list of paths, e.g. /path/to/plate1_manifest.tsv,/path/to/plate2_manifest.tsv. Each file is tab-separated with no header and one row per well: <well> <row> <col> <plate>, e.g. A01 A 1 PLATE1. The stage workflow also reads a fifth column, the well's source: the plate's index_xml, or the well's ND2 file (wells whose source ends in .nd2 are staged from ND2). Leave unset (null) to have them generated: stage builds them from each plate's index_xml or nd2_dir, and run_pipeline indexes the plate folders in rn_image_dir. | `string` |  |  |  |
| `rn_manifest_registration` | Registration manifest This dictates which plates will be merged and registered. If left to null no merging or registration is performed | `string` |  |  |  |
| `rn_publish_dir` | Directory to store and cache the output. Generally name results | `string` | ../results |  |  |
| `rn_image_dir` | Permanent cache for images [optional] Defaults to: ../results/images (relative to launch dir, independent of rn_publish_dir) | `string` | ../results/images |  |  |
| `rn_decon_dir` | Permanent cache for deconvolutions [optional] Defaults to: ../results/decon (relative to launch dir, independent of rn_publish_dir) | `string` | ../results/decon |  |  |
| `rn_max_project` | Max project prior to running segmentation and cellprofiler Decon is still done in 3d, but results are saved as max projections. | `boolean` |  |  |  |
| `rn_hybrid` | Run in hybrid 2d/3d mode. Masks and decon run and saved in 3d but only cellprofiler is run using max projections. In true ignores rn_max_project. Must be true to enable demultiplexing of nuclear and non-nuclear signals. | `boolean` |  |  |  |
| `rn_wells` | Select only these wells, useful for testing [optional] comma separated string of well ids: A06,B19,C22 | `string` |  |  |  |
| `rn_scratch` | Use scratch space for most workdir operations, which saves IO load on networked filesystems. But this makes debugging harder as tmp results are not available | `boolean` | True |  |  |
| `rn_cache_images` | Cache the final images (flatfield-corrected, deconvolved, demultiplexed, registered, scaled, max-projected) as <plate>/<row>/<col>/<field>.ome.tiff, CZYX, with the channels of later cycles appended. Needed by rn_make_cellcrops, qc_run and sc_autoscale: when turning this off, set those to false as well, otherwise the run stops at startup. Without the cache, CellProfiler runs directly on the finalized images; enable rn_scratch as well to avoid keeping large intermediates. In hybrid or max-projection mode the cache is small, so it's on by default. CellProfiler can't read the cached .ome.tiff files in 3D, so before CellProfiler runs they are split into `<field>_<plate>_<well>_ch<channel>.tiff` (2D and 3D). Set up your CellProfiler pipeline's file names to match this pattern. | `boolean` | True |  |  |
| `rn_make_cellcrops` | Produce h5 files with cellcrops | `boolean` | True |  |  |
| `rn_max_per_field` | When making cellcrops, if there are more then this many cells per field, skip the field | `integer` | 1000 |  |  |
| `rn_conda_env` | Tglow conda env path. Keep in sync with nextflow.config. | `string` | /software/conda/users/ob7/tglow-gamma |  |  |
| `rn_container` | Container for the tglow environment | `string` |  |  |  |

## Staging



| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `st_label` | Resource label for staging | `string` | small_img |  |  |

## Flatfield



| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `ff_run` | Run flatfield estimation or not. Overrides the manifest | `boolean` | True |  |  |
| `ff_global_flatfield` | Fit one flatfield per plate-channel, or one global flatfield per channel shared among the plates of a cycle | `boolean` |  |  |  |
| `ff_label` | Resource label for flatfield estimation | `string` | himem |  |  |
| `ff_mode` | Mode, one of BASICPY, POLY or PE | `string` | POLY |  |  |
| `ff_threshold` | Should images be thresholded prior to fitting, so only foreground pixels are used (see ff_threshold_mode). Helpful in sparse images but can throw off valuation if strong flatfield not handled well or outliers exist. In BASICPY mode a plain Otsu mask is supplied as fitting_weights to fit only actual signal avoiding background fitting. In POLY the polynomial is fit on foreground pixels only. | `boolean` |  |  |  |
| `ff_bin_stat` | [POLY only] Summarise the thresholded images into one value per ff_bin_size bin, pooling the foreground pixels of all images, and fit the polynomial on those bins with equal weight. 'mean': smoothest fit. 'median': ignores bright outliers (debris) but noisier. 'trimmed': mean after dropping ff_bin_trim from each end per bin. 'none': previous behaviour, fit on 4x4 block means of every image. | `string` | mean |  |  |
| `ff_bin_size` | [POLY only] Bin edge in px for ff_bin_stat, must evenly divide the image size (20 gives 108x108 bins at 2160 px). | `integer` | 20 |  |  |
| `ff_bin_trim` | [POLY only] Fraction dropped from each end within a bin when ff_bin_stat is 'trimmed'. | `number` | 0.1 |  |  |
| `ff_bin_min_pixels` | [POLY only] Bins with fewer foreground pixels, pooled over all images, are left out of the fit. | `integer` | 50 |  |  |
| `ff_threshold_mode` | Threshold used with ff_threshold for POLY fitting and the validation images. 'otsu_log': Otsu on log intensities after flooring low values (same as sc_debris_method Otsu_log). 'otsu': 2 class Otsu divided by 4, more lenient but lets background through when the signal is dim. | `string` | otsu_log |  |  |
| `ff_degree` | Degree for polynomial (2-4 recommended). If <=0 special polynomial model used same as PE Harmony fits, else numpy.polynomial.polynomial.polyvander2d used to generate design matrix with all combinations of x^i*y^i. Higher degrees more likely to overfit. | `integer` | 0 |  |  |
| `ff_nimg` | Number of random images to read into memory. Sampled with replacement. If no other option specified, this is number of images flatfield is trained on. | `integer` | 200 |  |  |
| `ff_nimg_test` | Number of images for independent sampling used for testing flatfield. Set 0 to skip flatfield evaluation. | `integer` | 100 |  |  |
| `ff_seed` | Seed for the random image sampling used in flatfield estimation, so flatfields are reproducible between runs. Set null to leave it unseeded. | `integer` | 42 |  |  |
| `ff_merge_n` | Number of images to max project into a compound — nimg times. If >1 basicpy run on nimg images each compound of merge_n images. Set null to run vanilla basicpy with no merging. Useful if low density images and flatfields tend to background signal rather than foreground. Recommended ff_nimg=100 and ff_merge_n=50 starting point but mileage varies. WARNING: samples same images into different compounds so some overlapping. | `integer` |  |  |  |
| `ff_pseudoreplicates` | Pseudoreplicate in memory related to merge_n but instead of disk I/O only nimg images read then pseudoreplicate compound images of size merge_n made. Sampling with replacement and overlaps possible. Goal similar to merge_n but avoids major IO load. Recommended to set nimg high to reduce overlap. | `integer` |  |  |  |
| `ff_pseudoreplicates_test` | Same as ff_pseudoreplicates but for flatfield evaluation | `integer` |  |  |  |
| `ff_use_ridge` | Use ridge regression instead of OLS to fit polynomial. Uses RidgeCV and 10 fold CV to find optimal alpha | `boolean` |  |  |  |
| `ff_all_planes` | Instead of randomly picking one plane for a stack, use all planes. Can cause issues with basicpy as it assumes random variation between images. When rn_max_project true all planes are read and max projected so not an issue. Not recommended. | `boolean` |  |  |  |
| `ff_autosegment` | Apply basicpy autosegment option, opposite of threshold, applies mask erosion. Not recommended, basicpy only. | `boolean` |  |  |  |
| `ff_no_tune` | Do not tune basicpy model. Not recommended, basicpy only. | `boolean` |  |  |  |

## Registration



| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `rg_mode` | Mode use skimage phase cross correlation or pystackreg with translation. CROSS or STACKREG. Currently STACKREG is disabled. | `string` | CROSS |  |  |
| `rg_label` | Resource label for registration | `string` | small |  |  |
| `rg_offset_x` | Offset in X. Positive shifts down (scipy.ndimage.shift convention) | `string` |  |  |  |
| `rg_offset_y` | Offset in Y. Positive shifts down (scipy.ndimage.shift convention) | `string` |  |  |  |
| `rg_eval` | Evaluate registration results with pearson correlation between registration channels. Useful if many signals as images mostly noise. TODO: Threshold image first then correlate | `boolean` | True |  |  |

## Deconvolution



| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `dc_label` | Resource label for deconvolution | `string` | gpu_normal |  |  |
| `dc_run` | Run deconvolution or not | `boolean` |  |  |  |
| `dc_niter` | Number of iterations to run Richardson Lucy deconvolution for | `integer` | 100 |  |  |
| `dc_psf_crop_z` | Number of planes around PSF center to use for decon. Defaults to all in PSF | `integer` |  |  |  |
| `dc_psf_subsample_z` | Select every x planes starting from PSF center. Useful if PSF image has higher z resolution than actual image. For example PSF 100nm spacing and image 500nm spacing set this to 5. dc_psf_crop_z is applied after this. | `integer` |  |  |  |
| `dc_mode` | Implementation of Richardson Lucy to use. Options: clij2 - clij2-fft richardson_lucy clij2_nc - clij2-fft non circulant richardson_lucy rlf_cpu - RedLionFish CPU mode rlf_gpu - RedLionFish GPU mode RedLionFish not recommended when strong edges in data | `string` | clij2_nc |  |  |
| `dc_regularization` | Regularization parameter for Richardson Lucy. Only used for clij2 and clij2_nc modes. Default recommended. See https://forum.image.sc/t/richardson-lucy-deconvolution-large-images/85325/7 and https://pubmed.ncbi.nlm.nih.gov/24436314/ | `number` | 0.0002 |  |  |
| `dc_clip_max` | Pixel value that maps to 65535 when deconvolved images are converted from 32 to 16 bit: `new_intensity = round((intensity / dc_clip_max) * 65535)`. Values above it are clipped to 65535. The default, `5 * 65535 = 327675`, keeps the upper end of the dynamic range, at the cost of some precision for low values. Set to 65535 to keep intensities unchanged and clip everything outside the 16-bit range. Keep it the same between runs so intensities stay comparable. | `integer` | 327675 |  |  |

## Segmentation



| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `cp_run` | Run Cellpose segmentation. The steps after it need the masks: if false, rn_cache_images and cpr_run must also be false (and so rn_make_cellcrops, qc_run and sc_autoscale too), otherwise the run stops at startup. | `boolean` | True |  |  |
| `cp_label` | Resource label for cellpose | `string` | gpu_normal_plus |  |  |
| `cp_cell_size` | Estimated cell size for cellpose in pixels. Default is a reasonable estimates for T cells at 0.149um pixel size | `integer` | 75 |  |  |
| `cp_nucl_size` | Estimated nucleus size for cellpose in pixels. Default is a reasonable estimates for T cells at 0.149um pixel size. | `integer` | 60 |  |  |
| `cp_min_cell_area` | Cellpose min cell area in pixels. Minimal area of ROIs. If null defaults to π (1/6th cp_cell_size)^2 for 2d or 4/3π (1/6th cp_cell_size)^3 for 3d. | `string` |  |  |  |
| `cp_min_nucl_area` | Cellpose min nucleus area in pixels. Minimal area of ROIs. If null defaults to π (1/6th cp_nucl_size)^2 for 2d or 4/3π (1/6th cp_nucl_size)^3 for 3d. | `string` |  |  |  |
| `cp_model` | Cellpose model. util built on cyto2 model and if possible will use nucleus channel. Other models should work in principle. | `string` | cyto2 |  |  |
| `cp_dont_use_nucl_for_declump` | Fit nucleus mask but do not use nuclei to declump objects in mask creation. | `boolean` |  |  |  |
| `cp_downsample` | Downsample images in YX prior to running cellpose. Scales diameter, anisotropy, min cell area, min nucl area to match. Improves speed at cost of mask resolution. Masks scaled up by nearest neighbour interpolation. Recommended integer values producing whole number in YX, 2 is good. | `number` |  |  |  |
| `cp_cell_flow_thresh` | Cellpose flow threshold for cells. See cellpose docs. | `number` | 0.4 |  |  |
| `cp_nucl_flow_thresh` | Cellpose flow threshold for nuclei. See cellpose docs. | `number` | 0.4 |  |  |
| `cp_cell_prob_threshold` | Cellpose cellprob threshold for cells. Between -6 and 6. Higher is tighter masks, lower looser masks. See cellpose docs for details. | `integer` | 0 |  |  |
| `cp_nucl_prob_threshold` | Cellpose cellprob threshold for nuclei. Between -6 and 6. Higher is tighter masks, lower looser masks. See cellpose docs for details. | `integer` | 0 |  |  |
| `rg_plot` | Run only if registration manifest provided. Make before/after images of registration results | `boolean` | True |  |  |

## Scaling



| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `sc_label` | Resource label for scaling | `string` | normal |  |  |
| `sc_manualscale` | Path to scaling_factors.txt with line formatted: <plate>_ch<channel>=<scale> <plate>_ch<channel>=<scale> <plate>_ch<channel>=<scale> Space separated Channels zero indexed <plate> is the reference plate <channel> after merging cycles <scale> factor by which channel in plate is divided | `string` |  |  |  |
| `sc_scale_slope` | Path to scaling_<slope/bias>.txt with one line formatted: <plate>_ch<channel>=<slope/bias> <plate>_ch<channel>=<slope/bias> <plate>_ch<channel>=<slope/bias> Sets shape of sigmoid curve used to weigh scaling factors differently in intensity ranges. Background pixels remain unscaled, smooth transition scales foreground pixels. Pipeline supports only pre-calculated slope and bias, cannot auto-estimate. Must supply both slope and bias if used. If null, scaling_factors applied uniformly. Works with --sc_manualscale and --sc_autoscale. | `string` |  |  |  |
| `sc_scale_bias` | See sc_scale_slope (must supply with sc_scale_slope if supplied) | `string` |  |  |  |
| `sc_autoscale` | Automatically determine scaling factors based on all images in manifest (excluding blacklist) Overrides sc_manualscale Runs after dc_clip_max applied Waits till deconvolution queue empty No feature extraction jobs submitted until autoscale completes Interacts with sc_control_list so dynamic range is optimal after plate offset factors. sc_control_list requires sc_autoscale=true; setting it without sc_autoscale is an error. | `boolean` |  |  |  |
| `sc_autoscale_q1` | The measure_intensity feature stat to read per cell/image for dynamic-range scaling (e.g. 'max' reads the ch<N>__max column). Only used to auto-derive a channel_map when sc_channel_map is null - ignored otherwise, since an explicit channel_map's dynamic_range_feature takes over. Valid options are whatever stat suffixes measure_intensity actually computes, e.g. 'min', 'q25', 'q50', 'mean', 'q75', 'q99', 'q99.9', 'q99.999', 'max'. | `string` | max |  |  |
| `sc_autoscale_q2` | Controls which quantile is taken across all images for chosen q1 Valid options: 0 - 1 | `number` | 0.95 |  |  |
| `sc_uint_max` | Max value of the raw intensity range - dynamic_range_feature quantiles (raw pixel intensities from measure_intensity) are divided by this so scale_factor comes out as a 0-1 ratio, matching what rescale_stack_inplace's `stack /= factor` expects (it has no rescale-back-up step afterward). Only change this if your images aren't 16-bit (e.g. 4095 for 12-bit-in-16-bit-container cameras that were never bit-shifted up). | `integer` | 65535 |  |  |
| `sc_registration_thresh` | Minimum registration correlation an object's matching columns (see sc_registration_pattern) must all meet to be kept; objects below threshold on any matching column (or missing/NaN) are removed before scaling factors are computed. Also used by the QC report (the Registration tab's QC'ed cell count/density plot, and the Intensities tab's stats) - shared rather than duplicated since both are the same registration-QC concept. | `number` | 0.4 |  |  |
| `sc_registration_pattern` | Substring used to find per-channel-pair registration correlation columns in object_features for sc_registration_thresh filtering. Also used by the QC report, same reasoning as sc_registration_thresh. | `string` | registration_corr |  |  |
| `sc_skip_sigmoid` | Skip sigmoid fitting globally and apply the raw scale factor (dynamic range * plate offset) instead - same effect as setting every row's skip_sigmoid=true in sc_channel_map, without needing to edit the file. Has no effect in dynamic-range-only mode (sigmoid fitting is already skipped there, since it needs control images to fit against). | `boolean` | False |  |  |
| `sc_skip_debris_removal` | Overrides the debris-removal feature selection (see sc_debris_max_pct/sc_debris_min_ratio): always use the bare (non-debris-removed) image feature for sigmoid fitting, even on images whose debris QC passes. | `boolean` | False |  |  |
| `sc_offset_mode` | How each plate's control mean is estimated for the plate offset. 'well' (default) averages within each control well first, then across well means - the well is the experimental unit (sc_control_list defines controls per well), so cells within a well are pseudoreplicates rather than independent samples of the plate's brightness. Whenever wells genuinely differ (seeding density, edge effects, pipetting, position) this is the lower-variance estimator, and the advantage grows as cell counts become unequal, since a single dense well can otherwise dominate the plate mean and feed that bias straight into plate_offset. 'cell' pools every control cell on the plate, implicitly weighting by cell count - the original behaviour, kept for reproducing pre-existing scaling factors. The mode is recorded in scaling_index.tsv and consensus_scaling_factors refuses to pool indices whose modes disagree. | `string` | well |  |  |
| `sc_offset_min_cells_per_well` | Control wells with fewer cells than this are dropped from the plate offset mean. Only applies to sc_offset_mode='well', where a well with a handful of cells would otherwise carry the same weight as one with thousands. Wells dropped this way are reported in scaling_warnings.tsv. | `integer` | 10 |  |  |
| `sc_reference_scaling_index` | One or more previous batches' scaling_index.tsv (comma separated, same convention as rn_manifest_well). When set, consensus_scaling_factors pools them with this batch's own index and recomputes the scaling factors over the combined plate set, making the output dynamic range comparable across batches. The pooled recompute reproduces exactly what a single run over all the pooled plates would have produced - it is NOT an average of the per-batch factors, which would be meaningless, since each batch's base_scale carries its own plate-offset anchor (base_scale = m * k, where m is that batch's dimmest control mean and k its saturation per unit control brightness). The current batch always participates in the pool, so the factors can only grow to accommodate it and nothing clips; a warning is raised when this batch is the one setting the scale, i.e. it is brighter per unit control than every reference. Outputs land in rr__scaling/consensus (scaling_index.tsv, scaling_factors.txt, consensus_diagnostics.tsv, scaling_warnings.tsv, plus pass-through sigmoid files) and supersede those in rr__scaling. Requires sc_autoscale. | `string` |  |  |  |
| `rn_stop_after_scaling_factors` | Stop the run once the scaling factors exist. Skips rescale, cellcrops and cellprofiler - the storage and compute heavy steps - but still finalizes the unscaled images, measures them, derives the scaling factors and renders the full QC report, including the Scaling factors tab and the debris/decon sample images, all of which read the unscaled images anyway. Intended for the two-step cross-batch workflow: run each batch with this set to characterise it cheaply, then re-run with sc_reference_scaling_index pointing at the other batches' indices. Requires sc_autoscale, and cannot be combined with sc_scale_in_finalize (which scales inside finalize, leaving no unscaled images to measure). | `boolean` | False |  |  |
| `sc_debris_max_pct` | ch<N>__debris_percentage must be below this for an image to count as clean. Used by the QC report's Debris tab for its no_debris/debris/unusually_high_debris classification (an image at or above this, whose threshold does separate debris from background, is classed "unusually_high_debris" rather than "debris" - see sc_debris_min_ratio), and by calculate_scaling_factors (sc_autoscale) to decide, per image, whether to use that image's debris-removed feature variant for sigmoid fitting - see sc_skip_debris_removal. Experiment-specific - tune per run. | `number` | 10.0 |  |  |
| `sc_debris_min_ratio` | Min ch<N>__threshold_mean_ratio for the threshold to separate debris from background - below this it sits too close to the background mean, which suggests there is no debris to find, so the image is classed "no_debris" and its debris_percentage is not used. Used by the QC report's Debris tab for its no_debris/debris/unusually_high_debris classification (see sc_debris_max_pct) and by calculate_scaling_factors (sc_autoscale) - see sc_debris_max_pct. Experiment-specific - tune per run. | `number` | 2 |  |  |
| `sc_debris_method` | Thresholding method measure_intensity uses to call debris (pixels above the threshold outside the cell mask). One of 'MCE', 'Otsu', 'Otsu_log' or 'Qxx' (a percentile, e.g. 'Q99'). Also used by the QC report's debris overlays (Debris tab) so they match what was measured. | `string` | Otsu_log |  |  |
| `sc_cellmask_expansion` | Pixels to expand the cell mask by before calling debris in measure_intensity, so signal right at the cell edge isn't counted as debris. Also used by the QC report's debris overlays (Debris tab). | `integer` | 0 |  |  |
| `sc_scale_in_finalize` | When scaling is enabled (sc_autoscale or sc_manualscale), controls whether finalize applies it directly (writing straight to processed_images/scaled) or defers to a separate rescale pass that reads processed_images/unscaled. false (default): finalize writes processed_images/unscaled and can run without waiting on scaling factors; rescale then produces processed_images/scaled from that. Keeps an unscaled artifact around and maximizes parallelism. true: finalize waits on scaling factors and writes processed_images/scaled directly, skipping the extra read/write pass; requires sc_manualscale and cannot be combined with sc_autoscale. No effect if scaling is disabled. | `boolean` | False |  |  |
| `sc_publish_unscaled` | Publish the unscaled processed images (rr__processed_images/unscaled) written by finalize when sc_scale_in_finalize is false. Disabling this saves storage - the unscaled images are still written to the work directory and used internally (e.g. by rescale), just not copied into rn_publish_dir. No effect when sc_scale_in_finalize is true, since finalize then writes straight to processed_images/scaled instead. | `boolean` | True |  |  |

## Cellprofiler



| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `cpr_label` |  | `string` | normal |  |  |
| `cpr_conda_env` | Conda env path for the CellProfiler processes (finalize, cellprofiler). Keep in sync with nextflow.config. | `string` | /software/conda/users/ob7/tglow-gamma |  |  |
| `cpr_plugins` | Folder with CellProfiler plugin files, passed to CellProfiler as --plugins-directory. Leave unset (null) if the pipeline uses no plugins. | `string` |  |  |  |
| `cpr_run` |  | `boolean` | True |  |  |
| `cpr_pipeline_2d` |  | `string` |  |  |  |
| `cpr_pipeline_3d` |  | `string` |  |  |  |
| `cpr_no_zip` |  | `boolean` |  |  |  |
| `cpr_container` | Container for the cellprofiler enviroment | `string` |  |  |  |
| `cpr_publish_features_per_well` | Publish CellProfiler feature outputs (rr__features/cellprofiler), written by either the cellprofiler process (cached-images path, rn_cache_images=true) or finalize_and_cellprofiler (combined, non-cached path, rn_cache_images=false) - whichever one actually runs. | `boolean` | False |  |  |
| `cpr_run_concat` | Aggregate each plate's per-well CellProfiler zips into one cell-level and one image-level parquet file (rr__features/cellprofiler_concat). Requires cpr_no_zip=false - each well's zip is self-contained, which loose per-well .txt files are not once staged together for a whole plate. | `boolean` | True |  |  |
| `cpr_merge_strategy` | How to aggregate a child object's numeric columns onto its parent cell when it has a 1:many relationship (e.g. several nucleoli per cell). One of 'mean', 'median', 'sum'. Categorical (non-numeric) columns instead keep the shared value if every child row agrees, or NA if they disagree. | `string` | mean |  |  |
| `cpr_parent_col` | Column used to match a child object row to its parent cell (e.g. CellProfiler's RelateObjects module writes this as Parent_<parent object name>). | `string` | Parent_cell |  |  |
| `cpr_child_pattern` | Regex identifying a CellProfiler output file as a child object to merge onto the parent cell - the first capture group is used as the object's name. Matches everything except _cell.txt, _Image.txt, _Experiment.txt and _Object relationships.txt, which are handled separately. | `string` | ^.*_([a-zA-Z]+\d*)\.txt$ |  |  |

## QC report



| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `qc_run` | Run the QC report subworkflow. Requires rn_cache_images=true, since it reads the measure_intensity parquet output produced inside finalize_images. The General QC tab is always shown, and the Well QC tab whenever well_qc.tsv was produced. The Registration, Intensities and Debris tabs appear whenever their source columns are present in the measurements. The Flatfields, Decon and Scaling factors tabs only appear if the corresponding optional pipeline stage actually ran. | `boolean` | True |  |  |
| `qc_label` | Resource label for the QC report's own processes (selecting/rendering debris samples and building the final HTML) - these previously hardcoded the "tiny" label, which is undersized once real images/masks are actually being loaded. | `string` | normal |  |  |
| `qc_n_sample_registration` | Number of registration images shown (click-through) in the QC report's Registration tab, PER GROUP - the tab shows the worst- and best-aligning fields separately, so 10 means 20 images. Fields are ranked by the percentage of their cells whose registration correlation clears sc_registration_thresh, so the examples are the actual extremes rather than a random sample. | `integer` | 10 |  |  |
| `qc_min_cells_registration` | Minimum segmented cells a field needs before it is eligible as a registration example in the QC report's Registration tab. A field with 3 cells, one of which aligns, scores 33% and would otherwise crowd the worst-aligning list with sparse fields rather than genuine misalignment. | `integer` | 10 |  |  |
| `qc_n_sample_decon` | Number of fields used to build the before/after decon comparison images in the QC report's Decon tab. The most cell-dense fields are picked (one field per well, spread across plates) - decon's effect can't be judged on a sparse field. | `integer` | 10 |  |  |
| `qc_decon_crop_pct` | Center crop applied to each before/after decon image in the QC report's Decon tab, as a % of the original width/height (100 = no crop). Decon's effect is often too subtle to see when the whole field is squeezed into a small QC thumbnail, so zooming into the middle of the field makes it easier to spot. | `number` | 25 |  |  |
| `qc_plate_format` | Plate format used to lay out the per-plate heatmaps in the QC report's General QC and Intensities tabs. One of 'auto', '24', '96', '384' or '1536'. 'auto' infers the format from the highest row/column seen in the data; set it explicitly to override. | `string` | auto |  |  |
| `qc_n_sample_debris` | Number of highest-debris images (per channel, by debris_percentage) rendered as clickable examples in the QC report's Debris tab | `integer` | 10 |  |  |
| `qc_min_cells_per_well` | FAIL a well in rr__qc/well_qc.tsv when it has fewer segmented cells than this. Independent of qc_min_cells_registration (field eligibility for registration examples) and sc_offset_min_cells_per_well (dropping sparse control wells from the plate-offset mean), which serve other steps. | `integer` | 50 |  |  |
| `qc_min_pct_registered` | FAIL a well when fewer than this percent of its cells clear sc_registration_thresh in every registration correlation column - the same rule filter_registration_correlation applies when selecting cells for scaling. Left blank and ignored when the run has no registration columns at all, so a single-cycle run is not penalised. | `number` | 25 |  |  |
| `qc_min_signal_ratio` | A cell counts as low signal when its qc_signal_stat sits below this multiple of its OWN field's ch<N>__background_mean. Compared per field rather than per well or plate, since background varies field to field. | `number` | 1.5 |  |  |
| `qc_max_pct_low_signal` | WARN a well when more than this percent of its cells are low signal (see qc_min_signal_ratio) in any checked channel. Warn rather than fail, because a dim channel is frequently legitimate - a marker genuinely absent in that well - so it is worth surfacing without failing the well. | `number` | 25 |  |  |
| `qc_signal_stat` | Per-cell statistic compared against the field background in the intensity check (e.g. median, mean). Must be a stat measure_intensity actually computes, i.e. a ch<N>__<stat> column. | `string` | q95 |  |  |
| `qc_intensity_skip_channels` | Comma-separated 0-indexed final channels to leave out of the intensity check, e.g. brightfield, where 'above background' is not a meaningful notion. Null checks every channel that has a background_mean measurement. | `string` |  |  |  |
