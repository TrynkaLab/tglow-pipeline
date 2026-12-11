include { validateManifestContent; validatePeFlatfieldSources; validateBlacklistContent; validateRegistrationManifestContent; validateControlListContent; validateChannelMapContent; validateChannelMapControlPopulations; validateControlListCoversPlates; validateScalingIndexContent; formatValidationErrors } from './validateInputs.nf'
include { asBoolean } from './utils.nf'

// Sanity check the run parameters, erroring out early on invalid combinations
def checkParamsMain(params) {


    // Basic IO checks for input files
    checkParamsBase(params)

    // Checks for scaling parameters
    checkParamsScaling(params)

    // Check cellprofiler parameters
    checkParamsCpr(params)

    // Check flatfield estimation parameters
    checkParamsFlatfield(params)

    // Check deconvolution parameters
    checkParamsDecon(params)

    // Check registration parameters
    checkParamsRegistration(params)

    // Check QC report parameters
    checkParamsQc(params)

    // Check cellcrops
    if (params.rn_make_cellcrops && !params.rn_cache_images) {
        error("rn_cache_images must be true when rn_make_cellcrops is true")
    }
    

    // Check cellpose is run
    if ((!params.cp_run && params.rn_cache_images) || (!params.cp_run && params.cpr_run)) {
        error("rn_cache_images & cpr_run can only be true when cp_run is also true")
    }
}


def checkParamsBase(params) {
        //------------------------------------------------------------
        // Defaults & sanity checks
        //------------------------------------------------------------
        if (params.rn_publish_dir == null) {
            error "rn_publish_dir file parameter is required: --rn_publish_dir"
        }
        
        if (params.rn_manifest == null) {
            error "rn_manifest file parameter is required: --rn_manifest"
        }
        
        if (!file(params.rn_manifest).exists()) {
            error("Specified manifest file does not exist or is not readable")
        }

        def manifestErrors = validateManifestContent(params.rn_manifest)
        if (manifestErrors) {
            error(formatValidationErrors("rn_manifest", manifestErrors))
        }

        // Check blacklist
        if (params.rn_blacklist != null) {
            if (!file(params.rn_blacklist).exists()) {
                error("Specified blacklist file does not exist or is not readable")
            }

            def blacklistErrors = validateBlacklistContent(params.rn_blacklist)
            if (blacklistErrors) {
                error(formatValidationErrors("rn_blacklist", blacklistErrors))
            }
        }

        // Check registration manifest
        if (params.rn_manifest_registration != null) {
            if (!file(params.rn_manifest_registration).exists()) {
                error("Specified registration manifest file does not exist or is not readable")
            }

            def registrationErrors = validateRegistrationManifestContent(params.rn_manifest_registration)
            if (registrationErrors) {
                error(formatValidationErrors("rn_manifest_registration", registrationErrors))
            }
        }

        // Check well level manifest(s) - comma separated list of paths
        if (params.rn_manifest_well != null) {
            params.rn_manifest_well.split(',').each { path ->
                if (!file(path).exists()) {
                    error("Specified rn_manifest_well file does not exist or is not readable: ${path}")
                }
            }
        }

        if (params.rn_cache_images && !(params.rn_max_project || params.rn_hybrid)) {
            log.warn "Caching images in 3d mode can take up a lot of space, are you sure this is what you want?"
        }

        // rn_hybrid ignores rn_max_project - warn so it's not mistaken for both being active
        if (params.rn_hybrid && params.rn_max_project) {
            log.warn "Both rn_hybrid and rn_max_project are true - rn_hybrid ignores rn_max_project, so rn_max_project has no effect"
        }

}


def checkParamsScaling(params) {
    if (!params.sc_autoscale && params.sc_control_list != null) {
        error "Provided --sc_control_list but --sc_autoscale false. Either drop --sc_control_list or set --sc_autoscale true"
    }
    
    if ((params.sc_manualscale != null) && params.sc_autoscale) {
        log.warn "Both sc_autoscale and sc_manualscale are provided, sc_manualscale will be overridden"
    }
        
    // Check control list
    if (params.sc_control_list != null) {
        if (!file(params.sc_control_list).exists()) {
            error("Specified control list file does not exist or is not readable")
        }

        def controlListErrors = validateControlListContent(params.sc_control_list)
        if (controlListErrors) {
            error(formatValidationErrors("sc_control_list", controlListErrors))
        }
    }

    // Check channel map
    if (params.sc_channel_map != null) {
        if (!file(params.sc_channel_map).exists()) {
            error("Specified channel map file does not exist or is not readable")
        }

        def channelMapErrors = validateChannelMapContent(params.sc_channel_map)
        if (channelMapErrors) {
            error(formatValidationErrors("sc_channel_map", channelMapErrors))
        }
    }

    // Cross-check channel_map's control_population values against the control list's
    // control_type values - needs both files, since there's nothing to check a
    // population against without a control list (and vice versa, an unused control
    // list without a channel_map isn't a misconfiguration worth failing on).
    if (params.sc_channel_map != null && params.sc_control_list != null) {
        def controlPopulationErrors = validateChannelMapControlPopulations(params.sc_channel_map, params.sc_control_list)
        if (controlPopulationErrors) {
            error(formatValidationErrors("sc_channel_map control_population", controlPopulationErrors))
        }

        // Every scaled plate needs control wells, else it silently gets plate_offset = 1.0
        def coverageErrors = validateControlListCoversPlates(params.rn_manifest, params.rn_manifest_registration, params.sc_channel_map, params.sc_control_list)
        if (coverageErrors) {
            error(formatValidationErrors("sc_control_list", coverageErrors))
        }
    }

    // sc_control_list and sc_channel_map are both optional: with neither set, autoscale
    // falls back to dynamic-range-only scaling (sc_autoscale_q1/q2, no plate offsets or
    // sigmoid fitting). But plate-offset correction needs a feature to average per channel,
    // which only comes from sc_channel_map's plate_offset_feature column, so sc_control_list
    // requires sc_channel_map to also be set.
    if (params.sc_autoscale) {
        if (params.sc_control_list != null && params.sc_channel_map == null) {
            error("sc_control_list requires sc_channel_map to be set - calculate_scaling_factors needs it to know which measured feature to average per channel for the plate offset")
        }

        if (!params.rn_cache_images) {
            error("Autoscaling is set to true, but image caching is disabled. Please set params.rn_cache_images=true")
        }
    }

    // sc_offset_mode picks the plate-mean estimator - anything else would silently fall
    // through argparse's choices= and fail the task rather than the submission.
    if (!(params.sc_offset_mode in ["well", "cell"])) {
        error("sc_offset_mode must be 'well' or 'cell', got '${params.sc_offset_mode}'")
    }

    if (params.sc_offset_min_cells_per_well.toString().toInteger() < 1) {
        error("sc_offset_min_cells_per_well must be at least 1, got '${params.sc_offset_min_cells_per_well}'")
    }

    // sc_reference_scaling_index pools previous batches' scaling_index.tsv with this batch's
    // own, so there has to BE a this-batch index to pool - which only sc_autoscale produces.
    if (params.sc_reference_scaling_index != null) {
        if (!asBoolean(params.sc_autoscale)) {
            error("sc_reference_scaling_index requires sc_autoscale - the consensus pools the reference indices with this batch's own scaling_index.tsv, which only autoscale produces")
        }

        params.sc_reference_scaling_index.toString().split(',').each { ref ->
            def refFile = file(ref.trim())
            if (!refFile.exists()) {
                error("Specified sc_reference_scaling_index file does not exist or is not readable: ${ref.trim()}")
            }

            def refErrors = validateScalingIndexContent(refFile)
            if (refErrors) {
                error(formatValidationErrors("sc_reference_scaling_index (${refFile.name})", refErrors))
            }
        }
    }

    // rn_stop_after_scaling_factors stops once the factors exist - meaningless without
    // autoscale (nothing is being derived), and incompatible with sc_scale_in_finalize
    // (which scales inside finalize, so there is no unscaled artifact to measure).
    if (asBoolean(params.rn_stop_after_scaling_factors)) {
        if (!asBoolean(params.sc_autoscale)) {
            error("rn_stop_after_scaling_factors requires sc_autoscale - there are no scaling factors being calculated to stop after")
        }

        if (asBoolean(params.sc_scale_in_finalize)) {
            error("rn_stop_after_scaling_factors cannot be combined with sc_scale_in_finalize - finalize would already have applied scaling, leaving no unscaled images to measure or a separate rescale pass to skip")
        }
    }


    // Check manual scale
    if (params.sc_manualscale != null) {
        if (!file(params.sc_manualscale).exists()) {
            error("Specified manual scale file does not exist or is not readable")
        }
    }

    // sc_scale_slope and sc_scale_bias must be supplied together, or neither -
    // rescale_images.py errors out on this deep in the run, so catch it here instead
    if ((params.sc_scale_slope != null) != (params.sc_scale_bias != null)) {
        error("Must supply both --sc_scale_slope and --sc_scale_bias, or neither")
    }

    // Check scale slope/bias files
    if (params.sc_scale_slope != null) {
        if (!file(params.sc_scale_slope).exists()) {
            error("Specified sc_scale_slope file does not exist or is not readable")
        }
    }

    if (params.sc_scale_bias != null) {
        if (!file(params.sc_scale_bias).exists()) {
            error("Specified sc_scale_bias file does not exist or is not readable")
        }
    }

    // sc_scale_in_finalize applies scaling directly in finalize, before any unscaled images
    // exist to measure/estimate factors from - so it can only work with pre-supplied manual
    // factors, never with autoscale (which needs those unscaled images first).
    if (params.sc_scale_in_finalize) {
        if (params.sc_manualscale == null) {
            error("sc_scale_in_finalize requires sc_manualscale to be set - autoscale factors cannot be estimated without first producing unscaled finalized images, which sc_scale_in_finalize skips")
        }
        if (params.sc_autoscale) {
            error("sc_scale_in_finalize cannot be combined with sc_autoscale - autoscale factors require measuring the unscaled finalized images first, which sc_scale_in_finalize skips producing")
        }
    }

    // Autoscale factors are estimated from the unscaled finalized images, which only exist
    // when images are cached
    if (params.sc_autoscale && !params.rn_cache_images) {
        error("sc_autoscale requires rn_cache_images to be true - autoscale factors are estimated from the cached, finalized unscaled images")
    }

}


def checkParamsCpr(params) {
    if (params.cpr_run) {
        if (params.rn_max_project || params.rn_hybrid) {
            if (params.cpr_pipeline_2d == null) {
                error("Running in hybrid or 2d mode with cpr_run=true, but cpr_pipeline_2d is not set")
            }
            if (!file(params.cpr_pipeline_2d).exists()) {
                error("Specified 2d cellprofiler pipeline is not accessible")
            }
            if (params.cpr_pipeline_3d != null) {
                log.warn "cpr_pipeline_3d is set but running in hybrid/2d mode - cpr_pipeline_3d will be ignored"
            }
        } else {
            if (params.cpr_pipeline_3d == null) {
                error("Running in 3d mode with cpr_run=true, but cpr_pipeline_3d is not set")
            }
            if (!file(params.cpr_pipeline_3d).exists()) {
                error("Specified 3d cellprofiler pipeline is not accessible")
            }
            if (params.cpr_pipeline_2d != null) {
                log.warn "cpr_pipeline_2d is set but running in 3d mode - cpr_pipeline_2d will be ignored"
            }
        }

        // cpr_plugins is passed straight to --plugins-directory with no validation otherwise.
        // It defaults to null (no plugins), so a path that is set but missing is a mistake
        if (params.cpr_plugins != null && !file(params.cpr_plugins).isDirectory()) {
            error("cpr_plugins is not an existing directory: ${params.cpr_plugins}. Point it at the folder with your CellProfiler plugins, or leave it unset if you don't use any.")
        }

        if (asBoolean(params.cpr_run_concat) && asBoolean(params.cpr_no_zip)) {
            error("cpr_run_concat requires cpr_no_zip to be false - plate-level concatenation needs each well's CellProfiler output as a self-contained zip")
        }

        if (asBoolean(params.cpr_run_concat) && !(params.cpr_merge_strategy in ["mean", "median", "sum"])) {
            error("cpr_merge_strategy must be one of ['mean', 'median', 'sum'] but got: ${params.cpr_merge_strategy}")
        }
    }

}


def checkParamsFlatfield(params) {
    if (params.ff_run) {
        def valid_modes = ["BASICPY", "POLY", "PE"]
        if (!(params.ff_mode in valid_modes)) {
            error("ff_mode must be one of ${valid_modes} but got: ${params.ff_mode}")
        }
        if (params.ff_mode == "PE" && params.rn_manifest != null && file(params.rn_manifest).exists()) {
            def peErrors = validatePeFlatfieldSources(params.rn_manifest)
            if (peErrors) {
                error(formatValidationErrors("rn_manifest", peErrors))
            }
        }
        def valid_threshold_modes = ["otsu_log", "otsu"]
        if (!(params.ff_threshold_mode in valid_threshold_modes)) {
            error("ff_threshold_mode must be one of ${valid_threshold_modes} but got: ${params.ff_threshold_mode}")
        }
        def valid_bin_stats = ["mean", "median", "trimmed", "none"]
        if (!(params.ff_bin_stat in valid_bin_stats)) {
            error("ff_bin_stat must be one of ${valid_bin_stats} but got: ${params.ff_bin_stat}")
        }
    }
}


def checkParamsDecon(params) {
    if (params.dc_run) {
        def valid_modes = ["clij2", "clij2_nc", "rlf_cpu", "rlf_gpu"]
        if (!(params.dc_mode in valid_modes)) {
            error("dc_mode must be one of ${valid_modes} but got: ${params.dc_mode}")
        }

        // Decon's storeDir is rn_decon_dir - if it matches rn_image_dir, decon output
        // would land on top of the raw images
        if (params.rn_image_dir == params.rn_decon_dir) {
            error("rn_image_dir and rn_decon_dir must not be the same path when dc_run is true")
        }

        // Deconvolution can't be skipped per plate: with dc_run on, segmentation and finalize
        // read every plate from the decon output, so a dc_psfs = none plate would be dropped
        // (or, with registration, make finalize wait forever on its decon). The manifest has
        // already been validated by checkParamsBase, so the columns exist
        def lines = new File(params.rn_manifest).readLines().findAll { !it.trim().isEmpty() }
        def header = lines[0].split('\t', -1)*.trim()
        def iPlate = header.indexOf("plate")
        def iPsfs = header.indexOf("dc_psfs")
        def noPsfPlates = lines.drop(1).collect { it.split('\t', -1)*.trim() }
            .findAll { fields -> fields[iPsfs] == "none" }
            .collect { fields -> fields[iPlate] }
        if (noPsfPlates) {
            error("dc_run is true but plate(s) ${noPsfPlates.join(', ')} have dc_psfs = none. " +
                  "Deconvolution can't be skipped per plate: either give every plate PSFs " +
                  "(only the channels listed in dc_psfs are deconvolved), or set dc_run = false.")
        }
    }
}


def checkParamsRegistration(params) {
    if (params.rn_manifest_registration != null) {
        // STACKREG is disabled due to dependency issues with pystackreg (see nextflow.config)
        if (params.rg_mode != "CROSS") {
            error("rg_mode '${params.rg_mode}' is not supported - only 'CROSS' is currently enabled (STACKREG is disabled due to dependency issues)")
        }
    }
}


def checkParamsQc(params) {
    if (params.qc_run && !params.rn_cache_images) {
        error("qc_run requires rn_cache_images to be true - the QC report reads the measure_intensity parquet output produced inside finalize_images")
    }
}