#!/usr/bin/env nextflow

// Resolve a channel_map's cycle/original-channel numbering (see the manifest's own
// convention) into the final, cycle-merged channel indices calculate_scaling_factors
// and measure_intensity actually need - see update_channel_map.py.
process update_channel_map {
    label "tiny"
    // cache 'deep' is set in conf/processes.config (withName, so a profile's generic
    // process.cache can't override it) - channel_indices is whichever well's copy arrived
    // first, so its path changes between runs even when the contents don't

    conda params.rn_conda_env
    container params.rn_container

    publishDir "$params.rn_publish_dir/rr__scaling/config"

    input:
        path channel_map
        // One channel_indices.tsv per independent reference-plate group - all
        // named "channel_indices.tsv" at their source, so stage each into its
        // own numbered subdir to avoid a staging collision.
        path channel_indices, stageAs: "channel_indices_input?/*"
        path manifest
        path manifest_registration
    output:
        path "updated_channel_map.tsv", emit: updated_channel_map
        path "intensity_mask.txt", emit: intensity_mask
        path "measure_intensity_extra_args.txt", emit: extra_args
        // Re-emitted purely so publishDir copies the user's original channel_map next to
        // the resolved one. Optional because this process also runs with no channel_map at
        // all, where the input is the non-existent NO_CHANNEL_MAP sentinel - Nextflow stages
        // that as a dangling symlink, so a required output here would fail the task.
        path channel_map, emit: channel_map_out, optional: true
    script:
        """
        update_channel_map.py \
        --channel_map $channel_map \
        --channel_indices channel_indices_input*/* \
        --manifest $manifest \
        --manifest_registration $manifest_registration \
        --output_channel_map updated_channel_map.tsv \
        --output_intensity_mask intensity_mask.txt \
        --output_extra_args measure_intensity_extra_args.txt
        """
    stub:
        """
        touch updated_channel_map.tsv
        echo "0:cell" > intensity_mask.txt
        echo "--ref-nucl-channel 0 --qry-nucl-channel 0" > measure_intensity_extra_args.txt
        """
}

// Determine scaling factors and sigmoid bias/slope from per-plate object/image intensity
// parquet files (produced by measure_intensity, aggregated per-plate by stage_as_plate).
process calculate_scaling_factors {
    label params.sc_label

    conda params.rn_conda_env
    container params.rn_container

    publishDir "$params.rn_publish_dir/rr__scaling"

    input:
        val x
        path plate_dirs, stageAs: "measurements/*"
        path channel_map
        path controls
        // md5 of the small user files this task reads (contentHash), only feeds the cache key
        val user_inputs_md5
    output:
        path "scaling_factors.txt", emit: scaling_factors
        path "sigmoid_bias.txt", emit: scaling_bias
        path "sigmoid_slope.txt", emit: scaling_slope
        path "scaling_index.tsv", emit: scaling_index
        path "scaling_warnings.tsv", emit: scaling_warnings
        // Per control image lower/upper values behind each plate's sigmoid x1/x2, for the QC report's density plots
        path "sigmoid_inputs.tsv", emit: sigmoid_inputs
    script:
        cmd =
        """
        calculate_scaling_factors.py \
        --input measurements \
        --output ./ \
        --q1 $params.sc_autoscale_q1 \
        --q2 $params.sc_autoscale_q2 \
        --registration_threshold $params.sc_registration_thresh \
        --registration_feature_pattern $params.sc_registration_pattern \
        --uint_max $params.sc_uint_max \
        --debris_min_ratio $params.sc_debris_min_ratio \
        --debris_max_pct $params.sc_debris_max_pct \
        --offset_mode $params.sc_offset_mode \
        --min_cells_per_well $params.sc_offset_min_cells_per_well \
        """

        if (channel_map.name != "NO_CHANNEL_MAP") {
            cmd += " --channel_map $channel_map"
        }

        if (controls.name != "NO_CONTROLS") {
            cmd += " --controls $controls"
        }

        if (params.sc_skip_sigmoid) {
            cmd += " --skip_sigmoid"
        }

        if (params.sc_skip_debris_removal) {
            cmd += " --skip_debris_removal"
        }

        cmd
    stub:
        """
        touch scaling_factors.txt
        touch sigmoid_bias.txt
        touch sigmoid_slope.txt
        touch scaling_index.tsv
        touch scaling_warnings.tsv
        touch sigmoid_inputs.tsv
        """
}


// Pool this batch's scaling_index.tsv with one or more previous batches' and recompute the
// scaling factors over the combined plate set, so the output dynamic range is comparable
// across batches. Produces a drop-in replacement for calculate_scaling_factors' own
// scaling_factors.txt - see scaling_reference_plan.md for the derivation.
process consensus_scaling_factors {
    label params.sc_label

    conda params.rn_conda_env
    container params.rn_container

    publishDir "$params.rn_publish_dir/rr__scaling/consensus"

    input:
        // The current index is staged under its own name because this process also DECLARES
        // scaling_index.tsv as an output; the references are numbered (ref1.tsv, ref2.tsv, ...)
        // because every one of them is really called scaling_index.tsv too and would otherwise
        // collide. Provenance survives the renaming - each file carries its own ref_plate column.
        path current_index, stageAs: "current_scaling_index.tsv"
        path reference_indices, stageAs: "ref*.tsv"
        // Passed through unchanged so rr__scaling/consensus is a complete, self-contained
        // replacement set: the sigmoid is fit in raw intensity units and is independent of
        // scale_factor, so pooling never invalidates it.
        path sigmoid_bias, stageAs: "in_sigmoid_bias.txt"
        path sigmoid_slope, stageAs: "in_sigmoid_slope.txt"
        // md5 of the small user files this task reads (contentHash), only feeds the cache key
        val user_inputs_md5
    output:
        path "scaling_factors.txt", emit: scaling_factors
        path "scaling_index.tsv", emit: scaling_index
        path "consensus_diagnostics.tsv", emit: diagnostics
        path "scaling_warnings.tsv", emit: scaling_warnings
        path "sigmoid_bias.txt", emit: scaling_bias
        path "sigmoid_slope.txt", emit: scaling_slope
    script:
        """
        consensus_scaling_factors.py \
        --current $current_index \
        --references $reference_indices \
        --output ./

        cp $sigmoid_bias sigmoid_bias.txt
        cp $sigmoid_slope sigmoid_slope.txt
        """
    stub:
        """
        touch scaling_factors.txt
        touch scaling_index.tsv
        touch consensus_diagnostics.tsv
        touch scaling_warnings.tsv
        touch sigmoid_bias.txt
        touch sigmoid_slope.txt
        """
}

