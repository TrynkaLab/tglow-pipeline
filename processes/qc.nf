#!/usr/bin/env nextflow

// Picks the qc_n_sample_decon most cell-dense fields (one per well, spread across
// plates) from object_features, for Tab 4's before/after decon examples - decon's
// effect is hard to judge on a sparse field. See select_decon_samples.py.
process qc_select_decon_samples {
    label params.qc_label

    conda params.rn_conda_env
    container params.rn_container

    publishDir "$params.rn_publish_dir/rr__qc/samples/decon"

    input:
        path plate_dirs, stageAs: "measurements/*"
        val n_samples
    output:
        path "decon_samples.tsv", emit: samples
    script:
        """
        select_decon_samples.py --input measurements --n ${n_samples} \
        --output decon_samples.tsv
        """
    stub:
        // One fabricated row per staged plate dir, rather than just a header: the
        // plate names are real (stage_as_plate names its output dir after the plate),
        // so the registration join in qc_report.nf and qc_decon_samples itself still
        // get exercised under -stub-run. The well/field/count are placeholders -
        // qc_decon_samples' own stub block never reads an image.
        """
        printf "plate\\trow\\tcol\\twell\\tfield\\tn_cells\\n" > decon_samples.tsv
        for plate_dir in measurements/*/; do
            printf "%s\\tA\\t1\\tA01\\t1\\t1\\n" "\$(basename \$plate_dir)" >> decon_samples.tsv
        done
        """
}


// Build one "before decon" / "after decon" side-by-side PNG per channel for a single
// sampled field. Reuses stage_cellprofiler.py (the same tool `finalize` uses to apply
// registration and merge cycle channels) against the raw image dir and the decon dir in
// turn, so the comparison is made at the same final, registration-merged channel layout
// the rest of the pipeline uses - without reimplementing that merge logic here.
//
// The (well, field) pairs come from qc_select_decon_samples (the most cell-dense
// fields), so the field is staged explicitly rather than always taking field 1, and
// n_cells is carried through purely for the output filenames/titles.
//
// A dummy (empty or dangling) raw/decon image dir is tolerated: that side is simply not
// staged and is rendered as a blank panel, rather than failing the task. A QC sample
// image is not worth taking a whole run down for, and the raw images in particular are
// routinely not kept around by the time the report is built - see the script block.
process qc_decon_samples {
    label params.qc_label

    conda params.rn_conda_env
    container params.rn_container

    scratch params.rn_scratch
    publishDir "$params.rn_publish_dir/rr__qc/samples/decon"

    input:
        // Only the sampled well's dirs are staged (one per cycle, see wellToPath), so the cache
        // key doesn't depend on other wells/plates. input_fingerprint only feeds the cache key,
        // catching regenerated storeDir inputs that the staged path hash misses under lenient
        tuple val(well), val(qry_plates), val(field), val(n_cells), path(raw_dirs, stageAs: "raw/cycle?/*"), path(decon_dirs, stageAs: "decon/cycle?/*"), path(registration_dirs, stageAs: "registration_in/*"), val(input_fingerprint)
        // Waits for every decon task, the value itself is constant
        val decon_barrier
    output:
        path "before_after/*.png", emit: images
    script:
        well_id = well.well
        ref_plate = well.plate
        merge_flag = qry_plates ? "--plate_merge " + qry_plates.join(" ") : ""
        registration_flag = registration_dirs ? "--registration_dir ./registration" : ""
        // Rebuild <plate>/<row>/<col> from the per-cycle dirs, cycle<i> follows wellToPath's order
        plates = [ref_plate] + (qry_plates ?: [])
        link_cmd = ["raw", "decon"].collect{ dir -> plates.withIndex().collect{ plate, i ->
            "mkdir -p ${dir}_images/${plate}/${well.row}\nln -s \$(pwd)/${dir}/cycle${i + 1}/${well.col} ${dir}_images/${plate}/${well.row}/${well.col}\n"
        }.join("") }.join("")
        if (registration_dirs) {
            link_cmd += "mkdir -p registration/${ref_plate}/${well.row}\nln -s \$(pwd)/registration_in/${well.col} registration/${ref_plate}/${well.row}/${well.col}\n"
        }
        """
        ${link_cmd}
        mkdir -p before after before_after

        # Either side can be staged as a dummy image dir: wellToPath builds the raw/decon
        # paths unconditionally, and Nextflow stages a path that doesn't exist as a dangling
        # symlink rather than failing. The usual cause is the pre-decon images not being kept
        # for the run (rn_image_dir then holds only the per-plate manifest.tsv), which used to
        # take the whole pipeline down here - stage_cellprofiler.py indexes 0 wells and
        # ProcessedImageProvider.build_channel_index raises KeyError on plates[0].
        #
        # So only stage a side that actually has image files behind it, and leave its output
        # dir empty otherwise. make_decon_before_after.py renders a blank panel for an empty
        # side, so Tab 4 still gets its PNGs (blank where there is nothing to show) instead of
        # a QC sample image failing the run.
        if [ -n "\$(find -L ./raw_images -type f -print -quit 2>/dev/null)" ]; then
            stage_cellprofiler.py \
            --input ./raw_images \
            --output ./before \
            --output_format OME_TIFF \
            --well ${well_id} \
            --plate ${ref_plate} \
            --fields ${field} \
            ${merge_flag} \
            ${registration_flag}
        else
            echo "qc_decon_samples: no images staged under ./raw_images - the 'before' panel will be blank" >&2
        fi

        if [ -n "\$(find -L ./decon_images -type f -print -quit 2>/dev/null)" ]; then
            stage_cellprofiler.py \
            --input ./decon_images \
            --output ./after \
            --output_format OME_TIFF \
            --well ${well_id} \
            --plate ${ref_plate} \
            --fields ${field} \
            ${merge_flag} \
            ${registration_flag}
        else
            echo "qc_decon_samples: no images staged under ./decon_images - the 'after' panel will be blank" >&2
        fi

        make_decon_before_after.py \
        --before ./before \
        --after ./after \
        --plate ${ref_plate} \
        --well ${well_id} \
        --field ${field} \
        --n_cells ${n_cells} \
        --crop_pct ${params.qc_decon_crop_pct} \
        --output ./before_after
        """
    stub:
        """
        mkdir -p before_after
        touch before_after/${well.plate}_${well.well}_${field}_ch0_cells${n_cells}_before_after.png
        """
}


// Picks the top qc_n_sample_debris highest-debris images per (channel, class) -
// "unusually_high_debris" and "debris", the same 3-way classification Tab 7's summary
// table uses (see tab_debris.py) - from image_features, for Tab 7's clickable
// example viewers. See select_debris_samples.py.
process qc_select_debris_samples {
    label params.qc_label

    conda params.rn_conda_env
    container params.rn_container

    publishDir "$params.rn_publish_dir/rr__qc/samples/debris"

    input:
        path plate_dirs, stageAs: "measurements/*"
        val n_samples
        val debris_max_pct
        val debris_min_ratio
    output:
        path "debris_samples.tsv", emit: samples
    script:
        """
        select_debris_samples.py --input measurements --n ${n_samples} \
        --debris_max_pct ${debris_max_pct} --debris_min_ratio ${debris_min_ratio} \
        --output debris_samples.tsv
        """
    stub:
        """
        printf "channel\\tsample_class\\tplate\\trow\\tcol\\twell\\tfield\\tdebris_percentage\\n" > debris_samples.tsv
        """
}


// Re-renders one debris-mask overlay PNG for a single (plate, well, field, channel)
// picked by qc_select_debris_samples. Images/masks are fed from
// measured_images_and_masks (see qc_report.nf) - the exact images measure_intensity
// itself measured, not necessarily the final rescaled images - and staged the
// same way processes/intensity.nf's own measure_intensity process does
// (path(..., stageAs: "input_images/*")), so make_debris_overlay.py can read them
// with the same AICSImageReader/ImageQuery path measure_well itself uses, instead
// of guessing at a raw TIFF's axis order.
process qc_debris_samples {
    label params.qc_label

    conda params.rn_conda_env
    container params.rn_container
    
    publishDir "$params.rn_publish_dir/rr__qc/samples/debris"

    input:
        // channel_num, not "channel" - a val() input named "channel" is shadowed by
        // Nextflow's own top-level `channel` binding (an alias for nextflow.Channel)
        // inside script/stub string interpolation, so ${channel} silently resolves
        // to "class nextflow.Channel" instead of the input value. sample_class (not
        // "class") avoids the same class of bug - every Groovy object has an
        // implicit .class property.
        tuple val(well), val(field), val(channel_num), val(sample_class), val(debris_percentage), val(threshold_ratio), path(images, stageAs: "input_images/*"), path(masks, stageAs: "input_masks/*")
    output:
        path "debris_samples/*.png", optional: true, emit: images
    script:
        """
        mkdir -p input/${well.relpath} debris_samples
        ln -s \$(pwd)/input_images/* input/${well.relpath}/
        ln -s \$(pwd)/input_masks/* input/${well.relpath}/

        make_debris_overlay.py \
        --path input/ \
        --channel ${channel_num} \
        --plate ${well.plate} \
        --well ${well.well} \
        --field ${field} \
        --sample_class ${sample_class} \
        --debris_percentage ${debris_percentage} \
        --threshold_ratio ${threshold_ratio} \
        --debris-method ${params.sc_debris_method} \
        --cellmask-expansion ${params.sc_cellmask_expansion} \
        --output ./debris_samples
        """
    stub:
        """
        mkdir -p debris_samples
        touch debris_samples/${well.plate}_${well.well}_${field}_ch${channel_num}_${sample_class}_pct0.00_ratio0.00_debris.png
        """
}


// Renders the final self-contained qc_report.html from whichever tabs are available.
// Missing optional inputs are passed as NO_X placeholders (same convention used
// elsewhere in the pipeline) - render_qc_report.py treats a nonexistent path as "tab
// not available" rather than erroring.
process qc_render_report {
    label params.qc_label

    conda params.rn_conda_env
    container params.rn_container

    publishDir "$params.rn_publish_dir/rr__qc"

    input:
        path plate_dirs, stageAs: "measurements/*"
        path manifest_file
        path blacklist_file
        path registration_manifest_file
        val registration_barrier
        path registration_images_dir
        val rg_params_json
        val show_flatfield
        val flatfield_barrier
        path flatfields_dir
        val ff_global_flatfield
        val ff_params_json
        val show_decon
        val dc_params_json
        path decon_pngs, stageAs: "decon_samples/*"
        val show_scaling
        val sc_params_json
        path scaling_index
        // scaling_warnings.tsv from calculate_scaling_factors and (when it ran)
        // consensus_scaling_factors. Numbered to dodge the shared basename; an empty
        // list stages nothing and the glob below then expands to no files.
        path scaling_warnings, stageAs: "scaling_warnings/warn*.tsv"
        // Per control image values behind the sigmoid x1/x2 (or the NO_SIGMOID_INPUTS placeholder)
        path sigmoid_inputs
        path debris_pngs, stageAs: "debris_samples/*"
        path well_qc
        val pipeline_version
        // md5 of the small user files this task reads (contentHash), only feeds the cache key
        val user_inputs_md5
    output:
        path "qc_report.html"
    script:
        decon_flag = show_decon ? "--show_decon" : ""
        scaling_flag = show_scaling ? "--show_scaling" : ""
        // Passing the flag with no values is meaningful: it draws the panel saying nothing
        // was raised. Omitting it entirely draws no panel at all.
        warnings_flag = scaling_warnings ? "--scaling_warnings scaling_warnings/*.tsv" : ""
        // Autoscale with manual sigmoid overrides: the report draws the fitted sigmoids, not the
        // applied ones (see subworkflows/scaling_factors.nf), so render_qc_report.py flags it
        manual_sigmoid_flag = (params.sc_autoscale && params.sc_scale_slope != null) ? "--manual_sigmoid" : ""
        """
        render_qc_report.py \
        --measurements_dir measurements \
        --manifest ${manifest_file} \
        --output qc_report.html \
        --pipeline_version '${pipeline_version}' \
        --blacklist ${blacklist_file} \
        --registration_manifest ${registration_manifest_file} \
        --registration_images_dir ${registration_images_dir} \
        --rg_params '${rg_params_json}' \
        --qc_regcor ${params.sc_registration_thresh} \
        --qc_registration_pattern ${params.sc_registration_pattern} \
        --qc_plate_format ${params.qc_plate_format} \
        --qc_n_sample_registration ${params.qc_n_sample_registration} \
        --qc_min_cells_registration ${params.qc_min_cells_registration} \
        --qc_debris_max_pct ${params.sc_debris_max_pct} \
        --qc_debris_min_ratio ${params.sc_debris_min_ratio} \
        ${show_flatfield ? "--show_flatfield" : ""} \
        --flatfields_dir ${flatfields_dir} \
        ${ff_global_flatfield ? "--ff_global_flatfield" : ""} \
        --ff_params '${ff_params_json}' \
        ${decon_flag} \
        --decon_samples_dir decon_samples \
        --dc_params '${dc_params_json}' \
        ${scaling_flag} \
        --scaling_index ${scaling_index} \
        --sc_params '${sc_params_json}' \
        ${warnings_flag} \
        ${manual_sigmoid_flag} \
        --sigmoid_inputs ${sigmoid_inputs} \
        --debris_samples_dir debris_samples \
        --well_qc ${well_qc}
        """
    stub:
        """
        touch qc_report.html
        """
}


// Per-well QC table (rr__qc/well_qc.tsv) - the machine-readable companion to the QC
// report's plots, so a downstream analysis can filter wells without parsing the HTML.
process qc_well_table {
    label params.qc_label

    conda params.rn_conda_env
    container params.rn_container

    publishDir "$params.rn_publish_dir/rr__qc"

    input:
        path plate_dirs, stageAs: "measurements/*"
        path blacklist_file
        path well_index_file
        path registration_manifest
        // md5 of the small user files this task reads (contentHash), only feeds the cache key
        val user_inputs_md5
    output:
        path "well_qc.tsv"
    script:
        cmd =
        """
        build_well_qc.py \
        --input measurements \
        --output well_qc.tsv \
        --min_cells_per_well $params.qc_min_cells_per_well \
        --min_pct_registered $params.qc_min_pct_registered \
        --registration_threshold $params.sc_registration_thresh \
        --registration_feature_pattern $params.sc_registration_pattern \
        --min_signal_ratio $params.qc_min_signal_ratio \
        --max_pct_low_signal $params.qc_max_pct_low_signal \
        --signal_stat $params.qc_signal_stat \
        --well_index $well_index_file \
        """

        if (blacklist_file.name != "NO_BLACKLIST") {
            cmd += " --blacklist $blacklist_file"
        }

        if (registration_manifest.name != "NO_REGISTRATION_MANIFEST") {
            cmd += " --registration_manifest $registration_manifest"
        }

        if (params.qc_intensity_skip_channels != null) {
            cmd += " --skip_channels $params.qc_intensity_skip_channels"
        }

        cmd
    stub:
        """
        touch well_qc.tsv
        """
}
