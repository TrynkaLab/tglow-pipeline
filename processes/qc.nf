#!/usr/bin/env nextflow

// Build one "before decon" / "after decon" side-by-side PNG per channel for a single
// sampled well. Reuses stage_cellprofiler.py (the same tool `finalize` uses to apply
// registration and merge cycle channels) against the raw image dir and the decon dir in
// turn, so the comparison is made at the same final, registration-merged channel layout
// the rest of the pipeline uses - without reimplementing that merge logic here.
process qc_decon_samples {
    label params.sc_label

    conda params.rn_conda_env
    container params.rn_container

    scratch params.rn_scratch

    input:
        tuple val(well_id), val(ref_plate), val(qry_plates)
        path raw_image_dir
        path decon_dir
        path registration_dir
        val decon_barrier
    output:
        path "before_after/*.png", emit: images
    script:
        merge_flag = qry_plates ? "--plate_merge " + qry_plates.join(" ") : ""
        registration_flag = (registration_dir.name != "NO_REGISTRATION") ? "--registration_dir ${registration_dir}" : ""
        """
        mkdir -p before after before_after

        stage_cellprofiler.py \
        --input ${raw_image_dir} \
        --output ./before \
        --output_format OME_TIFF \
        --well ${well_id} \
        --plate ${ref_plate} \
        --fields 1 \
        ${merge_flag} \
        ${registration_flag}

        stage_cellprofiler.py \
        --input ${decon_dir} \
        --output ./after \
        --output_format OME_TIFF \
        --well ${well_id} \
        --plate ${ref_plate} \
        --fields 1 \
        ${merge_flag} \
        ${registration_flag}

        make_decon_before_after.py \
        --before ./before \
        --after ./after \
        --plate ${ref_plate} \
        --well ${well_id} \
        --output ./before_after
        """
    stub:
        """
        mkdir -p before_after
        touch before_after/${ref_plate}_${well_id}_ch0_before_after.png
        """
}


// Picks the top qc_n_sample_debris highest-debris images per channel (by
// ch<N>__debris_percentage, restricted to images that actually clear
// sc_debris_max_pct/sc_debris_min_ratio - the same "with debris" criteria Tab 7's
// summary table uses) from image_features, for Tab 7's clickable example viewer.
// See select_debris_samples.py.
process qc_select_debris_samples {
    label "tiny"

    conda params.rn_conda_env
    container params.rn_container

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
        printf "channel\\tplate\\trow\\tcol\\twell\\tfield\\tdebris_percentage\\n" > debris_samples.tsv
        """
}


// Re-renders one debris-mask overlay PNG for a single (plate, well, field, channel)
// picked by qc_select_debris_samples. Reads directly off finalize's already-published
// rr__processed_images output (unscaled preferred - the version measure_intensity
// itself reads - falling back to scaled for manual-scale-only runs where unscaled
// was never published) rather than re-staging through stage_cellprofiler.py, since
// only one version of the field is needed here (not a before/after pair like decon).
// The image + its matching cell mask are symlinked into a combined input/<plate>/
// <row>/<col>/ directory - the exact layout processes/intensity.nf's own
// measure_intensity process stages into input/${well.relpath}/ - so
// make_debris_overlay.py can read them with the same AICSImageReader/ImageQuery
// path measure_well itself uses, instead of guessing at a raw TIFF's axis order.
// No separate barrier value needed (unlike registration/decon, which read a bare
// filesystem path with no channel dependency of their own): debris_sample_rows
// already derives from qc_select_debris_samples, which itself consumed
// measurements_dir - by the time that resolves, every well's finalize output
// (which measure_intensity depends on) has already been written.
process qc_debris_samples {
    label "tiny"

    conda params.rn_conda_env
    container params.rn_container

    input:
        // channel_num, not "channel" - a val() input named "channel" is shadowed by
        // Nextflow's own top-level `channel` binding (an alias for nextflow.Channel)
        // inside script/stub string interpolation, so ${channel} silently resolves
        // to "class nextflow.Channel" instead of the input value.
        tuple val(plate), val(row), val(col), val(well), val(field), val(channel_num), val(debris_percentage)
        path processed_images_dir
    output:
        path "debris_samples/*.png", optional: true, emit: images
    script:
        """
        mkdir -p debris_samples

        # field-number-then-literal-separator globs (not a bare "${field}*") so field 1
        # doesn't also pick up field 10/11/...'s files.
        image_path=\$(ls ${processed_images_dir}/unscaled/${plate}/${row}/${col}/${field}.*.tiff 2>/dev/null | head -n1)
        if [ -z "\$image_path" ]; then
            image_path=\$(ls ${processed_images_dir}/scaled/${plate}/${row}/${col}/${field}.*.tiff 2>/dev/null | head -n1)
        fi

        mask_path=\$(ls ${processed_images_dir}/masks/${plate}/${row}/${col}/${field}_cell_mask_*.tiff 2>/dev/null | head -n1)

        if [ -z "\$image_path" ] || [ -z "\$mask_path" ]; then
            echo "No processed image/mask found for ${plate} ${well} field ${field} - skipping debris overlay" >&2
        else
            mkdir -p input/${plate}/${row}/${col}
            ln -s "\$(pwd)/\$image_path" input/${plate}/${row}/${col}/
            ln -s "\$(pwd)/\$mask_path" input/${plate}/${row}/${col}/

            make_debris_overlay.py \
            --path input/ \
            --channel ${channel_num} \
            --plate ${plate} \
            --well ${well} \
            --field ${field} \
            --debris_percentage ${debris_percentage} \
            --output ./debris_samples
        fi
        """
    stub:
        """
        mkdir -p debris_samples
        touch debris_samples/${plate}_${well}_${field}_ch${channel_num}_pct0.0_debris.png
        """
}


// Renders the final self-contained qc_report.html from whichever tabs are available.
// Missing optional inputs are passed as NO_X placeholders (same convention used
// elsewhere in the pipeline) - render_qc_report.py treats a nonexistent path as "tab
// not available" rather than erroring.
process qc_render_report {
    label "tiny"

    conda params.rn_conda_env
    container params.rn_container

    publishDir "$params.rn_publish_dir/rr__qc", mode: 'copy'

    input:
        path plate_dirs, stageAs: "measurements/*"
        path manifest_file
        path blacklist_file
        path registration_manifest_file
        val registration_barrier
        path registration_images_dir
        val show_flatfield
        val flatfield_barrier
        path flatfields_dir
        val ff_global_flatfield
        val ff_params_json
        val show_decon
        path decon_pngs, stageAs: "decon_samples/*"
        val show_scaling
        path scaling_index
        path debris_pngs, stageAs: "debris_samples/*"
    output:
        path "qc_report.html"
    script:
        decon_flag = show_decon ? "--show_decon" : ""
        scaling_flag = show_scaling ? "--show_scaling" : ""
        """
        render_qc_report.py \
        --measurements_dir measurements \
        --manifest ${manifest_file} \
        --output qc_report.html \
        --blacklist ${blacklist_file} \
        --registration_manifest ${registration_manifest_file} \
        --registration_images_dir ${registration_images_dir} \
        --qc_regcor ${params.sc_registration_thresh} \
        --qc_registration_pattern ${params.sc_registration_pattern} \
        --qc_plate_format ${params.qc_plate_format} \
        --qc_n_sample_registration ${params.qc_n_sample_registration} \
        --qc_debris_max_pct ${params.sc_debris_max_pct} \
        --qc_debris_min_ratio ${params.sc_debris_min_ratio} \
        ${show_flatfield ? "--show_flatfield" : ""} \
        --flatfields_dir ${flatfields_dir} \
        ${ff_global_flatfield ? "--ff_global_flatfield" : ""} \
        --ff_params '${ff_params_json}' \
        ${decon_flag} \
        --decon_samples_dir decon_samples \
        ${scaling_flag} \
        --scaling_index ${scaling_index} \
        --debris_samples_dir debris_samples
        """
    stub:
        """
        touch qc_report.html
        """
}
