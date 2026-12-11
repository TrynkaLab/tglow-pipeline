#!/usr/bin/env nextflow

include { stage_as_plate as qc_stage_as_plate } from '../processes/intensity.nf'
include { qc_select_decon_samples; qc_decon_samples; qc_select_debris_samples; qc_debris_samples; qc_render_report; qc_well_table } from '../processes/qc.nf'
include { groupMeasurementsByPlate; collectPlateDirs; wellToPath; pathFingerprint; contentHash } from '../lib/utils.nf'

// Builds the self-contained QC report (params.qc_run). Tab 1 (general QC) is always
// produced from measure_intensity's output (guaranteed present - qc_run requires
// rn_cache_images, see checks.nf); tabs 2-6 each independently degrade to "not
// available" when their upstream stage didn't run, rather than failing the report.
//
// Registration/flatfield PNGs and scaling_index.tsv are read directly off the
// filesystem at their well-known publish locations (there's no clean Nextflow channel
// output for "all the PNGs a process wrote as a storeDir side effect") - the
// *_barrier values below exist purely to force qc_render_report to wait until those
// upstream stages have actually finished writing before it reads that directory.
workflow qc_report {

    take:
        measurements                 // tuple(well, [object/image_features.parquet]) - finalize_images.out.measurements
        manifest_file                // file(params.rn_manifest)
        manifest_registration        // channel of RegistrationRecord maps, or Channel.empty()
        manifest_registration_file   // file(params.rn_manifest_registration), or NO_REGISTRATION_MANIFEST
        has_registration              // bool: params.rn_manifest_registration != null
        blacklist_file                // file(params.rn_blacklist), or NO_BLACKLIST
        flatfield_out                 // flatfield_estimation.out.flatfield_out (barrier only), or Channel.empty() if !ff_run
        decon_out                     // tuple(well, manifest, path) from deconvolute, or Channel.empty() if !dc_run
        registration_out              // tuple(well, RegistrationRecord, path) from register, or Channel.empty() if !has_registration
        scaling_index_file            // estimate_scaling_factors.out.scaling_index_file (real file, or NO_SCALING_INDEX)
        scaling_warnings               // list of scaling_warnings.tsv (possibly empty)
        sigmoid_inputs_file            // sigmoid_inputs.tsv from calculate_scaling_factors (real file, or NO_SIGMOID_INPUTS)
        measured_images_and_masks      // tuple(well, images, masks) - finalize_images.out.measured_images_and_masks
                                       // (the exact images measure_intensity measured, NOT necessarily the final
                                       // rescaled images - see finalize_images.nf's comment on that emit)
        well_index_file                // well_index.tsv (<plate> <well> of every well set up to be processed) - setup.out.well_index_file

    main:
        //------------------------------------------------------------------------
        // Tab 1/2/5 data source: aggregate measure_intensity's per-well parquet
        // output into per-plate dirs (same pattern finalize_images.nf uses for
        // sc_autoscale, aliased since a process can only be invoked once per
        // workflow scope)
        //------------------------------------------------------------------------
        plate_measurements = qc_stage_as_plate(groupMeasurementsByPlate(measurements))
        measurements_dir = collectPlateDirs(plate_measurements)

        //------------------------------------------------------------------------
        // Tab 2: registration sample images
        //------------------------------------------------------------------------
        if (has_registration) {
            registration_images_dir = file(params.rn_publish_dir + "/registration")
            // Fingerprint of every registration output rather than the collected tuples, so it's
            // order independent and changes when a storeDir output is regenerated
            registration_barrier = registration_out.map{ row -> row[-1] }.collect().map{ ps -> pathFingerprint(ps) }
        } else {
            registration_images_dir = file("NO_REGISTRATION")
            registration_barrier = Channel.value(true)
        }

        rg_params_json = groovy.json.JsonOutput.toJson([
            rg_mode: params.rg_mode,
            rg_offset_x: params.rg_offset_x,
            rg_offset_y: params.rg_offset_y,
        ])

        //------------------------------------------------------------------------
        // Tab 3: flatfields
        //------------------------------------------------------------------------
        show_flatfield = params.ff_run
        if (show_flatfield) {
            flatfields_dir = file(params.rn_publish_dir + "/flatfields")
            // Same idea as registration_barrier above
            flatfield_barrier = flatfield_out.map{ _files, _string, fingerprint -> fingerprint }
        } else {
            flatfields_dir = file("NO_FLATFIELDS")
            flatfield_barrier = Channel.value(true)
        }

        ff_params_json = groovy.json.JsonOutput.toJson([
            ff_mode: params.ff_mode,
            ff_degree: params.ff_degree,
            ff_nimg: params.ff_nimg,
            ff_merge_n: params.ff_merge_n,
            ff_global_flatfield: params.ff_global_flatfield,
            ff_pseudoreplicates: params.ff_pseudoreplicates,
            ff_no_tune: params.ff_no_tune,
            ff_threshold: params.ff_threshold,
            ff_autosegment: params.ff_autosegment,
            ff_use_ridge: params.ff_use_ridge,
        ])

        //------------------------------------------------------------------------
        // Tab 4: decon before/after samples
        //
        // The qc_n_sample_decon most cell-dense fields (one field per well, spread
        // across plates - see select_decon_samples.py), picked from the same
        // measurements Tab 1/2/5 read. Decon's effect can't be judged on a sparse
        // field, which is what the previous content-blind sample of wells regularly
        // landed on. Selection is deterministic (no RNG), so -resume stays stable.
        //
        // Note this makes Tab 4 wait on all of finalize_images' measurements, where
        // it previously only waited on decon itself - the before/after PNGs are now
        // rendered at the end of the run. Only the sampled wells' raw/decon/registration
        // dirs are staged, see qc_decon_samples.
        //------------------------------------------------------------------------
        dc_params_json = groovy.json.JsonOutput.toJson([
            dc_mode: params.dc_mode,
            dc_niter: params.dc_niter,
            dc_regularization: params.dc_regularization,
            dc_clip_max: params.dc_clip_max,
            dc_psf_crop_z: params.dc_psf_crop_z,
            dc_psf_subsample_z: params.dc_psf_subsample_z,
        ])

        show_decon = params.dc_run
        if (show_decon) {
            decon_sample_rows = qc_select_decon_samples(measurements_dir, params.qc_n_sample_decon)
                .samples
                .splitCsv(header: true, sep: '\t')
                .map { row -> tuple(row.plate, row.well, row.field, row.n_cells) }

            if (has_registration) {
                // Measurement rows carry the reference plate (finalize stages with
                // --plate <ref> --plate_merge <qry>, see processes/finalize.nf), so the
                // sampled plate joins straight back onto the registration manifest to
                // recover the query plates qc_decon_samples has to merge in. No
                // well_channel filter needed either way - only wells that were actually
                // processed have measurements in the first place.
                decon_sample_tuples = decon_sample_rows
                    .combine(manifest_registration.map { reg -> tuple(reg.ref_plate, reg.qry_plates) }, by: 0)
                    .map { plate, well_id, field, n_cells, qry_plates -> tuple(well_id, plate, qry_plates, field, n_cells) }
            } else {
                decon_sample_tuples = decon_sample_rows
                    .map { plate, well_id, field, n_cells -> tuple(well_id, plate, [], field, n_cells) }
            }

            // Stage only the sampled well's dirs, plus a fingerprint of them (see qc_decon_samples)
            decon_sample_inputs = decon_sample_tuples
                .map { well_id, plate, qry_plates, field, n_cells ->
                    def well = Well.fromPlateWell(plate, well_id)
                    def raw = wellToPath(params.rn_image_dir, well, qry_plates)
                    def decon = wellToPath(params.rn_decon_dir, well, qry_plates)
                    def registration = has_registration ? [file("${params.rn_publish_dir}/registration/${plate}/${well.row}/${well.col}")] : []
                    tuple(well, qry_plates, field, n_cells, raw, decon, registration, pathFingerprint(raw + decon + registration))
                }

            // Wait-only barrier, constant so it doesn't depend on decon's completion order
            decon_barrier = decon_out.collect().map{ _rows -> true }
            // .ifEmpty([]) for the same reason as debris_images below: zero samples
            // (no segmented cells anywhere - a run where cellpose found nothing)
            // means qc_decon_samples is never invoked, and a bare .collect() on its
            // output would then never resolve - silently stalling qc_render_report.
            // Sorted, as the collected order is task completion order
            decon_images = qc_decon_samples(decon_sample_inputs, decon_barrier)
                .images.collect().map{ ps -> ps.sort(false){ p -> p.toString() } }.ifEmpty([])
        } else {
            // Empty list + stageAs glob in qc_render_report means the "decon_samples"
            // dir simply won't exist - same convention already used elsewhere for a
            // process input that's a no-op in this branch (see e.g. run_pipeline.nf's
            // estimate_scaling_factors(cellpose_out.last(), Channel.value([]), ...)).
            decon_images = Channel.value([])
        }

        //------------------------------------------------------------------------
        // Tab 6: scaling factors - scaling_index_file is already a real channel
        // dependency (no barrier needed)
        //------------------------------------------------------------------------
        show_scaling = params.sc_autoscale

        sc_params_json = groovy.json.JsonOutput.toJson([
            sc_autoscale_q1: params.sc_autoscale_q1,
            sc_autoscale_q2: params.sc_autoscale_q2,
            sc_uint_max: params.sc_uint_max,
            sc_registration_thresh: params.sc_registration_thresh,
            sc_registration_pattern: params.sc_registration_pattern,
            sc_skip_sigmoid: params.sc_skip_sigmoid,
            sc_skip_debris_removal: params.sc_skip_debris_removal,
            sc_debris_max_pct: params.sc_debris_max_pct,
            sc_debris_min_ratio: params.sc_debris_min_ratio,
        ] + (
            // Manual sigmoid overrides, only listed when set (file names only)
            params.sc_scale_slope ? [
                sc_scale_slope: file(params.sc_scale_slope).name,
                sc_scale_bias: file(params.sc_scale_bias).name,
            ] : [:]
        ))

        //------------------------------------------------------------------------
        // Tab 7: debris - top qc_n_sample_debris highest-debris images per
        // (channel, class) - "no_debris", "unusually_high_debris" and "debris" -
        // rendered as debris-mask overlay PNGs. No show_debris flag (unlike decon/flatfield/
        // scaling) - Tab 7 is column-presence-gated the same way Tab 5 already
        // is, so this always attempts to run and degrades to "no samples" on
        // its own.
        //
        // Images/masks are fed from measured_images_and_masks (a real per-well
        // channel dependency, the exact images measure_intensity itself measured -
        // NOT finalize_images_and_masks, which is the final rescaled artifact when
        // scaling runs as a separate pass, a different set of pixel values than what
        // produced the sampled debris_percentage), keyed by well.key ("<plate>:<well>",
        // see lib/Well.groovy) and fanned out against debris_sample_rows via
        // combine(by: 0) - several debris samples can share the same well, so this
        // is a many-to-one join, not a 1:1 pairing.
        //------------------------------------------------------------------------
        images_masks_by_well = measured_images_and_masks
            .map { well, images, masks -> tuple(well.key, well, images, masks) }

        debris_sample_rows = qc_select_debris_samples(
                measurements_dir,
                params.qc_n_sample_debris,
                params.sc_debris_max_pct,
                params.sc_debris_min_ratio,
            )
            .samples
            .splitCsv(header: true, sep: '\t')
            .map { row -> tuple("${row.plate}:${row.well}".toString(), row.field, row.channel, row.sample_class, row.debris_percentage, row.threshold_mean_ratio) }

        debris_with_images = debris_sample_rows
            .combine(images_masks_by_well, by: 0)
            .map { key, field, channel_num, sample_class, debris_percentage, threshold_ratio, well, images, masks ->
                tuple(well, field, channel_num, sample_class, debris_percentage, threshold_ratio, images, masks)
            }

        // .ifEmpty([]) matters here, not just cosmetically: if debris_with_images
        // is genuinely empty (e.g. zero images anywhere clear the "with debris"
        // thresholds - a perfectly normal clean-dataset outcome), qc_debris_samples
        // never gets invoked at all, and a bare .collect() on that process's output
        // then never resolves - which silently stalls qc_render_report forever
        // (nothing downstream of debris_images ever runs, no error is raised).
        debris_images = qc_debris_samples(debris_with_images).images.collect().map{ ps -> ps.sort(false){ p -> p.toString() } }.ifEmpty([])

        //------------------------------------------------------------------------
        // Render
        //------------------------------------------------------------------------
        // Per-well QC table - independent of the report itself, driven by the same
        // aggregated measurements and the same blacklist. The well index and registration
        // manifest let it flag wells that never made it to the measurements. Also fed into
        // the report, for the Well QC tab and Tab 1's failed/warned well counts.
        qc_well_table(measurements_dir, blacklist_file, well_index_file, manifest_registration_file, contentHash([params.rn_blacklist, params.rn_manifest_registration]))

        qc_render_report(
            measurements_dir,
            manifest_file,
            blacklist_file,
            manifest_registration_file,
            registration_barrier,
            registration_images_dir,
            rg_params_json,
            show_flatfield,
            flatfield_barrier,
            flatfields_dir,
            params.ff_global_flatfield,
            ff_params_json,
            show_decon,
            dc_params_json,
            decon_images,
            show_scaling,
            sc_params_json,
            scaling_index_file,
            scaling_warnings,
            sigmoid_inputs_file,
            debris_images,
            qc_well_table.out,
            workflow.manifest.version ?: "unknown",
            contentHash([params.rn_manifest, params.rn_blacklist, params.rn_manifest_registration]),
        )

    emit:
        qc_report_html = qc_render_report.out
        well_qc = qc_well_table.out
}
