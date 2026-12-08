#!/usr/bin/env nextflow
include { validateParameters } from 'plugin/nf-schema'

// Processes
include { asBoolean; wellToPath; pathFingerprint; contentHash } from '../lib/utils.nf'
include  { checkParamsMain } from '../lib/checks.nf'
include { deconvolute } from '../processes/decon.nf'
include { register } from '../processes/registration.nf'
include { cellpose } from '../processes/segmentation.nf'
include { cellprofiler;  finalize_and_cellprofiler } from '../processes/cellprofiler.nf'
include { concat_cellprofiler } from '../processes/concat_cellprofiler.nf'

// Subworkflows
include { setup } from "../subworkflows/setup.nf"
include { flatfield_estimation } from "../subworkflows/flatfield_estimation.nf"
include { estimate_scaling_factors } from "../subworkflows/scaling_factors.nf"
include { finalize_images } from "../subworkflows/finalize_images.nf"
include { qc_report } from "../subworkflows/qc_report.nf"

// Main workflow
workflow run_pipeline {

    main:

        // -------------
        -----------------------------------------------
        // Check parameters
        if (params.rn_skip_checks) {
            log.warn("Skipping parameter checks")
        } else {
            
            // Validate parameters plugin
            validateParameters()

            // Custom parameter checks
            checkParamsMain(params)
        }    
        
        //------------------------------------------------------------
        // Run setup
        //------------------------------------------------------------
        // Run the setup, parsing manifests and setting up channels
        setup(params)
        
        // Channels with file contents
        manifest = setup.out.manifest
        plates = setup.out.plates
        manifest_registration = setup.out.manifest_registration
        well_channel = setup.out.well_channel
        plate_index_map = setup.out.plate_index_map
        plate_well_counts = setup.out.plate_well_counts
        well_index_file = setup.out.well_index_file

        // Channels with file objects
        manifest_registration_file = setup.out.manifest_registration_file
        blacklist_file = setup.out.blacklist_file
        control_file = setup.out.control_file

        //------------------------------------------------------------
        // Run flatfield estimation
        //------------------------------------------------------------
        flatfield_estimation(
            manifest,
            manifest_registration,
            blacklist_file,
            params.rn_manifest,
            params.rn_manifest_registration,
            params.ff_run,
            params.ff_channels,
            params.ff_global_flatfield,
            plates
        )
        
        flatfield_out = flatfield_estimation.out.flatfield_out
        
        //------------------------------------------------------------
        // Deconvolute
        //------------------------------------------------------------
        def image_dir_file = file(params.rn_image_dir)
        if (params.dc_run) {
            
            decon_in = well_channel
            .combine(manifest.map{row -> tuple(row.plate, row)}, by: 0)
            .filter{ row -> row[2].dc_channels != "none" }
            .map{ row -> tuple(
                row[1], // Well
                row[2], // Manifest
                row[2].dc_psfs.collect{ ch, path -> ch.toString() + "=" + new File(path).getName() }.sort().join(" "), // String for channel file pairs
                row[2].dc_psfs.values().collect{ it -> file(it) }, // The psf files
                file(params.rn_image_dir + "/" + row[1].relpath) // The image files
            )}

            // A channel of Well, ManifestRecord, path to images
            decon_out = deconvolute(decon_in)

            cellpose_in = decon_out.filter{ row -> row[1].cp_cell_channel != "none" }

            // The image dir is now the decon output
            image_dir_file = file(params.rn_decon_dir)
        } else {
            // Channel of Well, ManifestRecord, path to images
            cellpose_in = well_channel
            .combine(manifest.map{row -> tuple(row.plate, row)}, by: 0)
            .filter{ row -> row[2].cp_cell_channel != "none" }
            .map{row -> tuple(row[1], row[2], file(params.rn_image_dir + "/" + row[1].relpath))}

            // Kept defined (empty) so qc_report can always reference it regardless of dc_run
            decon_out = Channel.empty()
        }
        
        //------------------------------------------------------------
        // Registeration
        //------------------------------------------------------------
        if (params.rn_manifest_registration != null) {
            // Well, RegistrationRecord, path to images
            registration_in = well_channel
            .combine(manifest_registration.map{row -> tuple(row.ref_plate, row)}, by:0)
            .map{ row -> tuple(row[1], row[2], file(params.rn_image_dir))} 

            // Run registration
            registration_out = register(registration_in)
            
            // TODO: allow segmentation on registration, not a high priority, could flip ref plate arround
            
            // Filter cellpose channel to run reference plates only 
            // Channel of Well, ManifestRecord, path to images
            cellpose_in = cellpose_in.map{ row -> tuple(row[0].plate, row) }
            .combine(manifest_registration.map{row -> tuple(row.ref_plate, row)}, by: 0)
            .map{ row -> tuple(row[1])}
             
        } else {
            registration_out = null
        }
        
        
        //------------------------------------------------------------
        // Cellpose
        //------------------------------------------------------------
        // Run cellpose
        if (params.cp_run) {
            cellpose_out = cellpose(cellpose_in)
        } else {
            cellpose_out = Channel.value(file('NO_MASKS'))
        }
        
        //------------------------------------------------------------
        // Finalize
        //------------------------------------------------------------

        // This ensures that all the decons are done before finalize starts
        if (params.rn_manifest_registration != null && params.dc_run) {

            // qry plate, ref plate (used as grouping key)
            // Setting the size of the grouping key allows it to emit items as soon as the decons are done
            qry_ref =  manifest_registration.flatMap{
                pair ->
                def key = pair.ref_plate
                def values= pair.qry_plates
                def result = [[key, groupKey(key, values.size()+1)]]
                values.each { val ->
                    result << [val, groupKey(key, values.size()+1)]
                }
                return result
            }

            // Add the reference plate to the decon output
            // Generates a channel, ref_plate:well, cyle plates [decon_c1, decon_c2, ...]
            // This is not really used other that for ensuring that both decons are done before
            // I tried to specify the files instead of the plates, but this is hard to stage
            // in a plate/row/col structure for finalize as the file directories have the same name
            //
            // decon_plates is passed straight through to finalize as a `val` (hashed verbatim)
            // purely as a completion barrier - groupTuple collects plate names in whatever order
            // the parallel per-plate decon tasks for this well happen to finish, so sort before
            // handing off or finalize's cache key (and therefore -resume) changes on every run
            // even when nothing about the actual data changed.
            image_input = decon_out
                .map{row -> tuple(row[0].plate, row[0], row[1], row[2])}
                .combine(qry_ref, by: 0)
                .map{ row -> tuple(groupKey(row[4] + ":" + row[1].well, row[4].getGroupSize()), row[0], row[1], row[2], row[3]) } // ref plate, plate, well, manifest, path
                .groupTuple(by: 0)
                .map{ row -> tuple(row[0].getGroupTarget(), row[1].sort()) }
        } else {
            // Generates a channel, ref_plate:well, [plates]
            image_input = cellpose_in.map{ row -> tuple(row[0].key, row[1].plate) } // key, cycle plates
        }
        
        //--------------------------------------------------------------------
        // Add the cell and nucleus masks for each well
        // key, Well, ManifestRecord, cell masks, nucl masks,
        if (params.cp_run) {
            finalize_in = cellpose.out
                .map{ row -> tuple(row[0].key, row[0], row[1], row[2], row[3]) }
                .combine(image_input, by:0)
                
            //--------------------------------------------------------------------
            // Add registration
            if (registration_out != null) {
                // re-key output
                // key, merge plates, path
                registration_out = registration_out.map{row -> tuple(row[0].key, row[1].qry_plates, row[2])} 
                finalize_in = finalize_in.join(registration_out, by: 0)                
            } else {
                finalize_in = finalize_in.map{row -> tuple(
                    row[0], // key,
                    row[1], // Well
                    row[2], // ManifestRecord
                    row[3], // cell masks,
                    row[4], // nucl masks,
                    null, // decon plates TODO: figure out what this does, it doesn't seem to be used in finalize or cellprofiler
                    null, // merge plates
                    file('NO_REGISTRATION')   // registration path
                )}                
            }

            // Append this well's own image dirs (one per cycle) and a fingerprint of everything
            // finalize reads for it. Staging per-well dirs rather than the whole image/decon dir
            // keeps the cache key independent of other wells and plates being added, and the
            // fingerprint catches a regenerated storeDir input that the path hash alone misses
            finalize_in = finalize_in.map{ row ->
                def well_dirs = wellToPath(image_dir_file.toString(), row[1], row[6])
                def registration = (row[7].fileName.name == "NO_REGISTRATION") ? [] : [row[7]]
                row.toList() + [well_dirs, pathFingerprint(well_dirs + [row[3]].flatten() + [row[4]].flatten() + registration)]
            }
        }
        

        //--------------------------------------------------------------------
        // Cache the final images for feature extraction
        if (params.rn_cache_images) {

            // Scaling factors are estimated from finalize's own unscaled output (or, for
            // sc_scale_in_finalize, resolved directly from sc_manualscale) - handled
            // internally by finalize_images, since it now depends on finalize's own output.
            finalize_images(finalize_in,
                        flatfield_out,
                        manifest_registration,
                        params.sc_scale_in_finalize,
                        params.sc_autoscale,
                        params.sc_manualscale,
                        params.sc_scale_slope,
                        params.sc_scale_bias,
                        params.sc_publish_unscaled,
                        params.rn_make_cellcrops,
                        params.rn_manifest_registration,
                        params.rn_publish_dir,
                        params.sc_control_list,
                        params.sc_channel_map,
                        params.sc_reference_scaling_index,
                        params.rn_stop_after_scaling_factors)

            finalize_images_and_masks = finalize_images.out.finalize_images_and_masks
        } else if (params.cpr_run) {
            // finalize_and_cellprofiler never persists a reusable unscaled image, so there's
            // nothing to measure/estimate autoscale factors from here (enforced in
            // checks.nf: sc_autoscale requires rn_cache_images) - only sc_manualscale works.
            estimate_scaling_factors(
                cellpose_out.last(), // images_ready - unused, sc_autoscale is always false here
                Channel.value([]),   // plate_dirs - unused, sc_autoscale is always false here
                params.sc_autoscale,
                params.sc_manualscale,
                params.sc_scale_slope,
                params.sc_scale_bias,
                params.sc_control_list,
                file(params.sc_channel_map ?: "NO_CHANNEL_MAP")
            )

            scaling_file = estimate_scaling_factors.out.scaling_file
            slope_file = estimate_scaling_factors.out.slope_file
            bias_file = estimate_scaling_factors.out.bias_file
        }

        //------------------------------------------------------------
        //                       Cellprofiler
        //------------------------------------------------------------
        // rn_stop_after_scaling_factors stops the run once the scaling factors exist, so there
        // are no scaled images for cellprofiler to read (and producing them is exactly the cost
        // this flag exists to avoid). The QC report below is unaffected - it reads the unscaled
        // images throughout.
        if (params.cpr_run && !asBoolean(params.rn_stop_after_scaling_factors)) {
            // Construct the pipeline channel
            if (params.rn_max_project || params.rn_hybrid) {
                cpr_pipeline = Channel.fromPath(params.cpr_pipeline_2d).first()
            } else {
                cpr_pipeline = Channel.fromPath(params.cpr_pipeline_3d).first()
            }      
            
            // Run cellprofiler        
            // The cppipe and plugins are user-supplied, hash their contents/listing (see contentHash)
            cpr_pipeline_path = (params.rn_max_project || params.rn_hybrid) ? params.cpr_pipeline_2d : params.cpr_pipeline_3d
            cpr_plugins_fp = (params.cpr_plugins && file(params.cpr_plugins).isDirectory()) ? pathFingerprint(file(params.cpr_plugins).listFiles().toList()) : "none"
            cpr_inputs_md5 = "${contentHash([cpr_pipeline_path])}:${cpr_plugins_fp}"
            if (params.cpr_run && params.rn_cache_images) {
                // Run cellprofiler on cached images
                cellprofiler_out = cellprofiler(finalize_images_and_masks, cpr_pipeline, cpr_inputs_md5)
            } else if (params.cpr_run) {
                // This does not cache images, and also reads the manual scaling files
                cellprofiler_out = finalize_and_cellprofiler(finalize_in,
                                                            flatfield_out,
                                                            scaling_file,
                                                            slope_file,
                                                            bias_file,
                                                            cpr_pipeline,
                                                            "${cpr_inputs_md5}:${contentHash([params.sc_manualscale, params.sc_scale_slope, params.sc_scale_bias])}")
            }

            //------------------------------------------------------------
            // Aggregate each plate's per-well CellProfiler zips into one cell-level
            // and one image-level parquet file (requires cpr_no_zip=false, enforced
            // in checks.nf - see processes/concat_cellprofiler.nf)
            //------------------------------------------------------------
            if (params.cpr_run_concat) {
                cellprofiler_by_plate = cellprofiler_out.features
                    .map { well, zip -> tuple(well.plate, zip) }
                    .combine(plate_well_counts, by: 0)
                    .map { plate, zip, count -> tuple(groupKey(plate, count), zip) }
                    .groupTuple(by: 0)
                    // groupTuple collects in completion order, sort so concat_cellprofiler's hash is stable on -resume
                    .map { key, zips -> tuple(key.getGroupTarget(), zips.flatten().sort(false){ z -> z.toString() }) }
                    .combine(plate_index_map)
                    .map { plate, zips, idx -> tuple(plate, idx[plate], zips) }

                concat_cellprofiler(cellprofiler_by_plate)
            }
        }

        //------------------------------------------------------------
        //                       QC report
        //------------------------------------------------------------
        // Requires rn_cache_images (enforced in checks.nf), so finalize_images.out is
        // always available by this point whenever qc_run is true.
        if (params.qc_run) {
            qc_report(
                finalize_images.out.measurements,
                file(params.rn_manifest),
                manifest_registration,
                manifest_registration_file,
                params.rn_manifest_registration != null,
                blacklist_file,
                flatfield_out,
                decon_out,
                registration_out,
                finalize_images.out.scaling_index_file,
                finalize_images.out.scaling_warnings,
                finalize_images.out.sigmoid_inputs_file,
                finalize_images.out.measured_images_and_masks,
                well_index_file,
            )
        }

}
