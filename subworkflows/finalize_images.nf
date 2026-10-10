#!/usr/bin/env nextflow

include { finalize; rescale; index_cellcrops; index_cellcrops_csv; cellcrops } from '../processes/finalize.nf'
include { measure_intensity; stage_as_plate } from '../processes/intensity.nf'
include { update_channel_map; consensus_scaling_factors } from '../processes/scaling.nf'
include { index_images as index_unscaled; index_images as index_scaled } from '../processes/staging.nf'
include { estimate_scaling_factors } from './scaling_factors.nf'
include { asBoolean } from '../lib/utils.nf'

// A path-type process output emitted via a glob (e.g. path("*.tiff")) comes through as a
// bare Path when exactly one file matches, and only as a List when more than one file
// matches (same quirk already worked around elsewhere - see the instanceof List checks in
// flatfield_estimation.nf and finalize.nf). Normalize to "the well's own output directory"
// regardless of match count.
def wellOutputDir(pathOrList) {
    return (pathOrList instanceof List) ? pathOrList[0].parent : pathOrList.parent
}

// Build a deterministic (plate, fingerprint) pair from a finalize/rescale processed_output
// channel. Nextflow's own cache hash for a directory `path` input only looks at that
// directory's own metadata, not its contents (confirmed empirically), so relying on the
// published directory path alone to detect real image changes silently misses changes
// made several directories deep.
//
// One entry per WELL, not per file: every channel file for a well is written together,
// atomically, into the same well.relpath leaf directory by a single finalize/rescale task,
// so that directory's own mtime is a sufficient stand-in for "did this well's images
// change" - confirmed empirically that Nextflow's publishDir (both explicit mode:"copy"
// and the default symlink mode this pipeline actually uses) bumps the containing
// directory's mtime when it replaces an existing published file, so an in-place
// re-publish (e.g. a well re-rescaled with new scaling factors) is still detected.
// This keeps the cost to one stat() per well regardless of channel count, instead of one
// per file.
def buildPlateFingerprint(processed_output) {
    return processed_output
        .map{ row -> tuple(row[0].plate, "${row[0].key}:${wellOutputDir(row[1]).lastModified()}") }
        .groupTuple(by: 0)
        .map{ row -> tuple(row[0], row[1].sort()) }
        .multiMap{ row -> plate: row[0]; fingerprint: row[1] }
}

// Same idea as buildPlateFingerprint, but index_cellcrops aggregates every well across
// every plate into a single output (no per-plate parameter to key off), so there's just
// one fingerprint for the whole run instead of one per plate. .collect() plays the same
// role groupTuple did above: it doesn't emit until the source channel fully closes (same
// "wait for every well" barrier timing as the .last() it replaces), but the payload is a
// deterministic, sorted list of well/mtime pairs instead of an arbitrary last-completed item.
def buildCellcropsFingerprint(h5_out) {
    return h5_out
        .map{ row -> "${row[0].key}:${wellOutputDir(row[1]).lastModified()}" }
        .collect()
        .map{ entries -> entries.sort() }
}

// Finalizes and caches images for feature extraction (rn_cache_images).
//
// Normal flow (sc_scale_in_finalize=false): finalize writes unscaled images to
// rr__processed_images/unscaled, intensities are always measured on those (even if no scaling is
// requested, to support a future QC step), then - if scaling is requested - factors are
// estimated from those same unscaled images and a separate rescale pass produces
// rr__processed_images/scaled.
//
// Fast path (sc_scale_in_finalize=true, requires sc_manualscale - enforced in checks.nf):
// scaling factors are already known upfront, so finalize applies them directly and writes
// straight to rr__processed_images/scaled, skipping the unscaled artifact, measurement, and the
// separate rescale pass entirely.
workflow finalize_images {

    take:
        finalize_in
        image_dir_file
        flatfield_out
        manifest_registration
        sc_scale_in_finalize
        sc_autoscale
        sc_manualscale
        sc_scale_slope
        sc_scale_bias
        sc_publish_unscaled
        rn_make_cellcrops
        rn_manifest_registration
        rn_publish_dir
        // Ingredients for estimating autoscale factors from the measured unscaled images
        // (only used when sc_autoscale is true)
        sc_control_list
        sc_channel_map
        // Comma-separated previous batches' scaling_index.tsv, or null. When set, the factors
        // estimated above are superseded by consensus_scaling_factors' pooled recompute.
        sc_reference_scaling_index
        // Stop once the factors exist: skip rescale/cellcrops (and, at the caller, cellprofiler)
        rn_stop_after_scaling_factors

    main:

        // Determine if scaling needs to be run at all
        run_scaling = sc_manualscale != null || sc_autoscale

        //------------------------------------------------------------------------
        // Block 1: finalize unscaled OR direct manual scaled images wihtout caching them in between
        //------------------------------------------------------------------------
        if (sc_scale_in_finalize && run_scaling) {
            finalize_scaling_in = Channel.value(file(sc_manualscale))
            finalize_slope_in   = (sc_scale_slope != null) ? Channel.value(file(sc_scale_slope)) : Channel.value(file("NO_SLOPE"))
            finalize_bias_in    = (sc_scale_bias != null)  ? Channel.value(file(sc_scale_bias))  : Channel.value(file("NO_BIAS"))
        } else {
            finalize_scaling_in = Channel.value(file("NO_SCALE"))
            finalize_slope_in   = Channel.value(file("NO_SLOPE"))
            finalize_bias_in    = Channel.value(file("NO_BIAS"))
        }

        finalize_out = finalize(finalize_in,
                    image_dir_file,
                    flatfield_out,
                    finalize_scaling_in,
                    finalize_slope_in,
                    finalize_bias_in)

        finalize_subdir = sc_scale_in_finalize ? "scaled" : "unscaled"

        // Index whatever finalize actually produced (index_unscaled despite the name -
        // when sc_scale_in_finalize writes directly to `scaled`, this call indexes that
        // instead; it's just the alias used for "whatever finalize wrote" since a process
        // can only be invoked once per workflow scope)
        //
        // previous_completed carries a per-plate content fingerprint (see
        // buildPlateFingerprint above) instead of a throwaway barrier value - it blocks
        // until every well has finalized, same as before, but the actual value now
        // reflects whether that plate's images genuinely changed, so this only reruns
        // when it needs to instead of on nearly every run (or, worse, never noticing a
        // real change - see buildPlateFingerprint's comment for why).
        finalize_fp = buildPlateFingerprint(finalize_out.processed_output)
        if (finalize_subdir != "unscaled" || asBoolean(sc_publish_unscaled)) {
            index_unscaled(finalize_fp.fingerprint,
                            "rr__processed_images/${finalize_subdir}",
                            file(rn_publish_dir + "/rr__processed_images/${finalize_subdir}"),
                            finalize_fp.plate)
        }

        // Resolve the (optional) channel_map's cycle/original-channel numbering into
        // final indices before measuring - measure_intensity needs --intensity-mask/
        // --ref-nucl-channel/--qry-nucl-channel either way, so this runs unconditionally,
        // not just when sc_channel_map is actually set (update_channel_map.py defaults
        // everything to "cell" when it isn't).
        //
        // finalize_out.channel_indices emits one (identical, per-group) file per well -
        // a run can have multiple independent reference-plate groups (e.g. one per
        // imaging batch), each with its own distinct channel_indices.tsv, so collapsing
        // to a single .first() would non-deterministically drop every group but
        // whichever well happened to finish first. Dedup by each file's own ref_plate
        // column instead, giving one representative file per group - .collect() waits
        // for every well to finish (same one-time-global-config cost calculate_scaling_factors'
        // own inputs already pay), but update_channel_map needs every group up front to
        // validate they all resolve to the same --ref-nucl-channel/--qry-nucl-channel set.
        //
        // Which well's copy wins depends on arrival order, so its path differs between runs -
        // update_channel_map uses cache 'deep' to hash contents instead (identical within a
        // group). The list is sorted by ref_plate because the hash is also order sensitive,
        // otherwise multiple groups arriving in a different order would still break -resume.
        def seenRefPlates = [] as Set
        channel_indices_files = finalize_out.channel_indices
            .map { path -> tuple(file(path).readLines()[1].split('\t')[0], path) }
            .filter { refPlate, path ->
                if (seenRefPlates.contains(refPlate)) return false
                seenRefPlates << refPlate
                return true
            }
            .toSortedList { a, b -> a[0] <=> b[0] }
            .map { rows -> rows.collect { it[1] } }

        update_channel_map(
            Channel.value(file(sc_channel_map ?: "NO_CHANNEL_MAP")),
            channel_indices_files,
            Channel.value(file(params.rn_manifest)),
            Channel.value(file(params.rn_manifest_registration ?: "NO_REGISTRATION_MANIFEST"))
        )

        // calculate_scaling_factors should still see the "no channel_map" sentinel as-is
        // when sc_channel_map isn't set - update_channel_map's own output in that case is
        // a real (but empty) file, which would otherwise be mistaken downstream for a
        // real channel_map.
        scaling_channel_map = (sc_channel_map != null) ? update_channel_map.out.updated_channel_map : file("NO_CHANNEL_MAP")

        // Always measure these images, even when no scaling is requested, to
        // support a future QC step
        measure_intensity(finalize_out.processed_output.join(finalize_out.mask_output, by: 0),
                           finalize_subdir,
                           update_channel_map.out.intensity_mask,
                           update_channel_map.out.extra_args)

        //------------------------------------------------------------------------
        // Block 2: default path, use cached images to determine scaling factors
        //------------------------------------------------------------------------
        // scaling_index.tsv (used by the QC report's Tab 6) only exists on the
        // sc_autoscale path - default to a placeholder, overridden below if it runs.
        scaling_index_file = Channel.value(file("NO_SCALING_INDEX"))

        // scaling_warnings.tsv only exists on the autoscale path, same as scaling_index.tsv.
        // An empty list (rather than a sentinel) means render_qc_report is simply not given
        // --scaling_warnings, so no warnings panel is drawn - see qc_report.nf.
        scaling_warnings = Channel.value([])

        // sigmoid_inputs.tsv (per control image values behind the sigmoid x1/x2, drawn as
        // densities in Tab 6) is autoscale-only too. Not replaced by consensus below, which
        // carries this batch's sigmoid over unchanged, so these inputs still match the curves.
        sigmoid_inputs_file = Channel.value(file("NO_SIGMOID_INPUTS"))

        if (!sc_scale_in_finalize && run_scaling) {
            if (sc_autoscale) {
                // Auto scaling: aggregate per-well parquet output into one directory per
                // plate before handing off to calculate_scaling_factors, so Nextflow
                // doesn't have to stage a well-level filelist that can run into the
                // thousands of files for a large plate
                plate_measurements = stage_as_plate(
                    measure_intensity.out.measurements
                        .map{row -> tuple(row[0].plate, row[1])}
                        .groupTuple(by: 0)
                        // groupTuple collects each well's [image, object] parquet pair into
                        // its own nested list - flatten so stage_as_plate's path input sees
                        // one flat filelist per plate, not a list-of-lists
                        .map{row -> tuple(row[0], row[1].flatten())}
                )

                // estimate_scaling_factors/calculate_scaling_factors runs once globally
                // (it aggregates every plate via plate_measurements...collect() below),
                // not once per plate like index_unscaled - so finalize_fp.fingerprint
                // (one emission per plate) needs collapsing into a single deterministic
                // value first, reusing the same per-well fingerprints computed above.
                finalize_fp_global = finalize_fp.fingerprint.collect().map{ it.flatten().sort() }
                    
                estimate_scaling_factors(
                    finalize_fp_global,
                    plate_measurements.map{row -> row[1]}.collect(),
                    sc_autoscale,
                    sc_manualscale,
                    sc_scale_slope,
                    sc_scale_bias,
                    sc_control_list,
                    scaling_channel_map
                )
                scaling_file = estimate_scaling_factors.out.scaling_file
                slope_file = estimate_scaling_factors.out.slope_file
                bias_file = estimate_scaling_factors.out.bias_file
                scaling_index_file = estimate_scaling_factors.out.scaling_index_file
                scaling_warnings = estimate_scaling_factors.out.scaling_warnings_file
                sigmoid_inputs_file = estimate_scaling_factors.out.sigmoid_inputs_file

                // Cross-batch consensus: pool this batch's index with the reference batches'
                // and recompute over the combined plate set. Everything downstream is
                // unchanged - only the source of scaling_file/scaling_index_file moves.
                if (sc_reference_scaling_index != null) {
                    reference_indices = Channel.value(
                        sc_reference_scaling_index.toString().split(',').collect{ file(it.trim()) }
                    )

                    consensus_out = consensus_scaling_factors(
                        scaling_index_file,
                        reference_indices,
                        bias_file,
                        slope_file
                    )

                    scaling_file = consensus_out.scaling_factors
                    scaling_index_file = consensus_out.scaling_index
                    slope_file = consensus_out.scaling_slope
                    bias_file = consensus_out.scaling_bias
                    // Both files are surfaced in the QC report - the local warnings explain how
                    // this batch's own factors were derived, the consensus ones how they moved.
                    scaling_warnings = scaling_warnings.concat(consensus_out.scaling_warnings).collect()
                }
            } else if (sc_manualscale != null){
                // Manual scaling
                scaling_file = file(sc_manualscale)
                slope_file = (sc_scale_slope != null) ? file(sc_scale_slope) : file("NO_SLOPE")
                bias_file = (sc_scale_bias != null)  ? file(sc_scale_bias)  : file("NO_BIAS")
            } 
            
            if (asBoolean(rn_stop_after_scaling_factors)) {
                // Two-step cross-batch workflow: the factors (and the QC report built from the
                // unscaled images) are the deliverable for this run, so stop before the
                // storage/compute heavy scaled output. images_out falls back to the unscaled
                // images so finalize_images_and_masks still emits a valid channel - its only
                // consumers (cellcrops below, cellprofiler at the caller) are skipped too.
                log.info("rn_stop_after_scaling_factors is set - skipping rescale, cellcrops and cellprofiler")
                images_out = finalize_out.processed_output
            } else {
                // Rescale the existing cached processed images
                rescale_out = rescale(finalize_out.processed_output, scaling_file, slope_file, bias_file)

                // rescale always writes to rr__processed_images/scaled - index it separately
                // from the unscaled output indexed above. See buildPlateFingerprint above
                // for why previous_completed carries a content fingerprint instead of a
                // throwaway barrier value.
                rescale_fp = buildPlateFingerprint(rescale_out.processed_output)
                index_scaled(rescale_fp.fingerprint,
                                "rr__processed_images/scaled",
                                file(rn_publish_dir + "/rr__processed_images/scaled"),
                                rescale_fp.plate)

                images_out = rescale_out.processed_output
            }
        } else {
            // Already wrote the final scaled images directly above - no unscaled artifact
            // exists to measure or estimate factors from, and no rescale is needed
            images_out = finalize_out.processed_output
        } 
        
        //------------------------------------------------------------------------
        // Block 3: paths converge again, and the output is used to make cellcrops
        //------------------------------------------------------------------------

        // Combined channel of well, images, masks - used by downstream steps that need both
        finalize_images_and_masks = images_out.join(finalize_out.mask_output, by: 0)

        // Same idea, but always the exact images measure_intensity measured (identical
        // join expression to the measure_intensity() call above) - NOT necessarily
        // images_out above. When scaling runs as a separate pass (sc_scale_in_finalize=false,
        // the default), images_out is rescale's output, a different set of pixel values
        // than the unscaled images measure_intensity actually measured. The QC report's
        // debris tab re-renders a debris mask from the sample's raw pixels and must use
        // this - the SAME images the reported debris_percentage came from - or the
        // recomputed mask silently corresponds to a different intensity distribution than
        // the number shown next to it.
        measured_images_and_masks = finalize_out.processed_output.join(finalize_out.mask_output, by: 0)

        // Skipped wholesale under rn_stop_after_scaling_factors - cellcrops are built from the
        // final scaled images, which this run deliberately never produces.
        if (rn_make_cellcrops && !asBoolean(rn_stop_after_scaling_factors)) {
            if (rn_manifest_registration != null) {
                // If we are registering cycles, we need to update the manifest to reflect the new channel indices
                // This is used to calculate the cycle correlations
                // Construct the channel to update the indices of <plate>:<old_channel> <registered_channel>
                // Custom streaming dedup instead of .unique() so it doesn't need to wait for the channel to complete.
                // channel_indices emits one file per WELL (each in its own work dir), so dedup must be on the
                // parsed rows, not the file paths - deduping paths kept every well's copy, which made the
                // groupTuple below emit one RegistrationRecord per well and cellcrops run wells x wells times.
                def seen = [] as Set
                channel_map = finalize_out.channel_indices
                .flatMap{ manifest_path -> file(manifest_path)
                .splitCsv(header:["ref_plate", "plate", "cycle", "channel", "name", "orig_channel", "orig_name"], sep:"\t")
                }
                .map{ row -> tuple(row.plate + ":" + row.orig_channel, row.channel) }
                .filter { row -> seen.add(row) }

                // Create a new registration channel where the channel has been updated to the post-registration channel index
                manifest_registration_updated = manifest_registration
                .flatMap {row ->
                    def result = []

                    // Add the ref plate
                    result <<  tuple(row.ref_plate + ":" + row.ref_channel, groupKey(row.ref_plate, row.qry_channels.size()+1), row.ref_channel, null, null)

                    // Add the query plates
                    row.qry_plates.eachWithIndex{
                        val, idx ->
                        result <<  tuple(val + ":" + row.qry_channels[idx], groupKey(row.ref_plate, row.qry_channels.size()+1), row.ref_channel, val, row.qry_channels[idx])
                    }
                    return result
                }
                .combine(channel_map, by: 0)
                .map{ row -> tuple(row[1], row[2], row[3], row[5]) }
                .groupTuple(by: 0)
                .map{ row -> RegistrationRecord.fromVars(row[0].getGroupTarget(), row[1][0], row[2].findAll(), row[3].findAll{ idx -> row[2][row[3].indexOf(idx)] != null}) } // findall removes the null (refplates) so they are not treated as qry

                // Create the cellcrop input channel with the updated registration record that has the registered channel indices to correlate
                cellcrop_in = finalize_images_and_masks
                .map{ row -> tuple(row[0].plate, row[0], row[1], row[2]) }
                .combine(manifest_registration_updated.map{ row -> tuple(row.ref_plate, row) }, by: 0)
                .map{ row -> tuple(row[1], row[4], row[2], row[3]) }
            } else {
                // No registration, just pass through, setting registration to null
                cellcrop_in = finalize_images_and_masks.map{ row -> tuple(row[0], null, row[1], row[2]) }
            }

            // Create cellcrops
            cellcrop_out = cellcrops(cellcrop_in)

            // Index cellcrops - see buildCellcropsFingerprint above for why this isn't
            // cellcrop_out.h5.last() (an arbitrary last-completed well, order-unstable
            // and blind to in-place content changes several directories deep)
            index_cellcrops(buildCellcropsFingerprint(cellcrop_out.h5), file(rn_publish_dir + "/rr__cellcrops"))
        }

    emit:
        finalize_images_and_masks = finalize_images_and_masks
        measured_images_and_masks = measured_images_and_masks
        measurements = measure_intensity.out.measurements
        scaling_index_file = scaling_index_file
        scaling_warnings = scaling_warnings
        sigmoid_inputs_file = sigmoid_inputs_file
}
