#!/usr/bin/env nextflow

include { index_imagedir } from '../processes/staging.nf'
include { readBlacklist; buildPlateIndex; warnUnindexedWells } from '../lib/utils.nf'
include { checkParamsBase } from '../lib/checks.nf'

workflow setup {
    
    take:
        params
    main:
        
        if (params.rn_skip_checks) {
            log.warn("Skipping parameter checks")
        } else {
            checkParamsBase(params)
        }
        //------------------------------------------------------------
        // Read manifests & input files
        //------------------------------------------------------------
        manifest = Channel.fromPath(params.rn_manifest)
            .splitCsv(header:true, sep:"\t")
            .map { row -> 
                ManifestRecord.fromRow(
                    plate: row.plate,
                    index_xml: row.index_xml,
                    ff_channels: (row.ff_channels == null) ? "none" : row.ff_channels,
                    cp_nucl_channel: row.cp_nucl_channel,
                    cp_cell_channel: row.cp_cell_channel,
                    dc_psfs: row.dc_psfs,
                    mask_channels: (row.mask_channels == null) ? "none" : row.mask_channels
            )
        }
        
        // Build a value channel for the plates in the manifest
        // '<plate_1> <plate_2> <plate_N>'
        plates = manifest.map{row -> row.plate}.collect().map { it.join(' ') }
        
        //------------------------------------------------------------------------
        // Registration manifest
        if (params.rn_manifest_registration != null) {
            manifest_registration = Channel
            .fromPath(params.rn_manifest_registration)
            .splitCsv(header:true, sep:"\t")
            .map { row -> 
                RegistrationRecord.fromRow(
                    ref_plate: row.reference_plate,
                    ref_channel: row.reference_channel,
                    qry_plates: row.query_plates,
                    qry_channels: row.query_channels
                )
            }               
        } 
        
        // Registration manifest, if missing just an empty channel
        if (params.rn_manifest_registration == null) {
            //log.info("No registration provided")
            manifest_registration_file = Channel.value(file('NO_REGISTRATION_MANIFEST'))
            manifest_registration = Channel.empty()
        } else {
            manifest_registration_file = Channel.value(file(params.rn_manifest_registration))
        }
            
        //------------------------------------------------------------------------
        // Blacklist channel, if missing just an empty channel
        if (params.rn_blacklist == null) {
            //log.info("No blacklist provided")
            blacklist_file = Channel.value(file('NO_BLACKLIST'))
        } else {
            blacklist_file = Channel.value(file(params.rn_blacklist))
        }
        
        //------------------------------------------------------------------------
        // Control list channel, if missing just an empty channel
        if (params.sc_control_list == null) {
            //log.info("No controlist provided")
            control_file = Channel.value(file('NO_CONTROL_LIST'))
        } else {
            control_file = Channel.value(file(params.sc_control_list))
        }

        //------------------------------------------------------------
        // Prepare per well input channels
        //------------------------------------------------------------

        // Loop over previously generated manifests assuming stage has been run
        if (params.rn_manifest_well == null) {
            manifests_in = index_imagedir(params.rn_image_dir, file(params.rn_image_dir), manifest.map{row -> row.plate}.unique())
                // The manifest is cached (storeDir), so flag wells added to the folder since
                .map{ manifest_path -> warnUnindexedWells(manifest_path); manifest_path }
        } else {
            manifests_in = Channel.from(params.rn_manifest_well.split(','))
        }

        // Construct the channel on the well level
        // This was needed without the indexing step file(manifest_path)
        well_channel = manifests_in.flatMap{ manifest_path -> manifest_path.splitCsv(header:["well", "row", "col", "plate"], sep:"\t")}
            .map{ row -> Well.fromMap(well: row.well, row: row.row, col: row.col, plate: row.plate) }

        // Every <plate>:<well> present on disk, taken before the blacklist so a blacklisted
        // query well doesn't also drop its reference well - its images are still there
        // for registration to read, as before
        indexed_wells = well_channel
            .map{ well -> well.key }
            .collect()
            .map{ keys -> keys.toSet() }

        // Filter blacklist. Blacklist read into arrat of <plate>:<well>
        if (params.rn_blacklist != null) {
            blacklist = readBlacklist(params.rn_blacklist)
            well_channel = well_channel.filter{ row -> row.key !in blacklist }
        }

        // Filter to specific wells, usefull for testing
        if (params.rn_wells != null) {
            wells = params.rn_wells.split(",")
            well_channel = well_channel.filter{ row -> row.well in wells }
        }

        // Add the plate for easier combining later
        well_channel = well_channel.map{ row -> tuple(row.plate, row) }

        // <plate> <well> of every well that will be processed (post blacklist/rn_wells), taken
        // before the cycle filter below so the well QC table can still flag wells missing a
        // cycle, and wells that never got measured
        well_index_file = well_channel
            .map { plate, well -> "${plate}\t${well.well}" }
            .collectFile(name: 'well_index.tsv', newLine: true, sort: true)

        // Drop wells not imaged in every cycle of their registration group - reference and
        // query plates alike, so nothing downstream (decon, cellpose, registration) runs on
        // a well that can't be merged. Plates outside any group are left untouched
        if (params.rn_manifest_registration != null) {
            // plate -> [ref_plate, qry_plates...] of the group it belongs to
            plate_groups = manifest_registration
                .map{ reg -> [reg.ref_plate] + reg.qry_plates }
                .collect(flat: false)
                .map{ groups -> groups.collectEntries{ g -> g.collectEntries{ p -> [(p): g] } } }

            well_channel = well_channel
                .combine(indexed_wells)
                .combine(plate_groups)
                .filter{ plate, well, indexed, groups ->
                    def missing = (groups.get(plate) ?: []).findAll{ p -> !indexed.contains("${p}:${well.well}".toString()) }
                    if (missing) log.warn("Skipping ${well.key}: well not imaged in cycle plate(s) ${missing.join(', ')}")
                    return !missing
                }
                .map{ plate, well, indexed, groups -> tuple(plate, well) }
        }
        
        
        // Deterministic plate -> plate_id (P1, P2, ...) lookup
        plate_index_map = Channel.value(buildPlateIndex(params.rn_manifest))

        // Wells per plate, from well_channel (settled at setup, long before any
        // plate's cellprofiler tasks finish). Setting groupTuple's size per-plate
        // via groupKey lets a plate's group emit as soon as its own wells are done,
        // instead of groupTuple waiting for cellprofiler_out to close entirely.
        // Counted after the cycle filter, so dropped wells aren't waited on.
        plate_well_counts = well_channel
            .map { plate, well -> tuple(plate, 1) }
            .groupTuple(by: 0)
            .map { plate, ones -> tuple(plate, ones.size()) }

    emit:
        manifest=manifest
        plates=plates
        manifest_registration=manifest_registration
        well_channel=well_channel
        plate_index_map=plate_index_map
        plate_well_counts=plate_well_counts
        well_index_file=well_index_file

        // File channels
        manifest_registration_file=manifest_registration_file
        blacklist_file=blacklist_file
        control_file=control_file

}