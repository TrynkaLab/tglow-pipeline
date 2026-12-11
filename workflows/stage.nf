#!/usr/bin/env nextflow
include { validateParameters } from 'plugin/nf-schema'
include { prepare_manifest; prepare_manifest_nd2; parse_fieldmatrix; fetch_raw; fetch_raw_nd2 } from '../processes/staging.nf'
include { validateStageManifestContent; formatValidationErrors } from '../lib/validateInputs.nf'

// True when a well's source path points at a Nikon .nd2 file
def is_nd2(source) {
    return source.toString().toLowerCase().endsWith(".nd2")
}

// Workflow to stage the data from NFS to lustre
workflow stage {
    main:
    
        // Check parameters
        if (params.rn_skip_checks) {
            log.warn("Skipping parameter checks")
        } else {
            // Validate parameters plugin
            validateParameters()
                                
            //------------------------------------------------------------
            if (params.rn_publish_dir == null) {
                error "rn_publish_dir file parameter is required: --rn_publish_dir"
            }
            
            if (params.rn_manifest == null) {
                error "rn_manifest file parameter is required: --rn_manifest"
            }

            // Each plate needs exactly one source: index_xml (PerkinElmer) or nd2_dir (Nikon ND2)
            def manifestErrors = validateStageManifestContent(params.rn_manifest)
            if (manifestErrors) {
                error(formatValidationErrors("rn_manifest", manifestErrors))
            }
        }


        // Read manifest: plate, index_xml, nd2_dir (optional column, 'none' when absent)
        manifest = Channel.fromPath(params.rn_manifest)
            .splitCsv(header:true, sep:"\t")
            .map { row -> tuple(row.plate, row.index_xml, (row.nd2_dir == null) ? "none" : row.nd2_dir) }

        // Read in the manifest
        if (params.rn_manifest_well == null) {

            // PerkinElmer plates: manifest and metadata from the index xml
            prepped_pe = prepare_manifest(manifest
                .filter { plate, index_xml, nd2_dir -> nd2_dir == "none" }
                .map { plate, index_xml, nd2_dir -> tuple(plate, index_xml) })

            // Nikon ND2 plates: manifest and metadata from the folder of well files
            prepped_nd2 = prepare_manifest_nd2(manifest
                .filter { plate, index_xml, nd2_dir -> nd2_dir != "none" }
                .map { plate, index_xml, nd2_dir -> tuple(plate, nd2_dir) })

            // ND2 files that don't name their well were given pseudowells (A01, A02, ...) - say so,
            // the mapping to the files is in the plate's pseudowells.tsv
            prepped_nd2.pseudowells.subscribe { plate, pseudowells ->
                def rows = pseudowells.readLines().drop(1).findAll { it.trim() }
                if (rows) {
                    log.warn("Plate ${plate}: ${rows.size()} ND2 file(s) don't say which well they are and got a pseudowell, " +
                             "see ${params.rn_image_dir}/${plate}/pseudowells.tsv:\n" +
                             rows.collect { "  " + it.split('\t').take(2).join(' <- ') }.join('\n'))
                }
            }

            // Extract the field matrix from the index json
            parse_fieldmatrix(prepped_pe.metadata
                .map { plate, index_xml, index_json, acquisition_info -> tuple(plate, index_json) }
                .mix(prepped_nd2.index))

            manifests_in = prepped_pe.manifest.mix(prepped_nd2.manifest)

        } else {
            // Comma-separated list of well manifests, same as run_pipeline (subworkflows/setup.nf)
            manifests_in = Channel.from(params.rn_manifest_well.split(','))
        }
        
        // The last column is the well's source: the plate's index xml, or the well's ND2 file
        well_channel = manifests_in.flatMap{ manifest_path -> file(manifest_path).splitCsv(header:["well", "row", "col", "plate", "source"], sep:"\t") }

        // tuple val(key), val(plate), val(well), val(row), val(col), val(source)
        well_channel = well_channel.map{ row -> tuple(
            row.plate + ":" + row.well,
            row.plate,
            row.well,
            row.row,
            row.col,
            row.source
        ) }
        

        // Filter blacklist
        if (params.rn_blacklist != null) {

            // Read blacklist as list of plate:well
            blacklist=[]
            
            new File(params.rn_blacklist).splitEachLine("\t") {fields ->
                blacklist.add(fields[0] + ":" + fields[1])
            }
            
            log.info("Blacklist consists of items: " + blacklist)
            
            well_channel=well_channel.filter{ row -> row[0] !in blacklist }
            
        }
                
        // Route each well by its source, so pre-built well manifests (rn_manifest_well) work too
        fetch_raw(well_channel.filter { row -> !is_nd2(row[5]) })
        fetch_raw_nd2(well_channel.filter { row -> is_nd2(row[5]) })
        
}