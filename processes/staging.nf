#!/usr/bin/env nextflow

// Fetches raw data from NFS and recodes into new OME file structure
// imaging queue
process fetch_raw {
    scratch params.rn_scratch
    label params.st_label
    
    conda params.rn_conda_env
    container params.rn_container
    
    storeDir "${params.rn_image_dir}"

    input:
        //tuple val(well), val(row), val(col), val(plate), val(index_xml)
        tuple val(key), val(plate), val(well), val(row), val(col), val(index_xml)

    output:
        path "$plate/$row/$col"
    script:
        """
        convert_pe_raw.py \
        --input_file '$index_xml' \
        --output_path ./ \
        --well $well \
        --update_name $plate
        
        md5sum $plate/$row/$col/*.ome.tiff > $plate/$row/$col/CHECKSUMS.txt
        """
    stub:
        """
        mkdir -p "$plate/$row/$col"
        cd "$plate/$row/$col"
        touch 1.ome.tiff
        touch CHECKSUMS.txt
        """         
}


// Prepare a manfiest
process prepare_manifest {
    label 'tiny_img'
    conda params.rn_conda_env
    container params.rn_container
    storeDir { "${params.rn_image_dir}/${plate}" }
    
    input:
        tuple val(plate), val(index_xml)
    output:
        path "manifest.tsv", emit: manifest
        tuple val(plate), path("Index.*xml"), path("Index.json"), path("acquisition_info.txt"), emit: metadata
    script:
        // Copy to a fixed name so the Index.*xml output matches whatever the source file is
        // called (e.g. P1_Index.xml). Operetta exports are Index.idx.xml, Phenix Index.xml
        def xml_name = index_xml.toString().toLowerCase().endsWith(".idx.xml") ? "Index.idx.xml" : "Index.xml"
        cmd =
        """
        parse_xml.py \
        --input_file '$index_xml' \
        --output_path ./ \
        --to_manifest \
        --update_name $plate

        cp '$index_xml' ./${xml_name}
        """
        cmd
    
    stub:
        // Two real rows rather than an empty file: stage.nf builds well_channel by
        // splitCsv-ing this manifest, so an empty one leaves the channel empty and
        // fetch_raw (and the blacklist filter before it) never runs - the stage stub
        // would report success while covering neither. Columns are well/row/col/plate/
        // index_xml, headerless, matching stage.nf's own splitCsv header list.
        """
        printf '%s\\t%s\\t%s\\t%s\\t%s\\n' A1 A 1 '$plate' '$index_xml' > manifest.tsv
        printf '%s\\t%s\\t%s\\t%s\\t%s\\n' B2 B 2 '$plate' '$index_xml' >> manifest.tsv
        touch Index.json
        touch Index.xml
        touch acquisition_info.txt
        """
}


// Splits one Nikon ND2 well file (fields as XY points) into the OME file structure,
// the ND2 counterpart of fetch_raw. nd2_file is a val, so the multi-GB file isn't staged
process fetch_raw_nd2 {
    scratch params.rn_scratch
    label params.st_label

    conda params.rn_conda_env
    container params.rn_container

    storeDir "${params.rn_image_dir}"

    input:
        tuple val(key), val(plate), val(well), val(row), val(col), val(nd2_file)

    output:
        path "$plate/$row/$col"
    script:
        """
        convert_nd2_raw.py \
        --input_file '$nd2_file' \
        --output_path ./ \
        --well $well \
        --plate $plate

        md5sum $plate/$row/$col/*.ome.tiff > $plate/$row/$col/CHECKSUMS.txt
        """
    stub:
        """
        mkdir -p "$plate/$row/$col"
        cd "$plate/$row/$col"
        touch 1.ome.tiff
        touch CHECKSUMS.txt
        """
}


// Index a plate of Nikon ND2 well files, the ND2 counterpart of prepare_manifest. Takes the
// folder (a val, nothing is staged) and globs it in parse_nd2.py, reading only the metadata.
// The manifest's last column is each well's ND2 file, for fetch_raw_nd2
process prepare_manifest_nd2 {
    label 'tiny_img'
    conda params.rn_conda_env
    container params.rn_container
    storeDir { "${params.rn_image_dir}/${plate}" }

    input:
        tuple val(plate), val(nd2_dir)
    output:
        path "manifest.tsv", emit: manifest
        tuple val(plate), path("Index.json"), emit: index
        path "nd2_metadata.json", emit: nd2_metadata
        path "acquisition_info.txt", emit: acquisition_info
        // ND2 files that don't name their well (e.g. PSF stacks) and the pseudowell each got;
        // header only when there are none
        tuple val(plate), path("pseudowells.tsv"), emit: pseudowells
    script:
        """
        parse_nd2.py \
        --input '$nd2_dir' \
        --output_path ./ \
        --update_name $plate
        """

    stub:
        // Two real rows, as in prepare_manifest's stub, so fetch_raw_nd2 runs under -stub-run
        """
        printf '%s\\t%s\\t%s\\t%s\\t%s\\n' A01 A 1 '$plate' '$nd2_dir/A01.nd2' > manifest.tsv
        printf '%s\\t%s\\t%s\\t%s\\t%s\\n' B02 B 2 '$plate' '$nd2_dir/B02.nd2' >> manifest.tsv
        touch Index.json
        touch nd2_metadata.json
        touch acquisition_info.txt
        printf 'pseudowell\\tnd2_file\\treason\\n' > pseudowells.tsv
        """
}


// Field position matrices from a plate's Index.json, PerkinElmer or ND2
process parse_fieldmatrix {
    
    label 'normal'
    conda params.rn_conda_env
    container params.rn_container
    storeDir { "${params.rn_image_dir}/${plate}" }
    
    input:
        tuple val(plate), path("Index.json")
    output:
        path "field_matrices/*"
    script:
        cmd =
        """
        parse_fieldmatrix.py \
        --file Index.json \
        --output_prefix ./field_matrices
        """
        cmd    
    stub:
        """
        mkdir -p field_matrices
        touch field_matrices/field_matrix.tsv
        """    
    
}

// Write the well manifest of a plate of published processed images (same rows as
// index_folder.py). Built from the wells the producing process emitted rather than by
// indexing the published dir, so nothing is staged and the task only reruns when the plate's
// set of wells changes, the only thing the manifest depends on. No stub block - the script
// is cheap and env-free, so -stub-run exercises it as is
process index_images {
    label "tiny"

    publishDir { "${params.rn_publish_dir}/$input_dir" }
    input:
        val input_dir
        // wells: sorted [row, col] pairs
        tuple val(plate), val(wells)
    output:
        path "$plate/manifest.tsv"
    script:
        // Literal \t / \n escapes, expanded by printf %b, so the whole manifest stays on one script line
        rows = wells.collect{ w -> ["${w[0]}${w[1].padLeft(2, '0')}", w[0], w[1].toInteger(), plate, "none"].join("\\t") }.join("\\n")
        """
        mkdir -p $plate
        printf '%b\\n' '${rows}' > $plate/manifest.tsv
        """
}

// Create a manifest for a dir of images if it does not exist yet
process index_imagedir {
    label "normal"
    
    conda params.rn_conda_env
    container params.rn_container
    
    storeDir { "${input_dir}" }
    
    input:
        val input_dir
        path images, stageAs: "input_images"
        val plate
    output:
        path "$plate/manifest.tsv"
    script:
        """
        index_folder.py \
        --input input_images \
        --plates $plate \
        --output ./
        """
    stub:
        """
        mkdir -p $plate
        cd $plate
        touch manifest.tsv
        """
}