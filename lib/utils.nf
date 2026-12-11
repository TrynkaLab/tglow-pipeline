
// Coerce a param to a real boolean. CLI overrides of boolean params (e.g. --foo false)
// arrive as the String "false" rather than an actual Boolean unless nf-schema's
// validateParameters() runs and coerces them (skipped when rn_skip_checks is set) -
// and Groovy treats any non-empty String, including "false", as truthy. Callers that
// need reliable boolean semantics (publishDir enabled:, workflow if-conditions) should
// go through this instead.
def asBoolean(value) {
    return (value instanceof String) ? value.toBoolean() : !!value
}

// Group measure_intensity's tuple(well, [parquet files]) output into one tuple(plate, files)
// per plate for stage_as_plate. groupTuple collects wells in task completion order and
// Nextflow's hash of a list input is order sensitive, so the files are sorted by path -
// otherwise stage_as_plate, and everything downstream, reruns on -resume
def groupMeasurementsByPlate(measurements) {
    return measurements
        .map { well, files -> tuple(well.plate, files) }
        .groupTuple(by: 0)
        // flatten each well's [image, object] pair into one flat filelist
        .map { plate, files -> tuple(plate, files.flatten().sort { it.toString() }) }
}

// Collect stage_as_plate's tuple(plate, dir) output into a single list of dirs, sorted by
// plate for the same -resume reason as groupMeasurementsByPlate. collect (rather than
// toSortedList) so nothing is emitted when there are no plates, same as a bare collect()
def collectPlateDirs(plate_dirs) {
    return plate_dirs
        .collect(flat: false)
        .map { rows -> rows.sort(false) { it[0] }.collect { it[1] } }
}

// The per-well image dirs finalize reads, one per cycle: the ref plate first, then the
// merge plates in manifest order. finalize/finalize_and_cellprofiler stage these as
// well_dirs/cycle<i>/ and map cycle<i> back to its plate by this same order
def wellToPath(String imageDir, Map well, List mergePlates) {
    return ([well.plate] + (mergePlates ?: [])).collect { plate -> file("${imageDir}/${plate}/${well.row}/${well.col}") }
}

// Short, order-independent fingerprint of a set of paths, passed as a val input so the task
// reruns when any of them is regenerated. Needed even for staged paths: under cache 'lenient'
// (lsf profiles) Nextflow only hashes path+size, and a regenerated storeDir dir (or a
// same-sized mask) keeps both. One stat per path - a storeDir output is moved (renamed, which
// keeps the mtime) into place after being written and nothing writes into it afterwards, so
// this is stable across resumes; worst case a lagging mtime on a fresh lustre write reruns
// that one well once
def pathFingerprint(List paths) {
    return paths.collect { p -> "${p}:${p.lastModified()}" }.sort().join("\n").md5()
}

// Like pathFingerprint, but walks into directories and stats every file inside them
// (path:size:mtime). pathFingerprint only stats the directory itself, whose mtime doesn't
// change when a file inside is overwritten in place. Used for the flatfield folders, which
// finalize gets as directory inputs that Nextflow hashes by the folder's own metadata only
def treeFingerprint(List paths) {
    return paths.flatten().collectMany { p ->
        def f = file(p.toString())
        if (!f.exists()) {
            return ["${f}:missing"]
        }
        def files = f.isDirectory() ?
            java.nio.file.Files.walk(f).withCloseable { s -> s.filter { java.nio.file.Files.isRegularFile(it) }.iterator().toList() } :
            [f]
        files.collect { c -> "${c}:${c.size()}:${c.lastModified()}" }
    }.sort().join("\n").md5()
}

// Warn about wells that have images on disk (<plate>/<row>/<col>/*.ome.tif[f]) but are not in
// the plate's indexed manifest.tsv. index_imagedir caches that manifest with storeDir, so wells
// added to a self-staged plate later are silently skipped until the manifest is deleted.
// Not an error: a manifest may have been edited by hand to leave wells out on purpose
def warnUnindexedWells(manifestPath) {
    def plateDir = manifestPath.parent
    def listed = manifestPath.readLines()
        .findAll { !it.trim().isEmpty() }
        .collect { line -> def f = line.split('\t'); "${f[1]}${f[2] as Integer}".toString() }
        .toSet()

    def onDisk = []
    plateDir.listFiles().findAll { it.isDirectory() && it.name ==~ /^[A-Z]{1,2}$/ }.each { rowDir ->
        rowDir.listFiles().findAll { it.isDirectory() && it.name ==~ /^\d+$/ }.each { colDir ->
            def hasImages = colDir.listFiles().any { it.name.endsWith(".ome.tiff") || it.name.endsWith(".ome.tif") }
            if (hasImages) {
                onDisk << "${rowDir.name}${colDir.name as Integer}".toString()
            }
        }
    }

    def missing = onDisk.findAll { !listed.contains(it) }.sort()
    if (missing) {
        log.warn("${plateDir.name}: ${missing.size()} well(s) have images on disk but are not in the cached " +
                 "${manifestPath} (${missing.join(', ')}), so they will not be processed. To include them, " +
                 "delete that manifest.tsv and re-run, so the plate is indexed again.")
    }
}

// md5 of the contents of small user-supplied files (null/missing entries allowed, e.g. unset
// params or NO_X sentinels), passed as a val input. Under cache 'lenient' Nextflow only hashes
// path+size, so an edit that keeps the size (0.5 -> 0.6) would otherwise not trigger a rerun
def contentHash(List paths) {
    return paths.findAll { p -> p != null }.collect { p ->
        def f = file(p.toString())
        "${f}:${f.exists() ? f.text.md5() : 'none'}"
    }.join("\n").md5()
}

// Parse the manfiest and extract what things should get flatfields
def parseManifestFlatfields(String rn_manifest) {
    //def csvFile = new File(params.rn_manifest)
    def csvFile = new File(rn_manifest)
    def csvData = csvFile.readLines()

    def plate_channel = []
    def plate_channel_global = []

    // Look columns up by header name, validateManifestContent checks they exist but not their order
    def header = csvData[0].split('\t', -1)*.trim()
    def iPlate = header.indexOf("plate")
    def iXml = header.indexOf("index_xml")
    def iFf = header.indexOf("ff_channels")

    // Returns a list of tuples, one for each plate channel with (plate, channel, pe_index)
    csvData.drop(1).eachWithIndex{ line, i ->
        def curLine = line.split('\t', -1)*.trim()

        if (curLine[iFf] != "none") {
            def curChannels = curLine[iFf].split(',')
            curChannels.each{ channel ->
                plate_channel << tuple(curLine[iPlate], channel.toInteger(), curLine[iXml])

                // Save the first line as the global channel
                if (i == 0) {
                    plate_channel_global << tuple(curLine[iPlate], channel.toInteger(), curLine[iXml])
                }
            }
        }
    }
    return [plate_channel, plate_channel_global]
}


// Deterministic plate -> plate_id (P1, P2, ...) lookup, assigned in manifest
// order (first plate encountered is P1, etc.) so it's stable regardless of
// Nextflow's actual (parallel, non-deterministic) task-completion order.
// Used to build globally unique cell/image ids in concat_cellprofiler, since
// CellProfiler's own ImageNumber/ObjectNumber only need to be unique within
// one well's output.
def buildPlateIndex(String manifestPath) {
    def header = null
    def plates = []

    new File(manifestPath).splitEachLine("\t") { fields ->
        if (header == null) {
            header = fields
        } else {
            def plate = fields[header.indexOf("plate")]
            if (!plates.contains(plate)) {
                plates << plate
            }
        }
    }

    return plates.withIndex(1).collectEntries { plate, i -> [plate, "P${i}"] }
}


// Read blacklist as list of plate:well
def readBlacklist(String path){

    def blacklist=[]
    
    new File(path).splitEachLine("\t") {fields ->
        blacklist.add(fields[0] + ":" + fields[1])
    }
    
    //log.info("Blacklist consists of " + blacklist.size() + " items")
            
    return blacklist
}


// Parse the registration manifest and return a list of lists
// one item per qry-ref pair
def parseRegManfiestAsQryRef(String rn_manifest_registration) {
    def qry_ref=[]
    new File(rn_manifest_registration).splitEachLine("\t") {fields ->
        def ref = fields[0]

        // Add the ref plate
        qry_ref.add([ref, ref])

        // Add the qry plates
        def qry_items = fields[2].split(",")
        qry_items.each{ qry ->
            qry_ref.add([qry, ref])
        }
    }

    return qry_ref
}


def parseRegManfiestAsQry(String rn_manifest_registration) {
    def qry_ref=[]
    new File(rn_manifest_registration).splitEachLine("\t") {fields ->
        def ref = fields[0]
        qry_ref.add(ref)
        // Add the ref plate
        //qry_ref.add([ref, ref])
        
        // Add the qry plates      
        //qry_items = fields[2].split(",")
        //for (qry in qry_items){
        //    qry_ref.add([qry, ref])
       // }
    }
    
    return qry_ref         
}


