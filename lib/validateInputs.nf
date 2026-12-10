#!/usr/bin/env nextflow

// Content validation for the user-supplied TSV input files (main manifest,
// blacklist, registration manifest, control list, channel map). lib/checks.nf only checks
// existence - this file checks headers and per-row value shape, so a
// malformed file fails fast with one aggregated error instead of silently
// falling through to a "none" sentinel deep in a downstream script.

// The only accepted "disabled/not set" marker for optional fields.
def SENTINEL() { return "none" }

def SINGLE_INT_RE() { return ~/^[0-9]+$/ }
def INT_LIST_RE() { return ~/^[0-9]+(,[0-9]+)*$/ }
// Long well format: 1-2 letter row + zero-padded 2-3 digit column, e.g. A01 (not A1)
def WELL_RE() { return ~/^[A-Z]{1,2}[0-9]{2,3}$/ }

// Values people commonly mistype in place of the "none" sentinel - these are
// deliberately rejected everywhere rather than silently tolerated
def BLANKISH() { return ["", "na", "n/a", SENTINEL(), "null", "nan", "false"] }

def isBlankish(String value) {
    return value == null || BLANKISH().contains(value.trim().toLowerCase())
}

// value must be exactly the sentinel, or satisfy pattern - used for optional columns
def checkOptional(String value, def pattern, String colName, String hint) {
    if (value == SENTINEL()) return null
    if (isBlankish(value)) {
        return "${colName} '${value}' is invalid - use ${hint} or '${SENTINEL()}'"
    }
    if (pattern != null && !(value ==~ pattern)) {
        return "${colName} '${value}' is invalid - use ${hint} or '${SENTINEL()}'"
    }
    return null
}

// value must satisfy pattern (or just be non-blank if pattern is null) - used for required columns
def checkRequired(String value, def pattern, String colName, String hint) {
    if (isBlankish(value)) {
        return "required field '${colName}' is missing/blank"
    }
    if (pattern != null && !(value ==~ pattern)) {
        return "${colName} '${value}' is invalid - use ${hint}"
    }
    return null
}

// value must be a comma-separated list of <positive integer>=<non-blank path> pairs,
// with no channel number repeated - used for dc_psfs
def checkPsfMap(String value, String colName) {
    def hint = "comma-separated <channel>=<path> pairs (e.g. 0=psf1.tif,3=psf4.tif)"
    def tokens = value.split(',')

    def malformed = tokens.find { token ->
        def parts = token.split('=', 2)
        parts.size() != 2 || !(parts[0] ==~ SINGLE_INT_RE()) || parts[1].trim().isEmpty()
    }
    if (malformed != null) {
        return "${colName} '${value}' is invalid - use ${hint} or '${SENTINEL()}'"
    }

    def channels = tokens.collect { it.split('=', 2)[0] }
    def duplicates = channels.findAll { channels.count(it) > 1 }.unique()
    if (duplicates) {
        return "${colName} '${value}' has duplicate channel(s) ${duplicates} - each channel may only appear once"
    }

    return null
}


// Main manifest (rn_manifest)
def validateManifestContent(String path) {
    def MANIFEST_COLUMNS = ["plate", "index_xml", "ff_channels", "cp_nucl_channel",
                            "cp_cell_channel", "dc_psfs", "mask_channels"] as Set
    // nd2_dir: folder of Nikon ND2 well files, for plates staged from ND2 rather than an index xml
    def OPTIONAL_COLUMNS = ["nd2_dir"] as Set

    def errors = []
    def lines = new File(path).readLines()
    if (lines.isEmpty()) {
        return ["file is empty"]
    }

    def header = lines[0].split('\t', -1)*.trim()
    def missing = MANIFEST_COLUMNS - (header as Set)
    def extra = (header as Set) - MANIFEST_COLUMNS - OPTIONAL_COLUMNS
    if (missing || extra) {
        def msg = "header does not match expected columns ${MANIFEST_COLUMNS} (optional: ${OPTIONAL_COLUMNS})."
        if (missing) msg += " Missing: ${missing}."
        if (extra) msg += " Unexpected: ${extra}."
        return [msg]
    }

    def colIndex = header.withIndex().collectEntries { name, i -> [(name): i] }

    lines.drop(1).eachWithIndex { line, i ->
        if (line.trim().isEmpty()) return
        def fields = line.split('\t', -1)*.trim()
        def rowNum = i + 1
        def plate = fields[colIndex.plate]
        def context = isBlankish(plate) ? "row ${rowNum}" : "row ${rowNum} (plate=${plate})"

        def rowErrors = []
        rowErrors << checkRequired(plate, null, "plate", "a plate name")
        rowErrors << checkOptional(fields[colIndex.index_xml], null, "index_xml", "a file path")
        if (colIndex.containsKey("nd2_dir")) {
            def nd2Dir = fields[colIndex.nd2_dir]
            rowErrors << checkOptional(nd2Dir, null, "nd2_dir", "a folder of ND2 files")
            if (nd2Dir != SENTINEL() && fields[colIndex.index_xml] != SENTINEL()) {
                rowErrors << "index_xml and nd2_dir are both set - a plate comes from one or the other, set the unused one to '${SENTINEL()}'"
            }
        }
        rowErrors << checkOptional(fields[colIndex.ff_channels], INT_LIST_RE(), "ff_channels", "a comma-separated list of integers")
        rowErrors << checkOptional(fields[colIndex.cp_nucl_channel], SINGLE_INT_RE(), "cp_nucl_channel", "a single integer")
        rowErrors << checkOptional(fields[colIndex.cp_cell_channel], SINGLE_INT_RE(), "cp_cell_channel", "a single integer")
        rowErrors << checkOptional(fields[colIndex.mask_channels], INT_LIST_RE(), "mask_channels", "a comma-separated list of integers")

        def dcPsfs = fields[colIndex.dc_psfs]
        if (dcPsfs != SENTINEL()) {
            def psfError = isBlankish(dcPsfs) ?
                "dc_psfs '${dcPsfs}' is invalid - use comma-separated <channel>=<path> pairs (e.g. 0=psf1.tif,3=psf4.tif) or '${SENTINEL()}'" :
                checkPsfMap(dcPsfs, "dc_psfs")
            rowErrors << psfError
        }

        rowErrors.findAll { it != null }.each { errors << "${context}: ${it}" }
    }

    return errors
}


// Main manifest as the stage workflow reads it: only plate, index_xml and the optional nd2_dir
// matter. Each plate needs exactly one source - a PerkinElmer index xml or a folder of
// Nikon ND2 well files (or a glob of them) - and it has to exist
def validateStageManifestContent(String path) {
    def errors = []
    def lines = new File(path).readLines()
    if (lines.isEmpty()) {
        return ["file is empty"]
    }

    def header = lines[0].split('\t', -1)*.trim()
    def missing = ["plate", "index_xml"] - header
    if (missing) {
        return ["header is missing column(s) ${missing}"]
    }
    def colIndex = header.withIndex().collectEntries { name, i -> [(name): i] }
    def hasNd2 = colIndex.containsKey("nd2_dir")
    def plates = []

    lines.drop(1).eachWithIndex { line, i ->
        if (line.trim().isEmpty()) return
        def fields = line.split('\t', -1)*.trim()
        def rowNum = i + 1
        def plate = fields[colIndex.plate]
        def context = isBlankish(plate) ? "row ${rowNum}" : "row ${rowNum} (plate=${plate})"

        def rowErrors = []
        rowErrors << checkRequired(plate, null, "plate", "a plate name")
        if (!isBlankish(plate)) {
            if (plate in plates) rowErrors << "plate '${plate}' is listed more than once"
            plates << plate
        }

        def indexXml = fields[colIndex.index_xml]
        def nd2Dir = hasNd2 ? fields[colIndex.nd2_dir] : SENTINEL()
        rowErrors << checkOptional(indexXml, null, "index_xml", "a file path")
        if (hasNd2) rowErrors << checkOptional(nd2Dir, null, "nd2_dir", "a folder of ND2 files")

        def xmlSet = !isBlankish(indexXml)
        def nd2Set = !isBlankish(nd2Dir)
        if (xmlSet && nd2Set) {
            rowErrors << "index_xml and nd2_dir are both set - a plate comes from one or the other, set the unused one to '${SENTINEL()}'"
        } else if (!xmlSet && !nd2Set) {
            rowErrors << "no source to stage from - set index_xml (PerkinElmer) or nd2_dir (Nikon ND2)"
        } else if (xmlSet && !new File(indexXml).isFile()) {
            rowErrors << "index_xml '${indexXml}' does not exist"
        } else if (nd2Set && !(nd2Dir ==~ /.*[*?\[].*/) && !new File(nd2Dir).exists()) {
            // A glob is resolved by parse_nd2.py, which fails if it matches nothing
            rowErrors << "nd2_dir '${nd2Dir}' does not exist"
        }

        rowErrors.findAll { it != null }.each { errors << "${context}: ${it}" }
    }

    return errors
}


// ff_mode PE reads the flatfields from a plate's PerkinElmer index xml, so every plate that
// gets flatfields needs one - ND2 files don't store flatfields
def validatePeFlatfieldSources(String path) {
    def errors = []
    def rows = readTsv(path)
    rows.eachWithIndex { row, i ->
        def ffChannels = row.ff_channels
        if (ffChannels != null && ffChannels != SENTINEL() && (row.index_xml == null || isBlankish(row.index_xml))) {
            errors << "row ${i + 1} (plate=${row.plate}): ff_mode PE needs index_xml to read the flatfields from, " +
                      "but it is '${row.index_xml}'. ND2 plates store no flatfields - use ff_mode BASICPY or POLY"
        }
    }
    return errors
}


// Blacklist (rn_blacklist) - no header, <plate> <well>
def validateBlacklistContent(String path) {
    def errors = []
    new File(path).readLines().eachWithIndex { line, i ->
        if (line.trim().isEmpty()) return
        def fields = line.split('\t', -1)*.trim()
        def rowNum = i + 1
        if (fields.size() != 2) {
            errors << "row ${rowNum}: expected 2 tab-separated columns (plate, well), got ${fields.size()}"
            return
        }
        def (plate, well) = fields
        def err = checkRequired(plate, null, "plate", "a plate name")
        if (err) errors << "row ${rowNum}: ${err}"
        err = checkRequired(well, WELL_RE(), "well", "long format, e.g. A01")
        if (err) errors << "row ${rowNum} (plate=${plate}): ${err}"
    }
    return errors
}


// Registration manifest (rn_manifest_registration)
def validateRegistrationManifestContent(String path) {
    def REGISTRATION_COLUMNS = ["reference_plate", "reference_channel", "query_plates", "query_channels"]

    def errors = []
    def lines = new File(path).readLines()
    if (lines.isEmpty()) {
        return ["file is empty"]
    }

    def header = lines[0].split('\t', -1)*.trim()
    if (header != REGISTRATION_COLUMNS) {
        return ["header must be exactly ${REGISTRATION_COLUMNS.join('\t')}, got ${header.join('\t')}".toString()]
    }

    lines.drop(1).eachWithIndex { line, i ->
        if (line.trim().isEmpty()) return
        def fields = line.split('\t', -1)*.trim()
        def rowNum = i + 1
        def (refPlate, refChannel, qryPlates, qryChannels) = fields
        def context = isBlankish(refPlate) ? "row ${rowNum}" : "row ${rowNum} (reference_plate=${refPlate})"

        def rowErrors = []
        rowErrors << checkRequired(refPlate, null, "reference_plate", "a plate name")
        rowErrors << checkRequired(refChannel, SINGLE_INT_RE(), "reference_channel", "a single integer")
        rowErrors << checkRequired(qryPlates, null, "query_plates", "a plate name or comma-separated list of plate names")
        rowErrors << checkRequired(qryChannels, INT_LIST_RE(), "query_channels", "an integer or comma-separated list of integers")

        if (!isBlankish(qryPlates) && !isBlankish(qryChannels) && (qryChannels ==~ INT_LIST_RE())) {
            def plateCount = qryPlates.split(',').size()
            def channelCount = qryChannels.split(',').size()
            if (plateCount != channelCount) {
                rowErrors << "query_plates has ${plateCount} entries but query_channels has ${channelCount} - they must pair up one-to-one".toString()
            }
        }

        rowErrors.findAll { it != null }.each { errors << "${context}: ${it}" }
    }

    return errors
}


// Control list (sc_control_list)
def validateControlListContent(String path) {
    def CONTROL_LIST_COLUMNS = ["plate", "well", "control_type"]

    def errors = []
    def lines = new File(path).readLines()
    if (lines.isEmpty()) {
        return ["file is empty"]
    }

    def header = lines[0].split('\t', -1)*.trim()
    if (header != CONTROL_LIST_COLUMNS) {
        return ["header must be exactly ${CONTROL_LIST_COLUMNS.join('\t')}, got ${header.join('\t')}".toString()]
    }

    lines.drop(1).eachWithIndex { line, i ->
        if (line.trim().isEmpty()) return
        def fields = line.split('\t', -1)*.trim()
        def rowNum = i + 1
        def (plate, well, controlType) = fields
        def context = isBlankish(plate) ? "row ${rowNum}" : "row ${rowNum} (plate=${plate})"

        def rowErrors = []
        rowErrors << checkRequired(plate, null, "plate", "a plate name")
        rowErrors << checkRequired(well, WELL_RE(), "well", "long format, e.g. A01")
        rowErrors << checkRequired(controlType, null, "control_type", "a control type label")

        rowErrors.findAll { it != null }.each { errors << "${context}: ${it}" }
    }

    return errors
}


// Channel map (sc_channel_map) - header, per-row value shape, and two whole-file
// invariants that only make sense across rows:
// - cycle numbering must start at 1 and run consecutively. Rows are keyed by
//   imaging cycle (1 = the reference cycle, 2 = the first merged query cycle,
//   ...) and resolved against channel_indices.tsv's own cycle column, so a gap
//   almost always means a mistyped cycle rather than a real one.
// - name must be unique, since sigmoid_from_channel references another row by
//   name and a duplicate makes that reference ambiguous.
// The feature columns are deliberately not checked here - whether e.g.
// ch2__background_mean exists depends on what measure_intensity produced, which
// doesn't exist yet this early.
def validateChannelMapContent(String path) {
    def CHANNEL_MAP_COLUMNS = ["cycle", "channel", "name", "dynamic_range_feature",
                               "plate_offset_feature", "sigmoid_lower_feature",
                               "sigmoid_upper_feature", "sigmoid_lower_quantile",
                               "sigmoid_upper_quantile", "control_population"] as Set
    // An original per-plate channel number, optionally ':in'/':ex' for a mask channel
    def CHANNEL_REF_RE = ~/^[0-9]+(:(in|ex))?$/

    def errors = []
    def lines = new File(path).readLines()
    if (lines.isEmpty()) {
        return ["file is empty"]
    }

    def header = lines[0].split('\t', -1)*.trim()
    def missing = CHANNEL_MAP_COLUMNS - (header as Set)
    if (missing) {
        // Extra columns are legitimate here (measure_in, skip_scaling, skip_sigmoid,
        // skip_plate_offsets, sigmoid_from_channel), so only missing ones are an error.
        if (missing.contains("cycle") && header.contains("plate")) {
            return ["header has a 'plate' column but no 'cycle' column - channel_map rows are keyed by " +
                    "imaging cycle (1 = the reference cycle, 2 = the first merged query cycle, ...) rather " +
                    "than by plate name, so one map covers every reference-plate group in a run. Rename the " +
                    "column and replace each plate name with its cycle number"]
        }
        return ["header is missing required column(s): ${missing}".toString()]
    }

    def colIndex = header.withIndex().collectEntries { name, i -> [(name): i] }

    def cycles = [] as Set
    def names = []

    lines.drop(1).eachWithIndex { line, i ->
        if (line.trim().isEmpty()) return
        def fields = line.split('\t', -1)*.trim()
        def rowNum = i + 1

        // Only an over-long row is a real structural error: editors routinely strip the
        // trailing tabs off a row whose last columns are blank, and pandas reads such a
        // row as trailing blanks, so pad to match rather than rejecting it.
        if (fields.size() > header.size()) {
            errors << "row ${rowNum}: expected at most ${header.size()} tab-separated columns, got ${fields.size()}".toString()
            return
        }
        fields = fields + [""] * (header.size() - fields.size())

        def cycle = fields[colIndex.cycle]
        def channel = fields[colIndex.channel]
        def name = fields[colIndex.name]
        def context = isBlankish(cycle) ? "row ${rowNum}" : "row ${rowNum} (cycle=${cycle}, channel=${channel})"

        def rowErrors = []
        rowErrors << checkRequired(cycle, SINGLE_INT_RE(), "cycle", "a single integer (1 = the reference cycle)")
        rowErrors << checkRequired(channel, CHANNEL_REF_RE, "channel", "an integer, optionally suffixed ':in'/':ex' (e.g. 0, 0:in)")
        rowErrors << checkRequired(name, null, "name", "a channel label")

        // The sigmoid quantiles only need a value on rows that fit a sigmoid: a
        // sigmoid_lower_feature set and skip_sigmoid not true
        def skipSigmoid = colIndex.containsKey("skip_sigmoid") &&
                          ["true", "t", "1", "yes", "y"].contains(fields[colIndex.skip_sigmoid].toLowerCase())
        def fitsSigmoid = !isBlankish(fields[colIndex.sigmoid_lower_feature]) && !skipSigmoid
        ["sigmoid_lower_quantile", "sigmoid_upper_quantile"].each { col ->
            def value = fields[colIndex[col]]
            if (isBlankish(value)) {
                if (fitsSigmoid) {
                    rowErrors << ("${col} is required because sigmoid_lower_feature is set - use a quantile " +
                                  "between 0 and 1 (e.g. 0.95, or 0.5 for the median), or set skip_sigmoid").toString()
                }
            } else if (!value.isBigDecimal() || value.toBigDecimal() < 0 || value.toBigDecimal() > 1) {
                rowErrors << "${col} '${value}' is invalid - use a quantile between 0 and 1 (e.g. 0.95, not 95)".toString()
            }
        }

        // Collected for the whole-file checks below, but only from rows that
        // parsed - a blank/non-numeric cycle is already reported above.
        if (cycle ==~ SINGLE_INT_RE()) {
            def cycleNum = cycle as Integer
            if (cycleNum < 1) {
                rowErrors << "cycle '${cycle}' is invalid - cycle numbering starts at 1 (the reference cycle)".toString()
            } else {
                cycles << cycleNum
            }
        }
        if (!isBlankish(name)) names << name

        rowErrors.findAll { it != null }.each { errors << "${context}: ${it}" }
    }

    def rowErrorCount = errors.size()

    def duplicateNames = names.findAll { names.count(it) > 1 }.unique().sort()
    if (duplicateNames) {
        errors << ("name must be unique across all channels, but ${duplicateNames} appear(s) on more than one row - " +
                   "sigmoid_from_channel references a channel by name, so a duplicate is ambiguous").toString()
    }

    if (cycles) {
        def maxCycle = cycles.max()
        def missingCycles = (1..maxCycle).findAll { !cycles.contains(it) }
        if (missingCycles) {
            errors << ("cycle numbering must be consecutive starting at 1, but cycle(s) ${missingCycles} have no rows " +
                       "(highest cycle present is ${maxCycle})").toString()
        }
    } else if (rowErrorCount == 0) {
        errors << "no channel rows found - at least cycle 1 (the reference cycle) must be present"
    }

    return errors
}


// Channel map (sc_channel_map) x control list (sc_control_list) cross-check - a
// misspelled or non-matching control_population would otherwise only surface as a
// silent plate_offset=1.0 fallback deep inside calculate_scaling_factors, well after
// the run has already spent time measuring intensities. control_population is a regex
// (fullmatch against control_type, e.g. "pos_control|neg_control" to pool two types).
// Kept separate from validateChannelMapContent because it needs both files - see the
// call site in checks.nf. Resolving channel/cycle to actual final indices is still
// left to update_channel_map.py, which needs channel_indices.tsv to exist first.
def validateChannelMapControlPopulations(String channelMapPath, String controlListPath) {
    def cmLines = new File(channelMapPath).readLines()
    if (cmLines.isEmpty()) {
        return ["channel_map file is empty"]
    }

    def cmHeader = cmLines[0].split('\t', -1)*.trim()
    def missingCols = (["channel", "control_population"] as Set) - (cmHeader as Set)
    if (missingCols) {
        return ["channel_map header is missing required column(s): ${missingCols}".toString()]
    }
    def cmColIndex = cmHeader.withIndex().collectEntries { name, i -> [(name): i] }
    def hasCycleCol = cmColIndex.containsKey("cycle")

    def clLines = new File(controlListPath).readLines()
    if (clLines.isEmpty()) {
        return ["control_list file is empty"]
    }
    def clHeader = clLines[0].split('\t', -1)*.trim()
    if (!clHeader.contains("control_type")) {
        return ["control_list header is missing required column: control_type"]
    }
    def clColIndex = clHeader.withIndex().collectEntries { name, i -> [(name): i] }

    def controlTypes = [] as Set
    clLines.drop(1).each { line ->
        if (line.trim().isEmpty()) return
        def fields = line.split('\t', -1)*.trim()
        controlTypes << fields[clColIndex.control_type]
    }

    def errors = []

    cmLines.drop(1).eachWithIndex { line, i ->
        if (line.trim().isEmpty()) return
        def fields = line.split('\t', -1)*.trim()
        def rowNum = i + 1
        def controlPopulation = fields[cmColIndex.control_population]
        def channel = fields[cmColIndex.channel]
        def cycle = hasCycleCol ? fields[cmColIndex.cycle] : null
        def context = cycle ? "row ${rowNum} (cycle=${cycle}, channel=${channel})" : "row ${rowNum} (channel=${channel})"

        // Blank = no restriction (every control well counts) - nothing to validate
        if (isBlankish(controlPopulation)) return

        try {
            java.util.regex.Pattern.compile(controlPopulation)
        } catch (java.util.regex.PatternSyntaxException e) {
            errors << "${context}: control_population '${controlPopulation}' is not a valid regex - ${e.message}".toString()
            return
        }

        def matches = controlTypes.any { it ==~ controlPopulation }
        if (!matches) {
            errors << "${context}: control_population '${controlPopulation}' matches no control_type in the control list (available: ${controlTypes.sort()})".toString()
        }
    }

    return errors
}


// Rows of a headered TSV as maps of column name -> value (null for a missing trailing field).
// Blank lines are skipped. A top-level function rather than a local closure, which Nextflow's
// strict syntax doesn't let you call like a function
def readTsv(String path) {
    def lines = new File(path).readLines().findAll { !it.trim().isEmpty() }
    if (lines.isEmpty()) return []
    def header = lines[0].split('\t', -1)*.trim()
    return lines.drop(1).collect { line ->
        def fields = line.split('\t', -1)*.trim()
        header.withIndex().collectEntries { name, i -> [(name): i < fields.size() ? fields[i] : null] }
    }
}


// Control list (sc_control_list) x scaled plates - a plate with no control wells at all gets
// plate_offset = 1.0 in calculate_scaling_factors, i.e. it is scaled as the dimmest plate.
// Only checked when some channel_map row uses plate offsets (a plate_offset_feature and no
// truthy skip_plate_offsets). The scaled plates are the registration reference plates when
// registrationPath is given (query plates are merged into them), else every manifest plate.
// This only catches plates missing from the control list entirely; wells that exist but
// match no control_population still only show up in scaling_warnings.tsv.
def validateControlListCoversPlates(String manifestPath, String registrationPath, String channelMapPath, String controlListPath) {
    def TRUE_VALUES = ["true", "t", "1", "yes", "y"] as Set

    def usesOffsets = readTsv(channelMapPath).any { row ->
        !isBlankish(row.plate_offset_feature) && !TRUE_VALUES.contains((row.skip_plate_offsets ?: "").toLowerCase())
    }
    if (!usesOffsets) return []

    def scaledPlates = registrationPath ?
        readTsv(registrationPath).collect { it.reference_plate } :
        readTsv(manifestPath).collect { it.plate }
    def controlPlates = readTsv(controlListPath).collect { it.plate } as Set

    def missing = scaledPlates.findAll { !controlPlates.contains(it) }.unique()
    if (!missing) return []

    return ["plate(s) ${missing.join(', ')} have no rows in the control list, so they would get no plate offset (1.0, i.e. scaled as the dimmest plate). Add their control wells, or set skip_plate_offsets for the channels that use plate offsets.".toString()]
}


def formatValidationErrors(String label, List errors) {
    if (!errors) return null
    def lines = errors.collect { "  ${it}" }.join('\n')
    return "${label} has ${errors.size()} problem(s):\n${lines}"
}


// Reference scaling index (sc_reference_scaling_index) - a previous batch's
// scaling_index.tsv, pooled with this batch's own by consensus_scaling_factors.
// Only the columns the pooled recompute actually reads are required:
// - channel / ref_plate: the join key and the plate identity
// - max_scale_plate: the per-plate saturation point, the numerator of k
// plate_feature_mean is deliberately NOT required - it is absent for a
// dynamic-range-only run, which pools perfectly well (offsets stay at 1.0).
// Checked here rather than in the script so a typo'd path or a truncated file
// fails at submission instead of after every plate has been measured.
def validateScalingIndexContent(path) {
    def REQUIRED_COLUMNS = ["channel", "ref_plate", "max_scale_plate"] as Set

    def errors = []
    def lines = new File(path.toString()).readLines()
    if (lines.isEmpty()) {
        return ["file is empty"]
    }

    def header = lines[0].split('\t', -1)*.trim()
    def missing = REQUIRED_COLUMNS - (header as Set)
    if (missing) {
        return ["header is missing required column(s): ${missing} - this should be a scaling_index.tsv " +
                "produced by calculate_scaling_factors or consensus_scaling_factors".toString()]
    }

    if (lines.size() < 2) {
        errors << "has a header but no data rows"
    }

    return errors
}
