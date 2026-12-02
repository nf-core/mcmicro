//
// Subworkflow with functionality specific to the nf-core/mcmicro pipeline
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { UTILS_NFSCHEMA_PLUGIN     } from '../../nf-core/utils_nfschema_plugin'
include { paramsSummaryMap          } from 'plugin/nf-schema'
include { samplesheetToList         } from 'plugin/nf-schema'
include { paramsHelp                } from 'plugin/nf-schema'
include { completionEmail           } from '../../nf-core/utils_nfcore_pipeline'
include { completionSummary         } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NFCORE_PIPELINE     } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NEXTFLOW_PIPELINE   } from '../../nf-core/utils_nextflow_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW TO INITIALISE PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_INITIALISATION {

    take:
    version           // boolean: Display version and exit
    validate_params   // boolean: Boolean whether to validate parameters against the schema at runtime
    monochrome_logs   // boolean: Do not use coloured log outputs
    nextflow_cli_args //   array: List of positional nextflow CLI args
    outdir            //  string: The output directory where the results will be saved
    input_cycle       //  string: Path to input_cycle samplesheet
    input_sample      //  string: Path to input_sample samplesheet
    input_macsima     //  string: Path to input_macsima samplesheet
    marker_sheet      //  string: Path to marker_sheet
    help              // boolean: Display help message and exit
    help_full         // boolean: Show the full help message
    show_hidden       // boolean: Show hidden parameters in the help message

    main:

    ch_versions = channel.empty()

    //
    // Print version and exit if required and dump pipeline parameters to JSON file
    //
    UTILS_NEXTFLOW_PIPELINE (
        version,
        true,
        outdir,
        workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1
    )

    //
    // Validate parameters and generate parameter summary to stdout
    //

    def before_text = ""
    def after_text = ""
    before_text = """
-\033[2m----------------------------------------------------\033[0m-
                                        \033[0;32m,--.\033[0;30m/\033[0;32m,-.\033[0m
\033[0;34m        ___     __   __   __   ___     \033[0;32m/,-._.--~\'\033[0m
\033[0;34m  |\\ | |__  __ /  ` /  \\ |__) |__         \033[0;33m}  {\033[0m
\033[0;34m  | \\| |       \\__, \\__/ |  \\ |___     \033[0;32m\\`-._,-`-,\033[0m
                                        \033[0;32m`._,._,\'\033[0m
\033[0;35m  nf-core/mcmicro ${workflow.manifest.version}\033[0m
-\033[2m----------------------------------------------------\033[0m-
"""
    after_text = """${workflow.manifest.doi ? "\n* The pipeline\n" : ""}${workflow.manifest.doi.tokenize(",").collect { doi -> "    https://doi.org/${doi.trim().replace('https://doi.org/','')}"}.join("\n")}${workflow.manifest.doi ? "\n" : ""}
* The nf-core framework
    https://doi.org/10.1038/s41587-020-0439-x

* Software dependencies
    https://github.com/nf-core/mcmicro/blob/master/CITATIONS.md
"""
    if (monochrome_logs) {
        before_text = before_text.replaceAll(/\033\[[0-9;]*m/, '')
    }

    command = "nextflow run ${workflow.manifest.name} -profile <docker/singularity/.../institute> [--input_cycle|--input_sample|--input_macsima] samplesheet.csv --outdir <OUTDIR>"

    UTILS_NFSCHEMA_PLUGIN (
        workflow,
        validate_params,
        null,
        help,
        help_full,
        show_hidden,
        before_text,
        after_text,
        command
    )

    //
    // Check config provided to the pipeline
    //
    UTILS_NFCORE_PIPELINE (
        nextflow_cli_args
    )

    //
    // Custom validation for pipeline parameters
    //
    validateInputParameters()

    //
    // Create channel from input file provided through params.input_cycle, .input_sample or .input_macsima
    //
    if (input_cycle) {
        ch_samplesheet = channel.fromList(samplesheetToList(params.input_cycle, "${projectDir}/assets/schema_input_cycle.json"))
            .dump(tag: 'ch_samplesheet (cycle)')
    } else if (input_sample) {
        ch_samplesheet = channel.fromList(samplesheetToList(params.input_sample, "${projectDir}/assets/schema_input_sample.json"))
            .flatMap { expandSampleRow(it) }
            .dump(tag: 'ch_samplesheet (sample)')
    } else if (input_macsima) {
        ch_samplesheet = channel.fromList(samplesheetToList(params.input_macsima, "${projectDir}/assets/schema_input_macsima.json"))
            .dump(tag: 'ch_samplesheet (macsima)')
    }

    if (input_macsima) {
        // markersheet is generated by MACSIMA_STAGING and validated in the MCMICRO workflow
        ch_markersheet = channel.empty()
    } else {
        // --marker_sheet: one global list of marker rows, shared by all samples
        def ch_markers = channel.fromList(samplesheetToList(params.marker_sheet, "${projectDir}/assets/schema_marker.json"))
            // Extract only the meta-maps since we mark all fields as meta.
            .collect({ it[0] }, flat: false)
            .map{ validateInputMarkersheet(it) }
            .dump(tag: 'ch_markersheet')

        ch_samplesheet.toList()
            .concat(ch_markers)
            .toList()
            .map{ samples, markers -> validateInputSamplesheetMarkersheet(samples, markers) }

        // One copy of the markersheet per sample: [ meta(id), [ rows ] ], the shape used by the whole pipeline.
        // The rows are wrapped in a list so that combine keeps them as one element.
        ch_markersheet = ch_samplesheet
            .map { meta, _image_tiles, _dfp, _ffp -> meta.subMap('id') }
            .unique()
            .combine(ch_markers.map { rows -> [ rows ] })
    }

    emit:
    samplesheet = ch_samplesheet
    markersheet = ch_markersheet // channel: [ meta(id), [ rows ] ] per sample (empty for input_macsima)
    versions    = ch_versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW FOR PIPELINE COMPLETION
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_COMPLETION {

    take:
    email           //  string: email address
    email_on_fail   //  string: email address sent on pipeline failure
    plaintext_email // boolean: Send plain-text email instead of HTML
    outdir          //    path: Path to output directory where results will be published
    monochrome_logs // boolean: Disable ANSI colour codes in log output
    multiqc_report  //  string: Path to MultiQC report

    main:
    summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def multiqc_reports = multiqc_report.toList()

    //
    // Completion email and summary
    //
    workflow.onComplete {
        if (email || email_on_fail) {
            completionEmail(
                summary_params,
                email,
                email_on_fail,
                plaintext_email,
                outdir,
                monochrome_logs,
                multiqc_reports.getVal(),
            )
        }

        completionSummary(monochrome_logs)

    }

    workflow.onError {
        log.error "Pipeline failed. Please refer to troubleshooting docs for common issues: https://nf-co.re/docs/running/troubleshooting"
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
//
// Check and validate pipeline parameters
//
def validateInputParameters() {

    def inputs = [params.input_sample, params.input_cycle, params.input_macsima].findAll()
    if (inputs.size() > 1) {
        error "You must specify only ONE of input_sample, input_cycle or input_macsima."
    } else if (!inputs) {
        error "You must specify one of input_sample, input_cycle or input_macsima."
    }

    if (params.input_macsima && params.marker_sheet) {
        error "Do not specify marker_sheet with input_macsima: the markersheet is generated by MACSima staging."
    } else if (!params.input_macsima && !params.marker_sheet) {
        error "You must specify a marker_sheet with input_sample or input_cycle."
    }

    if (params.cellpose_model && !params.segmentation.split(',').any{ it.equalsIgnoreCase("cellpose") }) {
        error "You can only provide a cellpose model if you have selected cellpose as one of your segmentation methods"
    }
}

//
// Validate channels from input samplesheet
//

def validateInputMarkersheet( markersheet_data ) {

    def marker_name_list = []
    def channel_number_list = []
    def cycle_number_list = []

    if (markersheet_data[0].channel_number != 1) {
        error("Please check input markersheet -> channel numbering must start with 1")
    }

    markersheet_data.each { row ->

        if (marker_name_list.contains(row.marker_name)) {
            error("Please check input markersheet -> duplicate marker name '${row.marker_name}'")
        } else {
            marker_name_list.add(row.marker_name)
        }

        if (channel_number_list && (row.channel_number != channel_number_list[-1] && row.channel_number != channel_number_list[-1] + 1)) {
            error("Please check input markersheet -> channel_number is not consecutive for marker '${row.marker_name}'")
        } else {
            channel_number_list.add(row.channel_number)
        }

        if (cycle_number_list && (row.cycle_number != cycle_number_list[-1] && row.cycle_number != cycle_number_list[-1] + 1)) {
            error("Please check input markersheet -> cycle_number is not consecutive for marker '${row.marker_name}'")
        } else {
            cycle_number_list.add(row.cycle_number)
        }
    }

    // uniqueness of (channel, cycle) tuple in marker sheet
    def test_tuples = [channel_number_list, cycle_number_list].transpose()
    def dups = test_tuples.countBy{ it }.findAll{ unused, count -> count > 1 }*.key
    if (dups) {
        error("Please check input markersheet -> duplicate [channel, cycle] pairs: ${dups}")
    }

    // Validate backsub data
    if (!params.backsub) {
        def backsub_columns = ['exposure', 'background', 'remove']
        if (markersheet_data*.subMap(backsub_columns)*.collect{ c, v -> v != null }.flatten().any()) {
            log.warn("One or more of the ${backsub_columns.join('/')} columns are present in the marker sheet, but params.backsub is set to false. Subtraction will NOT be performed unless params.backsub is set to true.")
        }
    } else {
        def markers_used_as_background = markersheet_data.findResults{ it.background }.toSet()
        if (!markers_used_as_background) {
            error("Please check input markersheet -> Backsub is enabled, but no background channels have been defined so subtraction can't proceed. Either set params.backsub=false or specify how the channel subtraction should be performed.")
        }
        markersheet_data.each { row ->
            if (row.background) {
                if (!row.exposure) {
                    error("Please check input markersheet -> Missing exposure value for marker: '${row.marker_name}'")
                }
                if (row.background !in marker_name_list) {
                    error("Please check input markersheet -> Unknown background '${row.background}' for marker '${row.marker_name}' (background must be the name of another marker in this sheet).")
                }
            }
            if (row.marker_name in markers_used_as_background && !row.exposure) {
                error("Please check input markersheet -> Missing exposure value for marker used as background: '${row.marker_name}'")
            }
        }
    }

    return markersheet_data
}

//
// Convert the merged macsima2mc markers.csv into markersheet rows. Every staged image (B and S of a
// MACSima cycle) is one pipeline cycle in ASHLAR order, so cycle_number is remapped to the image position.
//
def macsimaMarkersheetToList( images, markersheet ) {
    def image_cycles = images.withIndex(1).collectEntries { image, i ->
        def match = image.name =~ /cycle-(\d+)-src-([A-Z])/
        if (!match.find()) {
            error("Cannot parse MACSima cycle and source from image name: ${image.name}")
        }
        [ "${match.group(1) as Integer}_${match.group(2)}".toString(), i ]
    }

    def lines  = markersheet.readLines().findAll { line -> line.trim() }
    def header = lines[0].split(',', -1).collect { col -> col.trim().toLowerCase() }

    def rows = lines.drop(1).collect { line ->
        // bracket access, row.remove would call Map.remove()
        def row    = [header, line.split(',', -1).collect { value -> value.trim() }].transpose().collectEntries()
        def remove = row['remove'] ? row['remove'].equalsIgnoreCase('TRUE') : null
        def cycle  = image_cycles["${row['cycle_number'] as Integer}_${remove ? 'B' : 'S'}".toString()]
        if (!cycle) {
            error("No staged image found for MACSima marker '${row['marker_name']}' (cycle ${row['cycle_number']})")
        }

        return [
            channel_number       : row['channel_number'] as Integer,
            cycle_number         : cycle,
            // marker names are already unique: MACSIMA_STAGING suffixes repeated names (DAPI_2, ...)
            marker_name          : row['marker_name'],
            filter               : row['filter'] ?: null,
            exposure             : row['exposure'] ? row['exposure'] as Double : null,
            background           : row['background'] ?: null,
            remove               : remove
        ]
    }

    // every staged image needs at least one marker row
    def unused = (1..images.size()) - rows*.cycle_number
    if (unused) {
        error("No markers in the MACSima markersheet for staged image(s): ${unused.collect { i -> images[i - 1].name }}")
    }

    return rows
}

def validateInputSamplesheetMarkersheet ( samples, markers ) {
    def sample_cycles = samples.collect{ meta, image_tiles, dfp, ffp -> meta.cycle_number }
    def marker_cycles = markers.collect{ meta -> meta.cycle_number }

    if (marker_cycles.toSet() != sample_cycles.toSet() ) {
        error("cycle_number values must match between sample and marker sheets")
    }

    // TODO: should the following test be in a separate validateInputSamplesheet() function?

    def num_cycles = sample_cycles.toSet().max()
    def channel_cycle_map = samples.collect{ meta, image_tiles, dfp, ffp -> [meta.id,meta.cycle_number] }.groupBy{ it[0] }
    channel_cycle_map.each { entry ->
        def last_val = 0
        entry.value.collect{ it[1] }.each{ curr_val ->
            if (curr_val != last_val + 1) {
                error("cycle_number values must be increasing with no gaps")
            }
            last_val = curr_val
        }
        if (last_val != num_cycles) {
            error("Please cheek input samplesheet -> Missing cycles for sample: '${entry.key}' (expected ${num_cycles} cycles)")
        }
    }
}

def expandSampleRow( row ) {
    def (meta, image_directory, dfp, ffp) = row
    def files = []

    file(image_directory).eachFileRecurse (groovy.io.FileType.FILES) {
        if(it.toString().endsWith(".ome.tif")){
            files << file(it)
        }
    }

    return files.withIndex(1).collect{ f, i ->
        [meta + [cycle_number: i], f, dfp, ffp]
    }
}
//
// Generate methods description for MultiQC
//
def toolCitationText() {
    // Can use ternary operators to dynamically construct based conditions, e.g. params["run_xyz"] ? "Tool (Foo et al. 2023)" : "",
    // Uncomment function in methodsDescriptionText to render in MultiQC report
    def citation_text = [
            "Tools used in the workflow included:",
            params["illumination"] ? "Basicpy (Peng et al. 2017)," : "",
            "Ashlar (Muhlich et al. 2022),",
            params["segmentation"].contains("cellpose") ? "Cellpose (Stringer et al. 2021)," : "",
            params["segmentation"].contains("mesmer") ? "Mesmer (Van Valen et al. 2016)," : "",
            "MCQuant (Schapiro et al. 2022),",
            "MultiQC (Ewels et al. 2016)",
            "."
        ].join(' ').trim()

    return citation_text
}

def toolBibliographyText() {
    // Can use ternary operators to dynamically construct based conditions, e.g. params["run_xyz"] ? "<li>Author (2023) Pub name, Journal, DOI</li>" : "",
    // Uncomment function in methodsDescriptionText to render in MultiQC report
    def reference_text = [
            params["illumination"] ? "<li>Peng, T., Thorn, K., Schroeder, T., Wang, L., Theis, F.J., Marr*, C., Navab*, N. (2017). A BaSiC Tool for Background and Shading Correction of Optical Microscopy Images Nature Communication 8(14836). doi: 10.1038/ncomms14836</li>" : "",
            "<li>Muhlich, J.L., Chen, Y., Yapp, C., Russell, D., Santagata, S., Sorger, P.K. (2022) Stitching and registering highly multiplexed whole-slide images of tissues and tumors using ASHLAR, Bioinformatics 38(19), 4613–4621. doi: 10.1093/bioinformatics/btac544</li>",
            params["segmentation"].contains("cellpose") ? "<li>Stringer, C., Wang, T., Michaelos, M., & Pachitariu, M. (2021). Cellpose: a generalist algorithm for cellular segmentation. Nature methods, 18(1), 100-106.</li>" : "",
            params["segmentation"].contains("mesmer") ? "<li>Van Valen, D.A., Kudo, T., Lane, K.M., Macklin, D.N., Quach, N.T., DeFelice, M.M., Maayan, I., Tanouchi, Y., Ashley, E.A., Covert, M.W. (2016). Deep Learning Automates the Quantitative Analysis of Individual Cells in Live-Cell Imaging Experiments. PLOS Computational Biology 12(11), doi: 10.1371/journal.pcbi.1005177.</li>" : "",
            "<li>Schapiro, D., Sokolov, A., Yapp, C. et al. MCMICRO: a scalable, modular image-processing pipeline for multiplexed tissue imaging. Nat Methods 19, 311–315 (2022). doi: 10.1038/s41592-021-01308-y</li>",
            "<li>Ewels, P., Magnusson, M., Lundin, S., & Käller, M. (2016). MultiQC: summarize analysis results for multiple tools and samples in a single report. Bioinformatics , 32(19), 3047–3048. doi: /10.1093/bioinformatics/btw354</li>"
        ].join(' ').trim()

    return reference_text
}

def methodsDescriptionText(mqc_methods_yaml) {
    // Convert  to a named map so can be used as with familiar NXF ${workflow} variable syntax in the MultiQC YML file
    def meta = [:]
    meta.workflow = workflow.toMap()
    meta["manifest_map"] = workflow.manifest.toMap()

    // Pipeline DOI
    if (meta.manifest_map.doi) {
        // Using a loop to handle multiple DOIs
        // Removing `https://doi.org/` to handle pipelines using DOIs vs DOI resolvers
        // Removing ` ` since the manifest.doi is a string and not a proper list
        def temp_doi_ref = ""
        def manifest_doi = meta.manifest_map.doi.tokenize(",")
        manifest_doi.each { doi_ref ->
            temp_doi_ref += "(doi: <a href=\'https://doi.org/${doi_ref.replace("https://doi.org/", "").replace(" ", "")}\'>${doi_ref.replace("https://doi.org/", "").replace(" ", "")}</a>), "
        }
        meta["doi_text"] = temp_doi_ref.substring(0, temp_doi_ref.length() - 2)
    } else meta["doi_text"] = ""
    meta["nodoi_text"] = meta.manifest_map.doi ? "" : "<li>If available, make sure to update the text to include the Zenodo DOI of version of the pipeline used. </li>"

    // Tool references
    meta["tool_citations"] = ""
    meta["tool_bibliography"] = ""

    meta["tool_citations"] = toolCitationText().replaceAll(", \\.", ".").replaceAll("\\. \\.", ".").replaceAll(", \\.", ".")
    meta["tool_bibliography"] = toolBibliographyText()


    def methods_text = mqc_methods_yaml.text

    def engine =  new groovy.text.SimpleTemplateEngine()
    def description_html = engine.createTemplate(methods_text).make(meta)

    return description_html.toString()
}
