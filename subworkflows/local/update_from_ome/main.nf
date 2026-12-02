include { OMEVALIDATION   } from '../../../modules/local/omevalidation/main'

//
// Adds the metadata read from each image's OME-XML to the samplesheet (pixel size, channel count, ...)
// and to the markersheet rows of the same sample (exposure time per channel).
//
workflow UPDATE_FROM_OME {
    take:
    samplesheet // channel: [ meta(id, cycle_number), image_tiles, dfp, ffp ] one item per image
    markersheet // channel: [ meta(id), [ rows ] ] one item per sample
    xml         // channel: [ meta(id, cycle_number), xml ] one item per image

    main:

    if (workflow.stubRun) {
        return
    }

    def val_data = xml.dump(tag: "XMLpreOME").map{meta, x -> [meta, x]} | OMEVALIDATION

    samplesheet.join(val_data)
         .map { original_meta, image_tiles, dfp, ffp, xml_meta, marker_data ->
                [xml_meta + original_meta, image_tiles, dfp, ffp]
        }
        .dump(tag: "ch_samplesheet_meta")
        .set { samplesheet_meta }

    // Channel offset of every image within its own sample: [ [id, cycle_number], offset ].
    // The OME-XML numbers channels per image, the markersheet per sample, so the channels
    // of a cycle continue after the channels of the previous cycles of the same sample.
    def channel_offsets = samplesheet_meta
        .map { meta, _image_tiles, _dfp, _ffp -> [ meta.id, [ meta.cycle_number, meta.channel_count ] ] }
        .groupTuple()
        .flatMap { id, cycles ->
            def offset = 0
            cycles.sort { cycle -> cycle[0] }.collect { cycle_number, channel_count ->
                def entry = [ [ id, cycle_number ], offset ]
                offset += channel_count
                entry
            }
        }
        .dump(tag: "CHANNEL_DELTA_INDEX")

    // OME channel metadata with sample-wide channel_number, so it matches the markersheet
    val_data.map {
            meta, xml_meta, marker_meta -> marker_meta.collect{ it -> meta.subMap('id') + it }
        }
        .flatten()
        .map{
            meta -> [[meta.id, meta.cycle_number], meta]
        }
        .combine(channel_offsets, by: 0).dump(tag:"COMBINE")
        .map {
            key, meta, counter ->
            def temp = meta + [channel_number: meta.channel_number + counter]
            return temp
        }
        .dump(tag:'val_data_markers')
        .set{ val_data_markers }

    def markersheet_template =
    [
        'channel_number':null, 'cycle_number':null,
        'marker_name':null, 'filter':null,
        'excitation_wavelength':null, 'emission_wavelength':null,
        'exposure':null, 'background':null,
        'remove':null
        ]

    // Add the OME metadata to every marker row of the sample's own markersheet
    markersheet
        // one item per marker row, tagged with the id of its own sample
        .flatMap { meta, rows -> rows.collect { row -> meta.subMap('id') + row } }
        .dump(tag: "ch_markersheet_premeta")
        .map{ e -> [e.subMap('id', 'channel_number', 'cycle_number'), e.findAll{ it.value != null }] }
        .join(
            val_data_markers.map{ x -> [x.subMap('id', 'channel_number', 'cycle_number'), x] },
            remainder: true
        )
        .map{ it -> it.drop(1) }
        .dump(tag:'ch_markersheet_mismatch_check')
        .filter{ e -> !e.any{it == null}} // ignore errors, will be caught in PRELUDE
        .map{ orig, validated ->  markersheet_template + validated + orig }
        // regroup the rows per sample, ordered by channel: [ meta(id), [ rows ] ]
        .map{ row -> [ row.subMap('id'), row - row.subMap('id') ] }
        .groupTuple()
        .map{ meta, rows -> [ meta, rows.sort { row -> row.channel_number } ] }
        .dump(tag: "ch_markersheet_meta")
        .set { markersheet_meta }



    if (params.backsub) {
        markersheet_meta
            .map { entry ->
                if (entry.exposure_time == null){
                    error "Exposure time cannot be NULL if doing backsub"
                }
            }
    }

    emit:
    samplesheet = samplesheet_meta // channel: [ meta(id, cycle_number, + OME metadata), image_tiles, dfp, ffp ]
    markersheet = markersheet_meta // channel: [ meta(id), [ rows ] ] one item per sample
}
