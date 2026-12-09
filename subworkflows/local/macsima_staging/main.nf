include { MCSTAGING_MACSIMA2MC     } from '../../../modules/nf-core/mcstaging/macsima2mc/main'

workflow MACSIMA_STAGING {

    take:
    ch_rois // channel: [ val(meta), path(roi_dir) ]

    main:

    // 1. one item per cycle folder of the ROI; cycle number and cycle count go into meta for regrouping/sorting
    ch_cycles = ch_rois.flatMap { meta, roi ->
        def cycle_dirs = files("${roi}/*Cycle*", type: 'dir')
        if (!cycle_dirs) { error "No *Cycle* folders found in ROI folder: ${roi}" }
        cycle_dirs.collect { cycle_dir ->
            def match = cycle_dir.name =~ /Cycle_?(\d+)/
            if (!match.find()) { error "Cannot parse cycle number from folder name: ${cycle_dir.name}" }
            def cycle_number = match.group(1) as Integer
            [ meta + [cycle_number: cycle_number, n_cycles: cycle_dirs.size()], cycle_dir, "${meta.id}_cycle_${cycle_number}" ]
        }
    }

    MCSTAGING_MACSIMA2MC ( ch_cycles )

    // 2. regroup all cycles of a ROI (groupKey emits as soon as all cycles are done)
    //    and order images and markers.csv files by cycle number, cycle 1 being the ashlar reference
    ch_grouped = MCSTAGING_MACSIMA2MC.out.out_dir
        .map { meta, out_dirs ->
            def dirs     = [out_dirs].flatten().sort { dir -> dir.name }
            def images   = dirs.collectMany { dir -> files("${dir}/raw/*.ome.tif*").sort { image -> image.name } }
            def markers  = dirs.collect { dir -> dir.resolve('markers.csv') }
            def roi_meta = meta.findAll { k, _v -> !(k in ['cycle_number', 'n_cycles']) }
            [ groupKey(roi_meta, meta.n_cycles), meta.cycle_number, images, markers ]
        }
        .groupTuple()
        .map { key, cycle_numbers, images, markers ->
            def order = (0..<cycle_numbers.size()).toList().sort { i -> cycle_numbers[i] }
            [ key.getGroupTarget(), order.collectMany { i -> images[i] }, order.collectMany { i -> markers[i] } ]
        }

    ch_images = ch_grouped.map { meta, images, _markers -> [ meta, images ] }

    // 3. merge markers.csv files in cycle order: one header, channel_number renumbered 1..N,
    //    repeated marker names (e.g. DAPI in every cycle) suffixed _2, _3, ... to keep them unique.
    //    This file is passed unchanged to BACKSUB and is the source of the MCQUANT marker names.
    ch_markersheet = ch_grouped
        .map { meta, _images, markers ->
            def tables = markers.collect { csv -> csv.readLines().findAll { line -> line.trim() } }.findAll()
            def header = tables ? tables[0][0] : ''
            if (tables.any { table -> table[0] != header }) { error "markers.csv headers differ between cycles of ${meta.id}" }
            def columns       = header.split(',', -1).collect { col -> col.trim().toLowerCase() }
            def ch_idx        = columns.indexOf('channel_number')
            def name_idx      = columns.indexOf('marker_name')
            def marker_counts = [:]
            def rows   = tables.collectMany { table -> table.drop(1) }.withIndex().collect { row, i ->
                def cols = row.split(',', -1)
                if (ch_idx >= 0) { cols[ch_idx] = (i + 1).toString() }
                if (name_idx >= 0) {
                    def name  = cols[name_idx].trim()
                    def count = (marker_counts[name] ?: 0) + 1
                    marker_counts[name] = count
                    if (count > 1) { cols[name_idx] = "${name}_${count}".toString() }
                }
                cols.join(',')
            }
            [ "${meta.id}_markers.csv", ([header] + rows).join('\n') + '\n' ]
        }
        .collectFile()
        .map { csv -> [ csv.name - '_markers.csv', csv ] }
        .join( ch_grouped.map { meta, _images, _markers -> [ meta.id, meta ] } )
        .map { _id, csv, meta -> [ meta, csv ] }

    emit:
    images      = ch_images      // channel: [ val(meta), [ *.ome.tif ] ] -> ASHLAR images input
    markersheet = ch_markersheet // channel: [ val(meta), path(markers.csv) ]
    // versions are collected from the module via the `versions` topic
}
