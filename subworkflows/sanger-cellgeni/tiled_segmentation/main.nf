include { CELLPOSE_PREDICT as CELLPOSE                  } from '../../../modules/sanger-cellgeni/cellpose/predict/main'
include { IMAGING_STARDIST as STARDIST                  } from '../../../modules/sanger-cellgeni/imaging/stardist/main'
include { IMAGING_INSTANSEG as INSTANSEG                } from '../../../modules/sanger-cellgeni/imaging/instanseg/main'
include { IMAGING_MERGEOUTLINES as MERGEOUTLINES        } from '../../../modules/sanger-cellgeni/imaging/mergeoutlines/main'
include { IMAGING_GENERATETILES as GENERATE_TILE_COORDS } from '../../../modules/sanger-cellgeni/imaging/generatetiles/main'


workflow TILED_SEGMENTATION {
    take:
    images
    method

    main:
    def ch_versions = channel.empty()
    GENERATE_TILE_COORDS(images)
    ch_versions = ch_versions.mix(GENERATE_TILE_COORDS.out.versions.first())

    def images_tiles = GENERATE_TILE_COORDS.out.tile_coords
        .splitCsv(header: true, sep: ",")
        .map { meta, coords ->
            [meta, coords.X_MIN, coords.Y_MIN, coords.X_MAX, coords.Y_MAX]
        }
    def tiles_and_images = images_tiles.combine(images, by: 0)
    def wkts = null
    if (method == "CELLPOSE") {
        // cellpose/predict is a typed process: it takes and emits one record per tile.
        // params.cellpose_model (optional): a trained Cellpose model file used instead of cpsam.
        // Its version goes to the 'versions' topic, not to ch_versions.
        def custom_model = params.cellpose_model ? file(params.cellpose_model, checkIfExists: true) : null
        def cellpose_tiles = tiles_and_images
            .combine(channel.from(params.cell_diameters))
            .map { meta, x_min, y_min, x_max, y_max, image, cell_diameter ->
                record(
                    meta: meta,
                    x_min: x_min as Integer,
                    y_min: y_min as Integer,
                    x_max: x_max as Integer,
                    y_max: y_max as Integer,
                    image: image,
                    cell_diameter: cell_diameter as Integer,
                    custom_model: custom_model,
                )
            }
        CELLPOSE(cellpose_tiles)
        wkts = CELLPOSE.out.map { tile -> [tile.meta, tile.wkt] }.groupTuple(by: 0)
    }
    else if (method == "STARDIST") {
        STARDIST(tiles_and_images)
        wkts = STARDIST.out.wkts.groupTuple(by: 0)
        ch_versions = ch_versions.mix(STARDIST.out.versions.first())
    }
    else if (method == "INSTANSEG") {
        INSTANSEG(tiles_and_images)
        wkts = INSTANSEG.out.wkts.groupTuple(by: 0)
        ch_versions = ch_versions.mix(INSTANSEG.out.versions.first())
    }
    else {
        error("Invalid segmentation method: ${method}. Expected one of: CELLPOSE, STARDIST, INSTANSEG")
    }
    MERGEOUTLINES(wkts)
    ch_versions = ch_versions.mix(MERGEOUTLINES.out.versions.first())
    def ch_geojson = MERGEOUTLINES.out.multipoly_geojsons

    emit:
    geojson  = ch_geojson  // channel: [ val(meta), [ geojson ] ]
    versions = ch_versions // channel: [ versions.yml ]
}
