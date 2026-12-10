#!/usr/bin/env nextflow
//
// adopted from https://github.com/cellgeni/spatialxe/blob/dev/subworkflows/local/proseg_preset_proseg2baysor/main.nf
// Runs proseg for the xenium format and proseg2baysor to generate cell ploygons
//

include { PROSEG_PROSEG             } from '../../../modules/sanger-cellgeni/proseg/proseg/main'
include { PROSEG_PROSEGTOBAYSOR     } from '../../../modules/sanger-cellgeni/proseg/prosegtobaysor/main'
include { GEOJSON_FEATURECOLLECTION } from '../../../modules/sanger-cellgeni/geojson/featurecollection/main'

workflow PROSEG_PRESET_PROSEG2BAYSOR {
    take:
    _ch_bundle_path // channel: [ val(meta), ["path-to-xenium-bundle"] ]
    ch_samples // channel: record(meta, transcripts, segmentation?, segmentation_scale?, segmentation_cellprobs?)

    main:

    ch_versions = channel.empty()
    ch_coordinate_space = channel.value("microns")

    // One record per sample: its transcripts (Xenium transcripts.parquet) and, optionally, the prior
    // segmentation that goes with them: a label mask (uint32 .npy/.npy.gz, 0 = background, 1..N =
    // cells, e.g. from Cellpose), its pixel size in microns (default 0.2125, the Xenium morphology
    // image) and Cellpose cell probabilities. Samples without a segmentation use Xenium's own cells.
    // The record goes to PROSEG_PROSEG as it is, with the Xenium preset and this subworkflow's output formats.
    def ch_proseg_input = ch_samples.map { sample ->
        sample + record(
            preset: 'xenium',
            transcript_metadata_fmt: 'parquet',
            cell_metadata_fmt: 'csv',
            expected_counts_fmt: 'mtx.gz',
        )
    }

    // run proseg with the xenium format. PROSEG_PROSEG is a typed process: it takes and emits one record per
    // sample, and reports its version to the 'versions' topic rather than to ch_versions.
    PROSEG_PROSEG(ch_proseg_input)
    ch_proseg_sd_zarr = PROSEG_PROSEG.out.map { proseg -> [proseg.meta, proseg.zarr] }

    // run proseg-to-baysor on the data generated with the proseg run
    PROSEG_PROSEGTOBAYSOR(ch_proseg_sd_zarr)
    ch_versions = ch_versions.mix(PROSEG_PROSEGTOBAYSOR.out.versions)

    GEOJSON_FEATURECOLLECTION(PROSEG_PROSEGTOBAYSOR.out.cell_polygons)
    ch_versions = ch_versions.mix(GEOJSON_FEATURECOLLECTION.out.versions)
    ch_xr_polygons = GEOJSON_FEATURECOLLECTION.out.geojson
    ch_xr_metadata = PROSEG_PROSEGTOBAYSOR.out.transcript_metadata

    emit:
    proseg_sd_zarr   = ch_proseg_sd_zarr // channel: [ val(meta), path("<meta.id>-output.zarr") ]
    xr_polygons      = ch_xr_polygons // channel: [ val(meta), [ "xr-cell-polygons.geojson" ] ]
    xr_metadata      = ch_xr_metadata // channel: [ [ "xr-transcript-metadata.csv" ] ]
    coordinate_space = ch_coordinate_space // channel: [ "microns" ]
    versions         = ch_versions // channel: [ versions.yml ]
}
