nextflow.enable.types = true

// One proseg run: the transcripts of one sample, optionally guided by an existing cell segmentation.
//   preset: proseg platform preset (xenium, cosmx, cosmx-micron, merscope, visiumhd, ...); null means
//     the input columns are given in ext.args instead (--x-column, --gene-column, ...).
//   segmentation: optional prior segmentation, a 2D label mask (0 = background, 1..N = cells, rows = y,
//     columns = x) as uint32 .npy or .npy.gz, e.g. from Cellpose. Proseg starts from these cells
//     instead of the platform's own (e.g. Xenium's cell_id) and refines them with the transcripts.
//   segmentation_cellprobs: optional Cellpose cell probabilities (float32 logits, same shape as the
//     mask), which tell proseg how much to trust the mask at each pixel.
//   segmentation_scale: microns per mask pixel. Needed with a segmentation, except with the xenium
//     preset, where proseg assumes 0.2125 (the Xenium morphology image). Give an affine transform
//     instead with ext.args '--cellpose-x-transform a b c --cellpose-y-transform a b c'.
//   *_fmt: output formats, csv, csv.gz or parquet (default csv.gz); expected counts may also be mtx.gz.
record ProsegInput {
    meta: Map
    transcripts: Path
    preset: String?
    segmentation: Path?
    segmentation_cellprobs: Path?
    segmentation_scale: Float?
    transcript_metadata_fmt: String?
    cell_metadata_fmt: String?
    expected_counts_fmt: String?
}

process PROSEG_PROSEG {
    tag "${sample.meta.id}"

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'quay.io/cellgeni/proseg:3.2.0'
        : 'quay.io/cellgeni/proseg:3.2.0'}"

    input:
    sample: ProsegInput

    output:
    // One record per sample. The last seven fields hold extra outputs requested in ext.args, named
    // with the module's prefix (e.g. '--output-rates <meta.id>-output-rates.csv.gz'); they are empty
    // lists when not requested.
    record(
        meta: sample.meta,
        zarr: file("${prefix}output.zarr"),
        transcript_metadata: file("${prefix}transcript-metadata.${transcript_metadata_fmt}"),
        cell_metadata: file("${prefix}cell-metadata.${cell_metadata_fmt}"),
        expected_counts: file("${prefix}expected-counts.${expected_counts_fmt}"),
        cell_polygons: file("${prefix}cell-polygons.geojson.gz"),
        cell_polygons_layers: file("${prefix}cell-polygons-layers.geojson.gz"),
        union_cell_polygons: file("${prefix}cell-polygons-union.geojson.gz"),
        maxpost_counts: files("*maxpost-counts.{csv,csv.gz,parquet}", optional: true),
        output_rates: files("*output-rates.{csv,csv.gz,parquet}", optional: true),
        cell_hulls: files("*cell-hulls.{csv,csv.gz,parquet}", optional: true),
        gene_metadata: files("*gene-metadata.{csv,csv.gz,parquet}", optional: true),
        metagene_rates: files("*metagene-rates.{csv,csv.gz,parquet}", optional: true),
        metagene_loadings: files("*metagene-loadings.{csv,csv.gz,parquet}", optional: true),
        cell_voxels: files("*cell-voxels.{csv,csv.gz,parquet}", optional: true),
    )

    topic:
    tuple(task.process, 'proseg', eval('proseg --version | sed "s/proseg //"')) >> 'versions'

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${sample.meta.id}-"
    transcript_metadata_fmt = sample.transcript_metadata_fmt ?: 'csv.gz'
    cell_metadata_fmt = sample.cell_metadata_fmt ?: 'csv.gz'
    expected_counts_fmt = sample.expected_counts_fmt ?: 'csv.gz'
    def preset = sample.preset ? "--${sample.preset}" : ''
    def segmentation = ''
    if (sample.segmentation) {
        def has_transform = args.contains('--cellpose-x-transform')
        if (sample.segmentation_scale != null && has_transform) {
            error("PROSEG_PROSEG (${sample.meta.id}): give either segmentation_scale or --cellpose-x/y-transform in ext.args, not both")
        }
        if (sample.segmentation_scale == null && !has_transform && sample.preset != 'xenium') {
            error("PROSEG_PROSEG (${sample.meta.id}): a segmentation needs segmentation_scale (microns per mask pixel), or --cellpose-x/y-transform in ext.args")
        }
        segmentation = "--cellpose-masks ${sample.segmentation}"
        segmentation += sample.segmentation_cellprobs ? " --cellpose-cellprobs ${sample.segmentation_cellprobs}" : ''
        segmentation += sample.segmentation_scale != null ? " --cellpose-scale ${sample.segmentation_scale}" : ''
    }
    else if (sample.segmentation_cellprobs) {
        error("PROSEG_PROSEG (${sample.meta.id}): segmentation_cellprobs needs a segmentation")
    }
    """
    proseg \\
        ${preset} \\
        ${segmentation} \\
        ${args} \\
        --output-spatialdata ${prefix}output.zarr \\
        --output-transcript-metadata ${prefix}transcript-metadata.${transcript_metadata_fmt} \\
        --output-cell-polygons ${prefix}cell-polygons.geojson.gz \\
        --output-cell-metadata ${prefix}cell-metadata.${cell_metadata_fmt} \\
        --output-expected-counts ${prefix}expected-counts.${expected_counts_fmt} \\
        --output-cell-polygon-layers ${prefix}cell-polygons-layers.geojson.gz \\
        --output-union-cell-polygons ${prefix}cell-polygons-union.geojson.gz \\
        --nthreads ${task.cpus} \\
        ${sample.transcripts}
    """

    stub:
    prefix = task.ext.prefix ?: "${sample.meta.id}-"
    transcript_metadata_fmt = sample.transcript_metadata_fmt ?: 'csv.gz'
    cell_metadata_fmt = sample.cell_metadata_fmt ?: 'csv.gz'
    expected_counts_fmt = sample.expected_counts_fmt ?: 'csv.gz'
    """
    mkdir -p ${prefix}output.zarr
    echo | gzip > ${prefix}cell-metadata.${cell_metadata_fmt}
    echo | gzip > ${prefix}cell-polygons.geojson.gz
    echo | gzip > ${prefix}cell-polygons-layers.geojson.gz
    echo | gzip > ${prefix}expected-counts.${expected_counts_fmt}
    echo | gzip > ${prefix}transcript-metadata.${transcript_metadata_fmt}
    echo | gzip > ${prefix}cell-polygons-union.geojson.gz
    """
}
