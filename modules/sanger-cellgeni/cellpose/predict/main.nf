nextflow.enable.types = true

// One Cellpose job: an XY tile of an image, segmented at one cell diameter.
// custom_model is optional: a trained Cellpose (v4) model file, e.g. from cellpose/train, used in
// place of the built-in cpsam model. Leave it out (or null) to use cpsam.
// resolution_level is optional (default 0, full resolution): the pyramid level to read. The tile
// coordinates, and the output WKT, are in that level's pixels.
record CellposeTile {
    meta: Map
    x_min: Integer
    y_min: Integer
    x_max: Integer
    y_max: Integer
    image: Path
    cell_diameter: Integer
    custom_model: Path?
    resolution_level: Integer?
}

process CELLPOSE_PREDICT {
    tag "${tile.meta.id}"

    label 'process_gpu'
    label 'process_medium'

    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'quay.io/cellgeni/tiled_cellpose:v4.1.1-cu12.9.1'
        : 'quay.io/cellgeni/tiled_cellpose:v4.1.1-cu12.9.1'}"

    input:
    tile: CellposeTile

    output:
    // wkt: the tile's cell outlines in whole-image coordinates at resolution_level (empty when no
    // cell is found). outlines: Cellpose's own outlines (tile coordinates), null when there are none.
    // plots: Cellpose's mask/outline PNGs, empty when there are no cells.
    record(
        meta: tile.meta,
        x_min: tile.x_min,
        y_min: tile.y_min,
        x_max: tile.x_max,
        y_max: tile.y_max,
        resolution_level: tile.resolution_level ?: 0,
        cell_diameter: tile.cell_diameter,
        wkt: file("${prefix}/${prefix}_cp_outlines.wkt"),
        outlines: file("${prefix}/${prefix}_cp_outlines.txt", optional: true),
        plots: files("${prefix}/${prefix}*png", optional: true),
    )

    topic:
    tuple(task.process, 'cellpose', eval('python -c "from importlib.metadata import version; print(version(\'cellpose\'))"')) >> 'versions'

    script:
    if (workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1) {
        error("CELLPOSE_PREDICT module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${tile.meta.id}-${tile.x_min}_${tile.y_min}_${tile.x_max}_${tile.y_max}-diam_${tile.cell_diameter}"
    def model = tile.custom_model ? "--cellpose_model ${tile.custom_model}" : ''
    // Other Cellpose options go in ext.args, e.g. --channels "[0,1]", --zs "[2]" (one Z plane; 3D is
    // not supported), or any CellposeModel.eval() argument such as --flow_threshold 0.6.
    """
    export PYTHONNOUSERSITE=1
    # Keep the image's bundled cpsam weights; make HOME writable when running as a non-root user.
    export CELLPOSE_LOCAL_MODELS_PATH=\${CELLPOSE_LOCAL_MODELS_PATH:-\$HOME/.cellpose/models}
    export HOME=\$PWD
    export MPLCONFIGDIR=\$PWD/.cache/matplotlib

    cellpose_predict.py run \\
        --image ${tile.image} \\
        --x_min ${tile.x_min} \\
        --y_min ${tile.y_min} \\
        --x_max ${tile.x_max} \\
        --y_max ${tile.y_max} \\
        --cell_diameter ${tile.cell_diameter} \\
        --resolution_level ${tile.resolution_level ?: 0} \\
        --out_dir "${prefix}" \\
        ${model} \\
        ${args}
    """

    stub:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${tile.meta.id}-${tile.x_min}_${tile.y_min}_${tile.x_max}_${tile.y_max}-diam_${tile.cell_diameter}"
    """
    echo ${args}

    mkdir "${prefix}"
    touch "${prefix}/${prefix}_cp_outlines.wkt"
    """
}
