process POSTCODE_DECODE {
    tag "${meta.id}"
    label 'process_gpu'

    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'quay.io/cellgeni/postcode:0.2.1'
        : 'quay.io/cellgeni/postcode:0.2.1'}"

    input:
    tuple val(meta), file(profile), file(starfish_codebook), file(spot_loc)

    output:
    tuple val(meta), path("${out_name}"), file(starfish_codebook), emit: model_params_and_losses
    tuple val(meta), path("${prefix}_decode_out_parameters.pickle"), optional: true
    path "versions.yml", emit: versions

    script:
    prefix = meta.id ?: "none"
    out_name = "${prefix}_model_params_and_losses.pt"
    def args = task.ext.args ?: ""
    // decode.py defaults to `--device auto` (GPU if visible). When a GPU is requested
    // via the `accelerator` directive (e.g. nf-core's `process_gpu` label), require it,
    // so a missing GPU fails instead of silently training on CPU.
    // `--device` in ext.args takes precedence.
    def device = task.accelerator && !args.contains('--device') ? '--device cuda' : ''
    """
    decode.py run \
        --spot_profile_p ${profile} \
        --spot_locations_p ${spot_loc} \
        --starfish_codebook_p ${starfish_codebook} \
        --output_path ${out_name} \
        ${device} \
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bioinfotongli: \$(decode.py version)
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    out_name = "${prefix}_model_params_and_losses.pt"
    """
    touch ${out_name}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bioinfotongli: \$(decode.py version)
    END_VERSIONS
    """
}
