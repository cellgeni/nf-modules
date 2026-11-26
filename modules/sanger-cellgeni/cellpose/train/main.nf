process CELLPOSE_TRAIN {
    tag "${meta.id}"
    label 'process_gpu'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'quay.io/cellgeni/tiled_cellpose:v4.1.1-cu12.9.1'
        : 'quay.io/cellgeni/tiled_cellpose:v4.1.1-cu12.9.1'}"

    input:
    // train_data/test_data: annotated images, i.e. <name>.tif next to its label image <name>_masks.tif
    // (or GUI annotations <name>_seg.npy with `--mask_filter _seg.npy`), given as files and/or as
    // directories holding such pairs. test_data may be [] (no test loss is computed).
    // pretrained_model: cellpose model to fine-tune; [] fine-tunes the built-in cpsam model.
    tuple val(meta), path(train_data, stageAs: 'cellpose_train_input/*'), path(test_data, stageAs: 'cellpose_test_input/*'), path(pretrained_model, stageAs: 'cellpose_pretrained/*')

    output:
    tuple val(meta), path("${prefix}"), emit: model
    tuple val(meta), path("${prefix}_epoch_*"), emit: checkpoints, optional: true
    tuple val(meta), path("${prefix}.log"), emit: log
    tuple val("${task.process}"), val('cellpose'), eval('python -c "from importlib.metadata import version; print(version(\'cellpose\'))"'), emit: versions_cellpose, topic: versions

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def test_dir = test_data ? "--test_dir \$PWD/cellpose_test" : ''
    def model = pretrained_model ? "--pretrained_model ${pretrained_model}" : ''
    // Training options go in ext.args, e.g. --n_epochs 100 --learning_rate 1e-5 --weight_decay 0.1
    // --train_batch_size 1 --bsize 256 --min_train_masks 5 --mask_filter _masks --img_filter _img
    // --norm_percentile 1 99 --save_every 10 --save_each (per-epoch checkpoints). --dir, --test_dir,
    // --pretrained_model and --model_name_out are set by the module.
    // See https://cellpose.readthedocs.io/en/latest/train.html
    """
    # --verbose logs to ~/.cellpose/run.log; keep the model cache (cpsam) where it was.
    export CELLPOSE_LOCAL_MODELS_PATH=\${CELLPOSE_LOCAL_MODELS_PATH:-\$HOME/.cellpose/models}
    export HOME=\$PWD
    export MPLCONFIGDIR=\$PWD/.cache/matplotlib
    export OMP_NUM_THREADS=${task.cpus}

    # Cellpose writes <image>_flows.tif next to each image (and the model under --dir/models). Mirror
    # the inputs as real local folders of symlinks so nothing is written into a staged input directory.
    mkdir -p cellpose_train cellpose_test
    for f in cellpose_train_input/* cellpose_test_input/*; do
        [ -e "\$f" ] || continue
        dest=\$(dirname "\$f"); dest=\${dest%_input}
        cp -rs "\$(readlink -f "\$f")" "\$dest/"
    done

    # --look_one_level_down picks up pairs inside staged directories as well as staged files.
    python -m cellpose \\
        --train \\
        --verbose \\
        --use_gpu \\
        --look_one_level_down \\
        --dir \$PWD/cellpose_train \\
        ${test_dir} \\
        ${model} \\
        --model_name_out ${prefix} \\
        ${args}

    mv cellpose_train/models/${prefix}* .
    cp .cellpose/run.log ${prefix}.log
    """

    stub:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo ${args}

    touch ${prefix}
    touch ${prefix}.log
    """
}
