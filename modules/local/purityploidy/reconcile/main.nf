process PURITYPLOIDY_RECONCILE {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/33/33fa8d34bfa203dd5810f3c59c636df3ed30fe6911672d4e88d75eb22aa34fd1/data'
        : 'community.wave.seqera.io/library/numpy_pandas:bc4688c1a5f4584e'}"

    input:
    tuple val(meta), path(ascat_purityploidy), path(ascat_metrics), path(savana_fitted), path(savana_ranked), path(savana_nofit), path(wakhan_ranks)

    output:
    tuple val(meta), path("${prefix}.reconciled_purityploidy.tsv"), emit: tsv
    tuple val("${task.process}"), val('pandas'), eval("python -c 'import pandas; print(pandas.__version__)'"), topic: versions, emit: versions_pandas
    tuple val("${task.process}"), val('numpy'), eval("python -c 'import numpy; print(numpy.__version__)'"), topic: versions, emit: versions_numpy

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def ascat_metrics_arg = ascat_metrics ? "--ascat-metrics ${ascat_metrics}" : ''
    def savana_fitted_arg = savana_fitted ? "--savana-fitted ${savana_fitted}" : ''
    def savana_ranked_arg = savana_ranked ? "--savana-ranked ${savana_ranked}" : ''
    def savana_nofit_arg = savana_nofit ? "--savana-no-fit ${savana_nofit}" : ''
    def wakhan_ranks_arg = wakhan_ranks ? "--wakhan-ranks ${wakhan_ranks}" : ''
    """
    purity_ploidy_reconcile.py \\
        --sample-id ${meta.id} \\
        --ascat-purityploidy ${ascat_purityploidy} \\
        ${ascat_metrics_arg} \\
        ${savana_fitted_arg} \\
        ${savana_ranked_arg} \\
        ${savana_nofit_arg} \\
        ${wakhan_ranks_arg} \\
        --output ${prefix}.reconciled_purityploidy.tsv \\
        ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf 'sample_id\\tascat_purity\\tascat_ploidy\\tascat_goodness_of_fit\\tsavana_purity\\tsavana_ploidy\\twakhan_purity\\twakhan_ploidy\\tn_estimates\\tpurity_min\\tpurity_max\\tpurity_spread\\tploidy_min\\tploidy_max\\tploidy_spread\\tpurity_flag\\tploidy_flag\\tsavana_no_fit\\tnotes\\n' > ${prefix}.reconciled_purityploidy.tsv
    """
}
