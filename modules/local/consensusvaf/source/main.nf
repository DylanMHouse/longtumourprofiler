process CONSENSUSVAF_SOURCE {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/49/49bb136ff89cba46f14a9e37ee6429c9b8a329b0a8677adae268134c03fd42e8/data'
        : 'community.wave.seqera.io/library/numpy_pandas_scipy_cyvcf2_matplotlib-base:8a25bda5c31dc7c0'}"

    input:
    tuple val(meta), path(vcf)

    output:
    tuple val(meta), path("${prefix}.vaf_by_source.sites.tsv"), emit: sites
    tuple val(meta), path("${prefix}.vaf_by_source.summary.tsv"), emit: summary
    tuple val(meta), path("${prefix}.vaf_by_source.depth_matched.tsv"), emit: depth_matched
    tuple val(meta), path("${prefix}.vaf_by_source.png"), emit: png, optional: true
    tuple val("${task.process}"), val('cyvcf2'), eval("python -c 'import cyvcf2; print(cyvcf2.__version__)'"), topic: versions, emit: versions_cyvcf2
    tuple val("${task.process}"), val('pandas'), eval("python -c 'import pandas; print(pandas.__version__)'"), topic: versions, emit: versions_pandas
    tuple val("${task.process}"), val('scipy'), eval("python -c 'import scipy; print(scipy.__version__)'"), topic: versions, emit: versions_scipy

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    consensus_vaf_by_source.py \\
        --vcf ${vcf} \\
        --sample-id ${meta.id} \\
        --output-prefix ${prefix} \\
        ${args}
    """

    stub:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo ${args}

    touch ${prefix}.vaf_by_source.sites.tsv ${prefix}.vaf_by_source.summary.tsv ${prefix}.vaf_by_source.depth_matched.tsv ${prefix}.vaf_by_source.png
    """
}
