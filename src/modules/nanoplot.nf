process NANOPLOT {
    publishDir "${params.results_root}/${params.run_id}/preprocessing/nanoplot/", mode: params.publish_mode, overwrite: true
    label 'cpu_mid'
    label 'preprocessing'
    tag "${sample_id}"

    input:
        tuple val(sample_id), path(bam)

    output:
        path "${sample_id}_NanoStats.txt",        emit: stats
        path "${sample_id}_NanoPlot-report.html", emit: report

    script:
        """
        set -euo pipefail

        NanoPlot \\
            --ubam "${bam}" \\
            --threads ${task.cpus} \\
            --outdir . \\
            --prefix "${sample_id}_" \\
            --no_static \\
            --tsv_stats
        """

    stub:
        """
        touch "${sample_id}_NanoStats.txt" "${sample_id}_NanoPlot-report.html"
        """
}
