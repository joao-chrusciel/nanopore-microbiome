process MULTIQC {
    publishDir "${params.results_root}/${params.run_id}/profiling/multiqc/", mode: params.publish_mode, overwrite: true
    label 'cpu_low'
    label 'multiqc'

    input:
        path reports, stageAs: "inputs/*"
        path multiqc_config

    output:
        path "multiqc_report.html", emit: report
        path "multiqc_report_data", emit: data

    script:
        """
        set -euo pipefail

        multiqc --config "${multiqc_config}" --filename multiqc_report.html --force inputs/
        """

    stub:
        """
        touch multiqc_report.html
        mkdir multiqc_report_data
        """
}
