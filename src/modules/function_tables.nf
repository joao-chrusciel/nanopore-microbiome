process FUNCTION_TABLES {
    publishDir path: { out_dir }, mode: params.publish_mode, overwrite: true
    label 'cpu_mid'
    label 'function'

    input:
        path genes
        path clusters
        path ko_hits,       stageAs: "ko_hits/*"
        path ko_list
        path coverage,      stageAs: "coverage/*"
        path mapping,       stageAs: "mapping/*"
        path contig_to_mag, stageAs: "mags/*"
        path target_hits,   stageAs: "targets/*"
        path target_kos,    stageAs: "target_kos/*"
        val  out_dir

    output:
        path "genes/genes.tsv.gz",            emit: genes
        path "tables/ko_*.tsv",               emit: ko
        path "tables/mag_ko_gene_counts.tsv", emit: mag_ko,  optional: true
        path "tables/target_*.tsv",           emit: targets, optional: true
        path "reports/function_summary.tsv",  emit: summary

    script:
        """
        set -euo pipefail

        function_tables.py \\
            --genes "${genes}" \\
            --clusters "${clusters}" \\
            --ko-hits ko_hits/*.ko_hits.tsv \\
            --ko-list "${ko_list}" \\
            --coverage coverage/*.gene_coverage.tsv \\
            --mapping mapping/*.mapping.tsv \\
            ${contig_to_mag ? "--contig-to-mag ${contig_to_mag}" : ''} \\
            ${target_hits ? "--target-hits ${target_hits}" : ''} \\
            ${target_kos ? "--target-kos ${target_kos}" : ''}
        """
}
