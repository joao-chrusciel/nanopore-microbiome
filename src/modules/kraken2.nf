process KRAKEN2 {
    publishDir "${params.results_root}/${params.run_id}/profiling/kraken2/", mode: params.publish_mode, overwrite: true, pattern: "*.{kreport,kraken2.tsv.gz}"
    publishDir "${params.results_root}/${params.run_id}/profiling/metrics/", mode: params.publish_mode, overwrite: true, pattern: "*.metrics_*.tsv"
    label 'kraken2'
    label 'profiling'
    tag "${sample_id}"

    input:
        tuple val(sample_id), path(fastq)
        path kraken2_db
        val  confidence
        val  min_hit_groups
        val  memory_mapping

    output:
        path "${sample_id}.kreport",               emit: kreport
        path "${sample_id}.kraken2.tsv.gz",        emit: reads
        path "${sample_id}.metrics_5_kraken2.tsv", emit: metrics

    script:
        """
        set -euo pipefail

        gzip -dc "${fastq}" > reads.fastq

        kraken2 \\
            --db "${kraken2_db}" \\
            --threads ${task.cpus} \\
            --confidence ${confidence} \\
            --minimum-hit-groups ${min_hit_groups} \\
            ${memory_mapping ? '--memory-mapping' : ''} \\
            --report "${sample_id}.kreport" \\
            --output - \\
            reads.fastq \\
            | cut -f 1-4 \\
            | gzip -c > "${sample_id}.kraken2.tsv.gz"

        rm -f reads.fastq

        awk -F'\\t' -v OFS='\\t' -v s="${sample_id}" '
            { gsub(/^ +| +\$/, "", \$4) }
            \$5 == 0 { unclassified = \$2 }
            \$5 == 1 { classified = \$2 }
            \$4 == "S" { species += \$2 }
            \$4 == "F" { family += \$2 }
            END {
                total = unclassified + classified
                print s, "kraken2_reads", total
                print s, "kraken2_classified", classified + 0
                print s, "kraken2_unclassified", unclassified + 0
                print s, "kraken2_classified_pct", (total > 0) ? sprintf("%.2f", 100 * classified / total) : "NA"
                print s, "kraken2_reads_at_species", species + 0
                print s, "kraken2_reads_at_family", family + 0
            }
        ' "${sample_id}.kreport" > "${sample_id}.metrics_5_kraken2.tsv"
        """

    stub:
        """
        printf "100.00\\t10\\t10\\tU\\t0\\tunclassified\\n" > "${sample_id}.kreport"
        echo "" | gzip -c > "${sample_id}.kraken2.tsv.gz"
        printf "${sample_id}\\tkraken2_reads\\t0\\n" > "${sample_id}.metrics_5_kraken2.tsv"
        """
}
