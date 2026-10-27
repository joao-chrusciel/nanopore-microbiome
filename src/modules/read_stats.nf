process READ_STATS {
    publishDir "${params.results_root}/${params.run_id}/preprocessing/read_stats/", mode: params.publish_mode, overwrite: true, pattern: "*.seqkit.tsv"
    publishDir "${params.results_root}/${params.run_id}/preprocessing/metrics/", mode: params.publish_mode, overwrite: true, pattern: "*.metrics_*.tsv"
    label 'cpu_low'
    label 'preprocessing'
    tag "${sample_id}:${stage}"

    input:
        tuple val(sample_id), path(bam)
        val  stage

    output:
        path "${sample_id}.*.seqkit.tsv",     emit: seqkit
        path "${sample_id}.metrics_*.tsv",    emit: metrics

    script:
        def label = stage.replaceFirst(/^[0-9]+_/, '')
        """
        set -euo pipefail

        samtools fastq -@ ${task.cpus} "${bam}" \\
            | seqkit stats --all --tabular --threads ${task.cpus} --stdin-label "${sample_id}.${label}" \\
            > "${sample_id}.${label}.seqkit.tsv"

        awk -F'\\t' -v OFS='\\t' -v sample="${sample_id}" -v stage="${label}" '
            NR == 1 { for (i = 1; i <= NF; i++) col[\$i] = i; next }
            NR == 2 {
                print sample, stage "_reads", \$col["num_seqs"]
                print sample, stage "_bases", \$col["sum_len"]
                print sample, stage "_mean_length", ("avg_len" in col) ? \$col["avg_len"] : "NA"
                print sample, stage "_n50", ("N50" in col) ? \$col["N50"] : "NA"
                print sample, stage "_mean_qscore", ("AvgQual" in col) ? \$col["AvgQual"] : "NA"
            }
        ' "${sample_id}.${label}.seqkit.tsv" > "${sample_id}.metrics_${stage}.tsv"
        """

    stub:
        def label = stage.replaceFirst(/^[0-9]+_/, '')
        """
        printf "file\\tformat\\ttype\\tnum_seqs\\tsum_len\\n${sample_id}.${label}\\tFASTQ\\tDNA\\t1\\t1000\\n" > "${sample_id}.${label}.seqkit.tsv"
        printf "${sample_id}\\t${label}_reads\\t1\\n${sample_id}\\t${label}_bases\\t1000\\n" > "${sample_id}.metrics_${stage}.tsv"
        """
}
