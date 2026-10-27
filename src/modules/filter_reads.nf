process FILTER_READS {
    publishDir "${params.results_root}/${params.run_id}/preprocessing/bam_clean/", mode: params.publish_mode, overwrite: true, pattern: "*.clean.bam"
    publishDir "${params.results_root}/${params.run_id}/preprocessing/fastq_clean/", mode: params.publish_mode, overwrite: true, pattern: "*.fastq.gz"
    label 'cpu_mid'
    label 'preprocessing'
    tag "${sample_id}"

    input:
        tuple val(sample_id), path(bam), path(keep_ids)
        val  min_read_length
        val  min_read_qscore

    output:
        tuple val(sample_id), path("${sample_id}.clean.bam"), env('n_clean'), emit: bam
        tuple val(sample_id), path("${sample_id}.fastq.gz"),                  emit: fastq, optional: true

    script:
        """
        set -euo pipefail

        samtools view -@ ${task.cpus} -b \\
            -N "${keep_ids}" \\
            -e 'length(seq) >= ${min_read_length} && [qs] >= ${min_read_qscore}' \\
            -o "${sample_id}.clean.bam" "${bam}"

        n_clean=\$(samtools view -c "${sample_id}.clean.bam")
        if [ "\$n_clean" -gt 0 ]; then
            samtools fastq -@ ${task.cpus} -0 "${sample_id}.fastq.gz" "${sample_id}.clean.bam"
        else
            echo "[FILTER_READS] WARN: no host-free read of ${sample_id} passed length >= ${min_read_length} and qs >= ${min_read_qscore}; no FASTQ written, the sample is skipped in profiling" >&2
        fi
        """

    stub:
        """
        touch "${sample_id}.clean.bam"
        echo "" | gzip -c > "${sample_id}.fastq.gz"
        n_clean=1
        """
}
