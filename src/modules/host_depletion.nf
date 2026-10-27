process HOST_DEPLETION {
    publishDir "${params.results_root}/${params.run_id}/preprocessing/host_depletion/", mode: params.publish_mode, overwrite: true, pattern: "*.json"
    publishDir "${params.results_root}/${params.run_id}/preprocessing/metrics/", mode: params.publish_mode, overwrite: true, pattern: "*.metrics_*.tsv"
    label 'cpu_high'
    label 'preprocessing'
    tag "${sample_id}"

    input:
        tuple val(sample_id), path(bam)
        path host_index
        path deacon_index

    output:
        tuple val(sample_id), path("${sample_id}.keep_ids.txt"), emit: keep_ids
        path "${sample_id}.hostile.json",                        emit: json
        path "${sample_id}.deacon.json",                         emit: deacon, optional: true
        path "${sample_id}.metrics_3_host.tsv",                  emit: metrics

    script:
        def use_deacon = deacon_index ? "true" : "false"
        """
        set -euo pipefail
        export LC_ALL=C
        export HOSTILE_CACHE_DIR="\$PWD/hostile_cache"

        reads_in=\$(samtools view -c -F 0x900 "${bam}")
        samtools fastq -@ ${task.cpus} -n -0 "${sample_id}.fastq.gz" "${bam}"

        hostile clean \\
            --fastq1 "${sample_id}.fastq.gz" \\
            --aligner minimap2 \\
            --index "${host_index}" \\
            --threads ${task.cpus} \\
            --airplane \\
            --output hostile_out \\
            > "${sample_id}.hostile.json"

        hostile_in=\$(grep -oE '"reads_in": *[0-9]+' "${sample_id}.hostile.json" | grep -oE '[0-9]+\$')
        hostile_out=\$(grep -oE '"reads_out": *[0-9]+' "${sample_id}.hostile.json" | grep -oE '[0-9]+\$')
        if [ "\$hostile_in" -ne "\$reads_in" ]; then
            echo "[HOST_DEPLETION] ERROR: ${sample_id} has \$reads_in reads but Hostile read \$hostile_in" >&2
            exit 1
        fi

        clean_fastq=\$(find hostile_out -name '*.fastq.gz' | head -n 1)
        deacon_removed=0
        if [ "${use_deacon}" = "true" ]; then
            deacon filter -d "${deacon_index}" "\$clean_fastq" \\
                -o deacon_clean.fastq.gz \\
                -s "${sample_id}.deacon.json" \\
                --threads ${task.cpus}
            clean_fastq=deacon_clean.fastq.gz
        fi

        seqkit seq --name --only-id "\$clean_fastq" | sort -u > "${sample_id}.keep_ids.txt"
        kept=\$(wc -l < "${sample_id}.keep_ids.txt")
        if [ "${use_deacon}" = "true" ]; then
            deacon_removed=\$((hostile_out - kept))
        fi

        matched=\$(samtools view -c -N "${sample_id}.keep_ids.txt" "${bam}")
        if [ "\$matched" -ne "\$kept" ]; then
            echo "[HOST_DEPLETION] ERROR: ${sample_id} kept \$kept read IDs but \$matched records match them" >&2
            exit 1
        fi

        awk -v OFS='\\t' -v s="${sample_id}" -v n="\$reads_in" -v h="\$((reads_in - hostile_out))" -v d="\$deacon_removed" -v k="\$kept" 'BEGIN {
            print s, "host_index", "${host_index.name}"
            print s, "host_reads_removed_hostile", h
            print s, "host_reads_removed_deacon", d
            print s, "host_pct", (n > 0) ? sprintf("%.4f", 100 * (n - k) / n) : "NA"
            print s, "host_free_reads", k
        }' > "${sample_id}.metrics_3_host.tsv"

        rm -rf "${sample_id}.fastq.gz" hostile_out deacon_clean.fastq.gz hostile_cache
        """

    stub:
        """
        touch "${sample_id}.keep_ids.txt"
        echo '[{"reads_in": 0, "reads_out": 0, "reads_removed": 0, "reads_removed_proportion": 0.0}]' > "${sample_id}.hostile.json"
        printf "${sample_id}\\thost_reads_removed_hostile\\t0\\n${sample_id}\\thost_pct\\t0\\n" > "${sample_id}.metrics_3_host.tsv"
        """
}
