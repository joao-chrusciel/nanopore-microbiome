process MERGE_DEDUP {
    publishDir "${params.results_root}/${params.run_id}/preprocessing/bam_raw/", mode: params.publish_mode, overwrite: true, pattern: "*.raw.bam", enabled: params.publish_raw_bam.toString().toBoolean()
    publishDir "${params.results_root}/${params.run_id}/preprocessing/metrics/", mode: params.publish_mode, overwrite: true, pattern: "*.metrics_*.tsv"
    label 'cpu_mid'
    label 'preprocessing'
    tag "${sample_id}"

    input:
        tuple val(sample_id), val(barcodes), path(bams, stageAs: "chunks/*")
        val  run_id

    output:
        tuple val(sample_id), path("${sample_id}.raw.bam"), emit: bam
        path "${sample_id}_read_ids.txt",                   emit: read_ids
        path "${sample_id}.metrics_1_dedup.tsv",            emit: metrics

    script:
        """
        set -euo pipefail
        export LC_ALL=C

        ls chunks/*.bam > inputs.list

        samtools view -H "\$(head -n 1 inputs.list)" | { grep -v '^@RG' || true; } > header.sam
        while IFS= read -r f; do
            samtools view -H "\$f" | { grep '^@RG' || true; }
        done < inputs.list | sort -u >> header.sam

        samtools cat -h header.sam -b inputs.list -o merged.bam

        samtools view merged.bam | cut -f 1 | sort -S 2G -T . > all_ids.txt
        uniq -d all_ids.txt > dup_ids.txt
        uniq all_ids.txt > "${sample_id}_read_ids.txt"

        total=\$(wc -l < all_ids.txt)
        unique=\$(wc -l < "${sample_id}_read_ids.txt")

        if [ -s dup_ids.txt ]; then
            samtools view -h merged.bam \\
                | awk 'BEGIN { while ((getline id < "dup_ids.txt") > 0) dup[id] = 1 }
                       /^@/ { print; next }
                       (\$1 in dup) { if (seen[\$1]++) next }
                       { print }' \\
                | samtools view -b -@ ${task.cpus} -o "${sample_id}.raw.bam"
        else
            mv merged.bam "${sample_id}.raw.bam"
        fi

        kept=\$(samtools view -c "${sample_id}.raw.bam")
        if [ "\$kept" -ne "\$unique" ]; then
            echo "[MERGE_DEDUP] ERROR: ${sample_id} kept \$kept records but has \$unique unique read IDs" >&2
            exit 1
        fi

        {
            printf "%s\\trun_id\\t%s\\n" "${sample_id}" "${run_id}"
            printf "%s\\tbarcodes\\t%s\\n" "${sample_id}" "${barcodes}"
            printf "%s\\tbasecalling_chunks\\t%s\\n" "${sample_id}" "\$(wc -l < inputs.list)"
            printf "%s\\treads_merged\\t%s\\n" "${sample_id}" "\$total"
            printf "%s\\tduplicates_removed\\t%s\\n" "${sample_id}" "\$((total - unique))"
        } > "${sample_id}.metrics_1_dedup.tsv"

        rm -f merged.bam all_ids.txt
        """

    stub:
        """
        touch "${sample_id}.raw.bam" "${sample_id}_read_ids.txt"
        printf "${sample_id}\\trun_id\\t${run_id}\\n${sample_id}\\tbarcodes\\t${barcodes}\\n${sample_id}\\treads_merged\\t0\\n${sample_id}\\tduplicates_removed\\t0\\n" > "${sample_id}.metrics_1_dedup.tsv"
        """
}

process CROSS_SAMPLE_DUPLICATES {
    publishDir "${params.results_root}/${params.run_id}/preprocessing/reports/", mode: params.publish_mode, overwrite: true
    label 'cpu_low'
    label 'preprocessing'

    input:
        path read_ids

    output:
        path "cross_sample_duplicates.tsv", emit: report

    script:
        """
        set -euo pipefail
        export LC_ALL=C

        sort -m -S 1G -T . ${read_ids} | uniq -d > shared_ids.txt

        printf "read_id\\tsamples\\n" > cross_sample_duplicates.tsv
        if [ -s shared_ids.txt ]; then
            grep -F -x -f shared_ids.txt -H ${read_ids} \\
                | awk -F':' -v OFS='\\t' '{
                    sample = \$1
                    sub(/_read_ids[.]txt\$/, "", sample)
                    if (\$2 in ids) ids[\$2] = ids[\$2] "," sample
                    else ids[\$2] = sample
                }
                END { for (id in ids) print id, ids[id] }' \\
                | sort >> cross_sample_duplicates.tsv
        fi
        """
}

