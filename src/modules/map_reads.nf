process MAP_READS {
    label 'cpu_mid'
    label 'assembly'
    tag "${sample_id} on ${reference_id}"

    input:
        tuple val(sample_id), path(fastq)
        tuple val(reference_id), path(reference)
        val  preset

    output:
        tuple val(sample_id), path("${sample_id}.bam"), emit: bam
        path "${sample_id}.${reference_id}.mapping.tsv", emit: metrics

    script:
        """
        set -euo pipefail

        minimap2 -a -x ${preset} --secondary=no -t ${task.cpus} "${reference}" "${fastq}" \\
            | samtools sort -@ 2 -m 1G -T sort_tmp -o "${sample_id}.bam" -

        reads=\$(samtools view -c -F 0x900 "${sample_id}.bam")
        mapped=\$(samtools view -c -F 0x904 "${sample_id}.bam")

        awk -v OFS='\\t' -v s="${sample_id}" -v r="${reference_id}" -v reads="\$reads" -v mapped="\$mapped" 'BEGIN {
            print "sample_id", "reference", "reads", "mapped_reads", "mapped_pct"
            print s, r, reads, mapped, (reads > 0) ? sprintf("%.2f", 100 * mapped / reads) : "NA"
        }' > "${sample_id}.${reference_id}.mapping.tsv"
        """

    stub:
        """
        touch "${sample_id}.bam"
        printf "sample_id\\treference\\treads\\tmapped_reads\\tmapped_pct\\n${sample_id}\\t${reference_id}\\t0\\t0\\tNA\\n" > "${sample_id}.${reference_id}.mapping.tsv"
        """
}
