process SYLPH_PROFILE {
    publishDir "${params.results_root}/${params.run_id}/profiling/sylph/", mode: params.publish_mode, overwrite: true
    label 'cpu_mid'
    label 'profiling'
    tag "${sample_id}"

    input:
        tuple val(sample_id), path(fastq)
        path sylph_db

    output:
        tuple val(sample_id), path("${sample_id}.sylph.tsv"), emit: profile

    script:
        """
        set -euo pipefail

        sylph profile -d "${sylph_db}" -r "${fastq}" -t ${task.cpus} > "${sample_id}.sylph.tsv"
        """

    stub:
        """
        printf "Sample_file\\tGenome_file\\tTaxonomic_abundance\\tSequence_abundance\\n" > "${sample_id}.sylph.tsv"
        """
}

process SYLPH_TAX {
    publishDir "${params.results_root}/${params.run_id}/profiling/sylph/", mode: params.publish_mode, overwrite: true
    label 'cpu_low'
    label 'profiling'
    tag "${sample_id}"

    input:
        tuple val(sample_id), path(profile)
        path taxonomy_dir
        val  taxonomy

    output:
        path "${sample_id}.sylphmpa", emit: mpa

    script:
        """
        set -euo pipefail

        sylph-tax --no-config --taxonomy-dir "${taxonomy_dir}" \\
            taxprof "${profile}" -t "${taxonomy}" -o taxprof_

        produced=\$(find . -maxdepth 1 -name 'taxprof_*.sylphmpa' | head -n 1)
        if [ -n "\$produced" ]; then
            awk -F'\\t' -v OFS='\\t' -v s="${sample_id}" 'NR == 1 { \$2 = s } { print }' "\$produced" > "${sample_id}.sylphmpa"
            rm -f "\$produced"
        else
            echo "[SYLPH_TAX] WARN: sylph detected no genome above the ANI threshold in ${sample_id}" >&2
            printf "#SampleID\\t${sample_id}\\tTaxonomies_used:${taxonomy}\\nclade_name\\trelative_abundance\\tsequence_abundance\\tANI (if strain-level)\\tCoverage (if strain-level)\\n" > "${sample_id}.sylphmpa"
        fi
        """

    stub:
        """
        printf "#SampleID\\t${sample_id}\\nclade_name\\trelative_abundance\\tsequence_abundance\\n" > "${sample_id}.sylphmpa"
        """
}

process SYLPH_MERGE {
    publishDir path: { out_dir }, mode: params.publish_mode, overwrite: true
    label 'cpu_low'
    label 'profiling'

    input:
        path mpa_files, stageAs: "mpa/*"
        val  out_dir

    output:
        path "sylph_*.tsv", emit: tables

    script:
        """
        set -euo pipefail

        sylph-tax --no-config merge mpa/*.sylphmpa --column relative_abundance --output sylph_taxonomic_abundance.tsv
        sylph-tax --no-config merge mpa/*.sylphmpa --column sequence_abundance --output sylph_sequence_abundance.tsv
        """

    stub:
        """
        touch sylph_taxonomic_abundance.tsv sylph_sequence_abundance.tsv
        """
}
