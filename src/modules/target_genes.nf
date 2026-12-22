process SEARCH_TARGETS {
    label 'cpu_mid'
    label 'function'

    input:
        path proteins
        path targets
        val  min_identity
        val  min_coverage

    output:
        path "target_hits.tsv", emit: hits

    script:
        """
        set -euo pipefail

        printf "gene\\ttarget_sequence\\tidentity_pct\\tgene_coverage_pct\\ttarget_coverage_pct\\tevalue\\tbitscore\\n" > target_hits.tsv
        diamond makedb --in "${targets}" --db targets --quiet
        diamond blastp \\
            --query "${proteins}" \\
            --db targets \\
            --very-sensitive \\
            --id ${min_identity} \\
            --query-cover ${min_coverage} \\
            --subject-cover ${min_coverage} \\
            --max-target-seqs 1 \\
            --threads ${task.cpus} \\
            --outfmt 6 qseqid sseqid pident qcovhsp scovhsp evalue bitscore \\
            --quiet >> target_hits.tsv
        """

    stub:
        """
        printf "gene\\ttarget_sequence\\tidentity_pct\\tgene_coverage_pct\\ttarget_coverage_pct\\tevalue\\tbitscore\\n" > target_hits.tsv
        """
}
