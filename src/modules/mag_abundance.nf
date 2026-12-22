process MAG_REFERENCE {
    label 'cpu_low'
    label 'assembly'

    input:
        path genomes, stageAs: "genomes/*"

    output:
        path "mags.fasta", emit: fasta

    script:
        """
        set -euo pipefail
        export LC_ALL=C
        cat genomes/*.fa > mags.fasta
        """

    stub:
        """
        touch mags.fasta
        """
}

process COVERM {
    label 'cpu_low'
    label 'assembly'
    tag "${sample_id}"

    input:
        tuple val(sample_id), path(bam)
        path genomes, stageAs: "genomes/*"
        val  min_identity
        val  min_aligned

    output:
        path "${sample_id}.coverm.tsv", emit: table

    script:
        """
        set -euo pipefail

        coverm genome \\
            --bam-files "${bam}" \\
            --genome-fasta-directory genomes \\
            --genome-fasta-extension fa \\
            --methods count relative_abundance mean covered_fraction \\
            --min-covered-fraction 0 \\
            --min-read-percent-identity ${min_identity} \\
            --min-read-aligned-percent ${min_aligned} \\
            --output-format sparse \\
            --threads ${task.cpus} \\
            --output-file coverm.tsv

        awk -F'\\t' -v OFS='\\t' -v s="${sample_id}" 'NR == 1 { print "sample_id", "mag", "read_count", "relative_abundance_pct", "mean_coverage", "covered_fraction"; next } { print s, \$2, \$3, \$4, \$5, \$6 }' \\
            coverm.tsv > "${sample_id}.coverm.tsv"
        """

    stub:
        """
        printf "sample_id\\tmag\\tread_count\\trelative_abundance_pct\\tmean_coverage\\tcovered_fraction\\n" > "${sample_id}.coverm.tsv"
        printf "${sample_id}\\tunmapped\\tNA\\t0\\tNA\\tNA\\n" >> "${sample_id}.coverm.tsv"
        for fasta in genomes/*.fa; do
            printf "${sample_id}\\t%s\\t10\\t1\\t1\\t1\\n" "\$(basename "\$fasta" .fa)"
        done >> "${sample_id}.coverm.tsv"
        """
}
