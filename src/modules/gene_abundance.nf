process GENE_REFERENCE {
    label 'cpu_low'
    label 'assembly'

    input:
        path contigs, stageAs: "contigs/*"
        path genes,   stageAs: "genes/*"

    output:
        path "contigs.fasta", emit: fasta
        path "genes.tsv",     emit: genes

    script:
        """
        set -euo pipefail
        export LC_ALL=C

        printf "gene\\tcontig\\tstart\\tend\\tstrand\\tpartial\\n" > genes.tsv
        for fasta in contigs/*.contigs.fasta.gz; do
            set_id=\$(basename "\$fasta" .contigs.fasta.gz)
            gzip -dc "\$fasta" >> contigs.fasta
            tail -n +2 "genes/\${set_id}.genes.tsv" >> genes.tsv
        done
        """

    stub:
        """
        touch contigs.fasta
        printf "gene\\tcontig\\tstart\\tend\\tstrand\\tpartial\\n" > genes.tsv
        for table in genes/*.genes.tsv; do tail -n +2 "\$table"; done >> genes.tsv
        """
}

process GENE_COVERAGE {
    label 'cpu_low'
    label 'function'
    tag "${sample_id}"

    input:
        tuple val(sample_id), path(bam)
        path genes
        val  min_identity

    output:
        path "${sample_id}.gene_coverage.tsv", emit: table

    script:
        """
        set -euo pipefail

        awk -F'\\t' -v OFS='\\t' 'NR > 1 { print \$2, \$3 - 1, \$4, \$1 }' "${genes}" > genes.bed
        samtools view -H "${bam}" | awk -F'\\t' -v OFS='\\t' '/^@SQ/ { sub("SN:", "", \$2); sub("LN:", "", \$3); print \$2, \$3 }' > contigs.sizes

        printf "gene\\talignments\\taligned_bases\\n" > "${sample_id}.gene_coverage.tsv"
        samtools view -u -F 0x104 -e '[de] <= ${(100 - min_identity) / 100}' "${bam}" \\
            | bedtools bamtobed -i stdin \\
            | bedtools intersect -sorted -g contigs.sizes -wo -a genes.bed -b stdin \\
            | awk -F'\\t' -v OFS='\\t' '
                \$4 != gene { if (gene != "") print gene, alignments, bases; gene = \$4; alignments = 0; bases = 0 }
                { alignments++; bases += \$NF }
                END { if (gene != "") print gene, alignments, bases }
            ' >> "${sample_id}.gene_coverage.tsv"
        rm -f genes.bed contigs.sizes
        """

    stub:
        """
        printf "gene\\talignments\\taligned_bases\\n" > "${sample_id}.gene_coverage.tsv"
        awk -F'\\t' -v OFS='\\t' 'NR > 1 { print \$1, 2, 6 }' "${genes}" >> "${sample_id}.gene_coverage.tsv"
        """
}
