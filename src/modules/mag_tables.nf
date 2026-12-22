process MAG_TABLES {
    publishDir path: { "${out_dir}/tables" }, mode: params.publish_mode, overwrite: true
    label 'cpu_low'
    label 'mag_quality'

    input:
        path quality
        path clusters
        path rna_genes
        path genomes,  stageAs: "genomes/*"
        path taxonomy, stageAs: "taxonomy/*"
        path coverm,   stageAs: "coverm/*"
        val  out_dir

    output:
        path "bins.tsv",          emit: bins
        path "mags.tsv",          emit: mags
        path "contig_to_mag.tsv", emit: contigs,   optional: true
        path "mag_*.tsv",         emit: abundance, optional: true

    script:
        """
        set -euo pipefail

        mag_tables.py \\
            --quality "${quality}" \\
            --clusters "${clusters}" \\
            --rna-genes "${rna_genes}" \\
            ${taxonomy ? "--taxonomy ${taxonomy}" : ''} \\
            ${genomes ? '--genomes genomes' : ''} \\
            ${coverm ? '--coverm coverm/*.coverm.tsv' : ''}
        """
}
