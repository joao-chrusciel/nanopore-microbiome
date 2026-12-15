process TAXPASTA_TABLES {
    publishDir path: { out_dir }, mode: params.publish_mode, overwrite: true
    label 'cpu_low'
    label 'profiling'

    input:
        path kreports, stageAs: "kreports/*"
        path taxonomy
        val  out_dir

    output:
        path "kraken2_*.tsv",  emit: tables, optional: true
        path "kraken2_*.biom", emit: biom,   optional: true
        path "tables.log",     emit: log

    script:
        """
        set -euo pipefail

        n=\$(find kreports/ -name '*.kreport' | wc -l)
        if [ "\$n" -lt 2 ]; then
            echo "[TAXPASTA_TABLES] WARN: \$n Kraken2 report(s) found; taxpasta needs at least two samples to build merged tables." | tee tables.log
            exit 0
        fi

        taxpasta merge --profiler kraken2 --taxonomy "${taxonomy}" \\
            --add-name --add-rank --add-lineage --long \\
            --output kraken2_all_ranks_counts_long.tsv kreports/*.kreport

        for rank in species genus family; do
            taxpasta merge --profiler kraken2 --taxonomy "${taxonomy}" \\
                --summarise-at "\$rank" --add-name --add-lineage --wide \\
                --output "kraken2_\${rank}_counts.tsv" kreports/*.kreport

            awk -F'\\t' -v OFS='\\t' '
                NR == FNR {
                    if (FNR == 1) {
                        for (i = 1; i <= NF; i++) annotation[i] = (\$i ~ /^(taxonomy_id|name|rank|lineage|id_lineage|rank_lineage)\$/)
                    } else {
                        for (i = 1; i <= NF; i++) if (!annotation[i]) total[i] += \$i
                    }
                    next
                }
                FNR == 1 { print; next }
                {
                    for (i = 1; i <= NF; i++) if (!annotation[i]) \$i = (total[i] > 0) ? sprintf("%.6f", 100 * \$i / total[i]) : 0
                    print
                }
            ' "kraken2_\${rank}_counts.tsv" "kraken2_\${rank}_counts.tsv" > "kraken2_\${rank}_relative_pct.tsv"
        done

        taxpasta merge --profiler kraken2 --taxonomy "${taxonomy}" \\
            --summarise-at species \\
            --output kraken2_species_counts.biom kreports/*.kreport

        echo "[TAXPASTA_TABLES] merged \$n Kraken2 reports" > tables.log
        """

    stub:
        """
        touch kraken2_all_ranks_counts_long.tsv kraken2_species_counts.tsv kraken2_family_counts.tsv kraken2_species_counts.biom
        echo "stub" > tables.log
        """
}
