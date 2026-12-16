process READ_ACCOUNTING {
    publishDir path: { out_dir }, mode: params.publish_mode, overwrite: true
    label 'cpu_low'
    label 'preprocessing'

    input:
        path metrics, stageAs: "metrics/*"
        val  out_dir

    output:
        path "read_accounting.tsv",     emit: table
        path "read_accounting_mqc.tsv", emit: multiqc

    script:
        """
        set -euo pipefail
        export LC_ALL=C

        find metrics/ -name '*.metrics_*.tsv' \\
            | awk -F'.metrics_' '{ print \$2 "\\t" \$0 }' \\
            | sort -k1,1 -k2,2 \\
            | cut -f 2 > files.list

        xargs cat < files.list | awk -F'\\t' '
            NF < 3 { next }
            !(\$2 in seen_metric) { seen_metric[\$2] = 1; metric[++n_metric] = \$2 }
            !(\$1 in seen_sample) { seen_sample[\$1] = 1; sample[++n_sample] = \$1 }
            { value[\$1, \$2] = \$3 }
            END {
                printf "sample_id"
                for (i = 1; i <= n_metric; i++) printf "\\t%s", metric[i]
                printf "\\n"
                for (j = 1; j <= n_sample; j++) {
                    printf "%s", sample[j]
                    for (i = 1; i <= n_metric; i++) {
                        key = sample[j] SUBSEP metric[i]
                        printf "\\t%s", (key in value) ? value[key] : "NA"
                    }
                    printf "\\n"
                }
            }
        ' > unsorted.tsv

        { head -n 1 unsorted.tsv; tail -n +2 unsorted.tsv | sort -k1,1; } > read_accounting.tsv

        {
            echo "# plot_type: 'table'"
            echo "# id: 'read_accounting'"
            echo "# section_name: 'Read accounting'"
            echo "# description: 'Reads kept and removed at each step for every sample: merging and deduplication, host depletion, length and quality filter and, after profiling, Kraken2 classification.'"
            cat read_accounting.tsv
        } > read_accounting_mqc.tsv
        """
}
