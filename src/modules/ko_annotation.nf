process ANNOTATE_KO {
    label 'cpu_high'
    label 'function'
    tag "${proteins.baseName}"

    input:
        path proteins
        path profiles
        path ko_list
        val  profile_set

    output:
        path "${proteins.baseName}.ko_hits.tsv", emit: hits

    script:
        """
        set -euo pipefail

        gzip -dcf "${ko_list}" > ko_list.tsv

        exec_annotation \\
            -o hits.tsv \\
            -p "${profiles}/${profile_set}.hal" \\
            -k ko_list.tsv \\
            --cpu ${task.cpus} \\
            --tmp-dir scratch \\
            -f detail-tsv \\
            --no-report-unannotated \\
            "${proteins}"

        awk -F'\\t' -v OFS='\\t' '
            BEGIN { print "gene", "ko", "threshold", "score", "evalue" }
            \$1 == "*" { print \$2, \$3, \$4, \$5, \$6 }
        ' hits.tsv > "${proteins.baseName}.ko_hits.tsv"

        rm -rf scratch hits.tsv ko_list.tsv
        """

    stub:
        """
        printf "gene\\tko\\tthreshold\\tscore\\tevalue\\n" > "${proteins.baseName}.ko_hits.tsv"
        awk -v OFS='\\t' '/^>/ { print substr(\$1, 2), "K02886", 10, 20, 0 }' "${proteins}" >> "${proteins.baseName}.ko_hits.tsv"
        """
}
