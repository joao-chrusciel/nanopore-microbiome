process GTDBTK_CLASSIFY {
    publishDir path: { "${out_dir}/taxonomy" }, mode: params.publish_mode, overwrite: true
    label 'gtdbtk'

    input:
        path genomes, stageAs: "genomes/*"
        path database
        val  placement_memory
        val  out_dir

    output:
        path "gtdbtk_summary.tsv", emit: summary
        path "gtdbtk.log",         emit: log

    script:
        """
        set -euo pipefail
        export GTDBTK_DATA_PATH="\$(readlink -f "${database}")"

        find -L genomes -name '*.fa' | sort | while read -r fasta; do
            printf '%s\\t%s\\n' "\$fasta" "\$(basename "\$fasta" .fa)"
        done | split -l 50 -d -a 3 - batch_

        for batch in batch_*; do
            mkdir "scratch_\${batch}"
            gtdbtk classify_wf \\
                --batchfile "\$batch" \\
                --out_dir "out_\${batch}" \\
                --cpus ${task.cpus} \\
                --gplace_max_memory ${placement_memory} \\
                --tmpdir "scratch_\${batch}"
            cat "out_\${batch}/gtdbtk.log" >> gtdbtk.log
            rm -rf "scratch_\${batch}"
        done

        for summary in out_batch_*/classify/gtdbtk.*.summary.tsv out_batch_*/gtdbtk.*.summary.tsv; do
            [ -e "\$summary" ] || continue
            [ -e gtdbtk_summary.tsv ] || head -n 1 "\$summary" > gtdbtk_summary.tsv
            tail -n +2 "\$summary"
        done | sort -u > rows.tsv
        test -s gtdbtk_summary.tsv || { echo "[GTDBTK_CLASSIFY] ERROR: GTDB-Tk wrote no summary table" >&2; exit 1; }
        cat rows.tsv >> gtdbtk_summary.tsv
        rm -rf out_batch_* batch_* rows.tsv
        """

    stub:
        """
        printf "user_genome\\tclassification\\n" > gtdbtk_summary.tsv
        for fasta in genomes/*.fa; do
            printf "%s\\td__Bacteria;p__;c__;o__;f__;g__;s__\\n" "\$(basename "\$fasta" .fa)"
        done >> gtdbtk_summary.tsv
        touch gtdbtk.log
        """
}
