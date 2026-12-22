process BIN_CONTIGS {
    label 'cpu_high'
    label 'binning'
    tag "${bin_set}"

    input:
        tuple val(bin_set), val(semibin_command), path(contigs), path(bams, stageAs: "bams/*")
        val min_contig_length
        val min_bin_kb
        val seed

    output:
        path "bins/*.fa", emit: bins, optional: true

    script:
        """
        set -euo pipefail
        export LC_ALL=C
        export HOME="\$PWD"

        SemiBin2 ${semibin_command} \\
            --input-fasta "${contigs}" \\
            --input-bam bams/*.bam \\
            --output semibin \\
            --sequencing-type long_read \\
            --self-supervised \\
            --engine cpu \\
            --random-seed ${seed} \\
            --min-len ${min_contig_length} \\
            --minfasta-kbs ${min_bin_kb} \\
            --compression none \\
            --threads ${task.cpus}

        mkdir bins
        if [ "${semibin_command}" = multi_easy_bin ]; then
            for folder in semibin/samples/*/output_bins; do
                [ -d "\$folder" ] || continue
                set_id=\$(basename "\$(dirname "\$folder")")
                for fasta in "\$folder"/*.fa; do
                    [ -e "\$fasta" ] || continue
                    number=\$(basename "\$fasta" .fa | sed 's/^SemiBin_//')
                    sed "s/^>\${set_id}:/>/" "\$fasta" > "bins/\${set_id}.bin\${number}.fa"
                done
            done
        else
            for fasta in semibin/output_bins/*.fa; do
                [ -e "\$fasta" ] || continue
                number=\$(basename "\$fasta" .fa | sed 's/^SemiBin_//')
                cp "\$fasta" "bins/${bin_set}.bin\${number}.fa"
            done
        fi

        rm -rf semibin
        """

    stub:
        """
        mkdir bins
        printf ">${bin_set}_c000001\\nACGT\\n" > "bins/${bin_set}.bin1.fa"
        """
}
