process ASSEMBLE {
    publishDir path: { "${out_dir}/assembly" }, mode: params.publish_mode, overwrite: true, pattern: "*.contigs.{fasta.gz,tsv}"
    label 'cpu_high'
    label 'assembly'
    tag "${set_id}"

    input:
        tuple val(set_id), path(fastq)
        val  min_contig_length
        val  out_dir

    output:
        tuple val(set_id), path("${set_id}.contigs.fasta.gz"), emit: contigs
        path "${set_id}.contigs.tsv",                          emit: table
        path "${set_id}.assembly.tsv",                         emit: metrics

    script:
        """
        set -euo pipefail

        metaMDBG asm --in-ont ${fastq} --out-dir metamdbg --threads ${task.cpus}

        if [ ! -e metamdbg/contigs.fasta.gz ]; then
            echo "[ASSEMBLE] ERROR: metaMDBG finished without a contig file for ${set_id}" >&2
            exit 1
        fi

        printf "contig\\tset\\tassembler_name\\tlength\\tassembler_coverage\\tcircular\\n" > "${set_id}.contigs.tsv"

        gzip -dc metamdbg/contigs.fasta.gz \\
            | seqkit seq --min-len ${min_contig_length} --line-width 0 \\
            | awk -v OFS='\\t' -v set_id="${set_id}" -v table="${set_id}.contigs.tsv" '
                /^>/ {
                    original = substr(\$1, 2)
                    coverage = "NA"
                    circular = "NA"
                    for (i = 2; i <= NF; i++) {
                        split(\$i, field, "=")
                        if (field[1] == "coverage") coverage = field[2]
                        if (field[1] == "circular") circular = field[2]
                    }
                    name = sprintf("%s_c%06d", set_id, ++n)
                    print ">" name
                    next
                }
                {
                    print name, set_id, original, length(\$0), coverage, circular >> table
                    print
                }
            ' \\
            | gzip -c > "${set_id}.contigs.fasta.gz"

        rm -rf metamdbg

        tail -n +2 "${set_id}.contigs.tsv" | sort -t "\$(printf '\\t')" -k4,4nr | awk -F'\\t' -v OFS='\\t' -v set_id="${set_id}" '
            { size[NR] = \$4; total += \$4; if (\$6 == "yes") circular++ }
            END {
                for (i = 1; i <= NR; i++) {
                    running += size[i]
                    if (running >= total / 2) { n50 = size[i]; break }
                }
                print "set", "contigs", "total_bp", "n50_bp", "longest_bp", "circular_contigs"
                print set_id, NR, total + 0, n50 + 0, size[1] + 0, circular + 0
            }
        ' > "${set_id}.assembly.tsv"
        """

    stub:
        """
        printf ">${set_id}_c000001\\nACGT\\n" | gzip -c > "${set_id}.contigs.fasta.gz"
        printf "contig\\tset\\tassembler_name\\tlength\\tassembler_coverage\\tcircular\\n${set_id}_c000001\\t${set_id}\\tctg0\\t4\\t1\\tno\\n" > "${set_id}.contigs.tsv"
        printf "set\\tcontigs\\ttotal_bp\\tn50_bp\\tlongest_bp\\tcircular_contigs\\n${set_id}\\t1\\t4\\t4\\t4\\t0\\n" > "${set_id}.assembly.tsv"
        """
}

process CONTIG_CATALOGUE {
    label 'cpu_low'
    label 'assembly'

    input:
        path contigs, stageAs: "contigs/*"

    output:
        path "catalogue.fasta", emit: fasta

    script:
        """
        set -euo pipefail
        export LC_ALL=C

        for fasta in contigs/*.contigs.fasta.gz; do
            set_id=\$(basename "\$fasta" .contigs.fasta.gz)
            gzip -dc "\$fasta" | awk -v set_id="\$set_id" '/^>/ { print ">" set_id ":" substr(\$1, 2); next } { print }'
        done > catalogue.fasta

        test -s catalogue.fasta || { echo "[CONTIG_CATALOGUE] ERROR: no sample has a contig above the minimum length" >&2; exit 1; }
        """

    stub:
        """
        touch catalogue.fasta
        """
}
