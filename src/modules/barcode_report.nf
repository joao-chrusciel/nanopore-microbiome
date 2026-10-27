process BARCODE_REPORT {
    publishDir "${params.results_root}/${params.run_id}/preprocessing/reports/", mode: params.publish_mode, overwrite: true
    label 'cpu_low'
    label 'preprocessing'

    input:
        path summaries
        path expected_barcodes
        val  run_id

    output:
        path "barcode_counts.tsv",     emit: counts
        path "barcode_counts_mqc.tsv", emit: multiqc

    script:
        """
        set -euo pipefail
        export LC_ALL=C

        awk -F'\\t' -v OFS='\\t' '
            FNR == 1 {
                bc = 0
                for (i = 1; i <= NF; i++) {
                    if (\$i == "barcode_arrangement") bc = i
                    if (\$i == "sequence_length_template") len = i
                    if (\$i == "mean_qscore_template") q = i
                }
                next
            }
            {
                b = "unclassified"
                if (bc && match(\$bc, /barcode[0-9]+/)) b = substr(\$bc, RSTART, RLENGTH)
                reads[b]++
                bases[b] += \$len
                qsum[b] += \$q
            }
            END {
                for (b in reads) print b, reads[b], bases[b], sprintf("%.2f", qsum[b] / reads[b])
            }
        ' ${summaries} | sort -k1,1 > counts.tmp

        sort -k1,1 "${expected_barcodes}" > expected.tmp
        total=\$(awk -F'\\t' '{s += \$2} END {print s + 0}' counts.tmp)

        printf "barcode\\tsample_id\\tstatus\\treads\\tbases\\tmean_qscore\\tpct_reads\\n" > barcode_counts.tsv
        join -t \$'\\t' -a 1 -a 2 -e "0" -o 0,2.2,1.2,1.3,1.4 counts.tmp expected.tmp \\
            | awk -F'\\t' -v OFS='\\t' -v total="\$total" '{
                status = "expected"
                if (\$1 == "unclassified") { status = "unclassified"; \$2 = "none" }
                else if (\$2 == "0") { status = "unexpected"; \$2 = "none" }
                else if (\$3 == "0") status = "missing"
                pct = total > 0 ? 100 * \$3 / total : 0
                print \$1, \$2, status, \$3, \$4, \$5, sprintf("%.4f", pct)
            }' >> barcode_counts.tsv

        {
            echo "# plot_type: 'table'"
            echo "# id: 'barcode_counts'"
            echo "# section_name: 'Reads per barcode (${run_id})'"
            echo "# description: 'Expected barcodes come from the samplesheet. Unexpected barcodes point to carryover from a previous library on the same flow cell or to misassignment.'"
            cat barcode_counts.tsv
        } > barcode_counts_mqc.tsv
        """
}
