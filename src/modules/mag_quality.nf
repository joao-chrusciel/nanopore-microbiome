process CHECKM2 {
    label 'cpu_high'
    label 'mag_quality'

    input:
        path bins, stageAs: "bins/*"
        path database
        val  low_memory

    output:
        path "checkm2_quality.tsv", emit: report

    script:
        """
        set -euo pipefail

        checkm2 predict \\
            --input bins \\
            --extension fa \\
            --output-directory checkm2 \\
            --database_path "${database}" \\
            ${low_memory ? '--lowmem' : ''} \\
            --remove_intermediates \\
            --threads ${task.cpus}

        mv checkm2/quality_report.tsv checkm2_quality.tsv
        """

    stub:
        """
        printf "Name\\tCompleteness\\tContamination\\tContig_N50\\tGenome_Size\\tGC_Content\\tTotal_Coding_Sequences\\tTotal_Contigs\\n" > checkm2_quality.tsv
        for fasta in bins/*.fa; do
            printf "%s\\t95.0\\t1.0\\t4\\t4\\t0.5\\t1\\t1\\n" "\$(basename "\$fasta" .fa)"
        done >> checkm2_quality.tsv
        """
}

process DEREPLICATE {
    publishDir path: { out_dir }, mode: params.publish_mode, overwrite: true, pattern: "genomes/*.fa"
    label 'cpu_mid'
    label 'mag_quality'

    input:
        path bins, stageAs: "bins/*"
        path quality
        val  min_completeness
        val  max_contamination
        val  ani
        val  out_dir

    output:
        path "genomes/*.fa", emit: genomes, optional: true
        path "clusters.tsv", emit: clusters

    script:
        """
        set -euo pipefail

        passing=\$(awk -F'\\t' -v completeness=${min_completeness} -v contamination=${max_contamination} '
            NR == 1 { for (i = 1; i <= NF; i++) column[\$i] = i; next }
            \$column["Completeness"] >= completeness && \$column["Contamination"] <= contamination { n++ }
            END { print n + 0 }
        ' "${quality}")

        if [ "\$passing" -eq 0 ]; then
            echo "[DEREPLICATE] WARN: no bin reaches ${min_completeness}% completeness with at most ${max_contamination}% contamination, so the study has no MAG" >&2
            : > clusters.tsv
            exit 0
        fi

        galah cluster \\
            --genome-fasta-directory bins \\
            --genome-fasta-extension fa \\
            --checkm2-quality-report "${quality}" \\
            --min-completeness ${min_completeness} \\
            --max-contamination ${max_contamination} \\
            --ani ${ani} \\
            --output-cluster-definition clusters.paths.tsv \\
            --output-representative-list representatives.txt \\
            --threads ${task.cpus}

        awk -F'\\t' -v OFS='\\t' '
            { for (i = 1; i <= 2; i++) { sub(/.*\\//, "", \$i); sub(/\\.fa\$/, "", \$i) }; print \$1, \$2 }
        ' clusters.paths.tsv | sort > clusters.tsv

        mkdir genomes
        while IFS= read -r fasta; do
            cp -L "\$fasta" genomes/
        done < representatives.txt
        """

    stub:
        """
        mkdir genomes
        for fasta in bins/*.fa; do
            cp -L "\$fasta" genomes/
            name=\$(basename "\$fasta" .fa)
            printf "%s\\t%s\\n" "\$name" "\$name"
        done > clusters.tsv
        """
}

process RNA_GENES {
    label 'cpu_mid'
    label 'mag_quality'

    input:
        path bins, stageAs: "bins/*"
        path clusters

    output:
        path "rna_genes.tsv", emit: table

    script:
        """
        set -euo pipefail

        printf "bin\\trrna_5s\\trrna_16s\\trrna_23s\\ttrna_amino_acids\\n" > rna_genes.tsv

        cut -f 2 "${clusters}" | while IFS= read -r name; do
            barrnap --quiet --kingdom bac --threads ${task.cpus} "bins/\${name}.fa" > rrna.gff
            rm -f trna.tsv
            tRNAscan-SE -G --quiet --brief --thread ${task.cpus} -o trna.tsv "bins/\${name}.fa"
            touch trna.tsv

            rrna=\$(awk -F'\\t' -v OFS='\\t' '
                \$3 == "rRNA" && \$9 !~ /partial/ {
                    if (\$9 ~ /Name=5S/) small++
                    if (\$9 ~ /Name=16S/) medium++
                    if (\$9 ~ /Name=23S/) large++
                }
                END { print small + 0, medium + 0, large + 0 }
            ' rrna.gff)
            trna=\$(awk -F'\\t' '
                {
                    amino = \$5
                    gsub(/ /, "", amino)
                    if (amino == "Ile2") amino = "Ile"
                    if (amino == "fMet" || amino == "iMet") amino = "Met"
                    if (amino ~ /^(Ala|Arg|Asn|Asp|Cys|Gln|Glu|Gly|His|Ile|Leu|Lys|Met|Phe|Pro|Ser|Thr|Trp|Tyr|Val)\$/ && !(amino in seen) && \$0 !~ /pseudo/) { seen[amino] = 1; n++ }
                }
                END { print n + 0 }
            ' trna.tsv)
            printf "%s\\t%s\\t%s\\n" "\$name" "\$rrna" "\$trna" >> rna_genes.tsv
        done
        """

    stub:
        """
        printf "bin\\trrna_5s\\trrna_16s\\trrna_23s\\ttrna_amino_acids\\n" > rna_genes.tsv
        cut -f 2 "${clusters}" | while IFS= read -r name; do
            printf "%s\\t1\\t1\\t1\\t20\\n" "\$name"
        done >> rna_genes.tsv
        """
}
