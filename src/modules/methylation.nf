process ALIGN_MODBAM {
    label 'cpu_mid'
    label 'methylation'
    tag "${sample_id}"

    input:
        tuple val(sample_id), path(bam)
        path reference
        val  preset
        val  min_identity
        val  filter_percentile
        val  seed

    output:
        tuple val(sample_id), path("${sample_id}.mags.bam"), path("${sample_id}.mags.bam.bai"), emit: bam
        path "${sample_id}.mags.bam",       emit: bams
        path "${sample_id}.mags.bam.bai",   emit: indexes
        path "${sample_id}.thresholds.tsv", emit: thresholds

    script:
        """
        set -euo pipefail

        samtools fastq -@ 1 -T MM,ML,MN "${bam}" \\
            | minimap2 -y -a -x ${preset} --secondary=no -t ${task.cpus} "${reference}" - \\
            | samtools view -u -F 0x904 -e '[de] <= ${(100 - min_identity) / 100}' - \\
            | samtools sort -@ 1 -m 1G -T sort_tmp -o "${sample_id}.mags.bam" -
        samtools index "${sample_id}.mags.bam"

        printf "sample_id\\tbase\\tthreshold\\n" > "${sample_id}.thresholds.tsv"
        tagged=\$(samtools view -c -d MM "${sample_id}.mags.bam")
        if [ "\$tagged" -gt 0 ]; then
            modkit modbam sample-probs "${sample_id}.mags.bam" \\
                --percentiles ${filter_percentile / 100} \\
                --num-reads 20000 \\
                --seed ${seed} \\
                --threads ${task.cpus} \\
                --suppress-progress > probabilities.txt
            awk -v OFS='\\t' -v s="${sample_id}" '\$1 ~ /^[ACGT]\$/ { print s, \$1, \$3 }' probabilities.txt >> "${sample_id}.thresholds.tsv"
        else
            echo "[ALIGN_MODBAM] WARNING: no aligned read of ${sample_id} carries methylation tags" >&2
        fi
        """

    stub:
        """
        touch "${sample_id}.mags.bam" "${sample_id}.mags.bam.bai"
        printf "sample_id\\tbase\\tthreshold\\n${sample_id}\\tA\\t0.75\\n${sample_id}\\tC\\t0.75\\n" > "${sample_id}.thresholds.tsv"
        """
}

process COMMON_THRESHOLDS {
    publishDir path: { "${out_dir}/reports" }, mode: params.publish_mode, overwrite: true
    label 'cpu_low'
    label 'methylation'

    input:
        path thresholds, stageAs: "thresholds/*"
        val  out_dir

    output:
        path "call_thresholds.tsv", emit: table

    script:
        """
        set -euo pipefail
        export LC_ALL=C

        printf "sample_id\\tbase\\tthreshold\\n" > call_thresholds.tsv
        for table in thresholds/*.thresholds.tsv; do tail -n +2 "\$table"; done | sort -k2,2 -k1,1 > rows.tsv
        test -s rows.tsv || { echo "[COMMON_THRESHOLDS] ERROR: no sample has methylation tags on reads aligned to the MAGs" >&2; exit 1; }
        cat rows.tsv >> call_thresholds.tsv

        sort -k2,2 -k3,3g rows.tsv | awk -v OFS='\\t' '
            \$2 != base { report(); base = \$2; n = 0 }
            { value[++n] = \$3 }
            END { report() }
            function report() {
                if (n) print "median", base, (n % 2) ? value[(n + 1) / 2] : (value[n / 2] + value[n / 2 + 1]) / 2
            }
        ' >> call_thresholds.tsv
        """
}

process FIND_MOTIFS {
    label 'cpu_mid'
    label 'methylation'
    tag "${mag}"

    input:
        tuple val(mag), path(genome)
        path bams,    stageAs: "bams/*"
        path indexes, stageAs: "bams/*"
        path thresholds
        val  min_coverage
        val  min_sites
        val  min_fraction
        val  exhaustive_search

    output:
        path "${mag}.motifs.tsv",       emit: motifs
        path "${mag}.sites.bed",        emit: sites
        path "${mag}.modification.tsv", emit: modification

    script:
        """
        set -euo pipefail
        export LC_ALL=C

        samtools faidx "${genome}"
        awk -v OFS='\\t' '{ print \$1, 0, \$2 }' "${genome}.fai" > contigs.bed
        filters=\$(awk '\$1 == "median" { printf "--filter-threshold %s:%s ", \$2, \$3 }' "${thresholds}")

        samtools merge -@ ${task.cpus} -L contigs.bed -o pooled.bam bams/*.bam
        samtools index pooled.bam
        modifications=\$( { samtools view -d MM pooled.bam || true; } | awk -F'\\t' '
            {
                for (i = 12; i <= NF; i++) if (\$i ~ /^MM:Z:/) {
                    n = split(substr(\$i, 6), group, ";")
                    for (j = 1; j < n; j++) {
                        split(group[j], part, ",")
                        code = substr(part[1], 3); sub(/[?.]\$/, "", code)
                        if (code ~ /^[0-9]+\$/) print substr(part[1], 1, 1) ":" code
                        else for (k = 1; k <= length(code); k++) print substr(part[1], 1, 1) ":" substr(code, k, 1)
                    }
                }
            }
            NR == 200 { exit }
        ' | sort -u | tr '\\n' ' ')

        : > pooled.bed
        if [ -n "\$modifications" ]; then
            modkit pileup pooled.bam pooled.bed --include-bed contigs.bed --reference "${genome}" --modified-bases \$modifications \$filters --threads ${task.cpus} --suppress-progress
        fi

        awk -F'\\t' -v OFS='\\t' -v mag="${mag}" '
            BEGIN { print "mag", "mod_code", "positions", "valid_calls", "modified_calls" }
            { positions[\$4]++; valid[\$4] += \$10; modified[\$4] += \$12 }
            END { for (code in positions) print mag, code, positions[code], valid[code], modified[code] }
        ' pooled.bed > "${mag}.modification.tsv"

        : > motifs.tsv
        if [ -s pooled.bed ]; then
            modkit motif search \\
                --in-bedmethyl pooled.bed \\
                --ref "${genome}" \\
                --out-table motifs.tsv \\
                --min-coverage ${min_coverage} \\
                --min-sites ${min_sites} \\
                --min-frac-mod ${min_fraction} \\
                ${exhaustive_search ? '' : '--skip-search'} \\
                --threads ${task.cpus} \\
                --suppress-progress
        fi

        awk -F'\\t' -v OFS='\\t' -v mag="${mag}" '
            NR == 1 { print "mag", \$0; next }
            { print mag, \$0 }
        ' motifs.tsv > "${mag}.motifs.tsv"

        tail -n +2 motifs.tsv | while IFS=\$'\\t' read -r code motif offset _rest; do
            modkit motif bed "${genome}" "\$motif" "\$offset" \\
                | awk -F'\\t' -v OFS='\\t' -v name="${mag}|\$code|\$motif|\$offset" '{ print \$1, \$2, \$3, name, 0, \$6 }'
        done > "${mag}.sites.bed"

        rm -f pooled.bam pooled.bam.bai pooled.bed
        """

    stub:
        """
        printf "mag\\tmod_code\\tmotif\\toffset\\tfrac_mod\\n${mag}\\ta\\tGATC\\t1\\t0.95\\n" > "${mag}.motifs.tsv"
        printf "${mag}_contig\\t1\\t2\\t${mag}|a|GATC|1\\t0\\t+\\n" > "${mag}.sites.bed"
        printf "mag\\tmod_code\\tpositions\\tvalid_calls\\tmodified_calls\\n${mag}\\ta\\t10\\t100\\t5\\n" > "${mag}.modification.tsv"
        """
}

process MOTIF_CALLS {
    label 'cpu_mid'
    label 'methylation'
    tag "${sample_id}"

    input:
        tuple val(sample_id), path(bam), path(index)
        path sites
        path thresholds
        path reference

    output:
        path "${sample_id}.motif_calls.tsv", emit: table

    script:
        """
        set -euo pipefail
        export LC_ALL=C

        printf "sample_id\\tmotif_id\\tsites_covered\\tvalid_calls\\tmodified_calls\\n" > "${sample_id}.motif_calls.tsv"
        if [ -s "${sites}" ] && [ "\$(samtools view -c -d MM "${bam}")" -gt 0 ]; then
            filters=\$(awk '\$1 == "median" { printf "--filter-threshold %s:%s ", \$2, \$3 }' "${thresholds}")
            sort -k1,1 -k2,2n "${sites}" > sites.bed
            bedtools merge -i sites.bed > regions.bed
            modifications=\$(cut -f 4 sites.bed | awk -F'|' '{ print substr(\$3, \$4 + 1, 1) ":" \$2 }' | sort -u | tr '\\n' ' ')
            samtools faidx "${reference}"
            modkit pileup "${bam}" calls.bed --include-bed regions.bed --reference "${reference}" --modified-bases \$modifications \$filters --threads ${task.cpus} --suppress-progress
            sort -k1,1 -k2,2n calls.bed \\
                | bedtools intersect -sorted -s -wa -wb -a sites.bed -b stdin \\
                | awk -F'\\t' -v OFS='\\t' -v s="${sample_id}" '
                    {
                        split(\$4, id, "|")
                        if (\$10 != id[2] || \$16 == 0) next
                        sites[\$4]++; valid[\$4] += \$16; modified[\$4] += \$18
                    }
                    END { for (motif in sites) print s, motif, sites[motif], valid[motif], modified[motif] }
                ' | sort -k2,2 >> "${sample_id}.motif_calls.tsv"
            rm -f sites.bed regions.bed calls.bed
        fi
        """

    stub:
        """
        printf "sample_id\\tmotif_id\\tsites_covered\\tvalid_calls\\tmodified_calls\\n" > "${sample_id}.motif_calls.tsv"
        cut -f 4 "${sites}" | sort -u | awk -v OFS='\\t' -v s="${sample_id}" '{ print s, \$1, 1, 100, 95 }' >> "${sample_id}.motif_calls.tsv"
        """
}

process METHYLATION_TABLES {
    publishDir path: { "${out_dir}/tables" }, mode: params.publish_mode, overwrite: true
    label 'cpu_low'
    label 'methylation'

    input:
        path motifs,       stageAs: "motifs/*"
        path modification, stageAs: "modification/*"
        path calls,        stageAs: "calls/*"
        path mags
        val  min_calls
        val  out_dir

    output:
        path "motifs.tsv",               emit: motifs
        path "motif_methylation.tsv",    emit: long_table
        path "motif_methylation_pct.tsv", emit: wide_table
        path "mag_modification.tsv",     emit: modification

    script:
        """
        set -euo pipefail

        methylation_tables.py \\
            --motifs motifs/*.motifs.tsv \\
            --modification modification/*.modification.tsv \\
            --calls calls/*.motif_calls.tsv \\
            --mags "${mags}" \\
            --min-calls ${min_calls}
        """
}
