process PREDICT_GENES {
    label 'cpu_mid'
    label 'function'
    tag "${set_id}"

    input:
        tuple val(set_id), path(contigs)

    output:
        path "${set_id}.genes.tsv",    emit: genes
        path "${set_id}.proteins.faa", emit: proteins

    script:
        """
        set -euo pipefail

        gzip -dc "${contigs}" > contigs.fasta
        : > "${set_id}.proteins.faa"
        : > genes.gff
        if [ -s contigs.fasta ]; then
            pyrodigal -p meta -j ${task.cpus} --no-stop-codon -i contigs.fasta -a "${set_id}.proteins.faa" -o genes.gff -f gff
        fi

        awk -F'\\t' -v OFS='\\t' '
            BEGIN { print "gene", "contig", "start", "end", "strand", "partial" }
            /^#/ || NF < 9 { next }
            {
                split(\$9, attribute, ";")
                gene = attribute[1]; sub("ID=", "", gene)
                partial = attribute[2]; sub("partial=", "", partial)
                print gene, \$1, \$4, \$5, \$7, partial
            }
        ' genes.gff > "${set_id}.genes.tsv"

        rm -f contigs.fasta genes.gff
        """

    stub:
        """
        printf "gene\\tcontig\\tstart\\tend\\tstrand\\tpartial\\n${set_id}_c000001_1\\t${set_id}_c000001\\t1\\t3\\t+\\t11\\n" > "${set_id}.genes.tsv"
        printf ">${set_id}_c000001_1\\nM\\n" > "${set_id}.proteins.faa"
        """
}

process CLUSTER_PROTEINS {
    publishDir path: { "${out_dir}/genes" }, mode: params.publish_mode, overwrite: true, pattern: "representatives.faa.gz"
    label 'cpu_high'
    label 'function'

    input:
        path proteins, stageAs: "proteins/*"
        val  min_identity
        val  min_coverage
        val  out_dir

    output:
        path "representatives.faa",    emit: representatives
        path "representatives.faa.gz", emit: compressed
        path "clusters.tsv",           emit: clusters

    script:
        """
        set -euo pipefail
        export LC_ALL=C

        cat proteins/*.proteins.faa > all.faa
        test -s all.faa || { echo "[CLUSTER_PROTEINS] ERROR: no gene was predicted on the contigs" >&2; exit 1; }

        mmseqs easy-linclust all.faa clustered scratch \\
            --min-seq-id ${min_identity / 100} \\
            -c ${min_coverage / 100} \\
            --cov-mode 1 \\
            --kmer-per-seq 80 \\
            --threads ${task.cpus} \\
            -v 2

        sort -k1,1 -k2,2 clustered_cluster.tsv > clusters.tsv
        awk '/^>/ { print \$1; next } { print }' clustered_rep_seq.fasta > representatives.faa
        gzip -c representatives.faa > representatives.faa.gz
        rm -rf all.faa scratch clustered_*
        """

    stub:
        """
        cat proteins/*.proteins.faa > representatives.faa
        gzip -c representatives.faa > representatives.faa.gz
        awk -v OFS='\\t' '/^>/ { print substr(\$1, 2), substr(\$1, 2) }' representatives.faa > clusters.tsv
        """
}
