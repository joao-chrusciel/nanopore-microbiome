process BASECALL {
    label 'gpu'
    label 'dorado'
    tag "${chunk_id}"

    input:
        tuple val(chunk_id), path(pod5_files, stageAs: "pod5/?/*")
        path models_dir
        val  basecall_model
        val  basecall_mods
        val  barcoding_kit
        val  basecall_trim
        val  qscore_thresh
        val  gpu_devices

    output:
        tuple val(chunk_id), path("${chunk_id}.bam"), emit: bam

    script:
        def mods_models = basecall_mods
            ? "--modified-bases-models " + basecall_mods.tokenize(',').collect { mod -> "${models_dir}/${basecall_model}_${mod.trim()}" }.join(',')
            : ""
        """
        set -euo pipefail

        dorado basecaller "${models_dir}/${basecall_model}" pod5/ \\
            --recursive \\
            ${mods_models} \\
            --kit-name "${barcoding_kit}" \\
            --trim "${basecall_trim}" \\
            --min-qscore ${qscore_thresh} \\
            --device "cuda:${gpu_devices}" \\
            > "${chunk_id}.bam"

        samtools quickcheck -u "${chunk_id}.bam" \\
            || { echo "[BASECALL] ERROR: ${chunk_id}.bam is truncated or empty" >&2; exit 1; }
        """

    stub:
        """
        touch "${chunk_id}.bam"
        """
}

process DEMUX {
    publishDir "${params.results_root}/${params.run_id}/basecalling/bam/", mode: params.publish_mode, overwrite: true, pattern: "*.bam"
    publishDir "${params.results_root}/${params.run_id}/basecalling/summaries/", mode: params.publish_mode, overwrite: true, pattern: "*_summary.tsv"
    label 'cpu_mid'
    label 'dorado'
    tag "${chunk_id}"

    input:
        tuple val(chunk_id), path(bam)

    output:
        path "${chunk_id}__*.bam",      emit: bam
        path "${chunk_id}_summary.tsv", emit: summary

    script:
        """
        set -euo pipefail
        export LC_ALL=C
        ulimit -c 0 || true

        dorado summary "${bam}" > "${chunk_id}_summary.tsv"
        dorado demux "${bam}" --no-classify --threads ${task.cpus} --output-dir demux/
        mkdir -p demux

        find demux/ -name '*.bam' | sort > demux_files.txt
        awk -F/ '{ print \$(NF-1) }' demux_files.txt | sort -u > labels.txt

        if [ ! -s labels.txt ]; then
            echo "[DEMUX] ERROR: dorado demux wrote no BAM for ${chunk_id} (no read passed --min-qscore?)" >&2
            exit 1
        fi
        if grep -vqE '^(barcode[0-9]+|unclassified)\$' labels.txt; then
            echo "[DEMUX] ERROR: unexpected demux folder name in ${chunk_id}: \$(grep -vE '^(barcode[0-9]+|unclassified)\$' labels.txt | tr '\\n' ' ')" >&2
            exit 1
        fi

        while IFS= read -r label; do
            awk -F/ -v l="\${label}" '\$(NF-1) == l' demux_files.txt > "\${label}.list"
            samtools view -H "\$(head -n 1 "\${label}.list")" | { grep -v '^@RG' || true; } > "\${label}.header.sam"
            while IFS= read -r f; do
                samtools view -H "\$f" | { grep '^@RG' || true; }
            done < "\${label}.list" | sort -u >> "\${label}.header.sam"
            samtools cat -h "\${label}.header.sam" -b "\${label}.list" -o "${chunk_id}__\${label}.bam"
        done < labels.txt

        rm -rf demux/
        """

    stub:
        """
        touch "${chunk_id}__barcode01.bam" "${chunk_id}__barcode02.bam" "${chunk_id}__barcode05.bam" "${chunk_id}__unclassified.bam"
        printf "filename\\tread_id\\tbarcode_arrangement\\tsequence_length_template\\tmean_qscore_template\\n" > "${chunk_id}_summary.tsv"
        printf "${chunk_id}.bam\\tr1\\tbarcode01\\t3000\\t18.2\\n${chunk_id}.bam\\tr2\\tbarcode05\\t1200\\t12.1\\n" >> "${chunk_id}_summary.tsv"
        """
}
