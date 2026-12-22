process DOWNLOAD_DATABASE_FILE {
    publishDir path: { "${params.databases_root}/${kind}/${name}/" }, mode: 'move', overwrite: true, saveAs: { f -> f.endsWith('.manifest.tsv') ? null : f }
    label 'cpu_low'
    label 'preprocessing'
    tag "${name}:${file_path}"

    input:
        tuple val(kind), val(name), val(file_path), val(url), val(checksum_type), val(checksum)

    output:
        path "${file_path}",        emit: file
        path "*.manifest.tsv",      emit: manifest

    script:
        """
        set -euo pipefail

        mkdir -p "\$(dirname "${file_path}")"
        wget --quiet --tries 0 --retry-connrefused --waitretry=60 --continue -O "${file_path}" "${url}"

        case "${checksum_type}" in
            md5)    echo "${checksum}  ${file_path}" | md5sum --check --status ;;
            sha256) echo "${checksum}  ${file_path}" | sha256sum --check --status ;;
            none)   ;;
            *)      echo "[DOWNLOAD_DATABASE_FILE] ERROR: unknown checksum type '${checksum_type}'" >&2; exit 1 ;;
        esac

        printf "%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n" \\
            "${kind}" "${name}" "${file_path}" "${url}" \\
            "\$(stat -c %s "${file_path}")" "\$(sha256sum "${file_path}" | cut -d ' ' -f 1)" "${checksum_type}" \\
            > "file_${task.index}.manifest.tsv"
        """

    stub:
        """
        mkdir -p "\$(dirname "${file_path}")"
        touch "${file_path}"
        printf "${kind}\\t${name}\\t${file_path}\\t${url}\\t0\\tstub\\t${checksum_type}\\n" > "file_${task.index}.manifest.tsv"
        """
}

process DOWNLOAD_KRAKEN2_TAR {
    publishDir "${params.databases_root}/kraken2/", mode: 'move', overwrite: true, saveAs: { f -> f.endsWith('.manifest.tsv') ? null : f }
    label 'cpu_mid'
    label 'preprocessing'
    tag "${name}"

    input:
        tuple val(kind), val(name), val(file_path), val(url), val(checksum_type), val(checksum)

    output:
        path "${name}/**",     emit: db, type: 'file'
        path "*.manifest.tsv", emit: manifest

    script:
        """
        set -euo pipefail

        wget --quiet --tries 0 --retry-connrefused --waitretry=60 --continue -O "${file_path}" "${url}"
        echo "${checksum}  ${file_path}" | md5sum --check --status

        mkdir -p "${name}"
        tar --no-same-owner -xzf "${file_path}" -C "${name}"
        rm -f "${file_path}"

        find "${name}" -type f | sort | while IFS= read -r f; do
            printf "%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n" \\
                "kraken2" "${name}" "\${f#${name}/}" "${url}" \\
                "\$(stat -c %s "\$f")" "\$(sha256sum "\$f" | cut -d ' ' -f 1)" "md5_of_archive"
        done > "tar_${task.index}.manifest.tsv"
        """

    stub:
        """
        mkdir -p "${name}"
        touch "${name}/hash.k2d" "${name}/names.dmp" "${name}/nodes.dmp"
        printf "kraken2\\t${name}\\thash.k2d\\t${url}\\t0\\tstub\\tmd5_of_archive\\n" > "tar_${task.index}.manifest.tsv"
        """
}

process DOWNLOAD_REFERENCE_TAR {
    publishDir path: { "${params.databases_root}/${kind}/" }, mode: 'move', overwrite: true, saveAs: { f -> f.endsWith('.manifest.tsv') ? null : f }
    label 'cpu_mid'
    label 'preprocessing'
    tag "${name}"

    input:
        tuple val(kind), val(name), val(file_path), val(url), val(checksum_type), val(checksum)

    output:
        path "${name}/**",     emit: db, type: 'file'
        path "*.manifest.tsv", emit: manifest

    script:
        """
        set -euo pipefail

        wget --quiet --tries 0 --retry-connrefused --waitretry=60 --continue -O archive.tar.gz "${url}"

        case "${checksum_type}" in
            md5)    echo "${checksum}  archive.tar.gz" | md5sum --check --status ;;
            sha256) echo "${checksum}  archive.tar.gz" | sha256sum --check --status ;;
            sha256_of_file|none) ;;
            *)      echo "[DOWNLOAD_REFERENCE_TAR] ERROR: unknown checksum type '${checksum_type}'" >&2; exit 1 ;;
        esac

        mkdir "${name}"
        tar --no-same-owner --strip-components=1 -xzf archive.tar.gz -C "${name}"
        rm -f archive.tar.gz

        test -e "${name}/${file_path}" || { echo "[DOWNLOAD_REFERENCE_TAR] ERROR: ${file_path} is not in the archive of ${name}" >&2; exit 1; }
        if [ "${checksum_type}" = sha256_of_file ]; then
            echo "${checksum}  ${name}/${file_path}" | sha256sum --check --status
        fi

        find "${name}" -type f | LC_ALL=C sort > file_list.txt
        if [ "\$(wc -l < file_list.txt)" -gt 1000 ]; then
            printf "%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n" \\
                "${kind}" "${name}" "all files" "${url}" \\
                "\$(du -sb "${name}" | cut -f 1)" \\
                "\$(tr '\\n' '\\0' < file_list.txt | xargs -0 sha256sum | sha256sum | cut -d ' ' -f 1)" "${checksum_type}"
        else
            while IFS= read -r f; do
                printf "%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n" \\
                    "${kind}" "${name}" "\${f#${name}/}" "${url}" \\
                    "\$(stat -c %s "\$f")" "\$(sha256sum "\$f" | cut -d ' ' -f 1)" "${checksum_type}"
            done < file_list.txt
        fi > "reference_${task.index}.manifest.tsv"
        """

    stub:
        """
        mkdir -p "\$(dirname "${name}/${file_path}")"
        touch "${name}/${file_path}"
        printf "${kind}\\t${name}\\t${file_path}\\t${url}\\t0\\tstub\\t${checksum_type}\\n" > "reference_${task.index}.manifest.tsv"
        """
}

process DOWNLOAD_HOST_INDEX {
    publishDir "${params.databases_root}/host/", mode: 'move', overwrite: true, saveAs: { f -> f.endsWith('.manifest.tsv') ? null : f }
    label 'cpu_high'
    label 'preprocessing'
    tag "${name}"

    input:
        tuple val(kind), val(name), val(file_path), val(url), val(checksum_type), val(checksum)

    output:
        path "${name}.fa.gz",  emit: fasta
        path "${name}.mmi",    emit: mmi
        path "*.manifest.tsv", emit: manifest

    script:
        """
        set -euo pipefail

        wget --quiet --tries 0 --retry-connrefused --waitretry=60 --continue -O "${name}.fa.gz" "${url}"
        case "${checksum_type}" in
            md5)    echo "${checksum}  ${name}.fa.gz" | md5sum --check --status ;;
            sha256) echo "${checksum}  ${name}.fa.gz" | sha256sum --check --status ;;
            none)   ;;
            *)      echo "[DOWNLOAD_HOST_INDEX] ERROR: unknown checksum type '${checksum_type}'" >&2; exit 1 ;;
        esac

        minimap2 -x map-ont -t ${task.cpus} -d "${name}.mmi" "${name}.fa.gz"

        for f in "${name}.fa.gz" "${name}.mmi"; do
            printf "%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n" \\
                "host" "${name}" "\$f" "${url}" \\
                "\$(stat -c %s "\$f")" "\$(sha256sum "\$f" | cut -d ' ' -f 1)" "${checksum_type}"
        done > "host_${task.index}.manifest.tsv"
        """

    stub:
        """
        touch "${name}.fa.gz" "${name}.mmi"
        printf "host\\t${name}\\t${name}.mmi\\t${url}\\t0\\tstub\\t${checksum_type}\\n" > "host_${task.index}.manifest.tsv"
        """
}

process DOWNLOAD_DORADO_MODELS {
    publishDir "${params.databases_root}/dorado_models/", mode: 'move', overwrite: true, saveAs: { f -> f.endsWith('.manifest.tsv') ? null : f }
    label 'cpu_low'
    label 'dorado'

    input:
        val models

    output:
        path "dna_*/**",       emit: models, type: 'file'
        path "*.manifest.tsv", emit: manifest

    script:
        def model_list = models.join(' ')
        """
        set -euo pipefail

        for model in ${model_list}; do
            dorado download --model "\$model" --models-directory .
            test -d "\$model" || { echo "[DOWNLOAD_DORADO_MODELS] ERROR: \$model was not downloaded" >&2; exit 1; }
        done

        for model in ${model_list}; do
            printf "%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n" \\
                "dorado_model" "\$model" "\$model/" "dorado download" \\
                "\$(du -sb "\$model" | cut -f 1)" \\
                "\$(find "\$model" -type f -exec sha256sum {} + | sort -k 2 | sha256sum | cut -d ' ' -f 1)" "tree_sha256"
        done > "models_${task.index}.manifest.tsv"
        """

    stub:
        def model_list = models.join(' ')
        """
        for model in ${model_list}; do
            mkdir -p "\$model"
            touch "\$model/config.toml"
            printf "dorado_model\\t\$model\\t\$model/\\tdorado download\\t0\\tstub\\ttree_sha256\\n"
        done > "models_${task.index}.manifest.tsv"
        """
}

process DATABASE_MANIFEST {
    publishDir "${params.databases_root}/", mode: 'copy', overwrite: true
    label 'cpu_low'
    label 'preprocessing'

    input:
        path manifests, stageAs: "manifests/*"
        val  suffix

    output:
        path "db_manifest_${suffix}.tsv", emit: manifest

    script:
        """
        set -euo pipefail

        printf "kind\\tname\\tfile\\tsource\\tbytes\\tsha256\\tupstream_checksum\\n" > "db_manifest_${suffix}.tsv"
        cat manifests/*.manifest.tsv | sort >> "db_manifest_${suffix}.tsv"
        """

    stub:
        """
        printf "kind\\tname\\tfile\\tsource\\tbytes\\tsha256\\tupstream_checksum\\n" > "db_manifest_${suffix}.tsv"
        """
}
