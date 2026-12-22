include { DOWNLOAD_DATABASE_FILE ; DOWNLOAD_KRAKEN2_TAR ; DOWNLOAD_REFERENCE_TAR ; DOWNLOAD_HOST_INDEX ; DOWNLOAD_DORADO_MODELS ; DATABASE_MANIFEST } from '../modules/databases.nf'

workflow DATABASES {
    take:
        catalog_rows
        dorado_models
        suffix

    main:
        files_ch = catalog_rows.filter { row -> row[0] in ['kraken2', 'sylph', 'sylph_taxonomy', 'deacon', 'kofam_list'] }
        tar_ch   = catalog_rows.filter { row -> row[0] == 'kraken2_tar' }
        ref_ch   = catalog_rows.filter { row -> row[0] in ['checkm2', 'gtdbtk', 'kofam'] }
        host_ch  = catalog_rows.filter { row -> row[0] == 'host' }

        DOWNLOAD_DATABASE_FILE(files_ch)
        DOWNLOAD_KRAKEN2_TAR(tar_ch)
        DOWNLOAD_REFERENCE_TAR(ref_ch)
        DOWNLOAD_HOST_INDEX(host_ch)
        DOWNLOAD_DORADO_MODELS(dorado_models.filter { models -> models.size() > 0 })

        manifests = DOWNLOAD_DATABASE_FILE.out.manifest
            .mix(DOWNLOAD_KRAKEN2_TAR.out.manifest, DOWNLOAD_REFERENCE_TAR.out.manifest, DOWNLOAD_HOST_INDEX.out.manifest, DOWNLOAD_DORADO_MODELS.out.manifest)
            .collect()

        DATABASE_MANIFEST(manifests, suffix)

    emit:
        manifest = DATABASE_MANIFEST.out.manifest
}
