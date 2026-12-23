include { KRAKEN2 }                               from '../modules/kraken2.nf'
include { TAXPASTA_TABLES }                       from '../modules/taxpasta.nf'
include { SYLPH_PROFILE ; SYLPH_TAX ; SYLPH_MERGE } from '../modules/sylph.nf'
include { READ_ACCOUNTING }                       from '../modules/read_accounting.nf'
include { MULTIQC }                               from '../modules/multiqc.nf'

workflow PROFILING {
    take:
        fastq
        preprocessing_metrics
        preprocessing_reports
        kraken2_db
        kraken2_taxonomy
        kraken2_confidence
        kraken2_min_hit_groups
        kraken2_memory_mapping
        sylph_db
        sylph_taxonomy_dir
        sylph_taxonomy
        multiqc_config
        out_dir

    main:
        KRAKEN2(fastq, kraken2_db, kraken2_confidence, kraken2_min_hit_groups, kraken2_memory_mapping)
        TAXPASTA_TABLES(KRAKEN2.out.kreport.collect(), kraken2_taxonomy, "${out_dir}/tables")

        sylph_reports = channel.empty()
        if (params.enable_sylph.toString().toBoolean()) {
            SYLPH_PROFILE(fastq, sylph_db)
            SYLPH_TAX(SYLPH_PROFILE.out.profile, sylph_taxonomy_dir, sylph_taxonomy)
            SYLPH_MERGE(SYLPH_TAX.out.mpa.collect(), "${out_dir}/tables")
            sylph_reports = SYLPH_TAX.out.mpa
        }

        READ_ACCOUNTING(preprocessing_metrics.mix(KRAKEN2.out.metrics).collect(), "${out_dir}/reports")

        multiqc_inputs = preprocessing_reports
            .mix(KRAKEN2.out.kreport, sylph_reports, READ_ACCOUNTING.out.multiqc)
            .collect()

        MULTIQC(multiqc_inputs, multiqc_config)

    emit:
        kreports = KRAKEN2.out.kreport
        accounts = READ_ACCOUNTING.out.table
}
