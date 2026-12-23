include { TAXPASTA_TABLES } from '../modules/taxpasta.nf'
include { SYLPH_MERGE }     from '../modules/sylph.nf'
include { READ_ACCOUNTING } from '../modules/read_accounting.nf'

workflow STUDY {
    take:
        kreports
        sylph_mpa
        metrics
        kraken2_taxonomy
        out_dir

    main:
        TAXPASTA_TABLES(kreports.collect(), kraken2_taxonomy, "${out_dir}/tables")
        READ_ACCOUNTING(metrics.collect(), "${out_dir}/reports")

        if (params.enable_sylph.toString().toBoolean()) {
            SYLPH_MERGE(sylph_mpa.collect(), "${out_dir}/tables")
        }

    emit:
        accounts = READ_ACCOUNTING.out.table
}
