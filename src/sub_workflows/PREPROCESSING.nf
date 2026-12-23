include { BARCODE_REPORT }                          from '../modules/barcode_report.nf'
include { MERGE_DEDUP ; CROSS_SAMPLE_DUPLICATES }   from '../modules/merge_dedup.nf'
include { READ_STATS as READ_STATS_RAW }            from '../modules/read_stats.nf'
include { READ_STATS as READ_STATS_CLEAN }          from '../modules/read_stats.nf'
include { HOST_DEPLETION }                          from '../modules/host_depletion.nf'
include { FILTER_READS }                            from '../modules/filter_reads.nf'
include { NANOPLOT }                                from '../modules/nanoplot.nf'
include { READ_ACCOUNTING }                         from '../modules/read_accounting.nf'

workflow PREPROCESSING {
    take:
        chunk_bams
        summaries
        samples
        expected_barcodes
        host_index
        deacon_index
        min_read_length
        min_read_qscore
        run_id
        out_dir

    main:
        BARCODE_REPORT(summaries.collect(), expected_barcodes, run_id)

        bams_by_barcode = chunk_bams
            .map { bam -> tuple(bam.baseName.split('__')[-1], bam) }

        barcode_to_sample = samples
            .map { row -> tuple(row.barcode, row.sample_id) }

        if (params.keep_unclassified.toString().toBoolean()) {
            barcode_to_sample = barcode_to_sample.mix(channel.of(tuple('unclassified', "${params.run_id}_unclassified")))
        }

        per_sample = bams_by_barcode
            .combine(barcode_to_sample, by: 0)
            .map { barcode, bam, sample_id -> tuple(sample_id, barcode, bam) }
            .groupTuple(by: 0)
            .map { sample_id, barcodes, bams -> tuple(sample_id, barcodes.unique().sort().join(','), bams.sort { bam -> bam.name }) }

        MERGE_DEDUP(per_sample, run_id)
        CROSS_SAMPLE_DUPLICATES(MERGE_DEDUP.out.read_ids.collect())

        READ_STATS_RAW(MERGE_DEDUP.out.bam, '2_raw')
        HOST_DEPLETION(MERGE_DEDUP.out.bam, host_index, deacon_index)
        FILTER_READS(MERGE_DEDUP.out.bam.join(HOST_DEPLETION.out.keep_ids), min_read_length, min_read_qscore)

        clean_bams = FILTER_READS.out.bam
            .map { sample_id, bam, _n_clean -> tuple(sample_id, bam) }

        READ_STATS_CLEAN(clean_bams, '4_clean')

        if (params.enable_nanoplot.toString().toBoolean()) {
            NANOPLOT(
                FILTER_READS.out.bam
                    .filter { _sample_id, _bam, n_clean -> n_clean.toInteger() > 0 }
                    .map { sample_id, bam, _n_clean -> tuple(sample_id, bam) }
            )
        }

        metrics = MERGE_DEDUP.out.metrics
            .mix(READ_STATS_RAW.out.metrics, HOST_DEPLETION.out.metrics, READ_STATS_CLEAN.out.metrics)
            .collect()

        READ_ACCOUNTING(metrics, out_dir)

    emit:
        fastq    = FILTER_READS.out.fastq
        bam      = clean_bams
        accounts = READ_ACCOUNTING.out.table
}
