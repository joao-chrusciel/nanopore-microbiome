include { ASSEMBLE ; CONTIG_CATALOGUE }        from '../modules/assembly.nf'
include { MAP_READS as MAP_TO_CATALOGUE }      from '../modules/map_reads.nf'
include { MAP_READS as MAP_TO_COASSEMBLY }     from '../modules/map_reads.nf'
include { MAP_READS as MAP_TO_MAGS }           from '../modules/map_reads.nf'
include { BIN_CONTIGS }                        from '../modules/binning.nf'
include { CHECKM2 ; DEREPLICATE ; RNA_GENES }  from '../modules/mag_quality.nf'
include { GTDBTK_CLASSIFY }                    from '../modules/mag_taxonomy.nf'
include { MAG_REFERENCE ; COVERM }             from '../modules/mag_abundance.nf'
include { MAG_TABLES }                         from '../modules/mag_tables.nf'

workflow MAGS {
    take:
        fastq
        pooled_fastq
        settings
        checkm2_db
        gtdbtk_db
        out_dir

    main:
        ASSEMBLE(fastq.mix(pooled_fastq), settings.min_contig_length, out_dir)
        assembled = ASSEMBLE.out.contigs.branch { set_id, _contigs ->
            pooled: set_id == 'coassembly'
            single: true
        }

        CONTIG_CATALOGUE(assembled.single.map { _set_id, contigs -> contigs }.collect())
        catalogue  = CONTIG_CATALOGUE.out.fasta.map { fasta -> tuple('catalogue', fasta) }
        coassembly = assembled.pooled.first()

        MAP_TO_CATALOGUE(fastq, catalogue, settings.map_preset)
        MAP_TO_COASSEMBLY(fastq, coassembly, settings.map_preset)

        catalogue_bams  = MAP_TO_CATALOGUE.out.bam.map { _sample, bam -> bam }.toSortedList { a, b -> a.name <=> b.name }.map { bams -> [bams] }
        coassembly_bams = MAP_TO_COASSEMBLY.out.bam.map { _sample, bam -> bam }.toSortedList { a, b -> a.name <=> b.name }.filter { bams -> bams.size() > 0 }.map { bams -> [bams] }

        to_bin = catalogue
            .map { _name, fasta -> tuple('samples', 'multi_easy_bin', fasta) }
            .combine(catalogue_bams)
            .mix(coassembly.map { _name, fasta -> tuple('coassembly', 'single_easy_bin', fasta) }.combine(coassembly_bams))

        BIN_CONTIGS(to_bin, settings.min_binning_length, settings.min_bin_kb, settings.seed)

        bins = BIN_CONTIGS.out.bins.collect()
        CHECKM2(bins, checkm2_db, settings.checkm2_low_memory)
        DEREPLICATE(bins, CHECKM2.out.report, settings.min_completeness, settings.max_contamination, settings.ani, out_dir)
        RNA_GENES(bins, DEREPLICATE.out.clusters)

        genomes = DEREPLICATE.out.genomes.collect()

        taxonomy = channel.empty()
        if (params.enable_gtdbtk.toString().toBoolean()) {
            GTDBTK_CLASSIFY(genomes, gtdbtk_db, settings.gtdbtk_memory, out_dir)
            taxonomy = GTDBTK_CLASSIFY.out.summary
        }

        MAG_REFERENCE(genomes)
        MAP_TO_MAGS(fastq, MAG_REFERENCE.out.fasta.map { fasta -> tuple('mags', fasta) }, settings.map_preset)
        COVERM(MAP_TO_MAGS.out.bam, genomes, settings.min_read_identity, settings.min_read_aligned)

        MAG_TABLES(
            CHECKM2.out.report,
            DEREPLICATE.out.clusters,
            RNA_GENES.out.table,
            genomes.ifEmpty([]),
            taxonomy.ifEmpty([]),
            COVERM.out.table.collect().ifEmpty([]),
            out_dir
        )

        ASSEMBLE.out.metrics.collectFile(name: 'assembly_summary.tsv', storeDir: "${out_dir}/reports", keepHeader: true, sort: { table -> table.name })
        MAP_TO_CATALOGUE.out.metrics
            .mix(MAP_TO_COASSEMBLY.out.metrics, MAP_TO_MAGS.out.metrics)
            .collectFile(name: 'mapping_summary.tsv', storeDir: "${out_dir}/reports", keepHeader: true, sort: { table -> table.name })

    emit:
        genomes = genomes
        mags    = MAG_TABLES.out.mags
}
