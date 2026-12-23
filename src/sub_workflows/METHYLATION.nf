include { MAG_REFERENCE }                                                               from '../modules/mag_abundance.nf'
include { ALIGN_MODBAM ; COMMON_THRESHOLDS ; FIND_MOTIFS ; MOTIF_CALLS ; METHYLATION_TABLES } from '../modules/methylation.nf'

workflow METHYLATION {
    take:
        bams
        genomes
        mags
        settings
        out_dir

    main:
        MAG_REFERENCE(genomes.map { _mag, fasta -> fasta }.collect())
        ALIGN_MODBAM(bams, MAG_REFERENCE.out.fasta, settings.map_preset, settings.min_read_identity, settings.filter_percentile, settings.seed)
        COMMON_THRESHOLDS(ALIGN_MODBAM.out.thresholds.collect(), out_dir)

        FIND_MOTIFS(
            genomes,
            ALIGN_MODBAM.out.bams.toSortedList { a, b -> a.name <=> b.name },
            ALIGN_MODBAM.out.indexes.toSortedList { a, b -> a.name <=> b.name },
            COMMON_THRESHOLDS.out.table,
            settings.min_coverage,
            settings.min_sites,
            settings.min_fraction,
            settings.exhaustive_search
        )
        sites = FIND_MOTIFS.out.sites.collectFile(name: 'motif_sites.bed', sort: { table -> table.name })

        MOTIF_CALLS(ALIGN_MODBAM.out.bam, sites.first(), COMMON_THRESHOLDS.out.table, MAG_REFERENCE.out.fasta)

        METHYLATION_TABLES(
            FIND_MOTIFS.out.motifs.collect(),
            FIND_MOTIFS.out.modification.collect(),
            MOTIF_CALLS.out.table.collect(),
            mags,
            settings.min_calls,
            out_dir
        )

    emit:
        motifs = METHYLATION_TABLES.out.motifs
}
