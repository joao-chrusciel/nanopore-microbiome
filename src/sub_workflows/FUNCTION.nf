include { PREDICT_GENES ; CLUSTER_PROTEINS }  from '../modules/genes.nf'
include { ANNOTATE_KO }                       from '../modules/ko_annotation.nf'
include { SEARCH_TARGETS }                    from '../modules/target_genes.nf'
include { MAP_READS as MAP_TO_CONTIGS }       from '../modules/map_reads.nf'
include { GENE_REFERENCE ; GENE_COVERAGE }    from '../modules/gene_abundance.nf'
include { FUNCTION_TABLES }                   from '../modules/function_tables.nf'

workflow FUNCTION {
    take:
        fastq
        contigs
        settings
        kofam_profiles
        ko_list
        contig_to_mag
        target_proteins
        target_kos
        out_dir

    main:
        PREDICT_GENES(contigs)
        CLUSTER_PROTEINS(PREDICT_GENES.out.proteins.collect(), settings.min_cluster_identity, settings.min_cluster_coverage, out_dir)

        chunks = CLUSTER_PROTEINS.out.representatives.splitFasta(by: settings.proteins_per_task, file: true)
        ANNOTATE_KO(chunks, kofam_profiles, ko_list, settings.profile_set)

        target_hits = channel.empty()
        if (target_proteins) {
            SEARCH_TARGETS(CLUSTER_PROTEINS.out.representatives, target_proteins, settings.min_target_identity, settings.min_target_coverage)
            target_hits = SEARCH_TARGETS.out.hits
        }

        GENE_REFERENCE(contigs.map { _set_id, fasta -> fasta }.collect(), PREDICT_GENES.out.genes.collect())
        MAP_TO_CONTIGS(fastq, GENE_REFERENCE.out.fasta.map { fasta -> tuple('contigs', fasta) }, settings.map_preset)
        GENE_COVERAGE(MAP_TO_CONTIGS.out.bam, GENE_REFERENCE.out.genes, settings.min_read_identity)

        FUNCTION_TABLES(
            GENE_REFERENCE.out.genes,
            CLUSTER_PROTEINS.out.clusters,
            ANNOTATE_KO.out.hits.collect(),
            ko_list,
            GENE_COVERAGE.out.table.collect(),
            MAP_TO_CONTIGS.out.metrics.collect(),
            contig_to_mag,
            target_hits.ifEmpty([]),
            target_kos,
            out_dir
        )

    emit:
        summary = FUNCTION_TABLES.out.summary
}
