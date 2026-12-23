include { DATABASES }     from './sub_workflows/DATABASES.nf'
include { BASECALLING }   from './sub_workflows/BASECALLING.nf'
include { PREPROCESSING } from './sub_workflows/PREPROCESSING.nf'
include { PROFILING }     from './sub_workflows/PROFILING.nf'
include { STUDY }         from './sub_workflows/STUDY.nf'
include { MAGS }          from './sub_workflows/MAGS.nf'
include { FUNCTION }      from './sub_workflows/FUNCTION.nf'
include { METHYLATION }   from './sub_workflows/METHYLATION.nf'

def readSamplesheet(String sheet_path) {
    def lines = file(sheet_path, checkIfExists: true).text
        .replaceFirst('^\uFEFF', '')
        .readLines()
        .findAll { line -> line.trim() }

    def header = lines[0].split(',').collect { value -> value.trim() }
    def missing = ['run_id', 'barcode', 'sample_id'].findAll { column -> !(column in header) }
    if (missing) {
        error "Samplesheet ${sheet_path} is missing the column(s): ${missing.join(', ')}"
    }

    def rows = lines.drop(1).withIndex().collect { line, index ->
        def values = line.split(',', -1).collect { value -> value.trim() }
        if (values.size() != header.size()) {
            error "Samplesheet ${sheet_path}, line ${index + 2}: expected ${header.size()} columns, found ${values.size()}"
        }
        [header, values].transpose().collectEntries()
    }

    rows.each { row ->
        if (!(row.barcode ==~ /barcode[0-9]{2}/)) {
            error "Samplesheet: barcode '${row.barcode}' must look like barcode09"
        }
        if (!(row.sample_id ==~ /[A-Za-z][A-Za-z0-9_-]*/) || row.sample_id == 'unclassified') {
            error "Samplesheet: sample_id '${row.sample_id}' must start with a letter and use only letters, numbers, '_' or '-'"
        }
        if ('group' in header && !(row.group ==~ /[A-Za-z0-9][A-Za-z0-9_.-]*/)) {
            error "Samplesheet: group '${row.group}' of sample ${row.sample_id} must start with a letter or number and use only letters, numbers, '_', '.' or '-'; fill the group of every row or leave the column out"
        }
    }

    def groups_per_sample = rows.groupBy { row -> row.sample_id }.collectEntries { sample, sample_rows -> [sample, sample_rows.collect { row -> row.group }.unique()] }
    def mixed_groups = groups_per_sample.findAll { _sample, groups -> groups.size() > 1 }.keySet()
    if ('group' in header && mixed_groups) {
        error "Samplesheet: sample_id values with more than one group: ${mixed_groups.join(', ')}"
    }

    def pairs = rows.collect { row -> "${row.run_id}:${row.barcode}".toString() }
    def repeated_pairs = pairs.findAll { pair -> pairs.count(pair) > 1 }.unique()
    if (repeated_pairs) {
        error "Samplesheet: run_id and barcode pairs appear more than once: ${repeated_pairs.join(', ')}"
    }

    def runs_per_sample = rows.groupBy { row -> row.sample_id }.collectEntries { sample, sample_rows -> [sample, sample_rows.collect { row -> row.run_id }.unique()] }
    def split_samples = runs_per_sample.findAll { _sample, runs -> runs.size() > 1 }.keySet()
    if (split_samples) {
        error "Samplesheet: sample_id values used in more than one run_id: ${split_samples.join(', ')}"
    }

    return rows
}

def requireRunId() {
    if (!params.run_id) {
        error "--step ${params.step} needs --run_id (one library loading on one flow cell, or a flow cell with its reloads, e.g. run01)"
    }
}

def databaseOnDisk(Map row) {
    def root = params.databases_root
    if (row.kind == 'host') {
        return file("${root}/host/${row.name}.mmi").exists() && file("${root}/host/${row.name}.fa.gz").exists()
    }
    if (row.kind == 'kraken2_tar') {
        return ['hash.k2d', 'opts.k2d', 'taxo.k2d'].every { name -> file("${root}/kraken2/${row.name}/${name}").exists() }
    }
    return file("${root}/${row.kind}/${row.name}/${row.file}").exists()
}

def studyDesign(List samples) {
    def runs   = samples.collect { s -> s.run_id }.unique().sort()
    def groups = samples.collect { s -> s.group }.unique().sort()
    def counts = runs.collectMany { run -> groups.collect { group -> [run, group, samples.count { s -> s.run_id == run && s.group == group }] } }
    def notes  = []
    if (groups.size() < 2 || runs.size() < 2) {
        notes << "Design check skipped: the study has ${groups.size()} group(s) in ${runs.size()} run(s), so group and run cannot be confounded."
        return [counts: counts, warnings: [], notes: notes]
    }
    def groups_in_run = runs.collectEntries { run -> [run, groups.findAll { group -> counts.any { c -> c[0] == run && c[1] == group && c[2] > 0 } }] }
    def runs_of_group = groups.collectEntries { group -> [group, runs.findAll { run -> group in groups_in_run[run] }] }
    def warnings = []
    if (runs.every { run -> groups_in_run[run].size() == 1 }) {
        warnings << "Group and run are fully confounded: every run holds samples of a single group, so a difference between groups cannot be told apart from a difference between runs."
    } else {
        groups.findAll { group -> runs_of_group[group].size() == 1 }.each { group ->
            warnings << "Group ${group} is in a single run (${runs_of_group[group][0]}), so its difference from the other groups cannot be told apart from the effect of that run."
        }
        runs.findAll { run -> groups_in_run[run].size() < groups.size() }.each { run ->
            warnings << "Run ${run} has no sample of group(s) ${(groups - groups_in_run[run]).join(', ')}."
        }
    }
    return [counts: counts, warnings: warnings, notes: notes]
}

def readRunManifest(String run_dir) {
    def manifest = file("${run_dir}/preprocessing/reports/read_accounting.tsv")
    if (!manifest.exists()) {
        error "Missing ${manifest}; run --step preprocessing for this run first"
    }
    def lines     = manifest.readLines().findAll { line -> line.trim() }
    def header    = lines[0].split('\t').toList()
    def clean_col = header.indexOf('clean_reads')
    def rows      = lines.drop(1).collect { line -> line.split('\t', -1).toList() }
    def profiled  = rows.findAll { fields -> clean_col < 0 || (fields[clean_col] ==~ /[0-9]+/ && fields[clean_col].toLong() > 0) }
    return [all: rows.collect { fields -> fields[0] }, profiled: profiled.collect { fields -> fields[0] }]
}

def reportsFolder() {
    // workflow.session is not among the documented workflow fields, so a Nextflow release without it skips the check
    try {
        def trace_file = workflow.session.config.navigate('trace.file')
        return trace_file ? file(trace_file.toString()).toAbsolutePath().normalize().parent : null
    } catch (Exception _e) {
        return null
    }
}

def sampleName(file_path) {
    return file_path.name.replaceFirst(/(\.metrics_.+|\.fastq\.gz|\.clean\.bam|\.kreport|\.sylphmpa|\.hostile\.json|\.(raw|clean)\.seqkit\.tsv|_NanoStats\.txt)$/, '')
}

def keepSamples(List file_list, List samples, String what) {
    def stale = file_list.collect { f -> sampleName(f) }.findAll { name -> !(name in samples) }.unique()
    if (stale) {
        log.warn "Ignoring ${what} of sample(s) not in the latest preprocessing run: ${stale.join(', ')}"
    }
    return file_list.findAll { f -> sampleName(f) in samples }
}

def cleanFastq(List<String> runs) {
    def fastq_files = runs.collectMany { run ->
        def manifest = readRunManifest("${params.results_root}/${run}")
        def clean    = keepSamples(files("${params.results_root}/${run}/preprocessing/fastq_clean/*.fastq.gz"), manifest.profiled, "clean FASTQ files of ${run}")
        def missing  = manifest.profiled - clean.collect { fq -> sampleName(fq) }
        if (missing) {
            error "Clean FASTQ missing for sample(s) ${missing.join(', ')} in ${params.results_root}/${run}/preprocessing/fastq_clean"
        }
        clean
    }
    def names    = fastq_files.collect { fq -> sampleName(fq) }
    def repeated = names.findAll { name -> names.count(name) > 1 }.unique()
    if (repeated) {
        error "Sample names repeat across runs and cannot be combined: ${repeated.join(', ')}"
    }
    if (!names) {
        error "No clean FASTQ found for run(s) ${runs.join(', ')}. Run --step preprocessing for them first."
    }
    return fastq_files.sort { fq -> fq.name }
}

workflow {
    def tested_nextflow = ['26.10.7', '26.10.8']
    if (!(nextflow.version.toString() in tested_nextflow)) {
        log.warn "This pipeline was tested on Nextflow ${tested_nextflow.join(' and ')}, and this run uses ${nextflow.version}. To run on a tested release, start the command with NXF_VER=26.10.7 (Nextflow downloads that release once and leaves the installed one unchanged)."
    }

    def steps = ['databases', 'basecalling', 'preprocessing', 'profiling', 'study', 'mags', 'function', 'methylation']
    if (!(params.step in steps)) {
        error "Set --step to one of: ${steps.join(', ')}. See README.md (Usage)."
    }

    def reports_dir  = reportsFolder()
    def expected_dir = file("${params.results_root}/pipeline_info").toAbsolutePath().normalize()
    if (reports_dir && reports_dir != expected_dir) {
        log.warn "The Nextflow trace, report and timeline of this run go to ${reports_dir}, not to ${expected_dir}. Nextflow builds their paths when it reads src/nextflow.config, before any config file given with -c, so a results_root set in such a file moves the step outputs but not these reports. Give --results_root on the command line or in the -params-file to keep them together (see docs/parameters.md, Precedence of values)."
    }

    def run_root           = "${params.results_root}/${params.run_id}"
    def models_dir         = params.models_dir ?: "${params.databases_root}/dorado_models"
    def kraken2_db         = params.kraken2_db ?: "${params.databases_root}/kraken2/${params.kraken2_db_name}"
    def kraken2_taxonomy   = params.kraken2_taxonomy ?: (file("${kraken2_db}/taxonomy").exists() ? "${kraken2_db}/taxonomy" : kraken2_db)
    def host_index         = params.host_index ?: "${params.databases_root}/host/${params.host_name}.mmi"
    def deacon_index       = params.host_deacon_index ?: (params.host_deacon_name ? "${params.databases_root}/deacon/${params.host_deacon_name}/${params.host_deacon_name}.k31w15.idx" : null)
    def sylph_db           = params.sylph_db ?: "${params.databases_root}/sylph/${params.sylph_db_name}/${params.sylph_db_name}.syl2db"
    def sylph_taxonomy_dir = params.sylph_taxonomy_dir ?: "${params.databases_root}/sylph_taxonomy/${params.sylph_taxonomy}"
    def checkm2_db         = params.checkm2_db ?: "${params.databases_root}/checkm2/${params.checkm2_db_name}"
    def gtdbtk_db          = params.gtdbtk_db ?: "${params.databases_root}/gtdbtk/${params.gtdbtk_db_name}"
    def kofam_db           = params.kofam_db ?: "${params.databases_root}/kofam/${params.kofam_db_name}"
    def kofam_list         = params.kofam_list ?: "${params.databases_root}/kofam_list/${params.kofam_db_name}/ko_list.gz"
    def mods_models        = params.basecall_mods ? params.basecall_mods.tokenize(',').collect { mod -> "${params.basecall_model}_${mod.trim()}".toString() } : []

    if (params.step == 'databases') {
        log.info """
        ===============================================================
        DATABASES - download and verify references
        ===============================================================
        requested groups                : ${params.databases}
        databases root                  : ${params.databases_root}
        catalog                         : ${params.database_catalog}
        dorado models                   : ${([params.basecall_model] + mods_models).join(', ')}
        kraken2 database                : ${params.kraken2_db_name}
        sylph database / taxonomy       : ${params.sylph_db_name} / ${params.sylph_taxonomy}
        host index                      : ${params.host_name}
        deacon index (optional)         : ${params.host_deacon_name ?: 'none'}
        checkm2 database (mags)         : ${params.checkm2_db_name}
        gtdb-tk reference (mags)        : ${params.gtdbtk_db_name}
        kofam profiles (function)       : ${params.kofam_db_name}
        ===============================================================
        """.stripIndent()

        def groups         = params.databases.tokenize(',').collect { group -> group.trim() }
        def allowed_groups = ['dorado_models', 'kraken2', 'sylph', 'host', 'checkm2', 'gtdbtk', 'kofam']
        def unknown_groups = groups - allowed_groups
        if (!groups || unknown_groups) {
            error "--databases must list one or more of ${allowed_groups.join(', ')}, separated by commas; got '${params.databases}'"
        }
        def catalog = file(params.database_catalog, checkIfExists: true).splitCsv(header: true, sep: '\t')
        def wanted  = []
        if ('kraken2' in groups) {
            wanted << [kinds: ['kraken2', 'kraken2_tar'], name: params.kraken2_db_name]
        }
        if ('sylph' in groups) {
            wanted << [kinds: ['sylph'], name: params.sylph_db_name]
            wanted << [kinds: ['sylph_taxonomy'], name: params.sylph_taxonomy]
        }
        if ('host' in groups) {
            wanted << [kinds: ['host'], name: params.host_name]
            if (params.host_deacon_name) {
                wanted << [kinds: ['deacon'], name: params.host_deacon_name]
            }
        }

        if ('checkm2' in groups) {
            wanted << [kinds: ['checkm2'], name: params.checkm2_db_name]
        }
        if ('gtdbtk' in groups) {
            wanted << [kinds: ['gtdbtk'], name: params.gtdbtk_db_name]
        }
        if ('kofam' in groups) {
            wanted << [kinds: ['kofam', 'kofam_list'], name: params.kofam_db_name]
        }

        def selected = []
        wanted.each { item ->
            def rows = catalog.findAll { row -> row.kind in item.kinds && row.name == item.name }
            if (!rows) {
                error "Database '${item.name}' (${item.kinds.join('/')}) is not in ${params.database_catalog}; add a row for it (see docs/databases.md)"
            }
            selected.addAll(rows)
        }

        def present = selected.findAll { row -> databaseOnDisk(row) }
        present.each { row ->
            log.info "Already in ${params.databases_root}, not downloaded again: ${row.kind}/${row.name}/${row.file}"
        }

        def wanted_models = 'dorado_models' in groups ? [params.basecall_model] + mods_models : []
        def models_present = wanted_models.findAll { model -> file("${params.databases_root}/dorado_models/${model}").exists() }
        models_present.each { model ->
            log.info "Already in ${params.databases_root}, not downloaded again: dorado_models/${model}"
        }

        def catalog_rows = channel.fromList(selected - present)
            .map { row -> tuple(row.kind, row.name, row.file, row.url, row.checksum_type, row.checksum ?: '') }
        def dorado_models = channel.value(wanted_models - models_present)

        DATABASES(catalog_rows, dorado_models, params.trace_report_suffix)
    }

    if (params.step == 'basecalling') {
        requireRunId()
        def pod5_path = params.pod5_path ?: "${params.data_root}/raw/${params.run_id}"

        log.info """
        ===============================================================
        BASECALLING - POD5 to per-barcode BAM
        ===============================================================
        run id                          : ${params.run_id}
        POD5 directory                  : ${pod5_path}
        POD5 files per basecalling task : ${params.pod5_batch_size}
        dorado model                    : ${params.basecall_model}
        modified base models            : ${mods_models ? mods_models.join(', ') : 'none'}
        models directory                : ${models_dir}
        barcoding kit                   : ${params.barcoding_kit}
        trimming                        : ${params.basecall_trim}
        minimum mean qscore             : ${params.qscore_thresh}
        GPU devices                     : cuda:${params.gpu_devices}
        output directory                : ${run_root}/basecalling
        ===============================================================
        """.stripIndent()

        def pod5_batches = channel.fromPath("${pod5_path}/**.pod5", checkIfExists: true)
            .toSortedList { a, b -> a.toString() <=> b.toString() }
            .flatMap { pod5_files ->
                def batches      = pod5_files.collate(params.pod5_batch_size as Integer)
                def ids          = batches.collect { batch -> "${batch[0].parent.name}_${batch[0].simpleName}".toString() }
                def repeated_ids = ids.findAll { id -> ids.count(id) > 1 }.unique()
                if (repeated_ids) {
                    error "Basecalling batch names repeat under ${pod5_path}: ${repeated_ids.join(', ')}. Two batches start with files of the same name in folders of the same name, and their BAMs would overwrite each other (see docs/pipeline_notes.md#basecall)"
                }
                batches
            }
            .map { batch -> tuple("${batch[0].parent.name}_${batch[0].simpleName}".toString(), batch) }

        BASECALLING(
            pod5_batches,
            file(models_dir, checkIfExists: true),
            params.basecall_model,
            params.basecall_mods ?: '',
            params.barcoding_kit,
            params.basecall_trim,
            params.qscore_thresh,
            params.gpu_devices
        )
    }

    if (params.step == 'preprocessing') {
        requireRunId()
        if (!params.samplesheet) {
            error "--step preprocessing needs --samplesheet (columns run_id,barcode,sample_id)"
        }
        def run_rows = readSamplesheet(params.samplesheet).findAll { row -> row.run_id == params.run_id }
        if (!run_rows) {
            error "No row of ${params.samplesheet} has run_id '${params.run_id}'"
        }

        def bam_barcodes     = files("${run_root}/basecalling/bam/*__*.bam").collect { bam -> bam.baseName.split('__')[-1] }.unique()
        def rows_without_bam = run_rows.findAll { row -> !(row.barcode in bam_barcodes) }
        if (rows_without_bam.size() == run_rows.size()) {
            error "No basecalling BAM in ${run_root}/basecalling/bam matches a barcode of run ${params.run_id} in ${params.samplesheet} (barcodes found: ${bam_barcodes ? bam_barcodes.sort().join(', ') : 'none'})"
        }
        rows_without_bam.each { row ->
            log.warn "Samplesheet barcode ${row.barcode} (sample ${row.sample_id}) has no basecalling BAM; the sample is left out (status 'missing' in barcode_counts.tsv)"
        }

        log.info """
        ===============================================================
        PREPROCESSING - merge, deduplicate, deplete host, filter
        ===============================================================
        run id                          : ${params.run_id}
        samples in this run             : ${run_rows.size()}
        samplesheet                     : ${params.samplesheet}
        keep unclassified reads         : ${params.keep_unclassified}
        host index                      : ${host_index}
        second host pass (Deacon)       : ${deacon_index ?: 'none'}
        minimum read length (bp)        : ${params.min_read_length}
        minimum mean qscore (dorado qs) : ${params.min_read_qscore}
        NanoPlot reports                : ${params.enable_nanoplot}
        output directory                : ${run_root}/preprocessing
        ===============================================================
        """.stripIndent()

        def samples           = channel.fromList(run_rows)
        def expected_barcodes = channel.fromList(run_rows)
            .map { row -> "${row.barcode}\t${row.sample_id}".toString() }
            .collectFile(name: 'expected_barcodes.tsv', newLine: true, sort: true)
        def chunk_bams        = channel.fromPath("${run_root}/basecalling/bam/*__*.bam", checkIfExists: true)
        def summaries         = channel.fromPath("${run_root}/basecalling/summaries/*_summary.tsv", checkIfExists: true)

        PREPROCESSING(
            chunk_bams,
            summaries,
            samples,
            expected_barcodes,
            file(host_index, checkIfExists: true),
            deacon_index ? file(deacon_index, checkIfExists: true) : [],
            params.min_read_length,
            params.min_read_qscore,
            params.run_id,
            "${run_root}/preprocessing/reports"
        )
    }

    if (params.step == 'profiling') {
        requireRunId()

        log.info """
        ===============================================================
        PROFILING - taxonomic counts, cross-check and report
        ===============================================================
        run id                          : ${params.run_id}
        kraken2 database                : ${kraken2_db}
        kraken2 taxonomy                : ${kraken2_taxonomy}
        kraken2 confidence              : ${params.kraken2_confidence}
        kraken2 minimum hit groups      : ${params.kraken2_min_hit_groups}
        kraken2 memory mapping          : ${params.kraken2_memory_mapping}
        sylph cross-check               : ${params.enable_sylph}
        sylph database                  : ${params.enable_sylph.toString().toBoolean() ? sylph_db : 'not used'}
        sylph taxonomy                  : ${params.enable_sylph.toString().toBoolean() ? params.sylph_taxonomy : 'not used'}
        output directory                : ${run_root}/profiling
        ===============================================================
        """.stripIndent()

        def manifest    = readRunManifest(run_root)
        def fastq_files = keepSamples(files("${run_root}/preprocessing/fastq_clean/*.fastq.gz"), manifest.profiled, 'clean FASTQ files')
        def no_fastq    = manifest.profiled.findAll { name -> !(name in fastq_files.collect { fq -> sampleName(fq) }) }
        if (no_fastq) {
            error "Clean FASTQ missing for sample(s) ${no_fastq.join(', ')} in ${run_root}/preprocessing/fastq_clean"
        }
        if (manifest.all.size() > manifest.profiled.size()) {
            log.warn "Sample(s) with no read left after filtering, not profiled: ${(manifest.all - manifest.profiled).join(', ')}"
        }

        def fastq                 = channel.fromList(fastq_files).map { fq -> tuple(sampleName(fq), fq) }
        def preprocessing_metrics = channel.fromList(keepSamples(files("${run_root}/preprocessing/metrics/*.metrics_*.tsv"), manifest.all, 'metrics files'))
        def report_groups = [
            keepSamples(files("${run_root}/preprocessing/read_stats/*.seqkit.tsv"), manifest.all, 'read statistics'),
            keepSamples(files("${run_root}/preprocessing/host_depletion/*.hostile.json"), manifest.all, 'Hostile reports'),
            keepSamples(files("${run_root}/preprocessing/nanoplot/*_NanoStats.txt"), manifest.all, 'NanoPlot statistics'),
            files("${run_root}/preprocessing/reports/barcode_counts_mqc.tsv")
        ]
        def preprocessing_reports = channel.fromList(report_groups.collectMany { group -> group })

        PROFILING(
            fastq,
            preprocessing_metrics,
            preprocessing_reports,
            file(kraken2_db, checkIfExists: true),
            file(kraken2_taxonomy, checkIfExists: true),
            params.kraken2_confidence,
            params.kraken2_min_hit_groups,
            params.kraken2_memory_mapping.toString().toBoolean(),
            params.enable_sylph.toString().toBoolean() ? file(sylph_db, checkIfExists: true) : [],
            params.enable_sylph.toString().toBoolean() ? file(sylph_taxonomy_dir, checkIfExists: true) : [],
            params.sylph_taxonomy,
            file(params.multiqc_config, checkIfExists: true),
            "${run_root}/profiling"
        )
    }

    if (params.step == 'study') {
        if (!params.study_runs) {
            error "--step study needs --study_runs with the run ids to combine, e.g. --study_runs run01,run02"
        }
        def runs    = params.study_runs.tokenize(',').collect { run -> run.trim() }
        def out_dir = "${params.results_root}/study_${params.project_name}"

        def manifests     = runs.collectEntries { run -> [run, readRunManifest("${params.results_root}/${run}")] }
        def kreport_files = runs.collectMany { run -> keepSamples(files("${params.results_root}/${run}/profiling/kraken2/*.kreport"), manifests[run].all, "Kraken2 reports of ${run}") }
        def names         = kreport_files.collect { kreport -> kreport.name }
        def repeated      = names.findAll { name -> names.count(name) > 1 }.unique()
        if (repeated) {
            error "Sample names repeat across runs and cannot be merged: ${repeated.join(', ')}"
        }
        def empty_runs = runs.findAll { run -> !kreport_files.any { kreport -> kreport.toString().contains("/${run}/profiling/") } }
        if (empty_runs) {
            error "No Kraken2 report found for run(s): ${empty_runs.join(', ')}. Run --step profiling for them first."
        }

        log.info """
        ===============================================================
        STUDY - merge count tables across runs
        ===============================================================
        runs                            : ${runs.join(', ')}
        samples                         : ${kreport_files.size()}
        kraken2 taxonomy                : ${kraken2_taxonomy}
        sylph tables                    : ${params.enable_sylph}
        output directory                : ${out_dir}
        ===============================================================
        """.stripIndent()

        def metrics = channel.fromList(runs.collectMany { run ->
            def run_metrics = [
                files("${params.results_root}/${run}/preprocessing/metrics/*.metrics_*.tsv"),
                files("${params.results_root}/${run}/profiling/metrics/*.metrics_*.tsv")
            ].collectMany { group -> group }
            keepSamples(run_metrics, manifests[run].all, "metrics files of ${run}")
        })
        def sylph_mpa = channel.fromList(runs.collectMany { run ->
            keepSamples(files("${params.results_root}/${run}/profiling/sylph/*.sylphmpa"), manifests[run].all, "sylph profiles of ${run}")
        })

        if (params.samplesheet) {
            def merged_samples = runs.collectMany { run -> manifests[run].all.collect { sample -> [sample_id: sample, run_id: run] } }
            def sheet_rows     = readSamplesheet(params.samplesheet).findAll { row -> row.run_id in runs }
            def has_group      = sheet_rows && sheet_rows[0].containsKey('group')
            def group_of       = sheet_rows.collectEntries { row -> [row.sample_id, has_group ? row.group : 'NA'] }
            def not_in_sheet   = merged_samples.findAll { s -> !group_of.containsKey(s.sample_id) }.collect { s -> s.sample_id }
            if (not_in_sheet) {
                log.warn "Samples in the merged runs but not in ${params.samplesheet}, left out of the design table: ${not_in_sheet.join(', ')}"
            }
            def samples = merged_samples.findAll { s -> group_of.containsKey(s.sample_id) }.collect { s -> s + [group: group_of[s.sample_id]] }
            def sample_lines = ["sample_id\trun_id\tgroup"] + samples.collect { s -> "${s.sample_id}\t${s.run_id}\t${s.group}".toString() }
            channel.of(sample_lines.join('\n') + '\n').collectFile(name: 'samples.tsv', storeDir: "${out_dir}/design")
            if (has_group) {
                def design = studyDesign(samples)
                def design_lines = ["run_id\tgroup\tsamples"] + design.counts.collect { c -> "${c[0]}\t${c[1]}\t${c[2]}".toString() }
                channel.of(design_lines.join('\n') + '\n').collectFile(name: 'design_table.tsv', storeDir: "${out_dir}/design")
                design.notes.each { note -> log.info note }
                design.warnings.each { warning -> log.warn "Study design: ${warning}" }
                def check_lines = design.warnings ?: (design.notes ?: ["No design warning: every group is in more than one run and every run has samples of every group."])
                channel.of(check_lines.join('\n') + '\n').collectFile(name: 'design_check.txt', storeDir: "${out_dir}/design")
            } else {
                log.info "The samplesheet has no group column, so the study step writes the sample table without a design check."
            }
        } else {
            log.info "No --samplesheet given, so the study step writes no sample table and no design check."
        }

        STUDY(
            channel.fromList(kreport_files),
            sylph_mpa,
            metrics,
            file(kraken2_taxonomy, checkIfExists: true),
            out_dir
        )
    }

    if (params.step == 'mags') {
        if (!params.study_runs) {
            error "--step mags needs --study_runs with the run ids to combine, e.g. --study_runs run01,run02"
        }
        def runs    = params.study_runs.tokenize(',').collect { run -> run.trim() }
        def out_dir = "${params.results_root}/study_${params.project_name}/mags"

        def fastq_files = cleanFastq(runs)
        def names       = fastq_files.collect { fq -> sampleName(fq) }
        if ('coassembly' in names) {
            error "The sample name 'coassembly' is reserved for the pooled assembly; rename the sample or set --enable_coassembly false"
        }

        log.info """
        ===============================================================
        MAGS - assemble, bin and quantify genomes across runs
        ===============================================================
        runs                            : ${runs.join(', ')}
        samples                         : ${names.size()}
        pooled co-assembly              : ${params.enable_coassembly}
        minimum contig length (bp)      : ${params.assembly_min_contig_length} kept, ${params.binning_min_contig_length} binned
        mapping preset (minimap2)       : ${params.mag_map_preset}
        MAG quality                     : completeness >= ${params.mag_min_completeness}%, contamination <= ${params.mag_max_contamination}%
        dereplication (ANI)             : ${params.mag_ani}%
        checkm2 database                : ${checkm2_db}
        gtdb-tk taxonomy                : ${params.enable_gtdbtk.toString().toBoolean() ? gtdbtk_db : 'not used'}
        output directory                : ${out_dir}
        ===============================================================
        """.stripIndent()

        def settings = [
            min_contig_length:  params.assembly_min_contig_length,
            map_preset:         params.mag_map_preset,
            min_binning_length: params.binning_min_contig_length,
            min_bin_kb:         params.binning_min_bin_kb,
            seed:               params.binning_seed,
            checkm2_low_memory: params.checkm2_low_memory.toString().toBoolean(),
            min_completeness:   params.mag_min_completeness,
            max_contamination:  params.mag_max_contamination,
            ani:                params.mag_ani,
            min_read_identity:  params.mag_min_read_identity,
            min_read_aligned:   params.mag_min_read_aligned,
            gtdbtk_memory:      params.gtdbtk_memory.toString().replaceAll(/\s*GB?$/, "G")
        ]
        def checkm2_files = files("${checkm2_db}/**.dmnd")
        if (checkm2_files.size() != 1) {
            error "Expected one CheckM2 database (*.dmnd) under ${checkm2_db}, found ${checkm2_files.size()}. Run --step databases --databases checkm2 first."
        }

        MAGS(
            channel.fromList(fastq_files).map { fq -> tuple(sampleName(fq), fq) },
            params.enable_coassembly.toString().toBoolean() && names.size() > 1 ? channel.of(tuple('coassembly', fastq_files)) : channel.empty(),
            settings,
            checkm2_files[0],
            params.enable_gtdbtk.toString().toBoolean() ? file(gtdbtk_db, checkIfExists: true) : [],
            out_dir
        )
    }

    if (params.step == 'function') {
        if (!params.study_runs) {
            error "--step function needs --study_runs with the run ids to combine, e.g. --study_runs run01,run02"
        }
        def runs        = params.study_runs.tokenize(',').collect { run -> run.trim() }
        def study_dir   = "${params.results_root}/study_${params.project_name}"
        def out_dir     = "${study_dir}/function"
        def fastq_files = cleanFastq(runs)
        def names       = fastq_files.collect { fq -> sampleName(fq) }

        def wanted_sets = names + (params.enable_coassembly.toString().toBoolean() && names.size() > 1 ? ['coassembly'] : [])
        def contig_sets = wanted_sets.collect { name -> tuple(name, file("${study_dir}/mags/assembly/${name}.contigs.fasta.gz")) }
        def absent_sets = contig_sets.findAll { _name, fasta -> !fasta.exists() }.collect { name, _fasta -> name }
        if (absent_sets) {
            error "Contigs missing for ${absent_sets.join(', ')} in ${study_dir}/mags/assembly. Run --step mags with the same --study_runs, --project_name and --enable_coassembly first."
        }
        def contig_to_mag = file("${study_dir}/mags/tables/contig_to_mag.tsv")
        if (!contig_to_mag.exists()) {
            log.warn "No ${contig_to_mag}, so the gene tables come without the MAG of each gene."
        }
        def target_proteins = params.target_proteins ? file(params.target_proteins, checkIfExists: true) : []
        def target_kos      = params.target_kos ? file(params.target_kos, checkIfExists: true) : []
        if (target_kos && target_kos.readLines()[0].tokenize('\t') != ['target', 'ko']) {
            error "--target_kos must be a tab-separated file with the header 'target<TAB>ko'; got ${params.target_kos}"
        }

        log.info """
        ===============================================================
        FUNCTION - genes, KEGG orthologs and target genes per sample
        ===============================================================
        runs                            : ${runs.join(', ')}
        samples                         : ${names.size()}
        contigs                         : ${study_dir}/mags/assembly (${wanted_sets.size()} assemblies)
        protein clusters                : ${params.protein_cluster_identity}% identity, ${params.protein_cluster_coverage}% coverage
        kofam profiles                  : ${kofam_db} (${params.kofam_profile_set})
        minimum read identity           : ${params.gene_min_read_identity}%
        target proteins / target kos    : ${params.target_proteins ?: 'none'} / ${params.target_kos ?: 'none'}
        output directory                : ${out_dir}
        ===============================================================
        """.stripIndent()

        def settings = [
            min_cluster_identity: params.protein_cluster_identity as BigDecimal,
            min_cluster_coverage: params.protein_cluster_coverage as BigDecimal,
            proteins_per_task:    params.kofam_proteins_per_task as Integer,
            profile_set:          params.kofam_profile_set,
            map_preset:           params.mag_map_preset,
            min_read_identity:    params.gene_min_read_identity as BigDecimal,
            min_target_identity:  params.target_min_identity,
            min_target_coverage:  params.target_min_coverage
        ]

        FUNCTION(
            channel.fromList(fastq_files).map { fq -> tuple(sampleName(fq), fq) },
            channel.fromList(contig_sets),
            settings,
            file(kofam_db, checkIfExists: true),
            file(kofam_list, checkIfExists: true),
            contig_to_mag.exists() ? contig_to_mag : [],
            target_proteins,
            target_kos,
            out_dir
        )
    }

    if (params.step == 'methylation') {
        if (!params.study_runs) {
            error "--step methylation needs --study_runs with the run ids to combine, e.g. --study_runs run01,run02"
        }
        def runs      = params.study_runs.tokenize(',').collect { run -> run.trim() }
        def study_dir = "${params.results_root}/study_${params.project_name}"
        def out_dir   = "${study_dir}/methylation"
        def names     = cleanFastq(runs).collect { fq -> sampleName(fq) }
        def bam_files = runs.collectMany { run -> files("${params.results_root}/${run}/preprocessing/bam_clean/*.clean.bam") }.findAll { bam -> sampleName(bam) in names }
        def no_bam    = names - bam_files.collect { bam -> sampleName(bam) }
        if (no_bam) {
            error "Clean BAM missing for sample(s) ${no_bam.join(', ')}. The methylation tags are only in the BAM files, not in the FASTQ files."
        }
        def genomes   = files("${study_dir}/mags/genomes/*.fa")
        if (!genomes) {
            error "No genome in ${study_dir}/mags/genomes. Run --step mags with the same --study_runs and --project_name first."
        }

        log.info """
        ===============================================================
        METHYLATION - modified motifs of each MAG and their level per sample
        ===============================================================
        runs                            : ${runs.join(', ')}
        samples                         : ${names.size()}
        genomes                         : ${genomes.size()} (${study_dir}/mags/genomes)
        minimum read identity           : ${params.mag_min_read_identity}%
        calls filtered out              : ${params.methylation_filter_percentile}% least confident, same threshold in every sample
        motif search                    : coverage >= ${params.motif_min_coverage}, sites >= ${params.motif_min_sites}, methylated fraction >= ${params.motif_min_fraction}
        exhaustive motif search         : ${params.motif_exhaustive_search}
        output directory                : ${out_dir}
        ===============================================================
        """.stripIndent()

        def settings = [
            map_preset:        params.mag_map_preset,
            min_read_identity: params.mag_min_read_identity as BigDecimal,
            filter_percentile: params.methylation_filter_percentile as BigDecimal,
            seed:              params.methylation_seed,
            min_coverage:      params.motif_min_coverage,
            min_sites:         params.motif_min_sites,
            min_fraction:      params.motif_min_fraction,
            min_calls:         params.motif_min_calls,
            exhaustive_search: params.motif_exhaustive_search.toString().toBoolean()
        ]

        METHYLATION(
            channel.fromList(bam_files).map { bam -> tuple(sampleName(bam), bam) },
            channel.fromList(genomes).map { fasta -> tuple(fasta.baseName, fasta) },
            file("${study_dir}/mags/tables/mags.tsv", checkIfExists: true),
            settings,
            out_dir
        )
    }
}
