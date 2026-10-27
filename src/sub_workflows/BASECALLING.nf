include { BASECALL ; DEMUX } from '../modules/basecall.nf'

workflow BASECALLING {
    take:
        pod5_batches
        models_dir
        basecall_model
        basecall_mods
        barcoding_kit
        basecall_trim
        qscore_thresh
        gpu_devices

    main:
        BASECALL(
            pod5_batches,
            models_dir,
            basecall_model,
            basecall_mods,
            barcoding_kit,
            basecall_trim,
            qscore_thresh,
            gpu_devices
        )
        DEMUX(BASECALL.out.bam)

    emit:
        bam     = DEMUX.out.bam.flatten()
        summary = DEMUX.out.summary
}
