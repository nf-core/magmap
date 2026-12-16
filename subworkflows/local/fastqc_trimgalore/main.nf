//
// Read QC and trimming
//

include { TRIMGALORE       } from '../../../modules/nf-core/trimgalore/'

workflow FASTQC_TRIMGALORE {
    take:
    reads         // channel: [ val(meta), [ reads ] ]
    skip_trimming // boolean: true/false

    main:
    trim_reads = reads
    trim_html  = channel.empty()
    trim_zip   = channel.empty()
    trim_log   = channel.empty()

    if (!skip_trimming) {
        trim_reads  = TRIMGALORE ( reads ).reads
        trim_html   = TRIMGALORE.out.html
        trim_zip    = TRIMGALORE.out.zip
        trim_log    = TRIMGALORE.out.log
    }

    emit:
    reads = trim_reads // channel: [ val(meta), [ reads ] ]

    trim_html          // channel: [ val(meta), [ html ] ]
    trim_zip           // channel: [ val(meta), [ zip ] ]
    trim_log           // channel: [ val(meta), [ txt ] ]
}
