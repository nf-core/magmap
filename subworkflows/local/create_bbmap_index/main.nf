//
// Create a BBMap index out of a set of fasta nucleotide files.
//
include { CAT_MANY as CAT_FNA } from '../../../modules/local/cat/many/main'
include { BBMAP_INDEX         } from '../../../modules/nf-core/bbmap/index/main'

workflow CREATE_BBMAP_INDEX {
    take:
        ch_genome_fnas // [ meta, list_of_accnos, list_of_fnas ]
        build_index    // boolean: false emits the concatenated fasta, which BBMAP_ALIGN indexes itself

    main:
        CAT_FNA(ch_genome_fnas.map { g -> [ id: g[0].id ] }, ch_genome_fnas.map { g -> g[2] })

        if ( build_index ) {
            BBMAP_INDEX(CAT_FNA.out.concatenated_files)
            ch_index = BBMAP_INDEX.out.index
        } else {
            ch_index = CAT_FNA.out.concatenated_files
        }

    emit:
    index         = ch_index
    genome_accnos = ch_genome_fnas.map { meta, accnos, _fnas -> [ meta, accnos ] }
}
