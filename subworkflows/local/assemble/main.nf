/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT PLUGINS/FUNCTIONS/MODULES/SUBWORKFLOWS/WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
// MODULES
include { SPRING_CAT    } from '../../../modules/local/spring/cat'
include { MEGAHIT       } from '../../../modules/local/megahit'

workflow ASSEMBLE {

    take:
    reads_spring

    main:

    ch_reads_spring = reads_spring

    if ( params.run_coassembly ) {
        // group and set group as new id
        ch_coassembly_spring = reads_spring
            .map { meta, spring ->
                def grouping        = [:]
                grouping.group      = meta.group
                grouping.single_end = meta.single_end
                grouping.from_sra   = meta.from_sra

                [ grouping, meta, spring ]
            }
            .groupTuple( by: 0, sort:'deep' )
            .filter { _grouping, _meta, springs ->
                springs.size() > 1
            }
            .map { grouping, meta, spring ->
                def meta_new                = [:]
                meta_new.id                 = "${grouping.group}_coassembly".toString()
                meta_new.bioproject          = meta.source_db[0]
                meta_new.group              = grouping.group
                meta_new.single_end         = grouping.single_end
                meta_new.from_sra           = grouping.from_sra
                return [ meta_new, spring.flatten() ]
            }

        //
        // MODULE: Combine SPRING archives for coassembly
        //
        SPRING_CAT(
            ch_coassembly_spring
        )
        ch_reads_spring = ch_reads_spring.mix(SPRING_CAT.out.spring)
    }

    //
    // MODULE: Assemble samples with megahit
    //
    MEGAHIT(
        ch_reads_spring
    )

    emit:
    reads_spring        = ch_reads_spring
    assembly_fna_gz     = MEGAHIT.out.fna_gz
}

