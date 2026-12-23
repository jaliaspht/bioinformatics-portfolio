#!/usr/bin/env nextflow
/*
 * ACMG SF v3.3 secondary findings screen
 *
 *   build the reference bundle once:
 *     nextflow run main.nf --build_references --outdir bundle -profile docker
 *   then screen samples:
 *     nextflow run main.nf --input samplesheet.csv --refs bundle/refs --outdir results -profile docker
 */
nextflow.enable.dsl = 2

include { PREPARE_REFERENCES } from './workflows/prepare_references'
include { ACMG_SF            } from './workflows/acmg_sf'

workflow {
    if (params.build_references) {
        PREPARE_REFERENCES()
    } else {
        ACMG_SF()
    }
}
