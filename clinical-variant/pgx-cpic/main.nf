#!/usr/bin/env nextflow
/*
 * Pharmacogenomics: VCF -> star alleles -> CPIC recommendations -> PDF
 *
 *   build the reference bundle once:
 *     nextflow run main.nf --build_references --outdir bundle -profile docker
 *   then report on samples:
 *     nextflow run main.nf --input samplesheet.csv --refs bundle/refs --outdir results -profile docker
 */
nextflow.enable.dsl = 2

include { PREPARE_REFERENCES } from './workflows/prepare_references'
include { PGX_CPIC            } from './workflows/pgx_cpic'

workflow {
    if (params.build_references) {
        PREPARE_REFERENCES()
    } else {
        PGX_CPIC()
    }
}
