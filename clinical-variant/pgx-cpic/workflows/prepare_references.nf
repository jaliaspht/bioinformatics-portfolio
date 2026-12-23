include { FETCH_PHARMCAT_POSITIONS } from '../modules/local/build_references'
include { FETCH_REFERENCE_SLICE    } from '../modules/local/build_references'
include { FETCH_CPIC_FREQUENCIES   } from '../modules/local/build_references'
include { FETCH_PYPGX_BUNDLE       } from '../modules/local/build_references'
include { BUILD_HLA_INDEX          } from '../modules/local/build_references'
include { FETCH_GENOME             } from '../modules/local/build_references'

def flag(value) {
    value.toString().toLowerCase() in ['true', '1', 'yes', 'on']
}

workflow PREPARE_REFERENCES {
    main:
    FETCH_PHARMCAT_POSITIONS()
    FETCH_REFERENCE_SLICE(FETCH_PHARMCAT_POSITIONS.out.bed)
    FETCH_CPIC_FREQUENCIES()

    // only needed for the CRAM path, which is also the only path that needs the
    // whole genome; skip both when the run is VCF-only
    if (flag(params.call_cyp2d6)) {
        FETCH_PYPGX_BUNDLE()
    }
    if (flag(params.call_hla)) {
        BUILD_HLA_INDEX()
    }
    if (flag(params.call_cyp2d6) || flag(params.call_hla)) {
        FETCH_GENOME()
    }
}
