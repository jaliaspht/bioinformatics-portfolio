// Build the reference bundle: everything the analysis needs, cut down to the
// ACMG SF gene regions. Run once per ClinVar release you want to use.

include { DOWNLOAD_ANNOTATION } from '../modules/local/download_annotation'
include { SF_REGIONS          } from '../modules/local/sf_regions'
include { BUILD_REFERENCE     } from '../modules/local/build_reference'
include { FETCH_GNOMAD        } from '../modules/local/fetch_gnomad'
include { PREPARE_CLINVAR     } from '../modules/local/prepare_clinvar'
include { BUNDLE_MANIFEST     } from '../modules/local/bundle_manifest'

workflow PREPARE_REFERENCES {
    main:
    def genes = file(params.genes, checkIfExists: true)
    def chr_map = file("${projectDir}/assets/chr_map.txt")

    // optional: restrict to a handful of genes (used to build the test bundle)
    if (params.genes_subset) {
        def keep = params.genes_subset.tokenize(',')*.trim() as Set
        def lines = genes.readLines()
        def kept = [lines[0]] + lines.drop(1).findAll { keep.contains(it.tokenize('\t')[0]) }
        if (kept.size() - 1 != keep.size()) {
            error "genes_subset has names not in ${params.genes}: ${keep - kept.drop(1).collect { it.tokenize('\t')[0] }}"
        }
        genes = file("${workDir}/genes_subset.tsv")
        genes.text = kept.join('\n') + '\n'
    }

    DOWNLOAD_ANNOTATION(params.ensembl_release, params.mane_release)
    SF_REGIONS(DOWNLOAD_ANNOTATION.out.gtf, DOWNLOAD_ANNOTATION.out.mane, genes)
    BUILD_REFERENCE(SF_REGIONS.out.bed, params.fasta_source)
    FETCH_GNOMAD(SF_REGIONS.out.bed, ['exomes', 'genomes'])
    PREPARE_CLINVAR(params.clinvar_release, SF_REGIONS.out.bed, BUILD_REFERENCE.out.fasta, chr_map)

    def info = [
        ensembl_release: params.ensembl_release as String,
        mane_version   : "v${params.mane_release}",
        gnomad_version : "v${params.gnomad_version}",
        padding        : params.padding,
        genes_subset   : params.genes_subset ?: 'all',
        fasta_source   : params.fasta_source,
    ]
    BUNDLE_MANIFEST(PREPARE_CLINVAR.out.release, info)
}
