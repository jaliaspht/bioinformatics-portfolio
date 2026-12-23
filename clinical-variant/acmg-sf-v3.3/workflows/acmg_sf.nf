include { CLINVAR_VERDICT } from '../modules/local/clinvar_verdict'
include { PREP_SAMPLE_VCF } from '../modules/local/prep_sample_vcf'
include { VEP             } from '../modules/local/vep'
include { CLASSIFY        } from '../modules/local/classify'
include { REPORT          } from '../modules/local/report'
include { COHORT_SUMMARY  } from '../modules/local/cohort_summary'

def refFile(name) {
    def f = file("${params.refs}/${name}")
    if (!f.exists()) {
        error "reference bundle is missing ${name}. Build one with --build_references, or point --refs at an existing bundle."
    }
    return f
}

def parseSamplesheet(path) {
    def seen = [] as Set
    Channel.fromPath(path, checkIfExists: true)
        .splitCsv(header: true, strip: true)
        .map { row ->
            ['sample', 'vcf', 'sex'].each { col ->
                if (!row[col]) error "samplesheet row ${row} has no '${col}'"
            }
            if (!(row.sex in ['XX', 'XY', 'unknown'])) {
                error "sample ${row.sample}: sex must be XX, XY or unknown (got '${row.sex}')"
            }
            if (row.sample in seen) error "sample ${row.sample} appears twice in the samplesheet"
            seen << row.sample
            // the bundled test samplesheet uses ${projectDir} so it works from any launch dir
            def vcf_path = row.vcf.replace('${projectDir}', projectDir.toString())
            def vcf = file(vcf_path, checkIfExists: true)
            def idx = [file("${vcf_path}.tbi"), file("${vcf_path}.csi")].find { it.exists() } ?: file("${projectDir}/assets/NO_INDEX")
            def meta = [id: row.sample, sex: row.sex, vcf_sample: row.vcf_sample ?: row.sample, input_vcf: vcf.name]
            [meta, vcf, idx]
        }
}

workflow ACMG_SF {
    main:
    if (!params.input) error "--input is required (a samplesheet CSV with columns sample,vcf,sex)"
    if (!params.refs)  error "--refs is required (a reference bundle; see README for --build_references)"

    def bundle  = new groovy.json.JsonSlurper().parse(refFile('bundle.json'))
    def bed     = refFile('sf_genes.bed')
    def gtf     = tuple(refFile('sf_genes.gtf.gz'), refFile('sf_genes.gtf.gz.tbi'))
    def fasta   = tuple(refFile('sf_ref.fa.gz'), refFile('sf_ref.fa.gz.fai'), refFile('sf_ref.fa.gz.gzi'))
    def mane    = refFile('sf_mane.tsv')
    def clinvar = tuple(refFile('clinvar_sf.vcf.gz'), refFile('clinvar_sf.vcf.gz.tbi'))
    def scv     = refFile('clinvar_sf_scv.tsv.gz')
    def gne     = tuple(refFile('gnomad_exomes_sf.vcf.gz'), refFile('gnomad_exomes_sf.vcf.gz.tbi'))
    def gng     = tuple(refFile('gnomad_genomes_sf.vcf.gz'), refFile('gnomad_genomes_sf.vcf.gz.tbi'))
    def genes   = file(params.genes, checkIfExists: true)
    def terms   = file(params.condition_terms, checkIfExists: true)
    def overrides = params.overrides ? file(params.overrides, checkIfExists: true) : file("${projectDir}/assets/NO_OVERRIDES")
    def chr_map = file("${projectDir}/assets/chr_map.txt")

    samples = parseSamplesheet(params.input)

    CLINVAR_VERDICT(clinvar, scv, genes, terms)
    PREP_SAMPLE_VCF(samples, bed, fasta, chr_map)
    VEP(PREP_SAMPLE_VCF.out.vcf, gtf, fasta)

    def run_date = new Date().format('yyyy-MM-dd')
    with_meta = VEP.out.vcf.map { meta, vcf, tbi ->
        def m = [
            input_vcf       : meta.input_vcf,
            run_date        : run_date,
            pipeline_version: workflow.manifest.version,
            clinvar_release : bundle.clinvar_release,
            ensembl_release : bundle.ensembl_release,
            mane_version    : bundle.mane_version,
            gnomad_version  : bundle.gnomad_version,
            padding         : bundle.padding,
            genes_subset    : bundle.genes_subset,
            vep_version     : '116.3',
            bcftools_version: '1.25',
        ]
        [meta, vcf, tbi, m]
    }

    CLASSIFY(with_meta, CLINVAR_VERDICT.out.verdict, genes, mane, fasta, gne, gng, overrides)
    REPORT(CLASSIFY.out.summary, file(params.report_template, checkIfExists: true))
    COHORT_SUMMARY(CLASSIFY.out.summary.map { it[1] }.collect())

    CLINVAR_VERDICT.out.versions
        .mix(PREP_SAMPLE_VCF.out.versions, VEP.out.versions, CLASSIFY.out.versions, REPORT.out.versions)
        .map { it.text }
        .unique()
        .collectFile(name: 'software_versions.yml', storeDir: "${params.outdir}/pipeline_info", newLine: false)
}
