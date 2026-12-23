include { PREP_VCF                             } from '../modules/local/prep_vcf'
include { PHARMCAT_PREPROCESS; PHARMCAT_RUN    } from '../modules/local/pharmcat'
include { FILL_REFERENCE                       } from '../modules/local/fill_reference'
include { PYPGX_CYP2D6                         } from '../modules/local/pypgx_cyp2d6'
include { EXTRACT_HLA_READS                    } from '../modules/local/extract_hla_reads'
include { T1K_HLA                              } from '../modules/local/t1k_hla'
include { OUTSIDE_CALLS                        } from '../modules/local/outside_calls'
include { REPORT                               } from '../modules/local/report'
include { COHORT_SUMMARY                        } from '../modules/local/summary'

def refFile(name) {
    def f = file("${params.refs}/${name}")
    if (!f.exists()) {
        error "the reference bundle has no ${name}. Build one with --build_references, or point --refs at a bundle that has it."
    }
    return f
}

def placeholder(name) {
    file("${projectDir}/assets/${name}")
}

// the bundled test samplesheet writes ${projectDir} so it resolves from any launch dir
def samplesheetPath(value) {
    value ? file(value.replace('${projectDir}', projectDir.toString()), checkIfExists: true) : null
}

// --call_cyp2d6 false on the command line arrives as the string "false", which is
// truthy in Groovy; everything that can be switched off goes through here
def flag(value) {
    value.toString().toLowerCase() in ['true', '1', 'yes', 'on']
}

// The index next to the alignment file, unless the samplesheet names one. BAM is
// accepted as well as CRAM, so both naming conventions have to be tried.
def cramIndex(cram) {
    if (!cram) return null
    def stem = cram.toString()
    def candidates = ["${stem}.crai", "${stem}.bai", "${stem}.csi",
                      stem.replaceAll(/\.cram$/, '.crai'), stem.replaceAll(/\.bam$/, '.bai')]
    def found = candidates.collect { name -> file(name) }.find { f -> f.exists() }
    if (!found) error "no index next to ${cram}; run samtools index, or give cram_index in the samplesheet"
    return found
}

def parseSamplesheet(path) {
    def seen = [] as Set
    channel.fromPath(path, checkIfExists: true)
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

            def vcf = samplesheetPath(row.vcf)
            def idx = [file("${vcf}.tbi"), file("${vcf}.csi")].find { f -> f.exists() } ?: placeholder('NO_INDEX')
            def meta = [
                id        : row.sample,
                sex       : row.sex,
                vcf_sample: row.vcf_sample ?: row.sample,
                input_vcf : vcf.name,
                has_cram  : (row.cram ?: '') as boolean,
            ]
            [meta, vcf, idx,
             samplesheetPath(row.callable_bed)  ?: placeholder('NO_CALLABLE_BED'),
             samplesheetPath(row.cram)          ?: placeholder('NO_CRAM'),
             samplesheetPath(row.cram_index)    ?: cramIndex(samplesheetPath(row.cram)) ?: placeholder('NO_CRAM'),
             samplesheetPath(row.outside_calls) ?: placeholder('NO_EXTRA')]
        }
}

workflow PGX_CPIC {
    main:
    if (!params.input) error "--input is required (a samplesheet CSV: sample,vcf,sex[,callable_bed,cram,cram_index,vcf_sample,outside_calls])"
    if (!params.refs)  error "--refs is required (a reference bundle; see the README for --build_references)"
    if (!(params.missing_calls in ['callable', 'none', 'all'])) {
        error "--missing_calls must be callable, none or all (got '${params.missing_calls}')"
    }

    def positions   = tuple(refFile('pharmcat_positions.vcf.bgz'), refFile('pharmcat_positions.vcf.bgz.csi'))
    def pharmcat_jar  = refFile('pharmcat.jar')
    def preprocessor  = refFile('preprocessor')
    def regions     = refFile('pgx_positions.bed')
    def fasta       = tuple(refFile('pgx_ref.fa.gz'), refFile('pgx_ref.fa.gz.fai'), refFile('pgx_ref.fa.gz.gzi'))
    def frequencies = file("${params.refs}/phenotype_frequencies.json").exists()
        ? refFile('phenotype_frequencies.json') : placeholder('NO_FREQUENCIES')
    def template    = file(params.report_template, checkIfExists: true)

    rows = parseSamplesheet(params.input)

    PREP_VCF(rows.map { m, vcf, idx, _bed, _cram, _crai, _extra -> [m, vcf, idx] }, regions, fasta)
    PHARMCAT_PREPROCESS(PREP_VCF.out.vcf, positions, fasta, preprocessor)

    FILL_REFERENCE(
        PHARMCAT_PREPROCESS.out.vcf
            .join(rows.map { m, _vcf, _idx, bed, _cram, _crai, _extra -> [m, bed] }),
        positions
    )

    // CYP2D6 and HLA come from the CRAM when one was supplied; the whole-genome
    // reference is only needed on that path, so it is read here rather than up front
    with_cram = rows.filter { m, _vcf, _idx, _bed, _cram, _crai, _extra -> m.has_cram }
                    .map { m, _vcf, _idx, _bed, cram, crai, _extra -> [m, cram, crai] }

    cyp2d6_calls = channel.empty()
    if (flag(params.call_cyp2d6)) {
        def wgs_fasta  = tuple(refFile('genome.fa.gz'), refFile('genome.fa.gz.fai'), refFile('genome.fa.gz.gzi'))
        def pypgx_dir  = refFile('pypgx-bundle')
        PYPGX_CYP2D6(with_cram, wgs_fasta, pypgx_dir)
        cyp2d6_calls = PYPGX_CYP2D6.out.calls
    }

    hla_calls = channel.empty()
    if (flag(params.call_hla)) {
        def wgs_fasta = tuple(refFile('genome.fa.gz'), refFile('genome.fa.gz.fai'), refFile('genome.fa.gz.gzi'))
        EXTRACT_HLA_READS(with_cram, wgs_fasta, refFile('hla_regions.bed'))
        T1K_HLA(EXTRACT_HLA_READS.out.reads, refFile('hla_dna_seq.fa'))
        hla_calls = T1K_HLA.out.calls
    }

    outside_input = rows
        .map { m, _vcf, _idx, _bed, _cram, _crai, extra -> [m, extra] }
        .join(cyp2d6_calls, remainder: true)
        .join(hla_calls, remainder: true)
        .map { m, extra, cyp, hla ->
            [m, cyp ?: placeholder('NO_CYP2D6'), hla ?: placeholder('NO_HLA'), extra ?: placeholder('NO_EXTRA')]
        }

    OUTSIDE_CALLS(outside_input)

    PHARMCAT_RUN(FILL_REFERENCE.out.vcf.join(OUTSIDE_CALLS.out.calls), pharmcat_jar)

    REPORT(
        PHARMCAT_RUN.out.report
            .join(FILL_REFERENCE.out.audit)
            .join(OUTSIDE_CALLS.out.notes),
        frequencies,
        template
    )

    COHORT_SUMMARY(REPORT.out.summary.map { _m, json -> json }.collect())

    emit:
    summary = COHORT_SUMMARY.out.tsv
    reports = REPORT.out.pdf
}
