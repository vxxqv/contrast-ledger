include { VALIDATE } from './modules/validate'
include { FIT } from './modules/fit'
include { REPORT } from './modules/report'

params {
    counts: Path
    samples: Path
    reference: String
    target: String
    outdir: String = 'runs/workflow'
    source: Path? = null
    comparison_audit: Path? = null
    container_image: String = ''
    revision: String = ''
}

workflow {
    main:
    if (!params.counts.isFile() || !params.samples.isFile()) {
        error 'Supply existing count and sample TSVs.'
    }
    if (params.reference == params.target ||
        !(params.reference ==~ /[A-Za-z0-9][A-Za-z0-9._-]{0,79}/) ||
        !(params.target ==~ /[A-Za-z0-9][A-Za-z0-9._-]{0,79}/)) {
        error 'Use distinct explicit reference and target labels with letters, digits, dot, dash or underscore.'
    }
    if (params.revision && !(params.revision ==~ /[0-9a-f]{40}([0-9a-f]{24})?/)) {
        error '--revision must be a complete Git commit ID.'
    }
    if (params.source && !params.source.isFile()) {
        error '--source must point to an existing source receipt.'
    }
    if (params.comparison_audit && !params.comparison_audit.isFile()) {
        error '--comparison_audit must point to an existing rejected design audit.'
    }
    def profiles = workflow.profile.split(',')
    if ('docker' in profiles && 'ci_image' in profiles) {
        error 'Select one container profile.'
    }
    if ('docker' in profiles) {
        if (!(params.container_image ==~ /[A-Za-z0-9][A-Za-z0-9_.:\/-]*@sha256:[0-9a-f]{64}/)) {
            error 'The Docker profile requires an immutable registry image reference ending in @sha256:<digest>.'
        }
    }
    else if ('ci_image' in profiles) {
        if (!(params.container_image ==~ /sha256:[0-9a-f]{64}/)) {
            error 'The CI image profile requires the image ID produced by the current Docker build.'
        }
    }
    else if (params.container_image) {
        error 'An image may only be recorded with the docker or ci_image profile.'
    }

    def output_root = file(params.outdir)
    if (['design', 'fit', 'report'].any { folder -> output_root.resolve(folder).exists() }) {
        error 'Choose an output directory without existing design, fit or report results.'
    }
    def validator = projectDir.resolve('src/validate.py')
    def fitter = projectDir.resolve('src/fit_deseq2.R')
    def reporter = projectDir.resolve('src/report.py')
    def source = params.source ? [params.source] : []
    def optional_audit = params.comparison_audit ? [params.comparison_audit] : []
    def implementation = [
        'main.nf', 'nextflow.config', 'modules/validate.nf', 'modules/fit.nf', 'modules/report.nf',
        'containers/Dockerfile', 'src/validate.py', 'src/fit_deseq2.R', 'src/report.py', 'scripts/run_local.py',
        'data/airway/source.json', 'scripts/export_airway.R', 'scripts/export_parathyroid.R'
    ].collect { item -> projectDir.resolve(item) }

    VALIDATE(params.counts, params.samples, source, validator, projectDir.resolve('data/airway/source.json'),
             projectDir.resolve('data/parathyroid/source.json'), params.reference, params.target)
    FIT(VALIDATE.out.design, fitter)
    REPORT(VALIDATE.out.design, FIT.out.fit, optional_audit, [reporter, validator], implementation,
           params.container_image, params.revision, nextflow.version.toString())
}
