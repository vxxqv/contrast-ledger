process FIT {
    tag "paired-DESeq2"

    input:
    path design, stageAs: 'design'
    path fitter, stageAs: 'tools/fit_deseq2.R'

    output:
    path 'fit', emit: fit

    script:
    '''
    Rscript --vanilla tools/fit_deseq2.R design fit
    '''
}
