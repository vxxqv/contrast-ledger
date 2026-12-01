process VALIDATE {
    tag "paired-counts"

    input:
    path counts, stageAs: 'input/counts.tsv'
    path samples, stageAs: 'input/samples.tsv'
    path source_receipt, stageAs: 'source-receipt.json', arity: '0..1'
    path validator, stageAs: 'tools/validate.py'
    path airway_lock, stageAs: 'data/airway/source.json'
    path parathyroid_lock, stageAs: 'data/parathyroid/source.json'
    val reference
    val target

    output:
    path 'design', emit: design

    script:
    def source_option = source_receipt ? '--source source-receipt.json' : ''
    """
    python3 tools/validate.py --counts input/counts.tsv --samples input/samples.tsv \
      --reference '${reference}' --target '${target}' --out design ${source_option}
    """
}
