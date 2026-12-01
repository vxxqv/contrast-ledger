process REPORT {
    tag "receipt"

    input:
    path design, stageAs: 'design'
    path fitted, stageAs: 'fit'
    path comparison, stageAs: 'comparison-audit.json', arity: '0..1'
    path reporting_tools, stageAs: 'tools/*'
    path workflow_source, stageAs: 'workflow/*'
    val image
    val revision
    val nextflow_version

    output:
    path 'report', emit: report

    script:
    def comparison_option = comparison ? '--comparison-audit comparison-audit.json' : ''
    """
    python3 tools/report.py --audit design/design_audit.json --fit-dir fit --out report \
      --runner nextflow --workflow-dir workflow --revision '${revision}' \
      --image '${image}' --nextflow-version '${nextflow_version}' ${comparison_option}
    """
}
