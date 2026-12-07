process PREDICT {
    label 'cpu_1'
    label 'mem_500M'
    label 'time_12'

    secret 'MLFLOW_TRACKING_TOKEN'
    container "quay.io/sangerpathogens/pipeline_resource_optimisation:test_7"

    input:
    path(model_x_table)

    output:
    path("labels.csv"), emit: labels

    script:
    """
    modelling predict \\
        -n ${params.model} \\
        -tag ${params.model_tag} \\
        --predict \\
        --data features.csv \\
        --adjust-value ${params.model_adjust_value} \\
        --adjust-scale ${params.model_adjust_scale} \\
        > predictions.txt
    """
}
