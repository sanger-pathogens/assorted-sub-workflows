process PREDICT {
    label 'cpu_1'
    label 'mem_500M'
    label 'time_12'

    secret 'MLFLOW_TRACKING_TOKEN'
    container "quay.io/sangerpathogens/pipeline_resource_optimisation:dev"

    input:
    path(model_x_table)

    output:
    path("predictions.csv"), emit: predictions

    script:
    """
    modelling predict \\
        -n ${params.model} \\
        -tag ${params.model_tag} \\
        --predict \\
        --data ${model_x_table} \\
        --adjust-value ${params.model_adjust_value} \\
        --adjust-scale ${params.model_adjust_scale} \\
        > predictions.csv
    """
}
