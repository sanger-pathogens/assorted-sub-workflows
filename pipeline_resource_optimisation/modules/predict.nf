process PREDICT {
    label 'cpu_1'
    label 'mem_500M'
    label 'time_12'

    secret 'MLFLOW_TRACKING_TOKEN'
    container "quay.io/sangerpathogens/pipeline_resource_optimisation:dev"

    input:
    tuple val(id_col), path(model_feature_table)
    output:
    path("predictions.csv"), emit: predictions

    script:

    def model_dir = params.model_dir ? "--model-dir ${params.model_dir}" : ""
    
    """
    modelling predict \\
        -n ${params.model} \\
        -tag ${params.model_tag} \\
        --predict \\
        --data ${model_feature_table} \\
        --adjust-value ${params.model_adjust_value} \\
        --adjust-scale ${params.model_adjust_scale} \\
        --index-col ${id_col} \\
        ${model_dir} \\
        > predictions.csv
    """
}
