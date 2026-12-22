#!/usr/bin/env nextflow

nextflow.enable.dsl=2

process download_essentiality_data {
    publishDir "${output_dir}/data_download/essentiality/",
    pattern: "CRISPRcleanR_FC.txt",
    mode: 'copy'

    executor 'slurm'
    time '00:10:00'
    cpus 1
    memory '1 GB'

    output:
        path('CRISPRcleanR_FC.txt'), emit: data
        path('output.txt'), emit: textoutput

    script:
    """
    echo \$(date +"%F %T") > output.txt
    echo "downloaded ${params.url_integrated_crispr_data}" >> output.txt
    echo "integrated CRISPR data" >> output.txt
    echo "----------------------------------" >> output.txt

    wget -O integrated_Sanger_Broad_essentiality_matrices_20201201.zip ${params.url_integrated_crispr_data}
    unzip integrated_Sanger_Broad_essentiality_matrices_20201201.zip
    cp integrated_Sanger_Broad_essentiality_matrices_20201201/CRISPRcleanR_FC.txt .
    """
}


process download_depmap_meta {
    executor 'local'

    output:
        path('depmap_cln_meta.csv'), emit: data
        path('output.txt'), emit: textoutput

    script:
    """
    echo \$(date +"%F %T") > output.txt
    echo "loaded from local file: ${params.file_depmap_model_meta_data}" >> output.txt
    echo "DepMap cell line meta data" >> output.txt
    echo "----------------------------------" >> output.txt

    cp ${params.file_depmap_model_meta_data} depmap_cln_meta.csv
    """
}

process download_CMP_meta {
    executor 'local'

    output:
        path('cmp_cln_meta.csv'), emit: data
        path('output.txt'), emit: textoutput

    script:
    """
    echo \$(date +"%F %T") > output.txt
    echo "loaded from local file: ${params.file_cmp_model_meta_data}" >> output.txt
    echo "CMP cell line meta data" >> output.txt
    echo "----------------------------------" >> output.txt

    cp ${params.file_cmp_model_meta_data} cmp_cln_meta.csv
    """
}

process download_expression_data {
    executor 'local'

    output:
        path('DepMap_expression.csv'), emit: expression
        path('DepMap_expression_combat.csv'), emit: combatexpression
        path('output.txt'), emit: textoutput

    script:
    """
    echo \$(date +"%F %T") > output.txt
    echo "loaded from local file: ${params.file_depmap_expression_data}" >> output.txt
    echo "loaded from local file: ${params.file_depmap_expressionComBat_data} (combat corrected)" >> output.txt
    echo "DepMap expression data" >> output.txt
    echo "----------------------------------" >> output.txt

    cp ${params.file_depmap_expression_data} DepMap_expression.csv
    cp ${params.file_depmap_expressionComBat_data} DepMap_expression_combat.csv
    """
}

process download_proteomics_data {
    executor 'local'

    output:
        path('proteomics_all_20221214.csv'), emit: data
        path('output.txt'), emit: textoutput

    script:
    """
    echo \$(date +"%F %T") > output.txt
    echo "loaded from local file: ${params.file_cmp_proteomics_data}" >> output.txt
    echo "CMP proteomics data" >> output.txt
    echo "----------------------------------" >> output.txt

    cp ${params.file_cmp_proteomics_data} proteomics_all_20221214.csv
    """
}

process download_methylation_data {
    publishDir "${output_dir}/data_download/DepMap/",
    pattern: 'methylation_RRBS_TSS_1kb.txt',
    mode: 'copy'

    executor 'slurm'
    time '00:10:00'
    cpus 1
    memory '1 GB'

    output:
        path('methylation_RRBS_TSS_1kb.txt'), emit: data
        path('output.txt'), emit: textoutput

    script:
    """
    echo \$(date +"%F %T") > output.txt
    echo "downloaded ${params.url_depmap_methylation_data}" >> output.txt
    echo "DepMap methylation data" >> output.txt
    echo "----------------------------------" >> output.txt

    wget -O methylation_RRBS_TSS_1kb.txt '${params.url_depmap_methylation_data}'
    """
}

process download_mutation_data {
    executor 'local'

    output:
        path('depmap_mutation.csv'), emit: data
        path('output.txt'), emit: textoutput

    script:
    """
    echo \$(date +"%F %T") > output.txt
    echo "loaded from local file: ${params.file_depmap_mutation_data}" >> output.txt
    echo "DepMap mutation data" >> output.txt
    echo "----------------------------------" >> output.txt

    cp ${params.file_depmap_mutation_data} depmap_mutation.csv
    """
}

process download_gdsc1_data {
    executor 'local'

    output:
        path('drug_gdsc1.xlsx'), emit: data
        path('output.txt'), emit: textoutput

    script:
    """
    echo \$(date +"%F %T") > output.txt
    echo "loaded from local file: ${params.file_gdsc_gdsc1}" >> output.txt
    echo "Drug GDSC1" >> output.txt
    echo "----------------------------------" >> output.txt

    cp ${params.file_gdsc_gdsc1} drug_gdsc1.xlsx
    """
}

process download_gdsc2_data {
    executor 'local'

    output:
        path('drug_gdsc2.xlsx'), emit: data
        path('output.txt'), emit: textoutput

    script:
    """
    echo \$(date +"%F %T") > output.txt
    echo "loaded from local file: ${params.file_gdsc_gdsc2}" >> output.txt
    echo "Drug GDSC2" >> output.txt
    echo "----------------------------------" >> output.txt

    cp ${params.file_gdsc_gdsc2} drug_gdsc2.xlsx
    """
}

process download_gdsc_compound_data {
    executor 'local'

    output:
        path('drug_gdsc_compoundannotation.csv'), emit: data
        path('output.txt'), emit: textoutput

    script:
    """
    echo \$(date +"%F %T") > output.txt
    echo "loaded from local file: ${params.file_gdsc_compoundannot}" >> output.txt
    echo "Drug GDSC compoundannot" >> output.txt
    echo "----------------------------------" >> output.txt

    cp ${params.file_gdsc_compoundannot} drug_gdsc_compoundannotation.csv
    """
}