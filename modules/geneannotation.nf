#!/usr/bin/env nextflow

nextflow.enable.dsl=2

process download_gnomad_constraint {
    executor 'local'

    output:
        path("gnomad.v4.0.constraint_metrics.tsv"), emit: constraint_metrics
        path("gnomad_download.log"), emit: log

    script:
    """
    echo \$(date +"%F %T") > gnomad_download.log
    echo "loaded from local file: ${params.file_gnomad_constraint}" >> gnomad_download.log

    cp ${params.file_gnomad_constraint} gnomad.v4.0.constraint_metrics.tsv

    echo "Successfully loaded gnomAD constraint metrics" >> gnomad_download.log
    """
}

process convert_tfs_table {
    container 'file://env/python_pandas.sif'
    
    publishDir "${output_dir}/processed_data/additional_files/",
        mode: 'copy'

    output:
        path 'tfs_table.csv', emit: data

    script:
    """
    convert_tfs_table.py \
        --input ${params.weidemueller_tfs_path} \
        --output tfs_table.csv
    """
}

process download_uniprot_human_interpro {
    executor 'local'

    output:
        path('uniprot_human_interpro_swissprot.tsv'), emit: data
        path('output.txt'), emit: textoutput

    script:
    """
    echo \$(date +"%F %T") > output.txt
    echo "loaded from local file: ${params.file_uniprot_human_interpro}" >> output.txt
    echo "UniProt human InterPro mapping" >> output.txt
    echo "----------------------------------" >> output.txt

    cp ${params.file_uniprot_human_interpro} uniprot_human_interpro_swissprot.tsv
    """
}

process select_toplevel_interpro_families {
    container 'file://env/python_pandas.sif'

    executor 'slurm'
    time '03:00:00'
    cpus 1
    memory '10 GB'

    publishDir "${output_dir}/data_download/protein_family/",
        pattern: 'interpro_toplevel_families.*',
        mode: 'copy'

    input:
        path interpro_entry_file

    output:
        path('interpro_toplevel_families.tsv'), emit: data
        path('interpro_toplevel_families.h5'), emit: h5data

    script:
    """
    filter_toplevel_interpro_families.py \
        ${interpro_entry_file} \
        -o interpro_toplevel_families.tsv
    """
}

process download_interpro_entry_list {
    executor 'local'

    output:
        path('interpro_entry.list'), emit: data
        path('output.txt'), emit: textoutput

    script:
    """
    echo \$(date +"%F %T") > output.txt
    echo "loaded from local file: ${params.file_interpro_entry_list}" >> output.txt
    echo "InterPro entry list" >> output.txt
    echo "----------------------------------" >> output.txt

    cp ${params.file_interpro_entry_list} interpro_entry.list
    """
}

process get_tf_regulons {
    container 'file://env/python_decoupler.sif'

    executor 'slurm'
    time '00:10:00'
    cpus 1
    memory '1 GB'

    publishDir "${output_dir}/data_download/collectTRI/",
    pattern: 'collectri_human_regulons.tsv',
    mode: 'copy'

    output:
        path('collectri_human_regulons.tsv')

    script:
    """
    extract_collectri_tfregulons.py
    """
}

process download_string_db {
    executor 'local'

    output:
        tuple path("9606.protein.links.v12.0.txt.gz"), path("9606.protein.info.v12.0.txt.gz"), emit: stringdb_files
        path("stringdb_download.log"), emit: log

    script:
    """
    echo \$(date +"%F %T") > stringdb_download.log
    echo "Loading STRING database files from local copies" >> stringdb_download.log

    cp ${params.file_stringdb_links} 9606.protein.links.v12.0.txt.gz
    cp ${params.file_stringdb_info} 9606.protein.info.v12.0.txt.gz

    echo "Successfully loaded STRING database files" >> stringdb_download.log
    """
}

