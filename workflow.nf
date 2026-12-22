nextflow.enable.dsl=2

params.coreessent = '/nfs/research/petsalaki/users/pweide/CEN-tools/centools_lm_simulations/data/20220914_CORE_coreessentials/FiPer_AUC.txt'
params.neveressent = '/nfs/research/petsalaki/users/pweide/CEN-tools/centools_lm_simulations/data/20220914_CORE_coreessentials/curated_BAGEL_nonEssential.txt'
params.exprcounts = '/nfs/research/petsalaki/users/pweide/CEN-tools/centools_lm_simulations/data/20230606_CMPexpr/rnaseq_read_count_20220624.csv'
params.TCGAinputfolder = '/nfs/research/petsalaki/users/bmaier/pweidemueller_PLMCECS/data/'
params.cancerTCGAmapping = '/nfs/research/petsalaki/users/bmaier/pweidemueller_PLMCECS/output/preprocessed_data/cancer.tsv'

model_matrix = Channel.fromPath('/nfs/research/petsalaki/users/pweide/CEN-tools/centools_lm_simulations/results/20221022_integrateddata_Pacini_newBagel/model_matrix.csv')
ncls_percontext = Channel.fromPath('/nfs/research/petsalaki/users/pweide/CEN-tools/centools_lm_simulations/results/20221022_integrateddata_Pacini_newBagel/ncls_percontext.csv')
cln_meta = Channel.fromPath('/nfs/research/petsalaki/users/pweide/CEN-tools/centools_lm_simulations/data/20220821_integratedPacini2021/integrated_cellline_metadata.csv')
model_input = Channel.value('/nfs/research/petsalaki/users/pweide/CEN-tools/centools_lm_simulations/results/20221022_integrateddata_Pacini_newBagel/')
model_output = Channel.value('/nfs/research/petsalaki/users/pweide/CEN-tools/centools_lm_simulations/results/20230605_fitintegrateddata_Pacini_newBagel_steps50000_testing/')

// canc_driver_definition = Channel.of("hotspot", "clinpathogenic")
// canc_driver_thr = Channel.of(10, 20)
canc_driver_definition = Channel.of("clinpathogenic") // "hotspot", 
canc_driver_thr = Channel.of(10)

modelchoice = Channel.of("linear_softplus_log")

// thresholds = Channel.fromPath('/nfs/research/petsalaki/users/pweide/CEN-tools/PLMCECS/context_thresholds.json')

// weight_thres_cd = Channel.of("std_NE", "std_NE", 0.05, 0.1)
// weight_thres_cd_multiplier = Channel.of(1,2,0, 0)
// weight_thres_tissue_multiplier = Channel.of(1,2)
// tiss_cd_cont_thrs_multiplier = Channel.of(1,2)

weight_thres_cd = Channel.of("std_NE")
weight_thres_cd_multiplier = Channel.of(1)
weight_thres_tissue_multiplier = Channel.of(2)
tiss_cd_cont_thrs_multiplier = Channel.of(2)
ncln_thres = Channel.of(2) // 1,2

include { download_essentiality_data } from './modules/celllinedata.nf'
include { download_methylation_data } from './modules/celllinedata.nf'
include { download_expression_data } from './modules/celllinedata.nf'
include { download_proteomics_data } from './modules/celllinedata.nf'
include { download_depmap_meta } from './modules/celllinedata.nf'
include { download_mutation_data } from './modules/celllinedata.nf'
include { download_CMP_meta } from './modules/celllinedata.nf'
include { download_gdsc1_data } from './modules/celllinedata.nf'
include { download_gdsc2_data } from './modules/celllinedata.nf'
include { download_gdsc_compound_data } from './modules/celllinedata.nf'

include { download_pacini_st1 } from './modules/goldstandardset.nf'
include { download_pacini_st5_figshare } from './modules/goldstandardset.nf'    
include { convert_rdata_to_csv } from './modules/goldstandardset.nf'
include { download_behan } from './modules/goldstandardset.nf'
include { download_srivatsa_sd1 } from './modules/goldstandardset.nf'
include { download_srivatsa_sd2 } from './modules/goldstandardset.nf'
include { download_srivatsa_sd5 } from './modules/goldstandardset.nf'
include { download_kim_st2 } from './modules/goldstandardset.nf'
include { generate_goldstandard_tables } from './modules/goldstandardset.nf'
include { generate_goldstandard_plots } from './modules/goldstandardset.nf'
include { generate_sankey_plots } from './modules/goldstandardset.nf'

// download + conversion no longer needed; using pre-processed local files
// include { download_BAGEL_corenever_essentials } from './modules/coreneveressentials.nf'
// include { download_FiPer_core_essentials } from './modules/coreneveressentials.nf'
// include { convert_BAGEL_corenever_essentials } from './modules/coreneveressentials.nf'

include { scale_essentiality_data } from './modules/datapreparation.nf'
include { harmonise_input_data } from './modules/datapreparation.nf'
include { select_cancerdriver_genes } from './modules/datapreparation.nf'
include { produce_model_matrix } from './modules/datapreparation.nf'
include { query_omnipath_kinase_substrate } from './modules/datapreparation.nf'
include { combine_reactome_pathways } from './modules/datapreparation.nf'

include { prepare_PLMCECS_input } from './modules/PLMCECS.nf'
include { run_PLMCECS } from './modules/PLMCECS.nf'
include { create_threshold_file } from './modules/PLMCECS.nf'
include { call_context_genes } from './modules/PLMCECS.nf'
include { plot_context_distributions } from './modules/PLMCECS.nf'
include { classify_cd_context_genes } from './modules/PLMCECS.nf'
include { prepare_PLMCECS_input_plots } from './modules/PLMCECS.nf'

include { analyse_omics_layers } from './modules/sanitychecks.nf'
include { intersect_context_cone } from './modules/sanitychecks.nf'
include { test_oncogene_addiction } from './modules/sanitychecks.nf'
include { compare_to_drugresponse } from './modules/sanitychecks.nf'

include { convert_tfs_table } from './modules/geneannotation.nf'
include { download_uniprot_human_interpro } from './modules/geneannotation.nf'
include { download_interpro_entry_list } from './modules/geneannotation.nf'
include { select_toplevel_interpro_families } from './modules/geneannotation.nf'
include { download_gnomad_constraint } from './modules/geneannotation.nf'
include { get_tf_regulons } from './modules/geneannotation.nf'
include { download_string_db } from './modules/geneannotation.nf'

include { plot_tissueessential_overview } from './modules/tissueessentials.nf'
include { plot_tissueessential_enrichment } from './modules/tissueessentials.nf'
include { analyze_gnomAD_mutations } from './modules/tissueessentials.nf'
include { plot_tissueessential_enrichment_pertissue } from './modules/tissueessentials.nf'

include { plot_cancerdrivers_overview } from './modules/cancerdrivers.nf'
include { plot_cancerdrivers_ras_focus } from './modules/cancerdrivers.nf'



// ----- //

workflow GET_CORE_NEVER_ESSENTIALS {

    main:
        bagel_ch = Channel.of(
            [file(params.file_BAGEL_core_essentials), file(params.file_BAGEL_never_essentials)]
        )
        fiper_ch = Channel.of(file(params.file_FiPer_core_essentials))

    emit:
        bagel = bagel_ch
        fiper = fiper_ch

}

workflow RUN_PLMCECS {

    take:
        core_never_essentials
        fiper_core_essentials
        cln_meta_depmap
        cln_meta_CMP
        mutations_file
        cd_select_criteria
    main: 
        scaled_essentiality_analysis = scale_essentiality_data(core_never_essentials)
        meta_essentiality_mutation_data = harmonise_input_data(scaled_essentiality_analysis.essentialityscores, cln_meta_depmap, cln_meta_CMP, mutations_file)        
        cancerdriver_genes = select_cancerdriver_genes(meta_essentiality_mutation_data.harmonised_data, cd_select_criteria)
        model_matrix = produce_model_matrix(meta_essentiality_mutation_data.harmonised_data, cancerdriver_genes.cancerdrivers)
        plmcecs_inputs = prepare_PLMCECS_input(model_matrix.modelmatrix, meta_essentiality_mutation_data.harmonised_data, core_never_essentials)
        plmcecs_outputs = run_PLMCECS(plmcecs_inputs.plmcecsinputs)
        thresholds_combos = create_threshold_file(weight_thres_cd, weight_thres_cd_multiplier, weight_thres_tissue_multiplier, tiss_cd_cont_thrs_multiplier, ncln_thres)
        prepare_PLMCECS_input_plots(plmcecs_inputs.plmcecsinputs)
        plmcecs_files = plmcecs_inputs.plmcecsinputs
            .join(plmcecs_outputs.plmcecsoutputs, by:[0,1])
            .combine(thresholds_combos)
            .combine(fiper_core_essentials)
            .combine(core_never_essentials)

        context_genes = call_context_genes(plmcecs_files)

        context_genes_all = context_genes.cdincrease
            .join(context_genes.cddecrease, by: [0,1,2,3,4,5,6,7]) // join by all parameters except paths
            .join(context_genes.tissueincrease, by: [0,1,2,3,4,5,6,7])
            .join(context_genes.tissuedecrease, by: [0,1,2,3,4,5,6,7])
            .join(context_genes.geneannotcone, by: [0,1,2,3,4,5,6,7])
            .map { it -> 
                def (cd_definition, thr_ncln, weight_thres_cd, weight_thres_cd_multiplier, 
                    weight_thres_tissue_multiplier, tiss_cd_cont_thrs_multiplier, 
                    ncln_thres, thresholds,
                    ci_file1, ci_file2,    // cd increase files
                    cd_file1, cd_file2,     // cd decrease files
                    ti_file1, ti_file2,    // tissue increase files
                    td_file1, td_file2,    // tissue decrease files
                    geneannotcone_file
                    ) = it
                
                tuple(
                    cd_definition, thr_ncln, weight_thres_cd, weight_thres_cd_multiplier,
                    weight_thres_tissue_multiplier, tiss_cd_cont_thrs_multiplier,
                    ncln_thres, thresholds,
                    ci_file2, cd_file2, ti_file2, td_file2,  // only taking the '_sign.csv' files
                    geneannotcone_file
                )
            }

        plot_cont_distr = plot_context_distributions(context_genes_all)

        classific_input = context_genes.cdincrease
            .map { tuple -> tuple + ['CDincrease'] }
            .concat(context_genes.cddecrease.map { tuple -> tuple + ['CDdecrease'] })
            .concat(context_genes.tissueincrease.map { tuple -> tuple + ['Tincrease'] })
            .concat(context_genes.tissuedecrease.map { tuple -> tuple + ['Tdecrease'] })

        assoc_classification = classify_cd_context_genes(classific_input)

        outputinfo = meta_essentiality_mutation_data.textoutput
            .concat(scaled_essentiality_analysis.textoutput)
            .collectFile(name: 'outputs.txt')

        outputinfo = cancerdriver_genes.textoutput
            .combine(outputinfo)
            .join(model_matrix.textoutput, by:[0,1])
            .join(plmcecs_inputs.textoutput, by:[0,1])
            .join(plmcecs_outputs.textoutput, by:[0,1])

        outputinfo.map { tuplecontent ->
            def concatenatedFile = file("${output_dir}/processed_data/PLMCECS_files/${tuplecontent[0]}_${tuplecontent[1]}nclns/output_all.txt")
            def content1 = file(tuplecontent[3]).text
            def content2 = file(tuplecontent[2]).text
            def content3 = file(tuplecontent[4]).text
            def content4 = file(tuplecontent[5]).text
            def content5 = file(tuplecontent[6]).text

            concatenatedFile.text = ">>>>>>>>>>>>>PLMCECS_FILES\n" + "Cancer driver definition: " + tuplecontent[0] + "\nCell line threshold: " + tuplecontent[1] + "\n----------------------------\n" + content1 + content2 + content3 + content4 + content5
            
            // return [tuplecontent[0], tuplecontent[1], concatenatedFile]
        }

        outputinfo_contextgenes = context_genes.textoutput
            .join(plot_cont_distr.textoutput, by:[0,1,2,3,4,5,6])

        outputinfo_contextgenes.map { tuplecontent ->
            def concatenatedFile = file("${output_dir}/processed_data/PLMCECS_files/${tuplecontent[0]}_${tuplecontent[1]}nclns/contextgenes_${tuplecontent[2]}cdweight_${tuplecontent[3]}cdmulti_${tuplecontent[4]}tissmulti_${tuplecontent[5]}cdtissmulti_${tuplecontent[6]}nclns/CONTEXTGENES_output_all.txt")
            def content1 = file(tuplecontent[7]).text
            def content2 = file(tuplecontent[8]).text

            concatenatedFile.text = ">>>>>>>>>>>>>CONTEXT_GENES\n" + "----------------------------\n" + content1 + content2
            
            // return [tuplecontent[0], tuplecontent[1], concatenatedFile]
        }


    emit:
        meta_essentiality_mutation_data = meta_essentiality_mutation_data.harmonised_data
        cancerdrivers = cancerdriver_genes.cancerdrivers
        model_matrix = model_matrix.modelmatrix
        plmcecs_inputs = plmcecs_inputs.plmcecsinputs
        gene_cln_cont_table = context_genes.geneclncont
        cont_tissincr = context_genes.tissueincrease
        cont_tissdecr = context_genes.tissuedecrease
        cont_cdincr = context_genes.cdincrease
        cont_cddecr = context_genes.cddecrease
        cont_all = context_genes.allcontext
        geneannotcone = context_genes.geneannotcone
        assoc_classification = assoc_classification.assocclassification
}

workflow GET_CELLLINE_OMIC_DATA {

    main: 
        depmap_meta = download_depmap_meta()
        cmp_meta = download_CMP_meta()
        mutational_data = download_mutation_data()
        expression_data = download_expression_data()
        // methylation_data = download_methylation_data()
        proteomics_data = download_proteomics_data()
        gdsc1_data = download_gdsc1_data()
        gdsc2_data = download_gdsc2_data()
        gdsc_compoundannot = download_gdsc_compound_data()

        depmap_meta.textoutput
            .concat(cmp_meta.textoutput)
            .concat(mutational_data.textoutput)
            .concat(expression_data.textoutput)
            // .concat(methylation_data.textoutput)
            .concat(proteomics_data.textoutput)
            .concat(gdsc1_data.textoutput)
            .concat(gdsc2_data.textoutput)
            .concat(gdsc_compoundannot.textoutput)
            .collectFile(name: "outputs.txt") 
            .map { it -> 
                def concatenatedFile = file("${output_dir}/data_download/output.txt")
                concatenatedFile.text = ">>>>>>>>>>>>>GET_CELLLINE_OMIC_DATA\n" + it.text + ">>>>>>>>>>>>>\n"
            }

    emit: 
        depmap_meta = depmap_meta.data
        cmp_meta = cmp_meta.data
        mutational_data = mutational_data.data
        expression_data = expression_data.combatexpression
        // methylation_data = methylation_data.data
        proteomics_data = proteomics_data.data
        gdsc1_data = gdsc1_data.data
        gdsc2_data = gdsc2_data.data
        gdsc_compoundannot = gdsc_compoundannot.data

}

workflow SANITY_CHECKS {
    take:
        meta_essentiality_mutation_data
        plmcecs_inputs
        gene_cln_cont_table_data
        all_sigcontext_assocs
        geneannotcone
        cont_cdincr
        assoc_classif
        expression_data
        proteomics_data
        gdsc1_data
        gdsc2_data
        gdsc_compoundannot


    main:
        tmp = plmcecs_inputs.map { tuple ->
            [tuple[0], tuple[1], tuple[2]]
        } 
        cln_meta = meta_essentiality_mutation_data.map { tuple ->
            tuple[0]
        }    
        omics_input = gene_cln_cont_table_data
            .combine(geneannotcone, by:[0,1,2,3,4,5,6,7])
            .combine(tmp, by:[0,1])
            .combine(expression_data)
            .combine(proteomics_data)
            .combine(cln_meta)

        analyse_omics_layers(omics_input)

        drug_input = gene_cln_cont_table_data
            .combine(gdsc1_data)
            .combine(gdsc2_data)
            .combine(gdsc_compoundannot)
            .combine(cln_meta)

        compare_to_drugresponse(drug_input)

        Tincrease = assoc_classif
            .filter { cd_definition, thr_ncln, weight_thres_cd, weight_thres_cd_multiplier, weight_thres_tissue_multiplier, tiss_cd_cont_thrs_multiplier, ncln_thres, tabletype, filepath ->
                tabletype == 'Tincrease'
            }
            .map { cd_definition, thr_ncln, weight_thres_cd, weight_thres_cd_multiplier, weight_thres_tissue_multiplier, tiss_cd_cont_thrs_multiplier, ncln_thres, tabletype, filepath ->
                [cd_definition, thr_ncln, weight_thres_cd, weight_thres_cd_multiplier, weight_thres_tissue_multiplier, tiss_cd_cont_thrs_multiplier, ncln_thres, filepath]
            }

        intersectcone_input = all_sigcontext_assocs
            .combine(gene_cln_cont_table_data, by:[0,1,2,3,4,5,6,7])
            .combine(geneannotcone, by:[0,1,2,3,4,5,6,7])
            .combine(Tincrease, by:[0,1,2,3,4,5,6])

        intersect_context_cone(intersectcone_input)

        tmp = assoc_classif
            .filter { cd_definition, thr_ncln, weight_thres_cd, weight_thres_cd_multiplier, weight_thres_tissue_multiplier, tiss_cd_cont_thrs_multiplier, ncln_thres, tabletype, filepath ->
                tabletype == 'CDincrease'
            }
        addiction_input = cont_cdincr.map { tuple ->
            [tuple[0], tuple[1], tuple[2], tuple[3], tuple[4], tuple[5], tuple[6], tuple[7], tuple[8]]
        }.combine(tmp, by:[0,1,2,3,4,5,6])
        test_oncogene_addiction(addiction_input)
}

workflow GOLDSTANDARD {

    take:
        cont_tissincr
        cont_cdincr
        geneannotcone
        tfs_table

    main:

        cont_tissincr = cont_tissincr.map { tuple ->
            tuple[0..-3] + [tuple[-1]]  // Extract 0..-3 and append -1
        }

        cont_cdincr = cont_cdincr.map { tuple ->
            tuple[0..-3] + [tuple[-1]]  // Extract 0..-3 and append -1

        }

        input_files = cont_tissincr
            .combine(cont_cdincr, by:[0,1,2,3,4,5,6,7])
            .combine(geneannotcone, by:[0,1,2,3,4,5,6,7])
        
        pacini_st1 = download_pacini_st1()
        pacini_st5 = download_pacini_st5_figshare()
        behan = download_behan()
        srivatsa_sd1 = download_srivatsa_sd1()
        srivatsa_sd2 = download_srivatsa_sd2()
        srivatsa_sd5 = download_srivatsa_sd5()
        kim_st2 = download_kim_st2()
        
        pacini_st1.textoutput
            .concat(pacini_st5.textoutput)
            .concat(behan.textoutput)
            .concat(srivatsa_sd1.textoutput)
            .concat(srivatsa_sd2.textoutput)
            .concat(srivatsa_sd5.textoutput)
            .concat(kim_st2.textoutput)
            .collectFile(name: "outputs.txt") 
            .map { it -> 
                def concatenatedFile = file("${output_dir}/data_download/output.txt")

                concatenatedFile << ">>>>>>>>>>>>>GOLDSTANDARD\n" 
                concatenatedFile << it.text
                concatenatedFile << ">>>>>>>>>>>>>\n"
                // concatenatedFile.text = ">>>>>>>>>>>>>GOLDSTANDARD\n" + it.text + ">>>>>>>>>>>>>\n"
            }

        pacini_st5 = convert_rdata_to_csv(pacini_st5.data)

        input_files = input_files
            .combine(pacini_st1.data)
            .combine(pacini_st5)
            .combine(behan.data)
            .combine(srivatsa_sd1.data)
            .combine(srivatsa_sd2.data)
            .combine(srivatsa_sd5.data)
            .combine(kim_st2.data)

        goldstandardtables = generate_goldstandard_tables(input_files)

        generate_goldstandard_plots(goldstandardtables.goldstandard_tables.combine(tfs_table))
        generate_sankey_plots(goldstandardtables.goldstandard_tables)
    
            
}

workflow GENEANNOTATION {
    main:
        uniprot_interpro = download_uniprot_human_interpro()
        interpro_entry = download_interpro_entry_list()
        toplevel_families = select_toplevel_interpro_families(interpro_entry.data)
        gnomad_constraint = download_gnomad_constraint()
        tf_regulons = get_tf_regulons()

        interpro_entry.textoutput
            .concat(uniprot_interpro.textoutput)
            .concat(gnomad_constraint.log)
            .collectFile(name: "outputs.txt") 
            .map { it -> 
                def concatenatedFile = file("${output_dir}/data_download/protein_family/output.txt")
                concatenatedFile.text = ">>>>>>>>>>>>>>GENEANNOTATION\n" + it.text + ">>>>>>>>>>>>>>\n"
            }

    emit:
        uniprot_interpro = uniprot_interpro.data
        interpro_entry = interpro_entry.data
        interpro_toplevel_families = toplevel_families.data
        gnomad_constraint_metrics = gnomad_constraint.constraint_metrics
        tf_regulons = tf_regulons
}

workflow TISSUEESSENTIALS {
    take:
        assoc_classification
        geneannotcone
        tfs_table
        interpro_toplevel_families
        tf_regulons
        uniprot_interpro
        gnomad_constraint

    main:
        // Filter for Tincrease tables
        Tincrease = assoc_classification
            .filter { cd_definition, thr_ncln, weight_thres_cd, weight_thres_cd_multiplier, weight_thres_tissue_multiplier, tiss_cd_cont_thrs_multiplier, ncln_thres, tabletype, filepath ->
                tabletype == 'Tincrease'
            }

        // Run tissue essential overview
        plot_tissueessential_overview(Tincrease)

        // Prepare data for enrichment analysis
        enrichment_input = Tincrease
            .combine(geneannotcone, by:[0,1,2,3,4,5,6])
            .combine(tfs_table)
            .combine(interpro_toplevel_families)
            .combine(uniprot_interpro)
        
        // Run enrichment analysis
        plot_tissueessential_enrichment(enrichment_input)

        enrichment_tissue_input = Tincrease
            .combine(geneannotcone, by:[0,1,2,3,4,5,6])
            .combine(tf_regulons)
        plot_tissueessential_enrichment_pertissue(enrichment_tissue_input)
        
        // Run constraint analysis for each combination of parameters
        constraint_input = Tincrease
            .combine(geneannotcone, by:[0,1,2,3,4,5,6])
            .combine(gnomad_constraint)

        analyze_gnomAD_mutations(constraint_input)

}

workflow CANCERDRIVERS {
    take:
        assoc_classification
        geneannotcone

    main:
        stringdb_files = download_string_db()
        omnipath_kinase_substrate = query_omnipath_kinase_substrate(geneannotcone)
        
        // Collect all Reactome pathway files
        reactome_pathway_files = Channel.fromPath("${params.data_dir}/Reactome_pathway_*")
            .toList()
        combined_reactome_pathways = combine_reactome_pathways(reactome_pathway_files)
        
        // Filter for CDincrease tables
        CDincrease = assoc_classification
            .filter { cd_definition, thr_ncln, weight_thres_cd, weight_thres_cd_multiplier, weight_thres_tissue_multiplier, tiss_cd_cont_thrs_multiplier, ncln_thres, tabletype, filepath ->
                tabletype == 'CDincrease'
            }

        plot_cancerdrivers_overview(CDincrease)

        ras_focus_input = CDincrease
            .combine(geneannotcone, by:[0,1,2,3,4,5,6])
            .combine(combined_reactome_pathways.combined_pathways)
            .combine(omnipath_kinase_substrate.kinase_substrate_table)
            .combine(stringdb_files.stringdb_files)
        plot_cancerdrivers_ras_focus(ras_focus_input)
}
// process RunTCGAAnalysis {
//     container 'env/tcgalofanalysis.sif'

//     publishDir "${output_dir}/modelx_thresholds_${weight_thres_cd}_${weight_thres_cd_multiplier}_${weight_thres_tissue_multiplier}_${tiss_cd_cont_thrs_multiplier}/TCGA/",
//     pattern: 'output/*',
//     mode: 'copy'

//     executor 'slurm'
//     time '1h'
//     cpus 1
//     memory '30 GB'

//     input:
//         tuple val(weight_thres_cd), val(weight_thres_cd_multiplier), val(weight_thres_tissue_multiplier), val(tiss_cd_cont_thrs_multiplier), path(contextgenes)
    
//     output:
//         path('output/*'), emit: publishoutput

//     script:
//     """
//     mkdir -p output/figures

//     tcga_lof_analysis.R ${contextgenes} ${params.TCGAinputfolder} ${params.cancerTCGAmapping} output
//     """

// }

workflow {

    cancer_driv_select_criteria = canc_driver_definition.combine(canc_driver_thr)
    tfs_table = convert_tfs_table()
    gene_annotation = GENEANNOTATION()
    corenever_essentials = GET_CORE_NEVER_ESSENTIALS()
    raw_omic_data = GET_CELLLINE_OMIC_DATA()
    plmcecs_outputs = RUN_PLMCECS(corenever_essentials.bagel, corenever_essentials.fiper, raw_omic_data.depmap_meta, raw_omic_data.cmp_meta, raw_omic_data.mutational_data, cancer_driv_select_criteria)
    SANITY_CHECKS(plmcecs_outputs.meta_essentiality_mutation_data, plmcecs_outputs.plmcecs_inputs, plmcecs_outputs.gene_cln_cont_table, plmcecs_outputs.cont_all, plmcecs_outputs.geneannotcone, plmcecs_outputs.cont_cdincr, plmcecs_outputs.assoc_classification, raw_omic_data.expression_data, raw_omic_data.proteomics_data, raw_omic_data.gdsc1_data, raw_omic_data.gdsc2_data, raw_omic_data.gdsc_compoundannot)
    GOLDSTANDARD(plmcecs_outputs.cont_tissincr, plmcecs_outputs.cont_cdincr, plmcecs_outputs.geneannotcone, tfs_table.data)
    TISSUEESSENTIALS(
        plmcecs_outputs.assoc_classification, 
        plmcecs_outputs.geneannotcone, 
        tfs_table.data, 
        gene_annotation.interpro_toplevel_families,
        gene_annotation.tf_regulons,
        gene_annotation.uniprot_interpro,
        gene_annotation.gnomad_constraint_metrics
    )
    CANCERDRIVERS(plmcecs_outputs.assoc_classification, plmcecs_outputs.geneannotcone)
    
    // meta_essentiality_mutation_data = plmcecs_inputs.meta_essentiality_mutation_data
    // cancerdriver_mutations = plmcecs_inputs.cancerdrivers
    // meta_essentiality_mutation_data.view()
    // cancerdriver_mutations.view()

    // thresholds_combos = create_threshold_file(weight_thres_cd, weight_thres_cd_multiplier, weight_thres_tissue_multiplier, tiss_cd_cont_thrs_multiplier)

    // combined_ch = model_input.combine(model_output)
    //     .combine(model_matrix)
    //     .combine(ncls_percontext)
    //     .combine(cln_meta)
    //     .combine(thresholds_combos)

    // contextgenes = CallContextGenes(combined_ch)

    // metadata = GET_CELLLINE_META()

    // reg_files = ANALYSE_REGULATORY_LAYERS(metadata.depmap_meta)
    // reg_files.methylation.view()

    // RunTCGAAnalysis(contextgenes.tcgainput)

}