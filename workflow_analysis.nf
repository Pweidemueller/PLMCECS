nextflow.enable.dsl=2

// =====================================================================================
// workflow_analysis.nf
//
// Resume downstream analysis from pre-computed PLMCECS results.
// Loads prepare_PLMCECS_input and run_PLMCECS outputs from a given folder,
// then runs: context gene calling, classification, sanity checks, gold standard
// comparisons, tissue essential analysis, and cancer driver analysis.
//
// Usage:
//   nextflow run workflow_analysis.nf \
//       --plmcecs_dir <path/to/PLMCECS_files/clinpathogenic_10nclns> \
//       --harmonised_dir <path/to/harmonised_cell_line_datasets> \
//       --cd_definition clinpathogenic \
//       --thr_ncln 10
//
// Optional threshold overrides (defaults match workflow.nf):
//       --weight_thres_cd std_NE
//       --weight_thres_cd_multiplier 1
//       --weight_thres_tissue_multiplier 2
//       --tiss_cd_cont_thrs_multiplier 2
//       --ncln_thres 2
// =====================================================================================

// ---- Required parameters ---- //
params.plmcecs_dir = null
params.harmonised_dir = null
params.cd_definition = null
params.thr_ncln = null

// ---- Threshold parameters for context gene calling (overridable) ---- //
params.weight_thres_cd = "std_NE"
params.weight_thres_cd_multiplier = 1
params.weight_thres_tissue_multiplier = 2
params.tiss_cd_cont_thrs_multiplier = 2
params.ncln_thres = 2

// ---- Module includes ---- //

// PLMCECS (post-fitting steps)
include { create_threshold_file } from './modules/PLMCECS.nf'
include { call_context_genes } from './modules/PLMCECS.nf'
include { plot_context_distributions } from './modules/PLMCECS.nf'
include { classify_cd_context_genes } from './modules/PLMCECS.nf'
include { prepare_PLMCECS_input_plots } from './modules/PLMCECS.nf'

// Cell line omic data (needed by SANITY_CHECKS)
include { download_expression_data } from './modules/celllinedata.nf'
include { download_proteomics_data } from './modules/celllinedata.nf'
include { download_gdsc1_data } from './modules/celllinedata.nf'
include { download_gdsc2_data } from './modules/celllinedata.nf'
include { download_gdsc_compound_data } from './modules/celllinedata.nf'

// Gold standard sets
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
include { intersect_psgs } from './modules/goldstandardset.nf'

// Gene annotation
include { convert_tfs_table } from './modules/geneannotation.nf'
include { download_uniprot_human_interpro } from './modules/geneannotation.nf'
include { download_interpro_entry_list } from './modules/geneannotation.nf'
include { select_toplevel_interpro_families } from './modules/geneannotation.nf'
include { download_gnomad_constraint } from './modules/geneannotation.nf'
include { get_tf_regulons } from './modules/geneannotation.nf'
include { download_string_db } from './modules/geneannotation.nf'

// Data preparation (downstream-only processes)
// OmniPath query replaced with pre-downloaded local file (see params.file_omnipath_kinase_substrate)
// include { query_omnipath_kinase_substrate } from './modules/datapreparation.nf'
include { combine_reactome_pathways } from './modules/datapreparation.nf'

// Sanity checks
include { analyse_omics_layers } from './modules/sanitychecks.nf'
include { intersect_context_cone } from './modules/sanitychecks.nf'
include { test_oncogene_addiction } from './modules/sanitychecks.nf'
include { compare_to_drugresponse } from './modules/sanitychecks.nf'

// Tissue essentials
include { plot_tissueessential_overview } from './modules/tissueessentials.nf'
include { plot_tissueessential_overview_decrease } from './modules/tissueessentials.nf'
include { plot_tissueessential_enrichment } from './modules/tissueessentials.nf'
include { plot_tissueessential_enrichment_decrease } from './modules/tissueessentials.nf'
include { analyze_gnomAD_mutations } from './modules/tissueessentials.nf'
include { analyze_gnomAD_mutations_decrease } from './modules/tissueessentials.nf'
include { plot_tissueessential_enrichment_pertissue } from './modules/tissueessentials.nf'
include { plot_tissueessential_enrichment_pertissue_decrease } from './modules/tissueessentials.nf'
// Cancer drivers
include { plot_cancerdrivers_overview } from './modules/cancerdrivers.nf'
include { plot_cancerdrivers_overview_decrease } from './modules/cancerdrivers.nf'
include { plot_cancerdrivers_ras_focus } from './modules/cancerdrivers.nf'
include { run_genie_lof_analysis } from './modules/cancerdrivers.nf'


// =====================================================================================
// Sub-workflows
// =====================================================================================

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

workflow SANITY_CHECKS {
    take:
        meta_essentiality_mutation_data
        plmcecs_inputs
        gene_cln_cont_table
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
        gene_cln_cont_table_data = gene_cln_cont_table.map { tuple ->
            tuple[0..-2]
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

    emit:
        gene_annot_core_never = intersect_context_cone.out.geneannot
}

workflow GOLDSTANDARD {

    take:
        cont_tissincr
        cont_cdincr
        geneannotcone
        tfs_table

    main:

        cont_tissincr = cont_tissincr.map { tuple ->
            tuple[0..-3] + [tuple[-1]]
        }

        cont_cdincr = cont_cdincr.map { tuple ->
            tuple[0..-3] + [tuple[-1]]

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
        Tincrease = assoc_classification
            .filter { cd_definition, thr_ncln, weight_thres_cd, weight_thres_cd_multiplier, weight_thres_tissue_multiplier, tiss_cd_cont_thrs_multiplier, ncln_thres, tabletype, filepath ->
                tabletype == 'Tincrease'
            }

        Tdecrease = assoc_classification
            .filter { cd_definition, thr_ncln, weight_thres_cd, weight_thres_cd_multiplier, weight_thres_tissue_multiplier, tiss_cd_cont_thrs_multiplier, ncln_thres, tabletype, filepath ->
                tabletype == 'Tdecrease'
            }

        plot_tissueessential_overview(Tincrease)
        plot_tissueessential_overview_decrease(Tdecrease)

        enrichment_input = Tincrease
            .combine(geneannotcone, by:[0,1,2,3,4,5,6])
            .combine(tfs_table)
            .combine(interpro_toplevel_families)
            .combine(uniprot_interpro)
        
        plot_tissueessential_enrichment(enrichment_input)

        enrichment_input_decrease = Tdecrease
            .combine(geneannotcone, by:[0,1,2,3,4,5,6])
            .combine(tfs_table)
            .combine(interpro_toplevel_families)
            .combine(uniprot_interpro)
        
        plot_tissueessential_enrichment_decrease(enrichment_input_decrease)

        enrichment_tissue_input = Tincrease
            .combine(geneannotcone, by:[0,1,2,3,4,5,6])
            .combine(tf_regulons)
        plot_tissueessential_enrichment_pertissue(enrichment_tissue_input)

        enrichment_tissue_input_decrease = Tdecrease
            .combine(geneannotcone, by:[0,1,2,3,4,5,6])
            .combine(tf_regulons)
        plot_tissueessential_enrichment_pertissue_decrease(enrichment_tissue_input_decrease)
        
        constraint_input = Tincrease
            .combine(geneannotcone, by:[0,1,2,3,4,5,6])
            .combine(gnomad_constraint)

        analyze_gnomAD_mutations(constraint_input)

        constraint_input_decrease = Tdecrease
            .combine(geneannotcone, by:[0,1,2,3,4,5,6])
            .combine(gnomad_constraint)

        analyze_gnomAD_mutations_decrease(constraint_input_decrease)

}

workflow CANCERDRIVERS {
    take:
        assoc_classification
        geneannotcone
        gene_annot_core_never
        gene_cln_cont_table

    main:
        stringdb_files = download_string_db()
        omnipath_kinase_substrate = Channel.fromPath(params.file_omnipath_kinase_substrate)
        
        reactome_pathway_files = Channel.fromPath("${params.data_dir}/Reactome_pathway_*")
            .toList()
        combined_reactome_pathways = combine_reactome_pathways(reactome_pathway_files)
        
        CDincrease = assoc_classification
            .filter { cd_definition, thr_ncln, weight_thres_cd, weight_thres_cd_multiplier, weight_thres_tissue_multiplier, tiss_cd_cont_thrs_multiplier, ncln_thres, tabletype, filepath ->
                tabletype == 'CDincrease'
            }
        Tincrease = assoc_classification
            .filter { cd_definition, thr_ncln, weight_thres_cd, weight_thres_cd_multiplier, weight_thres_tissue_multiplier, tiss_cd_cont_thrs_multiplier, ncln_thres, tabletype, filepath ->
                tabletype == 'Tincrease'
            }
        overview_input = CDincrease
            .combine(Tincrease, by:[0,1,2,3,4,5,6])

        CDdecrease = assoc_classification
            .filter { cd_definition, thr_ncln, weight_thres_cd, weight_thres_cd_multiplier, weight_thres_tissue_multiplier, tiss_cd_cont_thrs_multiplier, ncln_thres, tabletype, filepath ->
                tabletype == 'CDdecrease'
            }
        Tdecrease = assoc_classification
            .filter { cd_definition, thr_ncln, weight_thres_cd, weight_thres_cd_multiplier, weight_thres_tissue_multiplier, tiss_cd_cont_thrs_multiplier, ncln_thres, tabletype, filepath ->
                tabletype == 'Tdecrease'
            }
        overview_input_decrease = CDdecrease
            .combine(Tdecrease, by:[0,1,2,3,4,5,6])

        plot_cancerdrivers_overview(overview_input)
        plot_cancerdrivers_overview_decrease(overview_input_decrease)

        ras_focus_input = CDincrease
            .combine(geneannotcone, by:[0,1,2,3,4,5,6])
            .combine(combined_reactome_pathways.combined_pathways)
            .combine(omnipath_kinase_substrate)
            .combine(stringdb_files.stringdb_files)
        plot_cancerdrivers_ras_focus(ras_focus_input)

        // GENIE LOF clinical validation
        // Assemble the four association tables (CDincrease, Tincrease, CDdecrease, Tdecrease)
        // keyed by the 7 parameter vals, then combine with the gene annotation file
        // and static external data channels.
        CDincrease_path = CDincrease.map { tuple ->
            tuple[0..6] + [tuple[8]]
        }

        Tincrease_path = assoc_classification
            .filter { it[7] == 'Tincrease' }
            .map { tuple -> tuple[0..6] + [tuple[8]] }

        CDdecrease_path = assoc_classification
            .filter { it[7] == 'CDdecrease' }
            .map { tuple -> tuple[0..6] + [tuple[8]] }

        Tdecrease_path = assoc_classification
            .filter { it[7] == 'Tdecrease' }
            .map { tuple -> tuple[0..6] + [tuple[8]] }

        Notcontext_essential = gene_cln_cont_table.map {
            tuple -> tuple[0..6] + [tuple[-1]]
        }

        genie_assoc_input = CDincrease_path
            .combine(Tincrease_path, by: [0,1,2,3,4,5,6])
            .combine(CDdecrease_path, by: [0,1,2,3,4,5,6])
            .combine(Tdecrease_path, by: [0,1,2,3,4,5,6])
            .combine(Notcontext_essential, by: [0,1,2,3,4,5,6])

        // External GENIE / COSMIC / GoFCards / TSG data channels
        genie_mutations   = Channel.fromPath(params.file_genie_mutations)
        genie_cna         = Channel.fromPath(params.file_genie_cna)
        genie_sample      = Channel.fromPath(params.file_genie_sample)
        genie_gene_matrix = Channel.fromPath(params.file_genie_gene_matrix)
        genie_gene_panels = Channel.fromPath(params.dir_genie_gene_panel, type: 'dir')
        cosmic_cmc        = Channel.fromPath(params.file_cosmic_cmc)
        gofcards          = Channel.fromPath(params.file_gofcards)
        tissue_mapping    = Channel.fromPath(params.file_genie_tissue_mapping)
        tsg_genes         = Channel.fromPath(params.file_tsg_genes)

        genie_lof_input = genie_assoc_input
            .combine(gene_annot_core_never)
            .combine(genie_mutations)
            .combine(genie_cna)
            .combine(genie_sample)
            .combine(genie_gene_matrix)
            .combine(genie_gene_panels)
            .combine(cosmic_cmc)
            .combine(gofcards)
            .combine(tissue_mapping)
            .combine(tsg_genes)

        run_genie_lof_analysis(genie_lof_input)
}


// =====================================================================================
// Main workflow
// =====================================================================================

workflow {

    // ---- Validate required parameters ---- //
    if (!params.plmcecs_dir)
        error "Required: --plmcecs_dir <path to PLMCECS results folder, e.g. output/processed_data/PLMCECS_files/clinpathogenic_10nclns/>"
    if (!params.harmonised_dir)
        error "Required: --harmonised_dir <path to harmonised cell line data folder, e.g. output/processed_data/harmonised_cell_line_datasets/>"
    if (!params.cd_definition)
        error "Required: --cd_definition <cancer driver definition, e.g. clinpathogenic>"
    if (!params.thr_ncln)
        error "Required: --thr_ncln <cell line threshold, e.g. 10>"

    def cd_definition = params.cd_definition
    def thr_ncln = params.thr_ncln as int

    // ---- Load pre-computed PLMCECS input files (from prepare_PLMCECS_input) ---- //
    plmcecs_inputs_ch = Channel.of(
        tuple(
            cd_definition,
            thr_ncln,
            file("${params.plmcecs_dir}/essentiality_scores.csv"),
            file("${params.plmcecs_dir}/model_matrix.csv"),
            file("${params.plmcecs_dir}/softplus_mean_std_fit_coeffs.csv"),
            file("${params.plmcecs_dir}/ncls_percontext.csv")
        )
    )

    // ---- Load pre-computed PLMCECS model output files (from run_PLMCECS) ---- //
    plmcecs_outputs_ch = Channel.of(
        tuple(
            cd_definition,
            thr_ncln,
            file("${params.plmcecs_dir}/trace.hdf5"),
            file("${params.plmcecs_dir}/credibility_intervals.hdf5"),
            file("${params.plmcecs_dir}/guide_loc_scale.hdf5"),
            file("${params.plmcecs_dir}/README.txt")
        )
    )

    // ---- Load harmonised cell line data (from harmonise_input_data) ---- //
    meta_essentiality_mutation_data = Channel.of(
        tuple(
            file("${params.harmonised_dir}/cell_line_metadata.csv"),
            file("${params.harmonised_dir}/cell_line_essentiality.csv"),
            file("${params.harmonised_dir}/cell_line_mutations.csv")
        )
    )

    // ---- Run independent data workflows ---- //
    corenever_essentials = GET_CORE_NEVER_ESSENTIALS()
    tfs_table = convert_tfs_table()
    gene_annotation = GENEANNOTATION()

    expression_data = download_expression_data()
    proteomics_data = download_proteomics_data()
    gdsc1_data = download_gdsc1_data()
    gdsc2_data = download_gdsc2_data()
    gdsc_compoundannot = download_gdsc_compound_data()

    // ---- Create threshold parameter combinations ---- //
    weight_thres_cd_ch = Channel.of(params.weight_thres_cd)
    weight_thres_cd_multiplier_ch = Channel.of(params.weight_thres_cd_multiplier as int)
    weight_thres_tissue_multiplier_ch = Channel.of(params.weight_thres_tissue_multiplier as int)
    tiss_cd_cont_thrs_multiplier_ch = Channel.of(params.tiss_cd_cont_thrs_multiplier as int)
    ncln_thres_ch = Channel.of(params.ncln_thres as int)

    thresholds_combos = create_threshold_file(
        weight_thres_cd_ch,
        weight_thres_cd_multiplier_ch,
        weight_thres_tissue_multiplier_ch,
        tiss_cd_cont_thrs_multiplier_ch,
        ncln_thres_ch
    )

    // ---- Plot PLMCECS input diagnostics ---- //
    prepare_PLMCECS_input_plots(plmcecs_inputs_ch)

    // ---- Call context genes ---- //
    plmcecs_files = plmcecs_inputs_ch
        .join(plmcecs_outputs_ch, by:[0,1])
        .combine(thresholds_combos)
        .combine(corenever_essentials.fiper)
        .combine(corenever_essentials.bagel)

    context_genes = call_context_genes(plmcecs_files)

    // ---- Plot context distributions ---- //
    context_genes_all = context_genes.cdincrease
        .join(context_genes.cddecrease, by: [0,1,2,3,4,5,6,7])
        .join(context_genes.tissueincrease, by: [0,1,2,3,4,5,6,7])
        .join(context_genes.tissuedecrease, by: [0,1,2,3,4,5,6,7])
        .join(context_genes.geneannotcone, by: [0,1,2,3,4,5,6,7])
        .map { it -> 
            def (cd_def, thr_n, weight_cd, weight_cd_mult, 
                weight_tiss_mult, cd_tiss_mult, 
                ncln_thr, thresholds,
                ci_file1, ci_file2,
                cd_file1, cd_file2,
                ti_file1, ti_file2,
                td_file1, td_file2,
                geneannotcone_file
                ) = it
            
            tuple(
                cd_def, thr_n, weight_cd, weight_cd_mult,
                weight_tiss_mult, cd_tiss_mult,
                ncln_thr, thresholds,
                ci_file2, cd_file2, ti_file2, td_file2,
                geneannotcone_file
            )
        }

    plot_cont_distr = plot_context_distributions(context_genes_all)

    // ---- Classify context genes ---- //
    classific_input = context_genes.cdincrease
        .map { tuple -> tuple + ['CDincrease'] }
        .concat(context_genes.cddecrease.map { tuple -> tuple + ['CDdecrease'] })
        .concat(context_genes.tissueincrease.map { tuple -> tuple + ['Tincrease'] })
        .concat(context_genes.tissuedecrease.map { tuple -> tuple + ['Tdecrease'] })

    assoc_classification = classify_cd_context_genes(classific_input)

    // ---- Context genes text output collection ---- //
    outputinfo_contextgenes = context_genes.textoutput
        .join(plot_cont_distr.textoutput, by:[0,1,2,3,4,5,6])

    outputinfo_contextgenes.map { tuplecontent ->
        def concatenatedFile = file("${output_dir}/processed_data/PLMCECS_files/${tuplecontent[0]}_${tuplecontent[1]}nclns/contextgenes_${tuplecontent[2]}cdweight_${tuplecontent[3]}cdmulti_${tuplecontent[4]}tissmulti_${tuplecontent[5]}cdtissmulti_${tuplecontent[6]}nclns/CONTEXTGENES_output_all.txt")
        def content1 = file(tuplecontent[7]).text
        def content2 = file(tuplecontent[8]).text

        concatenatedFile.text = ">>>>>>>>>>>>>CONTEXT_GENES\n" + "----------------------------\n" + content1 + content2
    }

    // ---- Intersect PSGs ---- //
    intersect_psgs(
        context_genes_all
            .combine(Channel.value(file("${params.plmcecs_dir}/model_matrix.csv")))
            .combine(Channel.value(file("${params.harmonised_dir}/cell_line_metadata.csv")))
    )

    // ---- Downstream analysis workflows ---- //

    SANITY_CHECKS(
        meta_essentiality_mutation_data,
        plmcecs_inputs_ch,
        context_genes.geneclncont,
        context_genes.allcontext,
        context_genes.geneannotcone,
        context_genes.cdincrease,
        assoc_classification.assocclassification,
        expression_data.combatexpression,
        proteomics_data.data,
        gdsc1_data.data,
        gdsc2_data.data,
        gdsc_compoundannot.data
    )

    GOLDSTANDARD(
        context_genes.tissueincrease,
        context_genes.cdincrease,
        context_genes.geneannotcone,
        tfs_table.data
    )

    TISSUEESSENTIALS(
        assoc_classification.assocclassification, 
        context_genes.geneannotcone, 
        tfs_table.data, 
        gene_annotation.interpro_toplevel_families,
        gene_annotation.tf_regulons,
        gene_annotation.uniprot_interpro,
        gene_annotation.gnomad_constraint_metrics
    )

    CANCERDRIVERS(
        assoc_classification.assocclassification,
        context_genes.geneannotcone,
        SANITY_CHECKS.out.gene_annot_core_never,
        context_genes.geneclncont,
    )

}
