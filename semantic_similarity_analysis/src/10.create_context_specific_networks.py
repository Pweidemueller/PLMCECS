#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import pandas # 2.1.4
import igraph # 0.11.4
import numpy # 1.26.4
import itertools
import os


if __name__ == '__main__':

    ###########################################################################
    # The context-essential or proliferation-suppressor genes are selected for
    # each cancer driver gene (cdg). Information about their association with
    # unique or multiple tissues is created. Finally a fully connected network
    # (all vs all) is created for each cdg and all the derived information about
    # the edges and the nodes is stored as attributes. There are two requirements
    # for the generated networks:
    # 1. A cdg should have more than 10 genes
    # 2. Only GO-annotated genes are used for the generation of networks
    #
    # The outout networks are stored in the ../results/increases/cdg_networks/ 
    # or ../results/decreased/cdg_networks/ directory.
    ###########################################################################

    ###########################################################################
    # Inputs
    ###########################################################################
    
    # Main directories to retrieve data and store the generated networks
    #main_output_dir = '../results/increased/' # for context-essential genes
    main_output_dir = '../results/decreased/' # for proliferation-suppressor genes
    os.makedirs(main_output_dir, exist_ok=True)
    data_dir = '../data/'
    
    # Genes with GO annotation - only these genes will be used to create the 
    # networks, because they should have GO annotation to calculate the semantic
    # similarities
    filename = data_dir+'all_genes_with_annotation.txt'
    F = open(filename, 'r')
    annotated_genes = [line.strip() for line in F.readlines()]
    F.close()
    
    # Lists of essential and proliferation-suppressor genes from PLMCECS
    #filename = data_dir+'results/CDincrease_sign_pot_associations_geneclass.csv'
    filename = data_dir+'results/CDdecrease_sign_pot_associations_geneclass.csv'
    plmcecs_inc_df = pandas.read_csv(filename, sep=',')
    # Keep lists with more than 10 genes
    counts = plmcecs_inc_df.loc[:,'Cancer_Driver'].value_counts()
    cdgs = counts[counts > 10].index.tolist() # 
    
    ###########################################################################
    # Main process
    ###########################################################################
    
    # Read the results from PLMCECS and create some draft objects
    matrices = {} # they will store data for the tissue-specificity
    metadata = []
    for cdg in cdgs:
        context_specific_df = plmcecs_inc_df.loc[plmcecs_inc_df.loc[:, 'Cancer_Driver'] == cdg, :]
        tissues = context_specific_df.loc[:,'Tissues'].unique().tolist()
        genes0 = context_specific_df.loc[:,'Gene'].unique().tolist()
        genes = list(set(genes0).intersection(annotated_genes)) # keep the annotated genes
        matrix = pandas.DataFrame(numpy.zeros((len(genes), len(tissues))))
        matrix.index = genes
        matrix.columns = tissues
        for gene in genes:
            tmp_tissues = context_specific_df.loc[context_specific_df.loc[:,'Gene'] == gene, 'Tissues'].tolist()
            matrix.loc[gene, tmp_tissues] = 1
        metadata.append([cdg, len(genes0), len(genes), ';'.join(tissues)])
        matrices.update({cdg:matrix})
    metadata = pandas.DataFrame(metadata, columns=['cdg', 'genes', 'annotated_genes', 'tissues'])
    metadata.to_csv(main_output_dir+'cdg_metadata.tsv', sep='\t')
    
    # Generate the networks and annotate nodes and edges
    output_dir = main_output_dir+'cdg_networks/'
    os.makedirs(output_dir, exist_ok=True)
    for cdg, matrix in matrices.items():
        # attributes for the nodes
        nodes = []
        for gene, row in matrix.iterrows():
            tmp = [gene]
            row = row[row > 0]
            if len(row) == 1: # robustly unique gene
                tmp.append('unique')
            else:
                tmp.append('shared')
            tmp.append(row.index.tolist())
            nodes.append(tmp)
        # attributes for the edges
        edges = []
        gene_pairs = list(itertools.combinations(matrix.index, r=2))
        for gene1, gene2 in gene_pairs:
            pair = sorted([gene1, gene2])
            tmp = pair[:]
            tmp.append('_'.join(pair))
            if (matrix.loc[pair,:].sum(axis=0) > 1).any() and (matrix.loc[pair,:].sum(axis=1) == 1).all():
                tmp.append('uniquely_intra-tissue')
            elif (matrix.loc[pair,:].sum(axis=0) > 1).any():
                tmp.append('intra-tissue')
            else:
                tmp.append('inter-tissue')
            edges.append(tmp)
        # data frames for nodes and edges
        nodes = pandas.DataFrame(nodes, columns=['node', 'classification', 'tissues'])
        edges = pandas.DataFrame(edges, columns=['gene1', 'gene2', 'edge_str', 'label'])
        # network
        network = igraph.Graph.DataFrame(edges, vertices=nodes, directed=False, use_vids=False)
        network.write_pickle(fname=output_dir+cdg+'.pkl')
