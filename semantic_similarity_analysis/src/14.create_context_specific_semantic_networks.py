#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import pandas # 2.1.4
import igraph # 0.11.4
import os


if __name__ == '__main__':
    
    ###########################################################################
    # Integration of the calculated similarities in the networks as edge 
    # attributes. The integration is performed by transforming the networks into
    # data frames, merging them with the similarities frames and then 
    # re-constructing the igraph network objects.
    ###########################################################################
    
    # Main directories
    main_dir = '../results/increased/'
    #main_dir = '../results/decreased/'
    output_dir = main_dir+'cdg_networks_with_semantics/'
    os.makedirs(output_dir, exist_ok=True)

    # Integrate the semantic similarities as attributes in the networks
    sem_similarities_df = pandas.read_csv(main_dir+'sem_similarities_for_network_edges.tsv', sep='\t')
    for cdg, cdg_df in sem_similarities_df.groupby(by='cdg'):
        network = igraph.Graph.Read_Pickle(main_dir+'cdg_networks/'+cdg+'.pkl')
        network_df = network.get_edge_dataframe()
        del cdg_df['job_array']
        del cdg_df['cdg']
        del network_df['source']
        del network_df['target']
        edges = pandas.merge(cdg_df, network_df, left_on='key', right_on='edge_str', how='inner')
        nodes = network.get_vertex_dataframe()
        nodes.reset_index(drop=True, inplace=True)
        del edges['key']
        new_network = igraph.Graph.DataFrame(edges, vertices=nodes, directed=False, use_vids=False)
        new_network.write_pickle(fname=output_dir+cdg+'.pkl')