#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import igraph # 0.11.4
import pandas # 2.1.4
import os
import itertools


if __name__ == '__main__':
    
    ###########################################################################
    # This scirpt is used to combine the context-essential gene networks for 
    # of four selected cancer-driver genes. The networks are aggregated to 
    # create a new global one. Like in the script 20A, the main problem is that 
    # new gene pairs are formed so their semantic similarities should be 
    # calculated. This additional step of semantic similarities calculation is 
    # performed in the following scripts.
    ###########################################################################
    
    
    # Inputs
    selected_cdgs = ['HRAS', 'NRAS', 'KRAS', 'BRAF']
    input_dir = '../results/increased/cdg_networks_with_semantics/'
    output_dir = '../results/selected_mapk_cdgs/cdg_networks/'
    os.makedirs(output_dir, exist_ok=True)
    
    # Load increased network files 
    network_files = os.listdir(input_dir)
    increased_networks = {}
    for f in network_files:
        key = f.split('.')[0]
        if key in selected_cdgs:
            network = igraph.Graph.Read_Pickle(input_dir+f)
            increased_networks.update({key:network})

    # Get the node data frames and modify them
    dfs = []
    for cdg, network in increased_networks.items():
        nodes_df = network.get_vertex_dataframe()
        nodes_df.rename({'classification':cdg+'_classification', 'tissues':cdg+'_tissues'}, inplace=True, axis=1)
        nodes_df.loc[:,cdg] = 1
        nodes_df.set_index('name', inplace=True)
        dfs.append(nodes_df)
    
    # Concatenate all the derived node data frames
    nodes_df = pandas.concat(dfs, ignore_index=False, axis=1)
    nodes_df.insert(0, 'name', nodes_df.index.tolist())
    nodes_df.reset_index(drop=True, inplace=True)
    
    # Get the edge data frame and modify them
    dfs = []
    for cdg, network in increased_networks.items():
        edges_df = network.get_edge_dataframe()
        cols = ['edge_str', 'Sim_Resnik_1999', 'Sim_Lin_1998', 'Sim_SimIC_2010', 'Sim_XGraSM_2013',
                'Sim_AIC_2014', 'Sim_GOGO_2018', 'Sim_Ancestor', 'GIC', 'consensus']
        edges_df = edges_df.loc[:,cols]
        dfs.append(edges_df)
    
    # Concatenate all the derived edge data frames
    existed_edges_df = pandas.concat(dfs, ignore_index=True, axis=0)
    nodes = nodes_df.name.tolist()
    all_pairs = list(itertools.combinations(nodes, 2))
    
    # Create a data frame with all gene pairs (nodes) of the combined network
    # and then merge the previously clalculated semantic similarities. Most
    # of the gene pairs should not have calcualted similarities
    edge_str = ['_'.join(sorted(pair)) for pair in all_pairs]
    all_edges_df = pandas.DataFrame(data={'edge_str':edge_str})
    edges_df = pandas.merge(all_edges_df, existed_edges_df, left_on='edge_str', 
                            right_on='edge_str', how='outer')
    edges_df = edges_df.loc[~edges_df.loc[:,['edge_str']].duplicated(keep='first'),:]
    edges_df.reset_index(drop=True, inplace=True)
    source = edges_df.loc[:,'edge_str'].apply(lambda x: x.split('_')[0])
    edges_df.insert(0, 'source', source)
    target = edges_df.loc[:,'edge_str'].apply(lambda x: x.split('_')[1])
    edges_df.insert(1, 'target', target)
    
    # Create the new network and store it
    new_network = igraph.Graph.DataFrame(edges_df, directed=False, vertices=nodes_df, use_vids=False)
    new_network.write_pickle(fname=output_dir+'selected_cdgs.pkl')
    
    