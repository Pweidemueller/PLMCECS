#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import igraph # 0.11.4
import pandas # 2.1.4
import os
import itertools


if __name__ == '__main__':
    
    ###########################################################################
    # This scirpt is used to combine the context-essential and proliferation-
    # suppressor gene networks for each cancer-driver gene. The networks are
    # aggregated to create a new global one. The main problem with this 
    # aggregation is that new gene pairs are formed so their semantic 
    # similarities should be calculated, like the previous part of the analysis.
    # This additional step of semantic similarities calculation is performed in
    # the following scripts.
    ###########################################################################
    
    # increased networks
    network_files = os.listdir('../results/increased/cdg_networks_with_semantics/')
    increased_networks = {}
    for f in network_files:
        network = igraph.Graph.Read_Pickle('../results/increased/cdg_networks_with_semantics/'+f)
        key = f.split('.')[0]
        increased_networks.update({key:network})
    
    # decreased networks
    network_files = os.listdir('../results/decreased/cdg_networks_with_semantics/')
    decreased_networks = {}
    for f in network_files:
        network = igraph.Graph.Read_Pickle('../results/decreased/cdg_networks_with_semantics/'+f)
        key = f.split('.')[0]
        decreased_networks.update({key:network})
    
    # output directory
    output_dir = '../results/combined_networks/cdg_networks/'
    os.makedirs(output_dir, exist_ok=True)
    
    # common cancer-driver genes in increased and decreased networks
    common_keys = set(increased_networks.keys()).intersection(decreased_networks.keys())

    for key in common_keys:
        increased_network = increased_networks[key]
        increased_network_df = increased_network.get_edge_dataframe()
        increased_nodes_df = increased_network.get_vertex_dataframe()
        decreased_network = decreased_networks[key]
        decreased_network_df = decreased_network.get_edge_dataframe()
        decreased_nodes_df = decreased_network.get_vertex_dataframe()
        
        new_pairs = list(itertools.product(increased_nodes_df.name.tolist(), 
                                           decreased_nodes_df.name.tolist())
                        )
        new_pairs = list(filter(lambda x: x[0]!=x[1], new_pairs))
        new_pairs_df = pandas.DataFrame(new_pairs, columns=['i', 'd'])
        labels = []
        edge_str = []
        for index, row in new_pairs_df.iterrows():
            tissue_i = increased_network.vs.find(name=row['i'])['tissues']
            tissue_d = decreased_network.vs.find(name=row['d'])['tissues']
            common_tissue = set(tissue_i).intersection(tissue_d)
            if len(common_tissue) == len(tissue_d) == len(tissue_i):
                labels.append('uniquely_intra-tissue')
            elif len(common_tissue) >= 1:
                labels.append('intra-tissue')
            else:
                labels.append('inter-tissue')
            pair = sorted([row['i'], row['d']])
            edge_str.append('_'.join(pair))
        new_pairs_df.loc[:,'label'] = labels
        new_pairs_df.loc[:,'edge_str'] = edge_str
        
        
        # new edge dataframe
        increased_network_df.loc[:,'source'] = increased_network_df.loc[:,'edge_str'].apply(lambda x: x.split('_')[0])
        increased_network_df.loc[:,'target'] = increased_network_df.loc[:,'edge_str'].apply(lambda x: x.split('_')[1])
        decreased_network_df.loc[:,'source'] = decreased_network_df.loc[:,'edge_str'].apply(lambda x: x.split('_')[0])
        decreased_network_df.loc[:,'target'] = decreased_network_df.loc[:,'edge_str'].apply(lambda x: x.split('_')[1])
        new_pairs_df.rename({'i':'source', 'd':'target'}, axis=1, inplace=True)
        new_network_df = pandas.concat([increased_network_df, decreased_network_df, new_pairs_df])
        new_network_df = new_network_df.loc[~new_network_df.loc[:,['edge_str']].duplicated(keep='first'),:]
        
        increased_nodes_df.columns = ['name', 'increased_classification', 'increased_tissues']
        decreased_nodes_df.columns = ['name', 'decreased_classification', 'decreased_tissues']
        new_nodes_df = pandas.merge(increased_nodes_df, decreased_nodes_df, left_on='name', 
                                    right_on='name', how='outer')
        tmp = []
        for index, row in new_nodes_df.iterrows():
            if not pandas.isnull(row).any():
                tmp.append('both')
            elif pandas.isnull(row['decreased_classification']):
                tmp.append('increased')
            else:
                tmp.append('decreased')
        new_nodes_df.loc[:,'type'] = tmp
        new_nodes_df.reset_index(drop=True, inplace=True)
        
        new_network = igraph.Graph.DataFrame(new_network_df, directed=False, vertices=new_nodes_df, use_vids=False)
        new_network.write_pickle(fname=output_dir+key+'.pkl')
        
        
        
        
        
        
        
        
        
        
        
        
        