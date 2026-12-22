#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import pandas # 2.1.4
import igraph # 0.11.4
import os


if __name__ == '__main__':
    
    ###########################################################################
    # This script intergrates the newly calculated semantic similarities in the 
    # combinded networks as edge attributes. Part of the similarities had been 
    # calculated in the previous part of the analysis (the creation of 
    # cancer-driver specific networks), so they already exist in the network.  
    # The output networks have all the edges annotated with the 8 semantic 
    # metrics and are ready to be used for the identification of semantic 
    # communities.
    ###########################################################################
    
    #type_of_networks = 'combined_networks'
    type_of_networks = 'mapk_cdgs'
    
    if type_of_networks == 'combined_networks':
        main_dir = '../results/combined_networks/'
    elif type_of_networks == 'mapk_cdgs':
        main_dir = '../results/selected_mapk_cdgs/'

    # Load the similarities calcualted in the previsou step
    sem_similarities_df = pandas.read_csv(main_dir+'sem_similarities_for_network_edges.tsv', sep='\t')
    
    output_dir = main_dir+'cdg_networks_with_semantics/'
    os.makedirs(output_dir, exist_ok=True)

    # Integrate the calculated semantic similarities in the networks
    for cdg, cdg_df in sem_similarities_df.groupby(by='cdg'):
    
        # The data frame of the new similarities
        cdg_df.rename({'key':'edge_str'}, axis=1, inplace=True)
        del cdg_df['job_array']
        del cdg_df['cdg']
        del cdg_df['gene1']
        del cdg_df['gene2']
        
        # Network data frame
        network = igraph.Graph.Read_Pickle(main_dir+'cdg_networks/'+cdg+'.pkl')
        network_df = network.get_edge_dataframe()
        del network_df['source']
        del network_df['target']

        if type_of_networks == 'combined_networks':
            labels_df = network_df.loc[:,['edge_str', 'label']]
            # New network data frame for the edge pairs for which the similarites 
            # were calculated
            cdg_df = pandas.merge(cdg_df, labels_df, left_on='edge_str', right_on='edge_str', how='inner')
        
        # Select thes edges for which the semantic similarities have been calculated
        # during the creation of increased and decreased context-specific networks
        new_network_df = network_df.loc[~pandas.isnull(network_df.consensus),:]
        # Concatenate the two network data frames
        new_network_df = pandas.concat([new_network_df, cdg_df], axis=0)
        
        # Finally create/modify the edges and nodes data frame to generate
        # the new networks
        nodes = network.get_vertex_dataframe()
        nodes.reset_index(drop=True, inplace=True)
    
        tmp = new_network_df.edge_str.apply(lambda x: x.split('_')[0])
        new_network_df.insert(0, 'source', tmp)
        tmp = new_network_df.edge_str.apply(lambda x: x.split('_')[1])
        new_network_df.insert(1, 'target', tmp)
        new_network_df.fillna(0, inplace=True)
        
        new_network = igraph.Graph.DataFrame(new_network_df, vertices=nodes, directed=False, use_vids=False)
        
        # Update the attributes of network nodes
        if type_of_networks == 'combined_networks':
            tissues = []
            types = []
            for index, row in new_network.get_vertex_dataframe().iterrows():
                gene_tissues = []
                if not pandas.isnull(row['increased_classification']):
                    gene_tissues.extend(row['increased_tissues'])
                if not pandas.isnull(row['decreased_classification']):
                    gene_tissues.extend(row['decreased_tissues'])
                gene_tissues = list(set(gene_tissues))
                tissues.append(gene_tissues)
                
                if row['type'] == 'increased':
                    gene_type = ['increased']
                elif row['type'] == 'decreased':
                    gene_type = ['decreased']
                else:
                    gene_type = ['increased','decreased']
                types.append(gene_type)
            new_network.vs.set_attribute_values('tissues', tissues)
            new_network.vs.set_attribute_values('types', types)
        elif type_of_networks == 'mapk_cdgs':
            tissues = []
            cdgs = []
            for index, row in new_network.get_vertex_dataframe().iterrows():
                gene_tissues = []
                gene_cdgs = []
                if row['HRAS'] == 1:
                    gene_tissues.extend(row['HRAS_tissues'])
                    gene_cdgs.extend(['HRAS'])
                if row['KRAS'] == 1:
                    gene_tissues.extend(row['KRAS_tissues'])
                    gene_cdgs.extend(['KRAS'])
                if row['NRAS'] == 1:
                    gene_tissues.extend(row['NRAS_tissues'])
                    gene_cdgs.extend(['NRAS'])
                if row['BRAF'] == 1:
                    gene_tissues.extend(row['BRAF_tissues'])
                    gene_cdgs.extend(['BRAF'])
                gene_tissues = list(set(gene_tissues))
                tissues.append(gene_tissues)
                cdgs.append(gene_cdgs)
            new_network.vs.set_attribute_values('tissues', tissues)
            new_network.vs.set_attribute_values('cdgs', cdgs)
        
        # Save the new (updated) network
        new_network.write_pickle(fname=output_dir+cdg+'.pkl')
