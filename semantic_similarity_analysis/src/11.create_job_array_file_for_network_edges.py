#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import pandas # 2.1.4
import igraph # 0.11.4
import os


if __name__ == "__main__":
    
    ###########################################################################
    # This script generates a CSV file, mapping all gene pairs of the cdg 
    # networks with specific indices (batches) in the range 1-500. These batches 
    # will be used in a job arrays configuration to execute the script which 
    # calculates the semantic similarities of gene pairs, multiple times in a 
    # parallel mode, on the server.
    ###########################################################################
    
    # Main directory
    main_output_dir = '../results/increased/'
    #main_output_dir = '../results/decreased/'
    
    # Read the network objects and create a data frame for the gene pairs
    network_files = os.listdir(main_output_dir+'cdg_networks/')
    dfs = []
    for f in network_files:
        network = igraph.Graph.Read_Pickle(main_output_dir+'cdg_networks/'+f)
        df = network.get_edge_dataframe()
        pairs = [tuple(e.split('_')) for e in df.loc[:,'edge_str'].tolist()]
        pairs_df = pandas.DataFrame(pairs, columns=['gene1', 'gene2'])
        pairs_df.loc[:,'cdg'] = f.split('.')[0]
        dfs.append(pairs_df)
    pairs_df = pandas.concat(dfs, axis=0)
    pairs_df.reset_index(drop=True, inplace=True)

    # Do the separation of gene pairs to batches
    N = pairs_df.shape[0]
    batches = 500
    size = int(round(N/batches))
    new_col = []
    
    for i in range(1,batches+1):
        if len(new_col) + size > N:
            new_col.extend([i]*(N-len(new_col)))
        else:
            new_col.extend([i]*size)
    pairs_df.loc[:,'job_array'] = new_col
    pairs_df.to_csv(main_output_dir+'network_edges_job_arrays.tsv', sep='\t')