#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import pandas # 2.1.4
import igraph # 0.11.4
import os


if __name__ == "__main__":
    
    ###########################################################################
    # This script examines all the input combined networks and selects their 
    # those gene pairs for which the semantic similarities have not been 
    # calculated yet. Then it generates a CSV to map all the non-annotated gene 
    # pairs to batches (using an index for each batch). These batches will be 
    # used in a job arrays configuration to calculate the remaining semantic 
    # similarities in a parallel mode on the server.
    #
    # The script is used for both the combinded (increase+decreased) networks
    # (batches=500) and the combined increased network of the selected MAPK 
    # cdgs (batches=250).
    ###########################################################################
    
    # Main directory
    #output_dir = '../results/combined_networks/'
    output_dir = '../results/selected_mapk_cdgs/'
    main_dir = output_dir+'cdg_networks/'
    files = os.listdir(main_dir)
    N_batches = 250 # 500
    dfs = []
    
    dfs = []
    for f in files:
        network = igraph.Graph.Read_Pickle(main_dir+f)
        df = network.get_edge_dataframe()
        df = df.loc[pandas.isnull(df.consensus),:]
        df.reset_index(inplace=True, drop=True)
        pairs = [tuple(e.split('_')) for e in df.loc[:,'edge_str'].tolist()]
        pairs_df = pandas.DataFrame(pairs, columns=['gene1', 'gene2'])
        pairs_df.loc[:,'cdg'] = f.split('.')[0]
        dfs.append(pairs_df)
    pairs_df = pandas.concat(dfs, axis=0)
    pairs_df.reset_index(drop=True, inplace=True)
    
    N = pairs_df.shape[0]
    batches = N_batches
    size = int(round(N/batches))
    new_col = []
    for i in range(1,batches+1):
        if len(new_col) + size > N or i == batches:
            new_col.extend([i]*(N-len(new_col)))
        else:
            new_col.extend([i]*size)

    pairs_df.loc[:,'job_array'] = new_col
    pairs_df.to_csv(output_dir+'network_edges_job_arrays.tsv', sep='\t')