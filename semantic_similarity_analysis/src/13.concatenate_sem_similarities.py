#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import pandas # 2.1.4
import os


if __name__ == '__main__':
    
    ###########################################################################
    # This script gathers all the generated CSV files with the calculated 
    # semantic simialrities and create a new global one. Additionally it
    # calculated a consensus similarity by averaging the 7 existing scores.
    ###########################################################################
    
    main_dir = '../results/increased/'
    #main_dir = '../results/decreased/'
    
    # Collect the output semantic similarity files from the previous task and 
    # concatenate the results in a unique data frame
    files = os.listdir(main_dir+'sem_similarities/')
    dfs = []
    for f in files:
        df = pandas.read_csv(main_dir+'sem_similarities/'+f, sep='\t')
        dfs.append(df)
    sims_df = pandas.concat(dfs, axis=0)
    
    # Calculate the consensus similarity, by averaging all the already calculated scores
    columns = ["Sim_Resnik_1999", "Sim_SimIC_2010","Sim_XGraSM_2013",
               "Sim_AIC_2014", "Sim_GOGO_2018", "Sim_Ancestor","GIC"]
    sims_df.loc[:,'consensus'] = sims_df.loc[:,columns].mean(axis=1).round(4)
    # key column describes the gene pairs
    sims_df.loc[:, 'key'] = sims_df.index.tolist()
    sims_df.drop_duplicates(inplace=True)
    
    network_df = pandas.read_csv(main_dir+'network_edges_job_arrays.tsv', sep='\t', index_col=0)
    network_df.loc[:,'key'] = network_df.loc[:,'gene1'] + '_' + network_df.loc[:,'gene2']
    
    final_df = pandas.merge(network_df, sims_df, right_on='key', left_on='key', how='inner')
    final_df.reset_index(drop=True, inplace=True)
    final_df.to_csv(main_dir+'sem_similarities_for_network_edges.tsv', index=False, sep='\t')