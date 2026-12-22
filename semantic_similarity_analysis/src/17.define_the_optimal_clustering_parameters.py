#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import pandas # 2.1.4

if __name__ == '__main__':
    
    ###########################################################################
    # The optimal number of clusters is defined for each cdg given the selected
    # (best performed) semantic similarity metric.
    ###########################################################################
    
    main_dir = '../results/increased/'
    #main_dir = '../results/decreased/'
    filename = main_dir+'louvain_clustering/silhouette_scores.tsv'
    clustering_results_df = pandas.read_csv(filename, sep='\t', index_col=0)
    max_sil_scores_dfs = []
    for cdg, cdg_df in clustering_results_df.groupby(by='cdg'):
        for metric, metric_df in cdg_df.groupby(by='metric'):
            score = metric_df.iloc[metric_df.sil_score.argmax(),:].sil_score
            n = metric_df.iloc[metric_df.sil_score.argmax(),:].n
            max_sil_scores_dfs.append([cdg, metric, score, n])
    max_sil_scores_df = pandas.DataFrame(max_sil_scores_dfs, columns=['cdg', 'metric','sil_score', 'n'])
    
    sem_sim_metric = 'GIC' # this was the best metric
    max_sil_scores_df = max_sil_scores_df.loc[max_sil_scores_df.metric == sem_sim_metric,:]
    filename = main_dir+'louvain_clustering/best_silouette_scores_'+sem_sim_metric+'.tsv'
    max_sil_scores_df.to_csv(filename, sep='\t')
