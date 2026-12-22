#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import pandas # 2.1.4
import numpy # 1.26.4
from matplotlib import pyplot as plt


if __name__ == '__main__':
    
    #main_dir = '../results/decreased/'
    main_dir = '../results/increased/'
    filename = main_dir+'louvain_clustering/silhouette_scores.tsv'
    clustering_results_df = pandas.read_csv(filename, sep='\t', index_col=0)
    
    max_sil_scores_dfs = []
    for cdg, cdg_df in clustering_results_df.groupby(by='cdg'):
        for metric, metric_df in cdg_df.groupby(by='metric'):
            score = metric_df.iloc[metric_df.sil_score.argmax(),:].sil_score
            n = metric_df.iloc[metric_df.sil_score.argmax(),:].n
            max_sil_scores_dfs.append([cdg, metric, score, n])
            
    max_sil_scores_df = pandas.DataFrame(max_sil_scores_dfs, columns=['cdg', 'metric','sil_score', 'n'])
    max_sil_scores = pandas.pivot_table(max_sil_scores_df, index='cdg', columns='metric', values='sil_score')
    
    rankings_df = max_sil_scores.rank(axis=1, ascending=False)
    bars = rankings_df.mean(axis=0).to_frame('ranking')
    #bars = bars.droplevel(0, axis=0)
    bars.sort_values(by='ranking', inplace=True)
    fig, ax = plt.subplots(figsize=(8,5))
    y = numpy.arange(len(bars))
    ax.barh(y, bars.loc[:,'ranking'], align='center', color='wheat',
            edgecolor='indianred', height=0.6, linewidth=2)
    ax.set_yticks(y, labels=bars.index, size=12)
    ax.invert_yaxis()  # labels read top-to-bottom
    ax.set_xlabel('Mean ranking based on silhouette scores', size=12)
    ax.set_xticks(numpy.arange(1,8.01,0.5), size=12)
    ax.set_xlim(1,8)
    plt.tight_layout()
    plt.grid(True, alpha=0.25, axis='x')
    plt.savefig(main_dir+'louvain_clustering/mean_ranking_silhouette_scores.pdf')
    
    bars = max_sil_scores.mean(axis=0).to_frame('sil_score')
    #bars = bars.droplevel(0, axis=0)
    bars.sort_values(by='sil_score', inplace=True)
    fig, ax = plt.subplots(figsize=(8,5))
    y = numpy.arange(len(bars))
    ax.barh(y, bars.loc[:,'sil_score'], align='center', color='wheat',
            edgecolor='indianred', height=0.6, linewidth=2)
    ax.set_yticks(y, labels=bars.index, size=12)
    ax.invert_yaxis()  # labels read top-to-bottom
    ax.set_xlabel('Mean silhouette scores', size=12)
    ax.set_xticks(numpy.arange(0,1.01,0.1), size=12)
    plt.tight_layout()
    plt.grid(True, alpha=0.25, axis='x')
    plt.savefig(main_dir+'louvain_clustering/mean_silhouette_scores.pdf')
    
    n_clusters = pandas.pivot_table(max_sil_scores_df, index='cdg', columns='metric', values='n')
    bars = n_clusters.mean(axis=0).to_frame('n')
    #bars = bars.droplevel(0, axis=0)
    bars.sort_values(by='n', inplace=True)
    fig, ax = plt.subplots(figsize=(8,5))
    y = numpy.arange(len(bars))
    ax.barh(y, bars.loc[:,'n'], align='center', color='wheat',
            edgecolor='indianred', height=0.6, linewidth=2)
    ax.set_yticks(y, labels=bars.index, size=12)
    ax.invert_yaxis()  # labels read top-to-bottom
    ax.set_xlabel('Mean number of identified clusters', size=12)
    ax.set_xticks(numpy.arange(2,8,1), size=12)
    ax.set_xlim(2,8)
    plt.tight_layout()
    plt.grid(True, alpha=0.25, axis='x')
    plt.savefig(main_dir+'louvain_clustering/mean_n_clusters.pdf')

