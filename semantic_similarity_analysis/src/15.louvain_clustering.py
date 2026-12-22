#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import pandas # 2.1.4
import igraph # 0.11.4
import os
import json # 2.0.9
import numpy # 1.26.4
from sklearn.cluster import AgglomerativeClustering # 1.4.1
from sklearn.metrics import silhouette_score # 1.4.1


def louvain_communities_worker(network, sem_sim_metric, Ntrials=100):
    matrix = numpy.zeros((len(network.vs), len(network.vs)))
    resolution_values = numpy.arange(1.2, 0.8, -0.01)
    for n in range(Ntrials):
        for res in resolution_values:
            res = round(res, 3)
            communities = network.community_multilevel(weights=sem_sim_metric,
                                                       return_levels=False, 
                                                       resolution=res)
            
            pred_labels = -numpy.ones(len(network.vs))
            for en, community in enumerate(list(communities)):
                for vertex_id in community:
                    pred_labels[vertex_id] = en
            modularity = network.modularity(pred_labels, weights=sem_sim_metric, directed=False, resolution=res)
            if modularity <= 0:
                continue
            for community in communities:
                for i in range(len(community)):
                    for j in range(i, len(community)):
                        vertex_i = community[i]
                        vertex_j = community[j]
                        if vertex_i == vertex_j:
                            matrix[vertex_i, vertex_j] += 0.5
                            matrix[vertex_j, vertex_i] += 0.5
                        else:
                            matrix[vertex_i, vertex_j] += 1
                            matrix[vertex_j, vertex_i] += 1                            
    return matrix


def clustering_worker(matrix):
    dist_matrix = (matrix.max() - matrix)**2
    if (dist_matrix == 0).all():
        sil_scores = []
        labels_dict = {}
        return sil_scores, labels_dict
    dist_matrix = dist_matrix/dist_matrix.max()
    sil_scores = []
    labels_dict = {}
    for n in range(2,12):
        if n >= dist_matrix.shape[0]:
            continue
        model = AgglomerativeClustering(n_clusters=n, metric='precomputed', linkage='average')
        labels = model.fit_predict(dist_matrix)
        if len(set(labels)) == dist_matrix.shape[0] or len(set(labels)) == 1:
            continue
        score = silhouette_score(dist_matrix, labels, metric='precomputed')
        sil_scores.append([n, score])
        labels_dict.update({n:labels})
    sil_scores = pandas.DataFrame(sil_scores, columns=['n', 'sil_score'])
    return sil_scores, labels_dict


if __name__ == '__main__':
    
    # Load the semantic networks
    networks_dir = '../results/increased/cdg_networks_with_semantics/'
    #networks_dir = '../results/decreased/cdg_networks_with_semantics/'
    network_files = os.listdir(networks_dir)
    networks = {}
    for f in network_files:
        network = igraph.Graph.Read_Pickle(networks_dir+f)
        cdg = f.split('.')[0]
        networks.update({cdg:network})
    
    # Output folder to store the results from clustering
    output_dir = '../results/increased/louvain_clustering/'
    #output_dir = '../results/decreased/louvain_clustering/'
    os.makedirs(output_dir, exist_ok=True)
    os.makedirs(output_dir+'matrices/', exist_ok=True)
    
    # 
    # 1. Run the analysis:
    # Louvain clustering (louvain_communities_worker)
    # 8 semantic similarity metrics
    # 100 trials
    # resolution values in [1.2, 0.8]
    # 
    # 2. Create (and store) the co-clustering matrix
    # 3. Perform agglomerative clustering (clustering_worker) and return
    # the respective silhouette scores
    #
    numpy.random.seed(1234)
    metrics = ['Sim_Resnik_1999', 'Sim_Lin_1998', 'Sim_SimIC_2010',
               'Sim_XGraSM_2013', 'Sim_AIC_2014', 'Sim_GOGO_2018', 
               'Sim_Ancestor', 'GIC', 'consensus']
    sil_scores_dfs = []
    global_labels_dict = {} 
    for cdg, network in networks.items():
        for sem_sim_metric in metrics:
            matrix = louvain_communities_worker(network, sem_sim_metric, Ntrials=100)
            matrix_df = pandas.DataFrame(matrix, index=network.vs['name'], columns=network.vs['name'])
            matrix_df.to_csv(output_dir+'matrices/'+cdg+'_'+sem_sim_metric+'.tsv', sep='\t')
            sil_scores, labels_dict = clustering_worker(matrix)
            if len(labels_dict) == 0:
                continue
            else:
                pass
            sil_scores.loc[:,'metric'] = sem_sim_metric
            sil_scores.loc[:,'cdg'] = cdg
            sil_scores_dfs.append(sil_scores)
            global_labels_dict.setdefault(cdg, {}).update({sem_sim_metric:labels_dict})
            print(cdg, sem_sim_metric)
    
    global_labels_dict2 = {}
    for cdg, tmp_dict in global_labels_dict.items():
        for sem, sem_dict in tmp_dict.items():
            for n, a in sem_dict.items():
                a = list(a)
                a = [int(i) for i in a]
                global_labels_dict2.setdefault(cdg, {}).setdefault(sem, {}).update({n:a})
    
    
    filename = output_dir+'global_labels_dict.json'
    with open(filename, 'w') as f:
        json.dump(global_labels_dict2, f)
        
    df = pandas.concat(sil_scores_dfs)
    df.reset_index(inplace=True, drop=True)
    df.to_csv(output_dir+'silhouette_scores.tsv', sep='\t')
    
    
    
