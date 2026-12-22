library(simona) # 1.4.0

# Calculation of gene-wise semantic similarities using their simplified GO 
# annotations and 7 metrics.
#
# This script is executed multiple times on the server, in a parallel, using 
# the job arrays technique. Each task is linked with a specific index number 
# which corresponds to a batch of gene pairs and it is imported as argument 
# from the main bash script that calls the execution. The index is used to subset
# the global pool of gene pairs and select those that are mapped to that index.
#
# 7 semantic metrics are used to calculate the GO terms semantic similarity. The
# GIC metric is calculated using a step-by-step implementation and not the 
# respective function of simona, because this function producesS false results.
#
# The gene-wise similatities are calcualted based on the best match average 
# (BMA) formula.


################################################################################
# Inputs
################################################################################
args = commandArgs(trailingOnly=TRUE)
job_array_index = args[1]

job_arrays_file = '../results/increased/network_edges_job_arrays.tsv'
#job_arrays_file = '../results/decreased/network_edges_job_arrays.tsv'
annotation_file <- '../data/databases/GO/gene_annotations.rds'

output_dir = paste('../results/increased/sem_similarities/', sep='')
#output_dir = paste('../results/decreased/sem_similarities/', sep='')
dir.create(output_dir, showWarnings=FALSE, recursive=TRUE)

gobp_dag <- readRDS('../data/databases/GO/gobp_dag.rds')


################################################################################
# Main process
################################################################################
# Read the file that contains the gene pairs
network_df <- read.csv(job_arrays_file, sep='\t')
# Select the gene pairs that correspond to the input job array index
pairs_df <- network_df[network_df$job_array == as.integer(job_array_index),]
# Load the GO annotation
annotation_list <- readRDS(annotation_file)

# Calculate the semantic similarities for the selected gene pairs
measures = c(
  'Sim_Resnik_1999', 'Sim_Lin_1998', 'Sim_SimIC_2010', 'Sim_XGraSM_2013',
  "Sim_AIC_2014", "Sim_GOGO_2018", 'Sim_Ancestor'
)
results <- c(c('pair', measures, 'GIC'))
for (i in 1:dim(pairs_df)[1]) {
  row <- pairs_df[i,]
  gene1 <- row$gene1
  gene2 <- row$gene2
  key <- paste(gene1, gene2, sep='_')

  terms_set1 = annotation_list[[gene1]]
  terms_set2 = annotation_list[[gene2]]
  sims <- c(key)
  for (method in measures) {
    sim = group_sim(gobp_dag, terms_set1, terms_set2,
                    method = 'GroupSim_pairwise_BMA',
                    control = list(IC_method = 'IC_annotation',
                                   term_sim_method = method),
                    verbose=FALSE)
    sims <- c(sims, round(sim,4))
  }
  extended_terms_set1 = terms_set1
  for (term in terms_set1) {
    ancestors = dag_ancestors(gobp_dag, term = term)
    extended_terms_set1 <- unique(c(extended_terms_set1, ancestors))
  }
  extended_terms_set2 = terms_set2
  for (term in terms_set2) {
    ancestors = dag_ancestors(gobp_dag, term = term)
    extended_terms_set2 <- unique(c(extended_terms_set2, ancestors))
  }
  nom <- sum(term_IC(gobp_dag, intersect(extended_terms_set1, extended_terms_set2), method='IC_annotation', verbose=FALSE))
  den <- sum(term_IC(gobp_dag, union(extended_terms_set1, extended_terms_set2), method='IC_annotation', verbose=FALSE))
  gic = nom/den

  sims <- c(sims, round(gic,4))
  results <- rbind(results, sims)
}

# Write the results
results <- as.data.frame(results)
names(results) <- results[1,]
results <- results[2:dim(results)[1],]
results <- results[!duplicated(results),]
row.names(results) <- results[,1]
results[,1] <- NULL
filename <- paste(output_dir, as.character(job_array_index), '.tsv', sep='')
write.table(results, file = filename, sep='\t', quote=FALSE)

