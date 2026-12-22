library(simona) # 1.4.0

# This script creates a job array mapping for GO-annotated genes to enable
# parallel processing of their GO annotations in the next step. During that step,
# the GO annotations are filtered to retain only semantically unique terms for
# each gene. The resulting job array mapping is used to distribute the workload
# across parallel jobs on the server. 496 batches of genes are created.

# Input GO-BP graph
gobp_dag <- readRDS('../data/databases/GO/gobp_dag.rds')
# Background genes
background <- as.character(unlist(term_annotations(gobp_dag, 'GO:0008150')))
# Some parameters to split the background
N <- length(background)
batches = 500
size = round(N/batches)
# Split the genes and annotated each batch with an index
df <- c()
array_index <- 1
for (i in seq(1, length(background), size)) {
  j = i+size-1
  if (j > N){
    j = N
  }
  tmp_df <- data.frame(gene=background[i:j], array_index=array_index)
  df <- rbind(df, tmp_df)
  array_index <- array_index+1
}
names(df) <- c('gene_symbol', 'job_array')
write.table(df, '../data/databases/GO/job_arrays_for_gene_annotation.tsv', sep='\t')
