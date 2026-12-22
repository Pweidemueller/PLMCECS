# This script collects the simplified GO annotation of genes and store them in 
# a list. This list will be used later to calculate the semantic similarities in 
# the semantic networks.

files <- list.files('../data/databases/GO/gene_annotations/')
simplified_annotation_list <- list()
for (f in files) {
  df <- read.csv(paste('../data/databases/GO/gene_annotations/', f, sep=''), sep='\t')
  for (i in 1:dim(df)[1]) {
    row = df[i,]
    gene_symbol <- row$gene_symbol
    terms <- strsplit(row$terms, ';')[[1]]
    simplified_annotation_list[[gene_symbol]] <- terms
  }
}
saveRDS(simplified_annotation_list, '../data/databases/GO/gene_annotations.rds')
