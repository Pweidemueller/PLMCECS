library(simona) # 1.4.0
library(igraph) # 2.3.2
library(tidyr) # 1.3.2

# GO graph creation using the simona library
# 
# This script reads the GO terms description in obo format (this file should be 
# downloaded from https://geneontology.org/docs/download-ontology/) and creates
# a graph object using functions of the simona library. Then, the subgraph
# of biological processes (GO-BP) is selected and the respective GO annotation
# is loaded and integrated on that graph.
# 
# The output graph of GO-BP is saved in the ../data/databases/GO/ directory,
# while a file containing all GO-annotated genes is saved in the ../data/ directory.
#
#
# go-basic.obo accessed 10/02/2026
# hsapiens annotation accessed 10/02/2026 via biomaRt
# mmusculus annotation accessed 11/02/2026 via biomaRt

go_dag <- import_obo('../data/databases/GO/go-basic.obo', 
                     relation_type=c('is_a', 'part_of'))

gobp_dag <- go_dag[["GO:0008150"]]

annotation_df <- read.csv('../data/databases/GO/go_annotation.tsv', sep='\t', 
                          row.names = 1)
annotation_df <- annotation_df[annotation_df$namespace_1003 == 'biological_process',]

terms <- dag_all_terms(gobp_dag)
obsolete_terms = setdiff(unique(annotation_df$go_id), terms)
annotation_df <- annotation_df[!(annotation_df$go_id %in% obsolete_terms),]

annotation_df <- annotation_df[,c('external_gene_name', 'go_id')]
new_annotation_df <- pivot_wider(annotation_df, names_from = 'go_id', 
                                 values_from = 'external_gene_name')
annotation_list <- list()
for (term in names(new_annotation_df)) {
  v <- new_annotation_df[,term]
  annotation_list[[term]] <- as.character(unlist(v))
}

gobp_dag <- add_annotation(gobp_dag, annotation_list)
saveRDS(gobp_dag, '../data/databases/GO/gobp_dag.rds')

gene_with_annotation <- data.frame(gene_symbol=unique(annotation_df$external_gene_name))
write.table(gene_with_annotation, file='../data/all_genes_with_annotation.txt',
            col.names=FALSE, row.names = FALSE, quote = FALSE)
