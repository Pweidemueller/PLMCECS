library(simona) # 1.4.0

# This script exploits the GO graph hierarchy to identify the semantically 
# unique GO  terms associated with each gene. This process reduces semantic 
# redundancy of the annotations, thereby minimizing bias in the calculation of 
# semantic similarities.

# Input index - this process is executed in parallel for hundreds of batches of
# genes on the server, using the job arrays technique. Each task is linked with 
# a specific index, which is imported as argument from the bash script that is
# used to create the parallel tasks.
args <- commandArgs(trailingOnly=TRUE)
job_array_index <- as.integer(args[1])

# Directory to retireve the data and store the resulting annotations
output_dir <- '../data/databases/GO/gene_annotations/'
dir.create(output_dir, showWarnings=FALSE)
# GO-BP graph
gobp_dag <- readRDS('../data/databases/GO/gobp_dag.rds')
# The following file contains the mapping of job array indices and genes
job_array_df <- read.csv('../data/databases/GO/job_arrays_for_gene_annotation.tsv',
                         sep='\t', row.names=1)

gene_symbols <- job_array_df[job_array_df$job_array == job_array_index, 'gene_symbol']
simplified_annotation <- c()
for (gene_symbol in gene_symbols) {
  tmp_terms <- annotated_terms(gobp_dag, gene_symbol)[[1]]
  to_remove <- c()
  for (term in tmp_terms) {
    # For each term retrieve its ancestors
    ancestors <- dag_ancestors(gobp_dag, term = term, include_self = FALSE)
    to_remove <- c(to_remove, ancestors)
  }
  # Remove all the identified ancestors from the list of GO terms
  tmp_terms <- setdiff(tmp_terms, to_remove)
  tmp_terms <- paste(tmp_terms, collapse = ';')
  simplified_annotation <- rbind(simplified_annotation, c(gene_symbol, tmp_terms))
}

simplified_annotation <- as.data.frame(simplified_annotation)
names(simplified_annotation) <- c('gene_symbol', 'terms')
filename <- paste(output_dir, as.character(job_array_index), '.tsv', sep='')
write.table(simplified_annotation, filename, sep='\t', quote = FALSE)