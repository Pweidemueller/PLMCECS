library(biomaRt) # 2.62.1

# This script uses the biomaRt package to retrieve Gene Ontology (GO) 
# annotations from the Ensembl database. The queries are split into three 
# sequential requests because submitting all genes in a single request 
# results in errors.
# The three output dataframes are combined to create the final output.
# The output file is saved in the ../data/databases/GO directory.
#
# hsapiens annotation accessed 10/02/2026 via biomaRt

mart <- useEnsembl(biomart = "ensembl", dataset = "hsapiens_gene_ensembl")
#attributes <- c("external_gene_name", "go_id", "namespace_1003")

attributes <- c("external_gene_name")
annot <- getBM(attributes = attributes, mart = mart)
dim(annot) # 41451

attributes <- c("external_gene_name", "go_id", "namespace_1003")

gene_symbols1 <- annot$external_gene_name[1:14000]
go_annot1 <- getBM(attributes = attributes, mart = mart,
                   filters = "external_gene_name",
                   values = gene_symbols1)

gene_symbols2 <- annot$external_gene_name[14000:28000]
go_annot2 <- getBM(attributes = attributes, mart = mart,
                   filters = "external_gene_name",
                   values = gene_symbols2)

gene_symbols3 <- annot$external_gene_name[28000:dim(annot)[1]]
go_annot3 <- getBM(attributes = attributes, mart = mart,
                   filters = "external_gene_name",
                   values = gene_symbols3)

go_annot <- do.call("rbind", list(go_annot1, go_annot2, go_annot3))

output_dir <- '../data/databases/GO/'
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
filename = '../data/databases/GO/go_annotation.tsv'
write.table(go_annot, file = filename, sep='\t')
