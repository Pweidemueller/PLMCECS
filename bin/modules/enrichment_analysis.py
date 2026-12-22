from scipy import stats
import pandas as pd

def compute_fisher(cat, setid, cat_to_genes, set_to_genes, background, set_id_to_name):
    genes_in_cat = cat_to_genes[cat]
    genes_with_set = set_to_genes[setid]
    genes_in_cat_with_set = genes_in_cat & genes_with_set
    # |             | In category | Not in category |
    # | set         |      a      |        b        |
    # | not-set     |      c      |        d        |
    a = len(genes_in_cat_with_set)
    b = len(genes_with_set) - a
    c = len(genes_in_cat) - a
    d = len(background) - (a + b + c)
    contingency = [[a, b], [c, d]]
    if (a + b == 0) or (c + d == 0) or (a + c == 0) or (b + d == 0):
        oddsratio, p_value = float('nan'), float('nan')
    else:
        oddsratio, p_value = stats.fisher_exact(contingency, alternative="greater")
    return {
        'gene_category': cat,
        'set_name': set_id_to_name.get(setid, ''),
        'set_ID': setid,
        'nb_genes_cat_set': a,
        'nb_genes_NOTcat_set': b,
        'nb_genes_cat_NOTset': c,
        'nb_genes_NOTcat_NOTset': d,
        "odds_ratio": oddsratio,
        "p_value": p_value,
        "genes_cat_set": ";".join(sorted(genes_in_cat_with_set))
    }

def test_enrichment(cat_to_genes, set_to_genes, set_id_to_name, background):

    # Use compute_fisher for each category
    results = []
    i = 1
    total_tests = len(cat_to_genes) * len(set_to_genes)
    print(f"Performing {total_tests} Fisher's exact tests")
    for cat in cat_to_genes.keys():
        for setid in set_to_genes.keys():
            if i % 1000 == 0:
                print(f"Test {i}/{total_tests}")
            result = compute_fisher(cat, setid, cat_to_genes, set_to_genes, 
                              background, set_id_to_name)
            results.append(result)
            i += 1
    
    results_df = pd.DataFrame(results)
    results_df = results_df.sort_values('p_value')
    results_df['p_value_adjusted'] = stats.false_discovery_control(results_df['p_value'].values, method='bh')
    
    return results_df


def load_msigdb(msigdb_file, min_set_size=1, max_set_size=None):
    """
    Load MSigDB gene sets from a GMT file.
    
    Args:
        msigdb_file (str): Path to the MSigDB gene sets GMT file
        
    Returns:
        dict: Dictionary with gene set names as keys and sets of genes as values
    """
    gene_sets = {}
    
    with open(msigdb_file, 'r') as f:
        for line in f:
            # Split line by tabs
            fields = line.strip().split('\t')
            if len(fields) < 3:  # Skip malformed lines
                continue
                
            # First field is the gene set name, remaining fields after the second are genes
            gene_set_name = fields[0]
            genes = set(fields[2:])  # Skip the second field (URL)
            gene_sets[gene_set_name] = genes
    
    gene_sets = {k: v for k, v in gene_sets.items() if len(v) >= min_set_size}
    if max_set_size is not None:
        gene_sets = {k: v for k, v in gene_sets.items() if len(v) <= max_set_size}
    return gene_sets

def filter_gene_sets(geneset_name, genesets, all_genes):
    check_intersect_genes_sets(geneset_name, genesets, all_genes)
    genesets = {k: v for k, v in genesets.items() if len(set(v).intersection(all_genes))>0}
    return genesets


def check_intersect_genes_sets(geneset_name, genesets, all_genes):
    geneset_genes = set([gene for i in genesets.values() for gene in i])
    diff1 = set(all_genes).difference(geneset_genes)
    diff2 = geneset_genes.difference(set(all_genes))

    print(f"{geneset_name}: {len(diff1)} / {len(all_genes)} CRISPR genes not found in any of the genesets. {len(diff2)} / {len(geneset_genes)} genes in the genesets not found in CRISPR genes.")
