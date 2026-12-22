# Input data used in the PLMCECS project
## Essentiality data
CRISPRcleanR corrected integrated CRISPR dataset: Wellcome Sanger Institute (release 1) and Broad Institute (20Q2), using the final version used in Pacini et al. 2021 where intersecting cell lines between Broad and Sanger were merged or dropped based on QC: https://figshare.com/projects/Integrated_CRISPR/78252, Folder: Final Integrated Sanger Broad Essentiality Matrices, link: https://figshare.com/ndownloader/files/26705222. There are also other locations where essentiality files related to the integrated dataset can be found, however we wanted to use the version the authors considered final which is found at that location. We chose to use the CRISPRcleanR corrected version (compared to CERES) because their benchmarked showed it to be better to identify context-dependent essentiality.

The file has to be manually downloaded since figshare sometimes doesn't return the actual file when trying to programmatically download with `wget` or `curl`. Downloaded on 27. June 2024.

Citation: Clare Pacini et al., ‘Integrated Cross-Study Datasets of Genetic Dependencies in Cancer’, Nature Communications 12, no. 1 (12 March 2021): 1661, https://doi.org/10.1038/s41467-021-21898-7.

## Core and never-essential gold standard sets
1. Gold-standard sets of core- and never-essentials based on BAGEL, curated by Vinceti et al. 2021: https://github.com/DepMap-Analytics/CoRe/raw/master/data/. Downloaded the Rdata object and converted to txt file with R on 03.07.2024.
2. Benchmarked extended sets of core-essential genes based on the FiPer method developed by Vinceti et al. 2021: https://github.com/DepMap-Analytics/CoRe/raw/master/notebooks/data/preComputed/FiPer_outputs.RData. Downloaded and converted on 08.07.2024.
    - I've used the FiPer AUC set as this was deemed the best performing one in the benchmarks of Vinceti et al. 

Citation: Alessandro Vinceti et al., ‘CoRe: A Robustly Benchmarked R Package for Identifying Core-Fitness Genes in Genome-Wide Pooled CRISPR-Cas9 Screens’, BMC Genomics 22, no. 1 (17 November 2021): 828, https://doi.org/10.1186/s12864-021-08129-5.

## Cell line meta and omics data
### Cell Model Passports
For the cell line metadata, the 20240110 release was downloaded on 13.05.2026 from https://cog.sanger.ac.uk/cmp/download/model_list_20240110.csv. For annotating the tissue cell lines, we used the `tissue` column in this table.

Citation: van der Meer D, Barthorpe S, Yang W, Lightfoot H, Hall C, Gilbert J, Francies HE, Garnett MJ. Cell Model Passports-a hub for clinical, genetic and functional datasets of preclinical cancer models. Nucleic Acids Res. 2019 Jan 8;47(D1):D923-D929. doi: 10.1093/nar/gky872. PMID: 30260411; PMCID: PMC6324059.

#### Proteomics Data
For most cell line data, DepMap tables were use, however their associated proteomics dataset is outdaded compared to the CMP one. The CMP proteomics data was downloaded on 13.05.2026 from https://cog.sanger.ac.uk/cmp/download/Proteomics_20221214.zip.

- DepMap's proteomics dataset: https://doi.org/10.1016%2Fj.cell.2019.12.023 (published 2020), 375 cell lines; in addition this dataset doesn't seem to be well integrated into the DepMap portal based on several Forum posts.
- CMP's proteomics dataset: https://doi.org/10.1016/j.ccell.2022.06.010 (published 2022), 949 cell lines; I'm using the provided Z-score to compare groups of genes across cell lines; The documentation (https://depmap.sanger.ac.uk/documentation/datasets/proteomics/) clearly states that protein intensities can't be used to compare different genes (just to compare the same gene across cell lines)

Citation: 

### Dependency Map
All files correspond to the 24Q2 data release unless stated otherwise, https://depmap.org/portal/data_page/?tab=allData (select 24Q2 release). 

To find URLs from which tables could be automatically downloaded, we consulted DepMap's csv file detailing links for computational access to the data: we used the API `curl -X GET "https://depmap.org/portal/api/download/files" -H  "accept: application/json"` and then looking for the relevant files of the 24Q2 release in the provided csv file.

Original download URLs (24Q2 release, via Figshare):
- Model metadata (`Model.csv`): https://ndownloader.figshare.com/files/46489732, downloaded on 13.05.2026, named as `depmap_cln_meta.csv`
- Somatic mutations (`OmicsSomaticMutations.csv`): https://ndownloader.figshare.com/files/46500367, downloaded on 27.06.2024, named as `depmap_mutation.csv`
- Expression (`OmicsExpressionProteinCodingGenesTPMLogp1.csv`): https://ndownloader.figshare.com/files/46490878, downloaded on 09.01.2025, named as `DepMap_expression.csv`
- Expression ComBat-corrected (`OmicsExpressionProteinCodingGenesTPMLogp1BatchCorrected.csv`): https://ndownloader.figshare.com/files/46493230, downloaded on 09.01.2025, named as `DepMap_expression_combat.csv`

Citation:
- DepMap, Broad (2024). DepMap 24Q2 Public. Figshare+. Dataset. https://doi.org/10.25452/figshare.plus.25880521.v1
- Tsherniak A, Vazquez F, Montgomery PG, Weir BA, Kryukov G, Cowley GS, Gill S, Harrington WF, Pantel S, Krill-Burger JM, Meyers RM, Ali L, Goodale A, Lee Y, Jiang G, Hsiao J, Gerath WFJ, Howell S, Merkel E, Ghandi M, Garraway LA, Root DE, Golub TR, Boehm JS, Hahn WC. Defining a Cancer Dependency Map. Cell. 2017 Jul 27;170(3):564-576. 

#### Expression data
DepMap changed their sequencing pipeline from unstranded to stranded with release 24Q2, which results in a small batch effect with previous samples. They recommend using the batch effect corrected expression data: https://forum.depmap.org/t/announcing-the-24q2-release/3312.

This is from their documentation: 
> Values are inferred from RNA-seq data using RSEM (stranded or unstranded mode, depending on each sample's sequencing protocol) and are reported after log2 transformation, using a pseudo-count of 1; log2(TPM+1).
> Batch-corrected for strandedness using ComBat https://academic.oup.com/nargab/article/2/3/lqaa078/5909519.

we did not use the Cell Model Passport expression data because expression values of SOX10 in Skin cell lines were 0 even though we expect SOX10 to be expresssed in Skin cell lines.

Citation: 

#### Methylation data
For methylation data there was no file in the 24Q2 release available. It seems Broad does not regularly do the methylation profiling. We took what looked like the latest version as part of the CCLE 2019 release. To locate the right file we downloaded the CSV overview table detailing all available datasets using `curl -X GET "https://depmap.org/portal/api/download/files" -H  "accept: application/json"`. In that table is one entry called `CCLE_RRBS_TSS1kb_20181022.txt.gz`. We downloaded that file from the given URL and deposited it under `data/` on the 23. July 2024 using the following URL `https://storage.googleapis.com/depmap-external-downloads/ccle/ccle_2019/CCLE_RRBS_TSS1kb_20181022.txt.gz?GoogleAccessId=depmap-external-downloads%40broad-achilles.iam.gserviceaccount.com&Expires=1721836304&Signature=R%252BXMRmGnAa1C%252B%252B7xNGAIgtUk1GxSg%252BPVIwe%252BTMwnWDEMS9DZJRrb6t6Bulq6BFHTN%252FDdAMt2%252FuH5hg6YTohMsmrUCutmDWYpjbKWQbENfoJSFGgm0s7XPpgCSe47S9dpZmxQ1LvTpy37BMB6wi01%252F07QKSiMXSrPm7Q5RAkjtB26QFcv7XJ7hFke%252Fdce6coECN1O4VDNFlUFEYpgteA4U2N2oSHgeShMGUwfUXMEtKcla9m5QfexvL%252B4zZi5hDRuZLQrVQn7oQAsd%252BcKDwE0SKXVPYyISXWgQAP%252B8AkPe5LlSQ%252BmDa5XrIbqQ%252Bpj2LixDiT3hIr1fvPIo1Ubh8q8%252FA%3D%3D&userProject=broad-achilles`.

Citation:
- Mahmoud Ghandi, Franklin W. Huang, Judit Jané-Valbuena, Gregory V. Kryukov, ... Todd R. Golub, Levi A. Garraway & William R. Sellers. 2019. Next-generation characterization of the Cancer Cell Line Encyclopedia. Nature 569, 503–508 (2019).

#### Mutational data
There are different options about how to define relevant variants in cancer drivers. The DepMap mutational data offers several columns to make this selection. We tried three different ways.

1. Using `Hotspot` mutations
`Hotspot` mutations are defined as the following:
> A variant is considered a hot spot if it's present in one of the following [data sources]: Hess et al. 2019 paper, OncoKB hotspot, COSMIC mutation significance tier 1, TERT promoter mutations (C228T or C250T)
> [A variant is considerd hotspot if a] variant satisfies at least one of the hotspot criteria above.

For more details on how Broad curated this `Hotspot` column, consult https://storage.googleapis.com/shared-portal-files/Tools/24Q2_Mutation_Pipeline_Documentation.pdf. 

2. Using variants with clinical significance (`VepClinSig`)
Mutations with clinical significance (`VepClinSig` column) are annoted as the following:
> ClinVar clinical significance of the dbSNP variant
In the DepMap mutation file one variant can have multiple annotations e.g. `pathogenic&likely_pathogenic&risk_factor`. It seems the vocabulary is based on the ClinVar clinsig dictionary: https://www.ncbi.nlm.nih.gov/clinvar/docs/properties/. From a bit of searching through DepMap's github we couldn't find how these multiple annotations are created.

3. Using oncogene and tumor suppressor variants with high impact (`TumorSuppressorHighImpact` and `OncogeneHighImpact`)
DepMap mutational data provide the following two columns:
> [`OncogeneHighImpact`] If variant is an Oncogene in OncoKB and has VepImpact == HIGH. Oncogene list: https://github.com/broadinstitute/depmap_omics/blob/master/depmapomics/tasks/oncokb_dm/data/onocogene_oncokb.txt
> [`TumorSuppressorHighImpact`] If variant is an Tumor suppressor in OncoKB and has VepImpact == HIGH. Tumor suppressor list: https://github.com/broadinstitute/depmap_omics/blob/master/depmapomics/tasks/oncokb_dm/data/tumor_suppressor_oncokb.txt

__IMPORTANT__: Variants of the most common oncogenes such as KRAS, BRAF etc. do NOT have any or very few variants with VepImpact == HIGH. Therefore we did not go forward with using this approach to select cancer drivers as this would include only a very small set of oncogenes and would not contain any of the main oncogenic drivers such as KRAS.

Citation: 

## Drug response data
### GDSC (Genomics of Drug Sensitivity in Cancer)
Drug response data from the GDSC release 8.5 was used. All files were downloaded from https://www.cancerrxgene.org/ on 13.05.2026.

Original download URLs:
- GDSC1 fitted dose response: https://cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/GDSC1_fitted_dose_response_27Oct23.xlsx , named as `drug_gdsc1.xlsx`
- GDSC2 fitted dose response: https://cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/GDSC2_fitted_dose_response_27Oct23.xlsx , named as `drug_gdsc2.xlsx`
- Screened compounds annotation: https://cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/screened_compounds_rel_8.5.csv , named as `drug_gdsc_compoundannotation.csv`

Citation:

## Sets of gene essentiality-context associations
### Sharma et al. - CEN-tools
We converted the network of gene essentiality-context associations underlying the data presented on http://cen-tools.com into a csv file (CEN-tools data was accessed 15. July 2024). It can be downloaded here: TO DO <INSERT LINK> and the file `CEN-toolsassociations.csv.gz` should be placed in the `data` folder. CEN-tools provides gene essentiality-context associations for a lot of different contexts, we focussed on associations with tissue context and tissue-specific cancer driver contexts.

Citation: 

### Dvir et al.
The authors reported gene essentiality associations with tissue contexts in Supplementary Table 3, Sheet "Tissue-specific genes". The file (`iyac134_supplemental_table_s3.xlsx`) needs to be manually downloaded and placed in the `data` folder since the download link expires after some time. We downloaded it on 9. January 2025 from https://oup.silverchair-cdn.com/oup/backfile/Content_public/Journal/genetics/222/3/10.1093_genetics_iyac134/1/iyac134_supplemental_table_s3.xlsx?Expires=1739485575&Signature=jYEQ9wLWja0VyfjE7d8AcAy66PDdaHrr6iYpqWzUpJsCCRW1wgAzsyu8AcP6F7BuhHeVIN1IIv7miaSSwfYxmebt3RefYoxI0eV3YsLFPInRthydA8PFdMeaqcmHMnCNqkNlqrJ-iKXH7-YjJIePIe6~DE~zga2JqXsQBhDgjbR9qJRgGofMXnlB~v2P2rTKrhdJ-VrtWuOpZ7qz0R3WjWqfAR4InPVCkUynq4GLypsOZiOXjpUJxqSmWYzl1EB4vzHXxwZhSLP3~ZBGBgLt3hX1y~jRBk6bSz6vPtd6Bu~nZt8lnz5DsFh7RxvwfQlj0JNNJc7T1QtBiiMemfhiKg__&Key-Pair-Id=APKAIE5G5CRDK6RD3PGA.


Citation: 

### Pacini et al. - Project Score 2
The authors reported gene essentiality associations with tissue contexts in Table S1, Sheet "Tissue specific core fitness": tissue core fitness genes" (https://ars.els-cdn.com/content/image/1-s2.0-S1535610823004440-mmc2.xls). Downloaded on 13.05.2026. They call associations "dependency-marker associations (DMAs)".

The authors reported gene essentiality associations with cancer type specific cancer driver contexts in Table S5, Sheet "Cancer_Type_Priority_Scores", however this is an aggregated table of the original ANOVA results. We downloaded the underlying ANOVA results from https://figshare.com/ndownloader/files/42811957 ("39_allMarkers_all.Rdata", figshare repo associated with the paper) on 13.05.2026.

Citation: Pacini, C., Duncan, E., Gonçalves, E., Gilbert, J., Bhosle, S., Horswell, S., Karakoc, E., Lightfoot, H., Curry, E., Muyas, F., Bouaboula, M., Pedamallu, C. S., Cortes-Ciriano, I., Behan, F. M., Zalmas, L.-P., Barthorpe, A., Francies, H., Rowley, S., Pollard, J., … Garnett, M. J. (2024). A comprehensive clinically informed map of dependencies in cancer cells and framework for target prioritization. Cancer Cell, 42(2), 301-316.e9.


### Behan et al. - Project Score
The authors reported gene essentiality associations with tissue contexts in Table S3 (entries where gene has "CF" (= core fitness) annotation for a given tissue).

The authors reported gene essentiality associations with cancer type specific cancer driver contexts in Table S8 (cancer type specific ANOVA with biomarkers). All supplementary tables can be downloaded from https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-019-1103-9/MediaObjects/41586_2019_1103_MOESM4_ESM.zip. Downloaded on 13.05.2026.

Citation: 

### Srivatsa et al - Slidr
The authors reported gene essentiality associations with cancer type specific cancer driver contexts using Project DRIVE shRNA data in Supplementary Data 1 (https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-022-35378-z/MediaObjects/41467_2022_35378_MOESM5_ESM.xlsx). Downloaded on 13.05.2026.

The authors also curated associations with literature support (Supplementary Data 2, https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-022-35378-z/MediaObjects/41467_2022_35378_MOESM6_ESM.xlsx). Downloaded on 13.05.2026. However, we didn't consider this list further since it only contained a small number of associations and was very biased to BRAF and TP53 cancer drivers.

The authors also applied Slidr to CERES CRISPR-KO data, results are reported in Supplementary Data 5 (https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-022-35378-z/MediaObjects/41467_2022_35378_MOESM9_ESM.xlsx). Downloaded on 13.05.2026.

Citation:

### Kim et al.
The authors reported gene essentiality associations with tissue contexts in Table S2 (https://static-content.springer.com/esm/art%3A10.1186%2Fs13059-022-02712-z/MediaObjects/13059_2022_2712_MOESM2_ESM.txt). Downloaded on 13.05.2026. Table S2 contains as a matrix of beta coefficients of logistic regression for features (rows) and genes dependencies (column); they chose |coeff| > 1.2 for further analysis.

Citation:

## Gene sets for enrichment analysis
### MSigDB
Because MSigDB requires logging in to access the gene sets, the files had to be downloaded manually and added to this workflow as files rather than allowing downloads as part of the workflow. Go to the https://www.gsea-msigdb.org/gsea/msigdb/collections.jsp website, manually download the following gene sets using "Gene Symbols" and deposit them in the `data` folder of this repository. Check that the file names match the ones set in the `nextflow.config` file.
- `C2: Canonical pathways`: downloaded on 05. July 2025, file name: `c2.cp.v2025.1.Hs.symbols.gmt.txt`
- `C2: Canonical pathways, Reactome subset of CP`: downloaded on 05. October 2025, file name: `c2.cp.reactome.v2025.1.Hs.symbols.gmt`
- `C5: Gene Ontology Biological Process`: downloaded on 05. July 2025, file name: `c5.go.bp.v2025.1.Hs.symbols.gmt.txt`
- `C6: Oncogenic signature gene sets`: downloaded on 05. July 2025, file name: `c6.all.v2025.1.Hs.symbols.gmt.txt`
- `C8: Cell type signature gene sets`: downloaded on 05. July 2025, file name: `c8.all.v2025.1.Hs.symbols.gmt.txt`

Citation:
- Liberzon, A., Subramanian, A., Pinchback, R., Thorvaldsdóttir, H., Tamayo, P., & Mesirov, J. P. (2011). Molecular signatures database (MSigDB) 3.0. Bioinformatics (Oxford, England), 27(12), 1739–1740.
- Subramanian, A., Tamayo, P., Mootha, V. K., Mukherjee, S., Ebert, B. L., Gillette, M. A., Paulovich, A., Pomeroy, S. L., Golub, T. R., Lander, E. S., & Mesirov, J. P. (2005). Gene set enrichment analysis: a knowledge-based approach for interpreting genome-wide expression profiles. Proceedings of the National Academy of Sciences of the United States of America, 102(43), 15545–15550.


### Reactome pathways
I manually downloaded the genes associated to the following Reactome pathways from https://reactome.org/PathwayBrowser/ on 02.11.2025.
- `Reactome_pathway_R-HSA-9648002.tsv`: "RAS processing",
- `Reactome_pathway_R-HSA-5673001.tsv`: "RAF/MAP kinase cascade",
- `Reactome_pathway_R-HSA-5673001-2.tsv`: "MAP2K and MAPK activation",
- `Reactome_pathway_R-HSA-5673001-3.tsv`: "Negative regulation of MAPK pathway",
- `Reactome_pathway_R-HSA-5673001-4.tsv`: "RAF activation"

### GnomAD
GnomAD provides their constraint analysis, comparing observed vs expected synonymous, missense and loss of function mutations across a large number of healthy samples, as download. I used Version 4.1, downloaded on 30.06.2025 from: https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/constraint/gnomad.v4.1.constraint_metrics.tsv.

### TF regulons
We extracted the regulons of transcription factors from CollecTRI

## Gene annotation
### InterPro protein families
InterPro entry list was downloaded on 01.06.2025 from https://ftp.ebi.ac.uk/pub/databases/interpro/releases/105.0/entry.list. Top-level InterPro family annotations for human proteins were obtained by cross-referencing with UniProt (see below).

### UniProt human InterPro mapping
Human reviewed (Swiss-Prot) protein entries with InterPro cross-references were downloaded on 01.06.2025 from the UniProt REST API: https://rest.uniprot.org/uniprotkb/stream?fields=accession%2Creviewed%2Cid%2Cprotein_name%2Cgene_names%2Corganism_name%2Clength%2Cxref_interpro&format=tsv&query=%28organism_id%3A9606%29+AND+%28model_organism%3A9606%29+AND+%28reviewed%3Atrue%29

### STRING database
Protein-protein interaction data from STRING v12.0 (human, taxon 9606) was used. Downloaded on 15.11.2025.

Original download URLs:
- Protein links: https://stringdb-downloads.org/download/protein.links.v12.0/9606.protein.links.v12.0.txt.gz
- Protein info: https://stringdb-downloads.org/download/protein.info.v12.0/9606.protein.info.v12.0.txt.gz

### OmniPath kinase-substrate relationships
Kinase-substrate relationships were retrieved from OmniPath on 07.01.2026 using the `omnipath` Python package (`Enzsub` endpoint). The query was run via `bin/query_omnipath_kinase_substrate.py` with the following command:

```
query_omnipath_kinase_substrate.py \
    --all_genes output/processed_data/PLMCECS_files/clinpathogenic_10nclns/contextgenes_std_NEcdweight_1cdmulti_2tissmulti_2cdtissmulti_2nclns/associations/gene_annotated_core.csv \
    --output kinase_substrate_results.csv
```

The result file `kinase_substrate_results.csv` was deposited in the `data/` folder because the OmniPath API can be unreliable.

### COSMIC census
Downloaded from: https://cancer.sanger.ac.uk/census, downloaded .csv by logging in, then transferring the file `Census_allWed Jul 24 10_16_49 2024.csv` to the `data/` folder in this repository. Downloaded on the 24.07.2024 (COSMICv100, GRCh38).

Citation: "Please cite the website address (cancer.sanger.ac.uk) and the paper COSMIC: the Catalogue of Somatic Mutations in Cancer"
https://cancer.sanger.ac.uk/ ; John G Tate et al., ‘COSMIC: The Catalogue Of Somatic Mutations In Cancer’, Nucleic Acids Research 47, no. D1 (8 January 2019): D941–47, https://doi.org/10.1093/nar/gky1015.

### Transcription factors
Used the table of transcription factors from Weidemueller et al. (2021) that is given in Supplementary Table 1. Download the table from https://analyticalsciencejournals.onlinelibrary.wiley.com/action/downloadSupplement?doi=10.1002%2Fpmic.202000034&file=pmic13435-sup-0002-TableS1.xls and deposit it in the `data` folder of this repository.

The version used in the publication was downloaded on 06.04.2025.

Citation:
Weidemüller, Paula, Maksim Kholmatov, Evangelia Petsalaki, and Judith B. Zaugg. ‘Transcription Factors: Bridge between Cell Signaling and Gene Regulation’. PROTEOMICS 21, no. 23–24 (2021): 2000034. https://doi.org/10.1002/pmic.202000034.

### Gene ID mapping
I will use gene ID mapping tables generated by Alessandro Lussana using his pipeline: https://gitlab.ebi.ac.uk/petsalakilab/idmapping. The specific mapping dictionaries were created 30. July 2024.

## Proliferation suppressors
### Lenoir et al.
Lenoir et al. analysed a version of the DepMap data to define proliferation suppressor genes within each cell line. In their available data is a table that contains gene cell line pairs and indicates whether they considered this a proliferation suppressor gene in that cell line. We downloaded the table `avana_output_update_2020_Q4.txt` from https://doi.org/10.6084/m9.figshare.16746040.v1 on 19.10.2026. 

Citation:
- Lenoir, Walter; Hart, Traver (2021). Data Files - Discovery of putative tumor suppressors from CRISPR screens reveals rewired lipid metabolism in acute myeloid leukemia cells. figshare. Dataset. https://doi.org/10.6084/m9.figshare.16746040.v1
- W. Frank Lenoir et al., ‘Discovery of Putative Tumor Suppressors from CRISPR Screens Reveals Rewired Lipid Metabolism in Acute Myeloid Leukemia Cells’, Nature Communications 12, no. 1 (11 November 2021): 6506, https://doi.org/10.1038/s41467-021-26867-8.