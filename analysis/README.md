# Quercetin and hippocampal expression in Alzheimer’s disease

Report.pdf opens with seven pages of new results, followed by the original seven-page structural supplement with independent pagination. Abstract.pdf is the first page. Graphical-abstract and Context are supplied as editable vector SVG, PDF and high-resolution PNG. The ../structural/ directory contains the earlier molecular inputs, trajectories and analysis scripts.

## Reproduce from the included analysis matrices

Use a working copy. All scripts operate in the current directory and regenerate outputs. R dependencies and versions appear in results/session.txt. Python analysis uses numpy, pandas and matplotlib. PDF assembly uses reportlab, pypdf and Georgia/Arial or Liberation fonts. On the original machine Python plotting and PDF assembly ran in separate environments.

    Rscript analysis.R
    Rscript sensitivity.R
    python3 verify.py
    python3 figures.py
    python3 report.py

sensitivity.R sources reversal.R. The input matrices in the root are sufficient. All seven expression studies were public by the end of 2020. No later cohort was used. The homology, platform and symbol maps are contemporary annotations, not cohorts.

## Source processing

prepare.py and pools.py document how to rebuild inputs from public downloads. They are optional and require the original files, not included. For each GSE use https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc= followed by its accession. Use the GEO series matrices for GSE48350, GSE5281, GSE13899 and GSE139288 saved as GSE<number>.gz. GPL570.gz is the GEO GPL570 annotation file. ag.tsv contains fields 1, 4 and 11 of the GPL21047 SOFT platform table. donors.xls is GSE5281_sample_characteristics.xls. For GSE116166 extract the four .count.tsv.gz files from GSE116166_RAW.tar. hgnc.tsv is the HGNC complete set with symbol and ensembl_gene_id. For GSE138852 strip the GSE138852_ prefix from counts.csv.gz and covariates.csv.gz. For GSE143758 use the supplementary file ending in Hippocampus_3TimeCourses_Astrocytes_WT_AD_Aging.csv.gz as astro.csv.gz. Cell group counts appear in pools.log. Include only the matched mouse ages specified in pools.py. hom.tsv comes from https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt. hm.gmt is the MSigDB_Hallmark_2020 collection from Enrichr. Biological contexts are described in the report. The fish means are transcribed group summaries from the earlier project.

## Results

*_design.csv gives the actual model inputs. g is 1 for disease or exposure. Within each experiment the corresponding named CSV has the limma contrast results. Age_* omits ambiguous ages in laser-captured neuron samples. The gene-level differential results use BH adjustment per model. hippocampus.csv records the two statistics and agreement. signature_genes.csv lists measurable genes and treatment statistics for the primary signature. reversal.csv contains all score tests, with n the requested genes per direction before assay matching. Shared, n=100 identifies the three main comparisons. rho uses all overlapping genes in each model (only directionally agreeing genes for Shared). null.csv and projections.csv give exact reference distributions and sample scores respectively. The monocyte sample names index changes relative to the corresponding baseline pair. common.csv and quantile.csv check gene coverage and preprocessing. pathways.csv reports within-model FDR and a separate global adjustment. camera05.csv repeats selected models at the stronger gene correlation. The tests and figures are exploratory, with no claim of prospective registration. No treated AD brain samples or individual zebrafish data were available.
