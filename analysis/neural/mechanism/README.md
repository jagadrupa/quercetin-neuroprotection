# Quercetin and neuronal injury

Open neural/mechanism/Report.pdf. Pages M1–M5 contain the new analysis. Earlier analyses follow as appendices. The standalone figures have PDF, SVG and PNG versions.

From neural/mechanism run the following with Python 3 (pandas, NumPy, Matplotlib, ReportLab, pypdf) and R (limma, edgeR, data.table). Report fonts use macOS Georgia and Arial or Linux Liberation fonts.

    python3 prep.py
    Rscript analysis.R
    python3 plots.py
    python3 report.py

The archived parent tables are required. See ../README.md for the cortical and precursor datasets. ko.gz and pfc.gz are GEO series matrices GSE122422 and GSE162315 in wild-type then knockout order. 25454.tsv and 29456.tsv are the corresponding GEO platform tables. mouse.tsv is TRRUST v2 (https://www.grnpedia.org/trrust/). refGene.gz and mrna.gz are UCSC mm10 database/refGene.txt.gz and transcript FASTA refMrna.fa.gz respectively. The archived hits.tsv can optionally be rebuilt before prep.py.

    awk -F '\t' '$2=="protein_coding" && length($4)==60{print $1,$4}' 25454.tsv > probes.txt
    c++ -std=c++17 -O3 map.cpp -o align
    gzip -dc mrna.gz | ./align > hits.tsv

scores.csv gives coverage, direction, median log2 change, mean standardised score difference, exact permutation P and BH q or descriptive rank. camera.csv gives competitive results for two assumed correlations. samples.csv uses g=1 for exposed or knockout. ranks.csv holds individual compounds. genes.csv contains gene estimates. modules.csv and targets.csv document membership. dose.csv records qualitative observations from PMID 18602817. Panels c and d summarise published findings without digitising figures or estimating unreported values.
