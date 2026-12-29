# Quercetin, acetylcholinesterase and NRF2

Open Report.pdf in this directory. The report starts with cross-species modelling and then evaluates the pathway connection. The source project is preserved in the parent folders, including earlier editions of the report.

From neural/link in the extracted archive run

    Rscript compare.R > check.txt 2>&1
    python3 plot.py
    python3 build.py

R uses edgeR and data.table. Python uses matplotlib, pandas, NumPy, pypdf and reportlab. PDF typography uses macOS Georgia and Arial or Liberation fonts. The prior neural and mechanism directories contain the input matrices, GEO files, gene sets and their reconstruction scripts. The two docking CSVs are the original comparative study exports. The previous mechanism PDF supplies the seven structural pages and pathway appendices.

comparison.csv gives one drug per row. Gene columns are log2 changes relative to the mean of vehicle log expression. Score is the mean gene-wise z score relative to vehicles. Rank 1 is highest. minimum and maximum are ranks after omitting one target at a time. matchedRank uses 174 drugs with controls sharing a library prefix. Prefix is a technical proxy. Columns marked median and positive summarise the 18 log2 changes. neuralRank is the mean ascending rank across seven neuronal markers.

specificity.csv includes all retained genes outside the 18 targets. rho is the Spearman correlation with target score and within adjusts the ranked vectors for library prefix. receptor.csv is the direct mouse Chrna7 count check. check.txt includes the marker, principal component and leave-one-out sensitivity analyses. session.txt records R versions. Compound-level comparisons are exploratory. The screen provides no direct measures of AChE activity, acetylcholine, receptor stimulation or NRF2 protein.
