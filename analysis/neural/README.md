# Neural signature reversal

The new analysis is in neural/. Run commands in neural/ after unpacking the complete archive. The parent folder contains the original disease contrasts, non-neural analysis and structural supplement.

    python3 inputs.py
    Rscript test.R
    python3 check.py
    python3 plot.py
    python3 build.py

The first step rebuilds mouse input tables from the archived GEO files and ../hom.tsv. Python uses pandas, NumPy and Matplotlib. Report generation needs pypdf and ReportLab and Georgia/Arial or Liberation fonts. R uses data.table, edgeR and limma. The prior project README and results/session.txt describe the original fits.

cortex.gz is the GSE110256 series matrix and cortical.gz is GSE110256_combined.count.txt.gz. GSE150803.gz is the series matrix and neural.gz is GSE150803_normalized_data.txt.gz. GEO search results in search.csv correspond to quercetin AND gse[ETYP] AND 1990:2020[PDAT]. This targeted search cannot exclude other studies. The pre-2021 publication analysis is the cortex screen only. GSE150803 meets a release-date cutoff only. Both are mouse cultures. No SEA-AD files were used.

In reversal.csv Shared at n=100 denotes the main contrast, with n genes per direction before mapping. Cortex and Run3083 are descriptive only. Their raw permutation fractions should not be interpreted as inferential P values because there is one treated sample. Run3083 restricts controls by matching library prefix. The All suffix relaxes detection filtering. scores for the screen ranking use all 227 samples for standardisation and therefore differ from the 10-sample comparison. drug_order.csv is ordered from lowest AD score to highest, ROS_order.csv from highest stress response to lowest. Other rankings are in rank_checks.csv. Gene-level estimates for the cortical sample have no inferential statistics. The stress-response analyses are exploratory. The two precursor conditions were modelled separately, with no between-stage causal inference.
