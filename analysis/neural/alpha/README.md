# Quercetin, α7 and NRF2

The current report and standalone abstract are at the repository root. The integrated figure is in figures/. The original analysis plots remain here. Archived earlier editions remain in their original folders. The AChE study is unchanged. New tests use pre-2021 experimental data. Software versions are contemporary.

## Reproduce

Run in analysis/neural/alpha after unpacking the complete study. Use the supplied docking outputs to reproduce the analysis without running Vina, or regenerate them with the first command. It requires AutoDock Vina 1.2.7 and mk_prepare_receptor.py on PATH, Meeko 0.9.0, RDKit 2026.09.3 and NumPy. Results may vary slightly with platform.

    python3 dock.py >run.log 2>&1
    python3 measure.py
    Rscript test.R >test.log 2>&1
    python3 plot.py
    python3 build.py

Analysis uses NumPy, pandas, matplotlib, edgeR and data.table. The PDF uses pypdf, reportlab and Georgia/Arial or Liberation fonts. session.txt gives R versions. The included ../link/Report.pdf supplies the cross-species pages and older appendices. Input counts and standardisation are documented in ../README.md and ../link/README.md.

## Coordinates and outputs

The original structure is https://www.rcsb.org/structure/3SQ6 (released 2011, coordinates updated in 2020, synonym metadata revised in 2024). Quercetin uses the neutral AChE input. A and B in run names mark principal chains at A–B and B–C. Control redocks crystallographic epibatidine. Pocket searches use a vacant pocket. Rim searches retain epibatidine at the interface of interest. The searches use different grids and cannot estimate cooperativity. No explicit calcium. The receptor is a soluble chimera.

poses.csv lists all output modes. E185 and D160 measure shortest distances to the corresponding carboxylate oxygens. The contacts field instead considers every heavy atom of each residue within 4 Å. EPJ_min and EPJ_center denote nearest-atom and centroid distances to the crystallographic ligand position. Control RMSD uses atom correspondence from the prepared crystal ligand. The images in Docking use rigid projections of the saved coordinates.

## Expression

The 2017 study at https://pmc.ncbi.nlm.nih.gov/articles/PMC5615458/ identifies the four genes. No expression values were inferred from its figures. panel.csv uses GSE110256 RNA measurements for 218 compounds, one sample each. Higher scores rank first. The four-gene score is panel, the disjoint NRF2 score is other15 and adjusted residuals are adjAche, adjBoth and excess. The first uses Ache log2 change, the second adds prefix and neuronal marker index, the last also adds other15. The full target list is in ../mechanism/modules.csv. subsets.csv enumerates overlapping alternative panels, without treating them as independent tests. Three genes in the four-gene set are shared with the original 18 NRF2 targets. Chrna7 expression is calculated from direct mouse counts.

An RNA adjustment does not control AChE activity. This analysis cannot distinguish direct receptor modulation from convergence on the same stress-responsive genes.

pair and pairRank restrict the expression score to HMOX1 and OSGIN1, the two genes from figure 8d of the 2017 study. This overlapping panel tests sensitivity to gene selection.
