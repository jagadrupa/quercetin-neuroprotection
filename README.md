# Quercetin, cholinergic signalling and NRF2

Could quercetin influence neuronal antioxidant defences through acetylcholinesterase (AChE) or the α7 nicotinic acetylcholine receptor? This computational study combines cross-species docking, short molecular dynamics simulations and reanalysis of public mouse cortical RNA data.

[Read the report](Report.pdf) · [One-page abstract](Abstract.pdf) · [Vector figure](figures/Graphical-abstract.pdf) · [Figure caption](figures/Caption.txt)

![Predicted AChE and α7 interactions and a proposed antioxidant pathway. Dashed arrows indicate hypotheses.](figures/Graphical-abstract.png)

## What the data show

| Analysis | Main observation | Evidence |
| --- | --- | --- |
| AChE docking | All nine top quercetin poses contacted the gorge entrance across zebrafish, human and mouse structures. | [Docking summary](structural/summary.csv) · [Poses](structural/poses) |
| Molecular dynamics | Two predicted mouse poses retained distinct contact patterns over 10 ps in restrained local fragments. The simulations cannot establish long-term stability. | [Trajectories](structural/dynamics) · [Alternative pose](structural/alternative) · [Distances](structural/mouse_distances.csv) |
| α7 receptor model | With epibatidine present, none of six top peripheral poses approached both Glu185 and Asp160 carboxylates within 4 Å. | [Docking figure](analysis/neural/alpha/Docking.pdf) · [All modes](analysis/neural/alpha/poses.csv) |
| Mouse cortical RNA | Quercetin ranked first among 218 compounds for a four-gene score and third for a broader 18-gene NRF2 score. | [Compound scores](analysis/neural/alpha/panel.csv) · [Sensitivity analysis](analysis/neural/alpha/subsets.csv) |

The four genes (*Hmox1*, *Txnrd1*, *Gclc* and *Osgin1*) came from a [published astrocyte experiment](https://pmc.ncbi.nlm.nih.gov/articles/PMC5615458/). The expression changes and rankings come from reanalysis of a [separate mouse cortical screen](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE110256) with one sample per compound and nine vehicle samples. The four-gene score closely tracked 15 other NRF2 targets (Spearman ρ = 0.92).

**Interpretation.** The screen supports an antioxidant response. Its measurements cannot establish α7 dependence, AChE inhibition or protection against Alzheimer’s disease. The neuronal pathway in the illustration is a hypothesis.

## Explore the project

- [Structural analysis](structural/README.md) covers receptor preparation, metabolite docking, controls and trajectory analysis.
- [α7 docking and pathway analysis](analysis/neural/alpha/README.md) covers the [3SQ6 chimera](https://www.rcsb.org/structure/3SQ6), expression scores and sensitivity tests.
- [Cholinesterase inhibitor comparison](analysis/neural/link/README.md) and [NRF2 analysis](analysis/neural/mechanism/README.md) document the comparison groups and pathway definitions.
- [Neural expression analysis](analysis/neural/README.md) and [human Alzheimer’s signatures](analysis/README.md) describe the disease comparisons and public data sources.
- [Illustration source](figures/source/draw.py) and [editable SVG](figures/Graphical-abstract.svg) accompany the integrated figure. Earlier figures and reports remain with their analyses.

## Verify the archived results

Run the following from the repository root with Python, NumPy, SciPy, pandas and MDTraj installed. The checks use saved results and do not require rerunning docking.

```sh
(cd structural && python3 verify.py)
(cd analysis/neural/alpha && python3 verify.py)
(cd analysis && python3 verify.py)
```

To regenerate the report from the archived figures and supporting sections, install ReportLab and pypdf and run the following. Use Georgia and Arial on macOS or Liberation fonts on Linux.

```sh
(cd analysis/neural/alpha && python3 build.py)
cp analysis/neural/alpha/Report.pdf Report.pdf
cp analysis/neural/alpha/Abstract.pdf Abstract.pdf
```

The analyses use experimental data released by the end of 2020. The precursor sensitivity analysis uses a dataset released in 2020 whose article appeared in 2021. Software and annotation versions may be newer. Processed matrices and results are included. The source guides identify original downloads needed for optional preprocessing, including the GSE5281 sample workbook. Public datasets and structural models retain their original attribution and terms.
