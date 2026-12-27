# Figure reproduction of *Achromobacter siphonis* sp. nov.

**Author:** Celina Janine F. Mundt  
Division of Clinical Bacteriology and Mycology, University Hospital Basel, Switzerland  
ORCID: https://orcid.org/0009-0007-9681-0671

Companion code for the manuscript *Comparative genomics links hospital sink
isolates to two geographically distributed lineages of Achromobacter siphonis
sp. nov.*

## Scope

This repository contains the R scripts and direct input files used to
reproduce the manuscript figures. Sequence data are associated with ENA
BioProject [PRJEB131858](https://www.ebi.ac.uk/ena/browser/view/PRJEB131858).
Comparative genomic results and reference accessions are provided in the
manuscript and its supplementary tables. The analysis methods and software
versions are described in the manuscript.

## Scripts

| Script | Figure | Input files in `data/` |
| --- | --- | --- |
| `Figure_1_RAxML.R` | Initial core-gene phylogram | `figure_1_raxml_tree.nwk`, `figure_1_tip_metadata.tsv` |
| `Figure_2_IQTREE.R` | Expanded core-gene phylogram | `figure_2_iqtree_tree.nwk`, `figure_2_tip_metadata.tsv` |
| `Figure_3_ANI_dDDH.R` | Pairwise relatedness matrix | `figure_3_genome_metadata.tsv`, `figure_3_pairwise_relatedness.tsv` |
| `Figure_S1_TYGS.R` | Complementary TYGS phylogram | `figure_s1_tygs_tree.nwk`, `figure_s1_tip_metadata.tsv` |

The Newick files contain the tree inputs used for plotting, and the TSV files
contain their associated metadata or matrix values. Figure 3 uses the
minimum reciprocal ANI and dDDH formula d4 values from Tables S7 and S9.
For Figure 2, the two terminal outgroup branches are each shortened by
0.25 amino acid substitutions per site for visualization only.

## Software requirements

The figure-generation scripts were developed using **R 4.5.1** and the following R packages:

| Package | Version |
| --- | --- |
| ape | 5.8.1 |
| phangorn | 2.12.1 |
| ggtree | 4.2.0 |
| ggplot2 | 4.0.3 |
| dplyr | 1.2.1 |
| tibble | 3.3.1 |
| scales | 1.4.0 |
| svglite (optional) | 2.2.2 |

The `svglite` package enables SVG export. Cairo graphics support is required for PDF and EPS export. The scripts also record R session information to document the software environment.

## Usage

Install the relevant R packages, then open R in the repository directory and run:

```r
source("Figure_1_RAxML.R", encoding = "UTF-8")
source("Figure_2_IQTREE.R", encoding = "UTF-8")
source("Figure_3_ANI_dDDH.R", encoding = "UTF-8")
source("Figure_S1_TYGS.R", encoding = "UTF-8")
```

Alternatively, use `Rscript Figure_1_RAxML.R` and the corresponding commands
for the other scripts. Keep the `data/` directory next to the scripts.
The scripts create a `figures/` output directory and record session information.
The optional environment variables `ACHROMO_FIGURE_DATA_DIR` and
`ACHROMO_FIGURE_DIR` allow alternative input and output paths.

## License and citation

The R scripts are licensed under the MIT License (see `LICENSE` in the
GitHub repository). Original figure-input data created by the authors are
made available under the [Creative Commons Attribution 4.0 International
license (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/).
Third-party content remains subject to its original terms.

If you use this repository in research, please cite it using the citation
information in `CITATION.cff` and cite the associated manuscript when available.
