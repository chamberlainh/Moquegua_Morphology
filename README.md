# Moquegua Valley Ancient Maize: Cob Morphology and AMS Radiocarbon Dates

Data and analysis code for:

> Chamberlain, H., Paucar Pari, E., Šimková, P. G., Hufford, M. B., Pinhasi, R., Goldstein, P. S., Baitzel, S. I., & Somerville, A. D. (in review). Shape Shifting: Morphological Variation in Ancient Maize (*Zea mays* ssp. *mays*) from the Moquegua Valley, Peru (750 BC–AD 1200). *Journal of Ethnobiology*. [DOI when published]

The study compares cob traits of 344 archaeological maize cobs from nine sites in the middle Moquegua Valley, southern Peru. The cobs are grouped by culture and period: Huaracane (Late Formative, LF), Huaracane-Wari (Cerro Trapiche M7, LF/MH), Tiwanaku (Middle Horizon, MH) and Tumilaca (early Late Intermediate Period, LIP). Twenty cobs were directly dated by AMS radiocarbon (758 BC–AD 1210). A subset of 36 cobs was analyzed with geometric morphometrics of 3D-scan outlines.

## Repository contents

| Folder | Contents |
|---|---|
| `Morphological_Analysis/` | Datasheets, the analysis script, the R project file, and the geometric morphometrics landmark file |
| `Supplementary/` | Supplementary files cited in the paper |
| `Figures/` | Figures 1–8 and Tables 1–3 as submitted |
| `AMS/` | Lab report and OxCal calibration files for the 20 radiocarbon dates |
| `Visuals/` | Earlier exploratory plots, kept for transparency. **Not used in the paper**; several show analyses that were replaced during revision |

Each folder has its own README.

## Reproducing the analysis

1. Open `Morphological_Analysis/Moquegua_Morphology.Rproj` in RStudio (this sets the working directory).
2. Run `Morphological_Analysis/Maize_analysis_Revision.R` from top to bottom.
3. The script writes the supplementary tables to `Supplementary/`, Figures 3, 4, 5, 7 and 8 and the Table 2 source to `Figures/`, and exploratory outputs to `Morphological_Analysis/Exploratory/`.

Analyses were run in R 4.4.2. Packages: readr, dplyr, tidyr, ggplot2, ggpubr, ggrepel, rstatix, car, emmeans, candisc, broom, writexl, multcomp, viridis, RColorBrewer.

Points in the box plots are jittered, so a rerun places them slightly differently from the submitted figures; all statistics are unaffected.

Figure 6 (outline shape, geometric morphometrics) was made in the EVAN Toolbox from `Morphological_Analysis/Maize_Morphologika.txt`; see the Methods of the paper.

## Sample sizes

- 344 cobs are analyzed: all cobs with complete data for the seven traits (288 measured directly, 56 from photographs and 3D models). The datasheet holds 358 cobs; 14 second-phase cobs lack a cupule count and are excluded from all trait analyses.
- 36 cobs (9 per group) were used for geometric morphometrics.
- 20 cobs were AMS dated.

## 3D models

3D surface models of the second-phase cobs: https://webserver.anthro.univie.ac.at/heascloud/index.php/f/31564. A video of the outline-plane procedure: https://doi.org/10.5281/zenodo.23500772.

## Citation

Please cite the paper above. To cite this repository, use its Zenodo DOI: [add after creating the Zenodo release].

## License

Code: MIT License. Data, tables and figures: CC BY 4.0. See `LICENSE`.

## Contact

Heather Chamberlain-Irwin, University of Vienna. heather.chamberlain.irwin@univie.ac.at
