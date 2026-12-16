# Morphological Analysis

Datasheets, analysis script and R project for the cob-trait analyses in the paper.

## How to run

Open `Moquegua_Morphology.Rproj`, then run `Maize_analysis_Revision.R` from top to bottom. The script reads the data files below and `../Supplementary/Supplementary_AMS_Full.csv`, and saves each output straight to its folder: the supplementary tables to `Supplementary/`, Figures 3, 4, 5, 7 and 8 and the Table 2 source to `Figures/`, and exploratory outputs to `Exploratory/`. Plots that were explored but are not in the paper are switched off; set `SHOW_EXPLORATORY <- TRUE` near the top of the script to draw them. The header of the script lists every change made during revision.

## Data files

| File | Contents |
|---|---|
| `Merged_Ancient_Maize_Cob_Data_Sheet_with_IDs.csv` | **Main datasheet.** One row per cob (358 cobs; 344 with complete data). Columns are described below |
| `cleaned_Ancient_Maize_Cob_Data_Sheet.csv` / `.xlsx` | First-phase cobs (288, measured directly) with the three separate cupule measurements per cob (top, middle, bottom) and cupule depth |
| `Maize_Morphologika.txt` | 20 pseudo-landmarks per cob for the 36 cobs in the geometric morphometric analysis (Morphologika format). Cobs are listed by their original codes (ZMDNA24_xx); `Supplementary/Supplementary_3D_Model_Key.xlsx` links these to the specimen IDs |

## Datasheet columns (`Merged_Ancient_Maize_Cob_Data_Sheet_with_IDs.csv`)

| Column | Meaning |
|---|---|
| `Specimen_ID` | Specimen ID used in the paper: Site_Lot_Number (e.g. M43_6261_03) |
| `Lot` | Excavation lot (provenience unit) |
| `Old_Sample_ID` | Original museum or paleogenomic code (e.g. ZMDNA24_30) |
| `UCIAMS` | Lab number for AMS-dated cobs |
| `Site` | Site code (M73 Tres Quebradas, M103 Montalvo, M7 Cerro Trapiche, M43 Rio Muerto, M10 Omo, M1 Chen Chen, M12 Omo, M11 Omo, M44 Cerro Chamos) |
| `Period` | LF, LF/MH, MH or LIP (assigned from archaeological context) |
| `Phase/Project`, `Phase` | Cultural affiliation and collection phase as recorded |
| `Cob_shape` | Qualitative outline shape |
| `Length_mm`, `Diameter_mm` | Cob length and midpoint diameter, caliper (mm) |
| `Cupule_number` | Number of cupules counted along the length of the cob |
| `Mean_Cupule_Width(mm)`, `Mean_cupule_height(mm)` | Mean of three measurements (top, middle, bottom), mm |
| `Mean_kernel_row` | **Kernel row number**: mean number of cupule (kernel) rows around the cob at top, middle and bottom. Not kernels per row |
| `Total_Wt_g` | Cob weight (g) |

First-phase cobs were measured directly; second-phase cupule traits were measured from images and converted with 72.4 pixels per cm (see `Supplementary/Supplementary_Batch2_Cob_Data_and_Conversion_Check.xlsx`). Three data-entry errors were corrected during revision (M43_6261_03, M103_1161_30, M10_12478_11).

## Outputs written by the script

Supplementary tables cited in the paper (saved to `Supplementary/`): `Supplementary_Morphology_Stats.xlsx` (including the `Within_cob_variation` sheet), `Supplementary_PCA.xlsx`, `Supplementary_Period_MANOVA.xlsx`, `Supplementary_Period_Comparisons.xlsx`, `Supplementary_CDA.xlsx`, `Supplementary_MH_Traits_with_AllSites.xlsx`, `Supplementary_LIP_Traits_with_AllSites.xlsx`, `Supplementary_ChenChen_vs_Omo.xlsx`.

Figures and Table 2 source (saved to `Figures/`): `Figure_3_PCA_biplot.png`, `Figure_4_traits_by_period.png`, `Figure_5_CDA_Traits_Sites.png`, `Figure_7_Cob_Dimensions_MH.png`, `Figure_8_Cupule_Characteristics_MH.png`, `Table_2_Summary_Stats_source.xlsx` (every value in Table 2).

## Exploratory/

Results from exploratory analyses, kept for transparency. **Not used in the paper.**

| File | Contents |
|---|---|
| `Exploratory/CDA_M12_M73_Traits.xlsx` | Tukey HSD comparisons for Tres Quebradas M73 (cupule number) and Omo M12 (kernel row number) against the other sites, run to follow up the CDA |
| `Exploratory/Period_Planned_Contrasts.xlsx` | Planned contrasts between periods (written when the script runs); the paper reports Games–Howell tests instead |
| `Exploratory/Style_PC1_Comparison_Results.xlsx` | Earlier comparison of PC1 scores between Chen Chen-style and Omo-style sites; replaced by `Supplementary/Supplementary_ChenChen_vs_Omo.xlsx` |
| `Exploratory/TukeyHSD_M7_Transition.xlsx` | MANOVA and Tukey HSD comparing Late Formative, Cerro Trapiche M7 and Middle Horizon cobs. This repeats the period comparison with a different test; the paper reports `Supplementary_Period_Comparisons.xlsx` instead |
| `Exploratory/Summary_Traits_By_Period.xlsx` | Earlier summary statistics of each trait by period; Table 2 uses `Figures/Table_2_Summary_Stats_source.xlsx` |
| `Exploratory/Trait_Summary_AMS.xlsx` | Trait summaries for the 20 AMS-dated cobs only (descriptive; too few cobs per period for tests) |

`Style_PC1_Comparison_Results.xlsx` comes from an earlier version of the analysis and is kept for reference; the script writes the others when it runs.
