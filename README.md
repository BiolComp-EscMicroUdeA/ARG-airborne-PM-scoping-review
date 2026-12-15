# Data and code: antibiotic resistance genes in airborne particulate matter (scoping review)

Data and analysis code for the article *Distribution of antibiotic resistance genes in airborne particulate matter: a scoping review* (Vargas, Parra, Cuesta Astroz, Múnera Porras).
Archived version (DOI): https://doi.org/10.5281/zenodo.25218851

## Files

- `analysis.R`: the complete analysis in one script. It makes Figs 2, 3, 4 and 5 and prints the numbers quoted in the Results.
- `charted_data.xlsx`: charted data from the 49 included studies.
  - Sheet `Genes`: one row per report. `Zona_de_muestreo` is the sampling zone (Z1 waste treatment areas, Z2 urban and traffic areas, Z3 livestock farms and grazing areas, Z4 hospitals and medical settings, Z5 educational institutions and university campuses). `Gen_de_resistencia` is the gene as written in the source study.
  - Sheet `Clases`: one row per report. `Sampling_area` is the sampling zone and `Antibiotic_class` the antibiotic class.
- `S1_Table_49_studies.xlsx`: S1 Table of the article, with the characteristics of each included study.
- `LICENSE`: MIT license for the code. The data are shared under CC BY 4.0.

## How to run

1. Install R and the packages: `install.packages(c("readxl","dplyr","tidyr","stringr","forcats","ggplot2","UpSetR","patchwork","sf","rnaturalearth","rnaturalearthdata","scales"))`
2. Download all files into one folder and set it as the working directory in R.
3. Run `analysis.R` from top to bottom. A folder `outputs/` is created with the figures (`Fig2.tiff` to `Fig5.tiff`), the tables (`.csv`) and `session_info.txt` (R version).

## Notes

- A "report" is one row of the charted sheets. Relative frequency = reports of a gene (or class) divided by all reports in the zone. It is not an abundance.
- A study that sampled several environments is listed in each corresponding zone.
- Study identifiers are not stored in `charted_data.xlsx`; `S1_Table_49_studies.xlsx` gives the details of each study.
- Fig 1 (flow diagram) was drawn from the record counts given in the Results.
