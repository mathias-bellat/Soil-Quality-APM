

# Data set

This file contains the information on the different data used for
computing the code of paper “Do you like soil? Effect of soil
attractiveness on settlement patterns from the Bronze Age to the Iron
Age in northwestern Kurdistan region (Iraq)”.

All data included in `Data.cvs` list the used and produced data from the
process. The [:file_folder: raw_data](./analysis/data/raw_data) list the
element used as input or covariates for the process and [:file_folder:
derived_data](./analysis/data/derived_data) contains the produced
elements during the process. As the files are too heavy to be contains
in a GitHub repository all the [:file_folder: data](./analysis/data)
folder is available at the Tübingen University repository on
[FDAT](https://doi.org/10.57754/FDAT.1sjzf-yvj16).

## Nature of the data

As some data are not freely accessible and available the full
reproducibility of the covariates can not be assured. To overcome this
problems an additional data folder as been provided to the reviewers and
we provide `.RData` files containing `data.frame` with the extracted
covariates which insure a full reproducibility of the models and
statistics but the the predictions mapping.

## Strucutre of the data

The data are organised in **7** folders each - excepted for the last
one - containing the `raw_data` (e.g. the input and covariates) and the
`dervied_data` (e.g. the export). Theses seven folders are as follow:

- `01 - Soil indexes`: The three soils indexes computation with three
  sub-folders `Iprod`, `SQI` and `Palaeosols`.
- `02 - Oak distribution`: The different attributes and the methodology
  used for computing the oak distribution maps.
- `03 - AMPs`: The computing process of the MaxEnt APMs, the input
  data/covariates, and the produced models along with their exports.
- `04 - Stasistics`: The code and results of the statistical test,
  visual comparision SOM and other.
- `05 - SHAP`: Shapley additivie value computation and visual.

## List of the data

All the data used or produced in the process are visible in the
`Data.csv` files visible in the [:file_folder: data](./analysis/data)
folder or at the [FDAT](https://doi.org/10.57754/FDAT.1sjzf-yvj16)
deposit.
