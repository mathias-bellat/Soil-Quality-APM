

<!-- README.md is generated from README.Rmd. Please edit that file -->

# Do you like soil? Effects of soil attractiveness on settlement patterns from the Bronze Age to the Iron Age in northern Mesopotamia

[![License:
MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![License: CC BY-SA
4.0](https://img.shields.io/badge/License-CC_BY--SA_4.0-lightgrey.svg)](https://creativecommons.org/licenses/by-sa/4.0/)
[![DOI](https://fdat.uni-tuebingen.de/badge/DOI/10.57754/FDAT.1sjzf-yvj16.svg)](https://doi.org/10.57754/FDAT.1sjzf-yvj16)
[![SWH](https://archive.softwareheritage.org/badge/swh:1:dir:d682218d6566666f9095fc1f59aa599fac2f1579/.png)](https://archive.softwareheritage.org/swh:1:dir:d682218d6566666f9095fc1f59aa599fac2f1579;origin=https://github.com/mathias-bellat/Soil-Quality-APM;visit=swh:1:snp:1058902242f4369eca6558702fd6cfe85c09507b;anchor=swh:1:rev:80f701f5410dc8ea3d3f67159904897ab54602e2)

This repository contains the data and code for our paper:

> Bellat et al.(2026). *Do you like soil? Effects of soil attractiveness
> on settlement patterns from the Bronze Age to the Iron Age in northern
> Mesopotamia*. FDAT <https://doi.org/10.57754/FDAT.1sjzf-yvj16>

## How to cite

Please cite this compendium as:

> Bellat, et al. (2026). *Compendium of R code and data for Do you like
> soil? Effects of soil attractiveness on settlement patterns from the
> Bronze Age to the Iron Age in northern Mesopotamia*. Accessed 23 déc.
> 2026. Online at <https://doi.org/10.57754/FDAT.1sjzf-yvj16>

## Contents

The **analysis** directory contains:

- [:file_folder: code](./analysis/code): Code/scripts in R and
  JavaScript languages.
- [:file_folder: derived data](./analysis/data/derived_data): Data
  produced in the analysis, available on FDAT.
- [:file_folder: raw data](./analysis/data/raw_data): Data used in the
  analysis extracted from API and library, available on FDAT.
- [:file_folder: paper](./analysis/paper): The qmd file for the
  manuscript with the production in html and docx.
- [:file_folder: supplementary
  material](./analysis/supplementary_material): Supplementary file
  document.

## How to run in your browser or download and run locally

This research compendium has been developed using the statistical
programming language R. To work with the compendium, you will need
installed on your computer the [R
software](https://cloud.r-project.org/) itself and optionally [RStudio
Desktop](https://rstudio.com/products/rstudio/download/). You also need
[Docker](https://docs.docker.com/get-docker/) to be able to build up the
versioning.

You can download the compendium as a zip from from this URL:
[master.zip](./archive/master.zip).

### 1. Built and compose the volume

In your terminal create a new folder where you want to download and run
the script then use the following code lines.

``` bash
git clone <url-of-this-repository>
cd <repository-folder>
docker compose up --build
```

The first build takes a long time (R packages are restored and the data
are downloaded). Later starts take a few seconds.

Then open:

- RStudio: <http://localhost:8787>
- JupyterLab: <http://localhost:8888/lab>

No password is needed. This is safe because both ports are bound to
`127.0.0.1`, which means they can only be reached from your own
computer. Do not change this to `0.0.0.0` on a shared network.

To start only one of the two services:

``` bash
docker compose up rstudio
docker compose up
```

### 2. If you cannot reach FDAT

If FDAT is not accessible from your network (for example, if a VPN is
required and you do not have one), the build must not try to download
the data. Copy the example settings file and start as usual:

``` bash
cp .env.example .env
mkdir -p analysis/data
docker compose up --build
```

### 3. Where the data reside in the default setup

By default, the data downloaded during the build are stored in a Docker
volume named `<project-folder>_soil_data`, which is mounted on
`analysis/data` inside the containers. Your local `analysis/data` folder
is then hidden from the containers. This is why `DATA_SOURCE` exists:
set it to `./analysis/data` if you prefer to work with a local folder.

## Licenses

**Text data and figures :**
[CC-BY-4.0](http://creativecommons.org/licenses/by/4.0/)

**Code :** See the [MIT](https://mit-license.org/)

## Contributions

We welcome contributions from everyone. Before you get started, please
see our [contributor guidelines](CONTRIBUTING.md). Please note that this
project is released with a [Contributor Code of Conduct](CONDUCT.md). By
participating in this project you agree to abide by its terms.
