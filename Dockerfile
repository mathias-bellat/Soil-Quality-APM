# =========================================================
# Soil-Quality-APM — Environnement reproductible
# RStudio Server + JupyterLab (kernel R + Python) + données FDAT
# =========================================================

FROM rocker/rstudio:4.6.2

# ---- Dépendances système ----
RUN apt-get update && apt-get install -y --no-install-recommends \
    build-essential \
    python3-dev \
    curl \
    libcurl4-openssl-dev \
    libssl-dev \
    libxml2-dev \
    libuv1-dev \
    libgdal-dev \
    gdal-bin \
    libgeos-dev \
    libudunits2-dev \
    libabsl-dev \
    libfontconfig1-dev \
    libfreetype6-dev \
    libharfbuzz-dev \
    libfribidi-dev \
    libpng-dev \
    libnetcdf-dev \
    libglpk-dev \
    libx11-dev \
    tcl-dev \
    tk-dev \
    default-jdk \
    pandoc \
    git \
    cmake \
    wget \
    unzip \
    python3 \
    python3-pip \
    python3-venv \
    && R CMD javareconf \
    && rm -rf /var/lib/apt/lists/*

# ---- Environnement Python isolé (venv, évite les conflits avec les paquets apt) ----
RUN python3 -m venv /opt/venv
ENV PATH="/opt/venv/bin:$PATH"

COPY requirements_python.txt /tmp/requirements_python.txt
RUN pip install --no-cache-dir --upgrade pip setuptools wheel \
    && pip install --no-cache-dir -r /tmp/requirements_python.txt

# ---- JupyterLab + kernel R (IRkernel) ----
RUN pip install --no-cache-dir jupyterlab
RUN R -e "install.packages(c('IRkernel', 'renv'), repos='https://cloud.r-project.org')" \
    && R -e "IRkernel::installspec(user = FALSE)"

# ---- Environnement R via renv ----
WORKDIR /home/rstudio/project
COPY renv.lock renv.lock
COPY renv/ renv/

# renv settings for the build:
#  - the package cache lives in a BuildKit cache mount, so a failed or repeated
#    build does not download and compile everything again;
#  - packages are copied (not symlinked) out of that cache, so the image stays
#    self-contained once the cache mount is gone;
#  - one install job at a time: lower memory use, which avoids installs being
#    killed when several large packages compile together.
ENV RENV_PATHS_CACHE=/renv-cache \
    RENV_CONFIG_CACHE_SYMLINKS=FALSE \
    RENV_CONFIG_INSTALL_JOBS=1

# Up to 3 attempts, because a network hiccup would otherwise cancel the whole
# restore (renv rolls back every package when one fails).
RUN --mount=type=cache,target=/renv-cache \
    for attempt in 1 2 3; do \
      R -e "options(timeout = 600); renv::restore()" && exit 0 ; \
      echo "renv::restore() failed (attempt $attempt of 3), retrying..." ; \
    done ; \
    exit 1

# ---- Téléchargement, vérification (MD5) et extraction des données ----
# FDAT, DOI: 10.57754/FDAT.1sjzf-yvj16 (data.csv, raw_data.zip, derived_data.zip)
# Le script est copié dans /tmp, donc on précise le dossier de sortie avec --out.
# Les archives .zip sont supprimées après extraction (même couche Docker),
# ce qui évite de stocker les données deux fois dans l'image.
# Build with DOWNLOAD_DATA=0 to skip this step (e.g. no access to FDAT / no VPN)
# and add the data manually in analysis/data afterwards.
ARG DOWNLOAD_DATA=1
COPY download_fdat.py /tmp/download_fdat.py
RUN if [ "$DOWNLOAD_DATA" = "1" ]; then \
      python3 /tmp/download_fdat.py --out /home/rstudio/project/analysis/data \
      && rm -f /home/rstudio/project/analysis/data/*.zip ; \
    else \
      echo "DOWNLOAD_DATA=$DOWNLOAD_DATA: data download skipped (add the data manually in analysis/data)" ; \
    fi

# ---- Copie du reste du repo ----
COPY . /home/rstudio/project
RUN chown -R rstudio:rstudio /home/rstudio/project

EXPOSE 8787 8888