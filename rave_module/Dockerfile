# RAVE dashboard with the ICA source localization module.
# Build from the top folder of the repository:
#   docker build -t seanmnoleary/rave-source-localization -f rave_module/Dockerfile .

FROM ghcr.io/astral-sh/uv:latest AS uv

FROM rocker/r-ver:4.6.1

# Dated CRAN snapshot
RUN sed -i 's#noble/[0-9-]*#noble/2026-10-01#' /usr/local/lib/R/etc/Rprofile.site \
  && Rscript -e 'stopifnot(grepl("2026-10-01", getOption("repos")[["CRAN"]]))'

RUN apt-get update && apt-get install -y --no-install-recommends \
      cmake curl g++ gfortran git libcairo2-dev libcurl4-openssl-dev libfftw3-dev \
      libfontconfig1-dev libfreetype6-dev libgl1 libglpk-dev libglu1-mesa-dev libgomp1 \
      libpng-dev libsecret-1-0 libsodium-dev libssl-dev libuv1-dev libx11-dev libxml2-dev \
      libxt-dev libzmq3-dev make pandoc pkg-config tcsh zlib1g-dev \
  && rm -rf /var/lib/apt/lists/*

# Python with MNE and OpenMEEG
COPY --from=uv /uv /usr/local/bin/uv
COPY rave_module/requirements.txt /opt/requirements.txt
ENV UV_PYTHON_INSTALL_DIR=/opt/python
RUN uv venv --python 3.14 /opt/mne-env \
  && uv pip install --no-cache --python /opt/mne-env/bin/python -r /opt/requirements.txt \
  && /opt/mne-env/bin/python -c "import mne, openmeeg, nibabel, sklearn, matplotlib"

# R packages
COPY rave_module/install_r_packages.R /opt/install_r_packages.R
RUN Rscript /opt/install_r_packages.R && rm -rf /tmp/*

# Dashboard: page templates from a fixed commit of the RAVE pipelines, then this module
RUN mkdir -p /app /tmp/shell \
  && curl -sfL https://github.com/seanmnoleary/rave-pipelines/archive/2711bf55af1fb2c2825bff48c60a5256db13bf50.tar.gz \
     | tar xz -C /tmp/shell --strip-components=1 \
  && cp -r /tmp/shell/index.html /tmp/shell/views /tmp/shell/www /tmp/shell/R /tmp/shell/LICENSE.md /app/ \
  && rm -rf /tmp/shell
COPY rave_module/app/ /app/
COPY rave_module/ica_sloreta_explorer/ /app/modules/ica_sloreta_explorer/
COPY localization/ICA_Pipeline.R /app/modules/ica_sloreta_explorer/R/shared-ica_pipeline.R
COPY localization/mne_seeg_pipeline_volume.py /app/modules/ica_sloreta_explorer/python/mne_seeg_pipeline_volume.py

# Settings and temporary files stay in folders that any user can write to, so the
# container also works with docker run --user
ENV HOME=/opt/rave \
    R_USER_CONFIG_DIR=/opt/rave/config \
    R_USER_DATA_DIR=/opt/rave/data \
    R_USER_CACHE_DIR=/opt/rave/cache \
    MNE_HOME=/opt/rave \
    MPLCONFIGDIR=/opt/rave/matplotlib \
    NUMBA_CACHE_DIR=/opt/rave/numba \
    RAVE_PORT=3838
RUN mkdir -p /opt/rave/config /opt/rave/data /opt/rave/cache \
      /data/rave_data/data_dir /data/rave_data/raw_dir /data/rave_data/cache_dir
COPY rave_module/configure_rave.R /opt/configure_rave.R
RUN Rscript /opt/configure_rave.R && chmod -R a+rwX /app /opt/rave /data/rave_data

WORKDIR /app
EXPOSE 3838
CMD ["Rscript", "/app/start.R"]
