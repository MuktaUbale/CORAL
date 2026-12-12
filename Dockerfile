FROM rocker/shiny:4.5.1
USER root
ENV HOME=/root

# System libs: tidyverse/plotly/drc/readxl + Oracle client deps
RUN apt-get update && apt-get install -y --no-install-recommends \
    libxml2-dev libssl-dev libcurl4-openssl-dev \
    libfontconfig1-dev libcairo2-dev libxt-dev \
        unixodbc-dev wget unzip \
        cmake \
        libharfbuzz-dev libfribidi-dev \
        libfreetype6-dev libpng-dev libtiff5-dev libjpeg-dev \
        curl \
    && (apt-get install -y --no-install-recommends libaio1 \
    || apt-get install -y --no-install-recommends libaio1t64) \
    && rm -rf /var/lib/apt/lists/*
RUN set -eux; \
    aio="$(ls /usr/lib/x86_64-linux-gnu/libaio.so.1t64* 2>/dev/null | head -1)"; \
    if [ -n "$aio" ] && [ ! -e /usr/lib/x86_64-linux-gnu/libaio.so.1 ]; then \
        ln -sf "$aio" /usr/lib/x86_64-linux-gnu/libaio.so.1; \
    fi; \
    ldconfig

# ---------------------------------------------------------------------------
# Oracle Instant Client (Basic + SDK) — required by ROracle.
# Pinned to a VERSIONED URL so the unzipped folder name matches the ENV paths.
# ---------------------------------------------------------------------------
ARG OIC_DIR=/opt/oracle/instantclient_23_5
ARG OIC_VERSION=23.5.0.24.07
RUN mkdir -p /opt/oracle && cd /opt/oracle && \
    wget -q https://download.oracle.com/otn_software/linux/instantclient/2350000/instantclient-basic-linux.x64-${OIC_VERSION}.zip && \
    wget -q https://download.oracle.com/otn_software/linux/instantclient/2350000/instantclient-sdk-linux.x64-${OIC_VERSION}.zip && \
    unzip -q -o instantclient-basic-linux.x64-${OIC_VERSION}.zip && \
    unzip -q -o instantclient-sdk-linux.x64-${OIC_VERSION}.zip && \
    rm -f *.zip
RUN echo "${OIC_DIR}" > /etc/ld.so.conf.d/oracle-instantclient.conf && ldconfig


# Oracle client + wallet env. TNS_ADMIN points at a wallet MOUNTED at runtime
# do NOT bake the wallet into the image
ENV ORACLE_HOME=${OIC_DIR}
ENV LD_LIBRARY_PATH=${OIC_DIR}
ENV PATH=$PATH:${OIC_DIR}
ENV OCI_LIB=${OIC_DIR}
ENV OCI_INC=${OIC_DIR}/sdk/include

# Location of the wallet zip mounted at runtime, and where it gets unzipped.
ENV CONFIG_DIR=/mnt/config
ENV WALLET_DIR=/home/shiny/coral/wallet
ENV TNS_ADMIN=/home/shiny/coral/wallet

ENV HOME=/home/shiny
WORKDIR /home/shiny/coral

# ---------------------------------------------------------------------------
# renv restore — honor the lockfile instead of pak.
# Copy ONLY renv metadata first so this layer caches unless the lock changes.
# Runs AFTER the Oracle client install because ROracle compiles against it.
# ---------------------------------------------------------------------------
ENV RENV_CONFIG_CACHE_ENABLED=FALSE
ENV RENV_CONFIG_SANDBOX_ENABLED=FALSE
ENV RENV_CONFIG_LOCKING_ENABLED=FALSE

RUN R -e "install.packages('renv', repos='https://cloud.r-project.org')"
COPY renv.lock renv.lock
COPY .Rprofile .Rprofile
COPY renv/activate.R renv/activate.R
COPY renv/settings.json renv/settings.json

# BuildKit cache mount persists downloads across builds.
# P3M serves fast prebuilt binaries, but its noble snapshot can lag plain
# CRAN for a given package (e.g. it only has curl 8.0.0 while the lockfile
# pins 8.1.0, which CRAN still serves as current). CRAN is kept as a second
# repo so renv falls back to it and builds the pinned version from source
# when P3M doesn't have it (system -dev libs are already installed above).
RUN --mount=type=cache,target=/root/.cache/R \
    R -e "repos <- c(P3M = 'https://packagemanager.posit.co/cran/__linux__/noble/latest', \
                      CRAN = 'https://cloud.r-project.org'); \
          options(repos = repos, renv.config.repos.override = repos); \
          renv::restore()"

# copy the rest of the app (invalidates cache only for app code changes)
COPY . /home/shiny/coral
COPY entrypoint.sh /usr/local/bin/entrypoint.sh
RUN chmod +x /usr/local/bin/entrypoint.sh && \
    mkdir -p "${WALLET_DIR}" && \
    chown -R shiny:shiny /home/shiny/coral

EXPOSE 3838
USER shiny
ENTRYPOINT ["/usr/local/bin/entrypoint.sh"]
CMD ["R", "-e", "shiny::runApp('/home/shiny/coral/dashboard', host='0.0.0.0', port=3838)"]