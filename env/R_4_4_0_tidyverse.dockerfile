FROM rocker/r-ver:4.4.0

# Install any additional dependencies
RUN apt-get update && apt-get install -y \
    libcurl4-openssl-dev \
    libssl-dev \
    libxml2-dev \
    libfontconfig1-dev \
    libfreetype6-dev \
    libharfbuzz-dev \
    libfribidi-dev \
    libpng-dev \
    libtiff5-dev \
    libjpeg-dev && \
    apt-get clean && \
    rm -rf /var/lib/apt/lists/*

# Install R packages from CRAN
RUN R -e "install.packages(c('data.table', 'tidyverse', 'reshape2', 'gtools', 'scales', 'ggnewscale', 'ggalluvial', 'here'))"

# Install devtools
RUN R -e "install.packages('devtools')"

# Install R package from GitHub
RUN R -e "devtools::install_github('Pweidemueller/fullRankMatrix')"
RUN R -e "devtools::install_github('davidsjoberg/ggsankey')"