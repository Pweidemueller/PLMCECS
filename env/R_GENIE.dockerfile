FROM rocker/tidyverse:4.5.0

RUN R -e " \
  options(warn = 2); \
  install.packages(c('data.table','rstatix','ggpubr','ggsignif','R.utils'))"

WORKDIR /workspace
CMD ["R"]