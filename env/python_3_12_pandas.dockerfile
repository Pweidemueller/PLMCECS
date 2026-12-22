# Use the Miniconda base image
FROM continuumio/miniconda3

RUN conda install -y -c conda-forge -c bioconda python=3.12 pandas matplotlib numpy scipy fastparquet pyarrow statsmodels h5py openpyxl xlrd gseapy upsetplot

# Ensure the environment is activated in non-interactive shells
RUN echo "source /opt/conda/etc/profile.d/conda.sh && conda activate base" > /etc/profile.d/conda.sh
SHELL ["/bin/bash", "--login", "-c"]

# Set the entrypoint to activate the environment and run a command
ENTRYPOINT ["conda", "run", "--no-capture-output", "-n", "base", "python"]

