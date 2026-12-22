FROM python:3

# Install required Python packages
RUN pip install numpy \
    pandas \
    matplotlib \
    upsetplot \
    networkx \
    scipy \
    fastparquet \
    pyarrow \
    statsmodels \
    h5py \
    openpyxl \
    xlrd \
    gseapy 


# Set working directory
WORKDIR /app

# Command to keep container running
CMD ["python3"]
