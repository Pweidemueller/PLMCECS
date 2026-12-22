FROM python:3.9-slim

# Install Python packages in a single layer to reduce image size
RUN pip install --no-cache-dir \
    numpy \
    pandas \
    matplotlib \
    scipy \
    tqdm \
    networkx \
    scanpy \
    anndata \
    && pip install --no-cache-dir decoupler

# Set working directory
WORKDIR /data

# Set the default command to python3
ENTRYPOINT ["python3"]
