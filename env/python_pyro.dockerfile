# Use the NVIDIA CUDA base image
FROM nvidia/cuda:12.1.1-cudnn8-devel-ubuntu20.04

# Set the environment variable to non-interactive to avoid prompts
ENV DEBIAN_FRONTEND=noninteractive

# Install necessary packages and clean up
RUN apt-get update -y && \
    apt-get install -y --no-install-recommends \
        python3 \
        python3-tk \
        python3-pip \
        python3-setuptools && \
    rm -rf /var/lib/apt/lists/*

RUN pip3 install pandas numpy fastparquet pyarrow h5py torch torchvision torchaudio pyro-ppl

# Set the entrypoint to use python3
ENTRYPOINT ["python3"]