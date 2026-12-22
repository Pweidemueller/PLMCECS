FROM python:3

# Install required Python packages
RUN pip install pandas \
    omnipath


# Set working directory
WORKDIR /app

# Command to keep container running
CMD ["python3"]

