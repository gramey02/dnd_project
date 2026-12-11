FROM python:3.12-slim

RUN apt-get update && apt-get install -y --no-install-recommends procps && rm -rf /var/lib/apt/lists/*

RUN pip install --no-cache-dir pandas==2.3.1 numpy==1.26.4 pysam==0.23.3
