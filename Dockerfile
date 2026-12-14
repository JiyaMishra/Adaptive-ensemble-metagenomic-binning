FROM python:3.13-slim
WORKDIR /app
COPY requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt snakemake
COPY . .
ENV PYTHONPATH=/app PYTHONHASHSEED=0
# External binners (MetaBAT2, MaxBin2, VAMB) and CheckM2/GUNC/dRep are installed via environment.yml;
# this image covers the ensemble, evaluation and test code.
CMD ["pytest", "-q"]
