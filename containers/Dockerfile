FROM bioconductor/bioconductor_docker@sha256:4d674c1916aecfe940d95a8135fa67f2529aa431364fb3b7ff2d23a52a8ed363

USER root
ENV OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

RUN if ! command -v python3 >/dev/null; then \
      apt-get update && apt-get install -y --no-install-recommends python3 \
      && rm -rf /var/lib/apt/lists/*; \
    fi \
    && python3 -c 'import sys; assert sys.version_info >= (3, 12)'

RUN Rscript --vanilla -e 'stopifnot(getRversion() == "4.6.2"); \
    BiocManager::install(c("DESeq2", "jsonlite"), version = "3.24", ask = FALSE, update = FALSE); \
    stopifnot(packageVersion("DESeq2") == "1.54.0", packageVersion("jsonlite") == "2.0.0", \
              packageVersion("BiocVersion") == "3.24.0")'

ENTRYPOINT []
CMD ["bash"]
