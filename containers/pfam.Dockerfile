FROM mambaorg/micromamba:1.5.10

RUN micromamba install -y -n base \
    -c conda-forge -c bioconda \
    pfam_scan=1.6 \
    hmmer \
    && micromamba clean --all --yes

ENV PATH="/opt/conda/bin:${PATH}"
