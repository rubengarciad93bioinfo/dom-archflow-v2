FROM mambaorg/micromamba:1.5.10

RUN micromamba install -y -n base \
    -c conda-forge -c bioconda \
    python=3.12 \
    pandas \
    numpy \
    biopython \
    requests \
    iqtree=2.3.6 \
    && micromamba clean --all --yes

ENV PATH=/opt/conda/bin:$PATH
