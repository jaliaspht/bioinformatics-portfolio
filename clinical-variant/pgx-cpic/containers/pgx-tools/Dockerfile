# Image for the Python steps (reference filling, call QC, the PDF) and the
# reference-bundle downloads. PharmCAT itself runs from pgkb/pharmcat.
FROM mambaorg/micromamba:2.0.5

COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml /tmp/environment.yml
RUN micromamba install -y -n base -f /tmp/environment.yml \
    && micromamba clean --all --yes

# Nextflow runs commands with bash and expects `ps` for task metrics
USER root
RUN apt-get update && apt-get install -y --no-install-recommends procps \
    && rm -rf /var/lib/apt/lists/*
USER $MAMBA_USER

ENV PATH=/opt/conda/bin:$PATH
