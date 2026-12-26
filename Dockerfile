FROM mambaorg/micromamba:2.10.0
COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml /tmp/pctsnet.yml
COPY --chown=$MAMBA_USER:$MAMBA_USER environment-node2vec.yml /tmp/node2vec.yml
RUN micromamba install -y -n base -f /tmp/pctsnet.yml && \
    micromamba create -y -n pctsnet-node2vec -f /tmp/node2vec.yml && \
    micromamba create -y -n fimo -c conda-forge -c bioconda python=3.10 meme=5.5.2 && \
    micromamba clean --all --yes
ENV PCTSNET_NODE2VEC_PYTHON=/opt/conda/envs/pctsnet-node2vec/bin/python
ENV PATH="${PATH}:/opt/conda/envs/fimo/bin"
ARG MAMBA_DOCKERFILE_ACTIVATE=1
WORKDIR /tmp
COPY --chown=$MAMBA_USER:$MAMBA_USER . /opt/pctsnet-preprocess
RUN python -c "import sys; assert sys.version_info[:3] == (3, 13, 5)" && \
    Rscript --vanilla -e "stopifnot(as.character(getRversion()) == '4.4.2')" && \
    python -m pip install --no-cache-dir --index-url https://download.pytorch.org/whl/cpu torch==2.7.1 && \
    python -m pip install --no-cache-dir --no-build-isolation '/opt/pctsnet-preprocess[models]' && \
    python -m pip check && \
    "$PCTSNET_NODE2VEC_PYTHON" -m pip check && \
    pctsnet-node2vec --check
CMD ["bash", "/opt/pctsnet-preprocess/example/run_pipeline_demo.sh"]
