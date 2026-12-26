FROM mambaorg/micromamba:2.10.0
COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml /tmp/pctsnet.yml
RUN micromamba install -y -n base -f /tmp/pctsnet.yml && \
    micromamba create -y -n fimo -c conda-forge -c bioconda python=3.10 meme=5.5.2 && \
    micromamba clean --all --yes
ENV PATH="${PATH}:/opt/conda/envs/fimo/bin"
ARG MAMBA_DOCKERFILE_ACTIVATE=1
WORKDIR /tmp
COPY --chown=$MAMBA_USER:$MAMBA_USER . /opt/pctsnet-preprocess
RUN python -m pip install --no-cache-dir --index-url https://download.pytorch.org/whl/cpu torch==2.7.1 && \
    python -m pip install --no-cache-dir --no-build-isolation '/opt/pctsnet-preprocess[models]'
CMD ["bash", "/opt/pctsnet-preprocess/example/run_pipeline_demo.sh"]
