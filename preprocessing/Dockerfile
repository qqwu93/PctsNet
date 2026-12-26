FROM mambaorg/micromamba:2.10.0
COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml /tmp/step1.yml
RUN micromamba install -y -n base -f /tmp/step1.yml && micromamba clean --all --yes
ARG MAMBA_DOCKERFILE_ACTIVATE=1
WORKDIR /tmp
COPY --chown=$MAMBA_USER:$MAMBA_USER . /opt/pctsnet-preprocess
RUN python -m pip install --no-cache-dir --no-build-isolation /opt/pctsnet-preprocess
CMD ["bash", "/opt/pctsnet-preprocess/example/run_demo.sh", "fresh"]
