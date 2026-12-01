FROM mambaorg/micromamba:latest

USER root
COPY . /sygma
WORKDIR /sygma
RUN micromamba install -y -n base -c conda-forge python rdkit pip && \
    micromamba run -n base pip install . && \
    micromamba clean -a -y

ENV PATH /opt/conda/bin:$PATH
WORKDIR /
ENTRYPOINT ["sygma"]
