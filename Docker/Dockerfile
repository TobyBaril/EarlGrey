FROM condaforge/miniforge3:latest AS build

RUN conda install -y -n base conda-build
COPY . /src
RUN conda build /src/conda --output-folder /tmp/conda-bld -c conda-forge -c bioconda \
    && version="$(sed -n 's/^{% set version = "\([^"]*\)" %}/\1/p' /src/conda/meta.yaml)" \
    && test -n "$version" \
    && conda create -y -p /opt/earlgrey -c file:///tmp/conda-bld -c conda-forge -c bioconda "earlgrey=$version"

FROM condaforge/miniforge3:latest
COPY --from=build /opt/earlgrey /opt/earlgrey
ENV PATH="/opt/earlgrey/bin:${PATH}" \
    PERL5LIB="/opt/earlgrey/share/RepeatMasker:/opt/earlgrey/share/RepeatModeler"
WORKDIR /data
CMD ["earlGrey", "-h"]
