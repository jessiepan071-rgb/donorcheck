# donorcheck with the exact tool versions of the audit (minimap2 2.31, samtools 1.22.1, SRA Toolkit 3.4.1).
# Build: docker build -t donorcheck:0.1.0 .      Run: docker run --rm -v $PWD:/data donorcheck:0.1.0 donorcheck --help
FROM mambaorg/micromamba:1.5.10
COPY --chown=$MAMBA_USER:$MAMBA_USER . /opt/donorcheck
RUN micromamba install -y -n base -c conda-forge -c bioconda python=3.12 minimap2=2.31 samtools=1.22.1 sra-tools=3.4.1 pip \
 && micromamba run -n base pip install --no-cache-dir /opt/donorcheck \
 && micromamba clean -a -y
ENV PATH=/opt/conda/bin:$PATH
WORKDIR /data
CMD ["donorcheck", "--help"]
