# MAKER genome annotation pipeline in a container.
#
# Build (from the repository root):
#   docker build --platform linux/amd64 -f docker/Dockerfile -t maker:3.01.04 .
# Build with MPI support:
#   docker build --platform linux/amd64 --build-arg MPI=1 -f docker/Dockerfile -t maker:3.01.04-mpi .

FROM mambaorg/micromamba:1.5.10

ARG MPI=0

# All external tools and Perl dependencies come from conda-forge/bioconda.
COPY --chown=$MAMBA_USER:$MAMBA_USER docker/environment.yml /tmp/environment.yml
RUN micromamba install -y -n base -f /tmp/environment.yml \
 && if [ "$MPI" = "1" ]; then micromamba install -y -n base -c conda-forge mpich mpich-mpicc; fi \
 && micromamba clean --all --yes

# Make the conda environment active for the RUN steps below.
ARG MAMBA_DOCKERFILE_ACTIVATE=1

# Install MAKER itself with its own Build.PL (no installdeps/installexes:
# conda already provides everything).
COPY --chown=$MAMBA_USER:$MAMBA_USER . /opt/maker
RUN cd /opt/maker/src \
 && if [ "$MPI" = "1" ]; then \
        echo yes | PERL_MM_USE_DEFAULT=1 perl Build.PL; \
    else \
        PERL_MM_USE_DEFAULT=1 perl Build.PL; \
    fi \
 && ./Build install \
 && ./Build realclean || true

# Fail the image build early if the install did not produce a working maker.
RUN test -x /opt/maker/bin/maker && /opt/maker/bin/maker --version

ENV PATH=/opt/maker/bin:/opt/conda/bin:$PATH \
    AUGUSTUS_CONFIG_PATH=/opt/conda/config \
    ZOE=/opt/conda/share/snap \
    OMPI_MCA_mpi_warn_on_fork=0

COPY --chown=$MAMBA_USER:$MAMBA_USER docker/smoke_test.sh /opt/maker/docker/smoke_test.sh

WORKDIR /data
CMD ["maker", "-h"]
