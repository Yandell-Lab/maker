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
 && micromamba clean --all --yes

# MPI=1: MPICH in its own environment (/opt/conda/envs/mpi), used only for
# MAKER's MPI module and for mpiexec.
# - MPICH, not OpenMPI: under OpenMPI 5, signals reach Perl on OpenMPI's
#   helper threads and MAKER segfaults (Perl_csighandler3 on a libpmix thread).
#   MAKER's INSTALL and bioconda's recipe both use MPICH.
# - MPICH 3.4, not 4.x/5.x: newer conda-forge MPICH builds use UCX, whose
#   background threads cause the same Perl signal crash.
# - Separate env: bioconda's hmmer (needed by RepeatMasker) is built against
#   OpenMPI; putting MPICH in the base env uninstalls hmmer and RepeatMasker.
# - xlocale.h: conda's perl 5.32 headers include <xlocale.h>, which newer
#   glibc dropped; a one-line shim restores it for the MPI module compile.
# - /opt/conda/mpi/bin holds only the MPICH launchers and is put first on PATH by
#   the conda activation script, so mpiexec is MPICH's (the base env's
#   OpenMPI also ships an mpiexec).
RUN if [ "$MPI" = "1" ]; then \
        micromamba create -y -n mpi -c conda-forge "mpich=3.4" "mpich-mpicc=3.4" \
     && echo '#include <locale.h>' > /opt/conda/envs/mpi/include/xlocale.h \
     && mkdir -p /opt/conda/mpi/bin /opt/conda/mpi/wrap /opt/conda/etc/conda/activate.d \
     && printf '%s\n' '#!/bin/sh' \
          '# mpicc that records where MPICH lives, so MAKER'"'"'s MPI module finds it at run time' \
          'exec /opt/conda/envs/mpi/bin/mpicc -Wl,-rpath,/opt/conda/envs/mpi/lib "$@"' \
          > /opt/conda/mpi/wrap/mpicc \
     && chmod +x /opt/conda/mpi/wrap/mpicc \
     && for t in mpiexec mpirun mpiexec.hydra hydra_pmi_proxy; do \
            ln -s /opt/conda/envs/mpi/bin/$t /opt/conda/mpi/bin/$t; \
        done \
     && printf '%s\n' \
          '# MPICH launchers for MAKER (see docker/README.md, MPI)' \
          'export PATH=/opt/conda/mpi/bin:$PATH' \
          > /opt/conda/etc/conda/activate.d/maker-mpi.sh \
     && micromamba clean --all --yes; \
    fi

# Make the conda environment active for the RUN steps below.
ARG MAMBA_DOCKERFILE_ACTIVATE=1

# Install MAKER itself with its own Build.PL (no installdeps/installexes:
# conda already provides everything).
COPY --chown=$MAMBA_USER:$MAMBA_USER . /opt/maker
RUN cd /opt/maker/src \
 && if [ "$MPI" = "1" ]; then \
        # answers: configure MPI? / path to mpicc / folder containing mpi.h
        # (PERL_MM_USE_DEFAULT would silently answer "N" to the MPI question)
        # /opt/conda/mpi/wrap/mpicc (made above; Build.PL insists the file is
        # named mpicc) records MPICH's library folder in MAKER's
        # MPI module. The base env's OpenMPI libmpi.so link is moved aside
        # while compiling, because perl's -L/opt/conda/lib comes before MPICH's
        # on the link line and -lmpi would otherwise pick OpenMPI (hmmer keeps
        # using libmpi.so.40, which stays in place).
        mv /opt/conda/lib/libmpi.so /opt/conda/lib/libmpi.so.openmpi-hidden \
     && printf 'y\n%s\n%s\n' /opt/conda/mpi/wrap/mpicc /opt/conda/envs/mpi/include | perl Build.PL \
     && ./Build install \
     && mv /opt/conda/lib/libmpi.so.openmpi-hidden /opt/conda/lib/libmpi.so \
     && ldd "$(find /opt/maker/perl -name MPI.so)" | grep -q 'envs/mpi/lib/libmpi.so.12'; \
    else \
        PERL_MM_USE_DEFAULT=1 perl Build.PL \
     && ./Build install; \
    fi \
 && (./Build realclean || true)

# Fail the image build early if the install did not produce a working maker.
RUN test -x /opt/maker/bin/maker && /opt/maker/bin/maker --version

ENV PATH=/opt/maker/bin:/opt/conda/bin:$PATH \
    AUGUSTUS_CONFIG_PATH=/opt/conda/config \
    ZOE=/opt/conda/share/snap \
    OMPI_MCA_mpi_warn_on_fork=0

COPY --chown=$MAMBA_USER:$MAMBA_USER docker/smoke_test.sh /opt/maker/docker/smoke_test.sh

WORKDIR /data

# Start an interactive shell by default; nothing runs automatically.
#   docker run -it --rm -v "$PWD":/data maker:3.01.04          -> bash prompt in /data
#   docker run --rm -v "$PWD":/data maker:3.01.04 maker -CTL   -> runs one command
# The base image's entrypoint (/usr/local/bin/_entrypoint.sh) only activates the
# conda environment and then runs the command, so it is kept.
CMD ["/bin/bash"]
