# MAKER in Docker

See the top-level [README.md](../README.md) for a full guide to MAKER (control files, output, training, troubleshooting).

This image packages MAKER 3.01.x together with everything it needs at run time. The tools and Perl modules come from conda-forge and bioconda (see [environment.yml](environment.yml)), so MAKER's own `./Build installdeps` and `./Build installexes` steps aren't used.

| Tool | Version |
|---|---|
| Perl | 5.32 |
| BLAST+ / RMBlast | 2.14.1 |
| RepeatMasker | 4.2.3, with Dfam 3.9 partition 0 only |
| Exonerate | 2.4.0 |
| SNAP | latest on bioconda |
| Augustus | 3.5.0 |

These are the versions resolved when the image was last built and tested. `environment.yml` pins BLAST exactly; the others are minimum versions.

## Two images: standard and MPI

| | Standard (`maker:3.01.04`) | MPI (`maker:3.01.04-mpi`) |
|---|---|---|
| Build flag | none | `--build-arg MPI=1` |
| Runs MAKER as | one process; `cpus=N` threads BLAST and RepeatMasker | N MAKER processes via `mpiexec -n N`; keep `cpus=1` |
| Best for | laptops, small genomes, one contig at a time | many contigs on one large machine |
| MPI library | none (don't use `mpiexec` here, see below) | MPICH 3.4 (set up automatically) |
| Tested | build + smoke test | build + MPI rank check + smoke test under `mpiexec -n 2` |

Both images contain the same tools and start in an interactive shell. If you aren't sure which one you need, use the standard image.

## Build

Run from the **repository root** (the folder containing `docker/`, `lib/` and `src/`), not from inside `docker/`. Running from `docker/` fails with `lstat docker: no such file or directory`. From inside `docker/`, use `-f Dockerfile ..` instead.

**Standard:**

```bash
docker build --platform linux/amd64 -f docker/Dockerfile -t maker:3.01.04 .
```

**MPI:**

```bash
docker build --platform linux/amd64 --build-arg MPI=1 -f docker/Dockerfile -t maker:3.01.04-mpi .
```

Each build takes several minutes the first time and produces an image of about 6 GB. The image is `linux/amd64` only, because bioconda's arm64 builds of RepeatMasker and Augustus are incomplete. On Apple Silicon, Docker Desktop runs it under emulation. It works, but more slowly.

## Run

In every example, your project folder is mounted at `/data`, which is the starting folder inside the container. Paths in the `.ctl` files must be paths *inside* the container, for example `genome=/data/genome.fasta`. `--user "$(id -u):$(id -g)"` makes output files belong to you.

### Standard image (no MPI)

Interactive shell:

```bash
docker run -it --rm -v "$PWD":/data --user "$(id -u):$(id -g)" maker:3.01.04
```

Then, at the container's prompt:

```bash
maker -CTL                      # write control files
nano maker_opts.ctl             # set genome=, est=, protein=, ... and cpus=4
maker                           # one MAKER process, BLAST/RepeatMasker use cpus= threads
gff3_merge -d genome.maker.output/genome_master_datastore_index.log
exit
```

Or the same thing as single commands from the host:

```bash
docker run --rm -v "$PWD":/data --user "$(id -u):$(id -g)" maker:3.01.04 maker -CTL
```

```bash
docker run --rm -v "$PWD":/data --user "$(id -u):$(id -g)" maker:3.01.04 maker -cpus 4
```

```bash
docker run --rm -v "$PWD":/data --user "$(id -u):$(id -g)" maker:3.01.04 \
  gff3_merge -d genome.maker.output/genome_master_datastore_index.log
```

### MPI image

MPI runs several MAKER processes that share the contigs between them. Set **`cpus=1`** in `maker_opts.ctl`: the parallelism comes from `-n`, and extra BLAST threads per process would oversubscribe the machine. Choose `-n` no larger than the CPUs Docker may use (Docker Desktop → Settings → Resources).

Interactive shell:

```bash
docker run -it --rm -v "$PWD":/data --user "$(id -u):$(id -g)" maker:3.01.04-mpi
```

Then, at the container's prompt:

```bash
maker -CTL
nano maker_opts.ctl             # set genome=, est=, protein=, ... and leave cpus=1
mpiexec -n 4 maker              # 4 MAKER processes
gff3_merge -d genome.maker.output/genome_master_datastore_index.log
exit
```

Or as single commands from the host:

```bash
docker run --rm -v "$PWD":/data --user "$(id -u):$(id -g)" maker:3.01.04-mpi maker -CTL
```

```bash
docker run --rm -v "$PWD":/data --user "$(id -u):$(id -g)" maker:3.01.04-mpi mpiexec -n 4 maker
```

```bash
docker run --rm -v "$PWD":/data --user "$(id -u):$(id -g)" maker:3.01.04-mpi \
  gff3_merge -d genome.maker.output/genome_master_datastore_index.log
```

The MPI image also runs plain `maker` (one process) like the standard image.

> **Don't use `mpiexec` with the standard image.** It contains an `mpiexec` (OpenMPI, pulled in by `hmmer`), but MAKER there isn't built for MPI. `mpiexec -n 4 maker` would start 4 separate MAKER copies that redo the same work, not one parallel job. Use the MPI image for MPI.

**How MPI is set up in the image:**
- **MPICH 3.4, in its own environment** (`/opt/conda/envs/mpi`). MAKER's INSTALL recommends MPICH. With OpenMPI 5 and with MPICH 5 (which uses UCX), MAKER crashed with a segfault: those libraries run background threads, and Perl can't handle signals that arrive on them. MPICH 3.4 runs no such threads on a single machine. MPICH can't share the main environment, because bioconda's `hmmer` (needed by RepeatMasker) is built against OpenMPI.
- **`mpiexec` is MPICH's.** The conda activation script `/opt/conda/etc/conda/activate.d/maker-mpi.sh` puts `/opt/conda/mpi/bin` first on `PATH`. That folder holds only the MPICH launchers (`mpiexec`, `mpirun`, `hydra_pmi_proxy`).
- **MAKER's MPI module is compiled against MPICH** and records MPICH's library folder, so no `LD_PRELOAD` or `LD_LIBRARY_PATH` is needed.
- **One machine only.** Running across several machines isn't set up: it needs ssh between containers or your cluster's own MPI launcher, for example Apptainer with the host's MPICH.

## Repeat masking (`model_org`)

MAKER's library check in `lib/GI.pm` was patched to accept Dfam libraries (`Libraries/Dfam.h5` or `Libraries/famdb/`) under either RepeatMasker engine. Before the patch, every run with `model_org` set stopped with "Could not determine if RepBase is installed".

Two things to know about RepeatMasker 4.2 (not MAKER issues):
- **`model_org=all` is no longer a valid RepeatMasker species.** MAKER's default was changed from `all` to `simple` (low-complexity/simple-repeat masking only), so `maker -CTL` now writes `model_org=simple`. For full TE masking, set `model_org` to a taxon name.
- **The image ships only Dfam partition 0**, a small starter set of 237 families. Most taxa live in other partitions. For example, human is in partition 7 and *Drosophila* is in partition 1. RepeatMasker will say which partition it needs:

      Taxon "human" is in partition 7 of the current FamDB however, this partition is absent.

  Download that partition from the Dfam FamDB releases (dfam.org, `releases/Dfam_3.9/families/FamDB/`; several GB each), place it in `/opt/conda/share/RepeatMasker/Libraries/famdb/` (for example, by building a derived image or mounting a volume there), and rerun RepeatMasker's `configure` as the RepeatMasker message instructs.

Alternatives that need no extra data: use your own library with `rmlib=/data/my_repeats.fasta` (for example, from RepeatModeler), or pass pre-computed repeats with `rm_gff=`.

## Smoke test

This annotates the bundled *Drosophila* dpp example and checks that gene models come out. It should end with `gene models: 1` and `PASS`.

**Standard:**

```bash
docker run --rm maker:3.01.04 bash /opt/maker/docker/smoke_test.sh
```

**MPI** (runs MAKER under `mpiexec` with `MPI_PROCS` processes):

```bash
docker run --rm -e MPI_PROCS=2 maker:3.01.04-mpi bash /opt/maker/docker/smoke_test.sh
```

## Not included

The MWAS web interface, and the GBrowse, Apollo and JBrowse setup, are left out on purpose. MWAS has known security problems and shouldn't be exposed to a network.
