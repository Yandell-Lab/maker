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

## Build

Run from the **repository root** (the folder containing `docker/`, `lib/` and `src/`), not from inside `docker/`. Running from `docker/` fails with `lstat docker: no such file or directory`. From inside `docker/`, use `-f Dockerfile ..` instead.

```bash
docker build --platform linux/amd64 -f docker/Dockerfile -t maker:3.01.04 .
```

With MPI support (MPICH). **This build hasn't been tested yet**:

```bash
docker build --platform linux/amd64 --build-arg MPI=1 -f docker/Dockerfile -t maker:3.01.04-mpi .
```

The image is `linux/amd64` only, because bioconda's arm64 builds of RepeatMasker and Augustus are incomplete. On Apple Silicon, Docker Desktop runs the image under emulation. It works, but more slowly.

## Run

Mount your project folder at `/data`:

```bash
docker run --rm -it -v "$PWD":/data maker:3.01.04 maker -CTL
# edit maker_opts.ctl (genome=, est=, protein=, ...)
docker run --rm -it -v "$PWD":/data maker:3.01.04 maker
```

Paths in the `.ctl` files must be paths *inside* the container, for example `/data/genome.fasta`. `maker -CTL` fills in `maker_exe.ctl` with the right tool locations automatically.

Merge the results:

```bash
docker run --rm -v "$PWD":/data maker:3.01.04 \
  gff3_merge -d genome.maker.output/genome_master_datastore_index.log
```

Use the host's UID so output files aren't owned by root: add `--user "$(id -u):$(id -g)"`.

### MPI

```bash
docker run --rm -v "$PWD":/data maker:3.01.04-mpi mpiexec -n 4 maker
```

## Repeat masking (`model_org`)

MAKER's library check in `lib/GI.pm` was patched to accept Dfam libraries (`Libraries/Dfam.h5` or `Libraries/famdb/`) under either RepeatMasker engine. Before the patch, every run with `model_org` set stopped with "Could not determine if RepBase is installed".

Two things to know about RepeatMasker 4.2 (not MAKER issues):
- **`model_org=all` is no longer a valid RepeatMasker species.** MAKER's default was changed from `all` to `simple` (low-complexity/simple-repeat masking only), so `maker -CTL` now writes `model_org=simple`. For full TE masking, set `model_org` to a taxon name.
- **The image ships only Dfam partition 0**, a small starter set of 237 families. Most taxa live in other partitions. For example, human is in partition 7 and *Drosophila* is in partition 1. RepeatMasker will say which partition it needs:

      Taxon "human" is in partition 7 of the current FamDB however, this partition is absent.

  Download that partition from the Dfam FamDB releases (dfam.org, `releases/Dfam_3.9/families/FamDB/`; several GB each), place it in `/opt/conda/share/RepeatMasker/Libraries/famdb/` (for example, by building a derived image or mounting a volume there), and rerun RepeatMasker's `configure` as the RepeatMasker message instructs.

Alternatives that need no extra data: use your own library with `rmlib=/data/my_repeats.fasta` (for example, from RepeatModeler), or pass pre-computed repeats with `rm_gff=`.

## Smoke test

This annotates the bundled *Drosophila* dpp example and checks that gene models come out:

```bash
docker run --rm maker:3.01.04 bash /opt/maker/docker/smoke_test.sh
```

## Not included

The MWAS web interface, and the GBrowse, Apollo and JBrowse setup, are left out on purpose. MWAS has known security problems and shouldn't be exposed to a network.
