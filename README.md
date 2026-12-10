# MAKER 3.01.04 — genome annotation pipeline

MAKER is a portable, easily configurable genome annotation pipeline from the [Yandell Lab](https://github.com/Yandell-Lab/maker). It finds repeats and masks them, aligns ESTs, mRNA-seq and proteins to a genome, runs gene predictors (SNAP, Augustus, GeneMark, FGENESH), and combines all of that evidence into evidence-weighted gene models with quality scores (AED). The results come out as GFF3 and FASTA, ready for genome browsers and databases.

This branch (`docker-and-deps-update`) keeps MAKER's code as it was, with two small fixes for current RepeatMasker. It adds a **Docker image** that runs MAKER with current versions of its tools and Perl modules. It also fixes the download links used by the old installer.

> The original plain-text MAKER manual is still in [`README`](README), and the original install guide is in [`INSTALL`](INSTALL). This file summarises both and covers what this branch changed.

---

## Contents

1. [What changed in this branch](#what-changed-in-this-branch)
2. [Quick start with Docker (recommended)](#quick-start-with-docker-recommended)
3. [Installing without Docker](#installing-without-docker)
4. [Running MAKER](#running-maker)
5. [Control files](#control-files)
6. [Output](#output)
7. [Repeat masking](#repeat-masking)
8. [Gene predictors and training](#gene-predictors-and-training)
9. [Running on a cluster (MPI)](#running-on-a-cluster-mpi)
10. [Bundled utilities](#bundled-utilities)
11. [Repository layout](#repository-layout)
12. [Troubleshooting](#troubleshooting)
13. [Known limitations](#known-limitations)
14. [License and support](#license-and-support)

---

## What changed in this branch

| Area | Change |
|---|---|
| **Docker** | New [`docker/`](docker/) folder: a `Dockerfile` that builds a standard image or an MPI image (`--build-arg MPI=1`, MPICH 3.4), a pinned conda environment ([`docker/environment.yml`](docker/environment.yml)), an end-to-end [`smoke_test.sh`](docker/smoke_test.sh) and [`docker/README.md`](docker/README.md). Containers start in a bash shell. |
| **Tools** | BLAST+ 2.14.1, RMBlast 2.14.1, RepeatMasker 4.2.3 (Dfam 3.9), Exonerate 2.4.0, SNAP, Augustus 3.5.0 and Perl 5.32, all from bioconda. Versions follow bioconda's own MAKER recipe. |
| **`lib/GI.pm`** | ① The RepeatMasker library check now recognises Dfam libraries (`Libraries/Dfam.h5` or `Libraries/famdb/`) under either search engine. Before, any run with `model_org` set stopped with *"Could not determine if RepBase is installed"*. ② The default `model_org` changed from `all` to `simple`, because RepeatMasker 4.2 no longer accepts `all` as a species. |
| **`src/locations`** | Fixed the `https:///` typos, and replaced the dead `blast+/LATEST/…2.12.0` link with the versioned 2.14.1 link. |
| **`INSTALL`** | Added a pointer to the Docker install. |
| **`.dockerignore`** | Keeps `.git` and the MWAS web interface out of the image. |

Verified: both images build, `maker -CTL` finds every required tool on its own, and the smoke test annotates the bundled *Drosophila* dpp example (RepeatMasker → BLAST → Exonerate → gene model) and passes in both. The MPI image passes under `mpiexec -n 2` after a check that the processes really form one MPI job.

---

## Quick start with Docker (recommended)

Install [Docker Desktop](https://www.docker.com/products/docker-desktop/) (or Docker Engine on Linux) and make sure it's running.

There are two images, built from the same `Dockerfile`. Pick one (or build both):

| | Standard image | MPI image |
|---|---|---|
| Tag | `maker:3.01.04` | `maker:3.01.04-mpi` |
| Parallelism | threads: `cpus=N` in `maker_opts.ctl` | processes: `mpiexec -n N maker`, with `cpus=1` |
| Use it for | small and medium genomes, first runs | genomes with many contigs on a machine with many cores |
| MPI library | none | MPICH 3.4 (installed and wired up automatically) |
| Runs on | one machine | one machine (multi-node needs your cluster's MPI) |

### 1. Build the image

Run these commands from the **repository root** (the folder that contains `docker/`, `lib/` and `src/`), not from inside `docker/`.

**Standard image:**

```bash
docker build --platform linux/amd64 -f docker/Dockerfile -t maker:3.01.04 .
```

**MPI image** (same command plus `--build-arg MPI=1` and a different tag):

```bash
docker build --platform linux/amd64 --build-arg MPI=1 -f docker/Dockerfile -t maker:3.01.04-mpi .
```

The first build downloads about 3 GB of tools and takes several minutes. The finished image is about 6 GB. If you build both, the second build reuses most of the first from Docker's cache. During the MPI build, look for `MPI SUPPORT ENABLED` in the output.

### 2. Check it

**Standard image:**

```bash
docker run --rm maker:3.01.04 maker --version
```

```bash
docker run --rm maker:3.01.04 bash /opt/maker/docker/smoke_test.sh
```

**MPI image** (`MPI_PROCS=2` runs the test under `mpiexec -n 2`, after checking that the processes report ranks `0 of 2` and `1 of 2`):

```bash
docker run --rm maker:3.01.04-mpi maker --version
```

```bash
docker run --rm -e MPI_PROCS=2 maker:3.01.04-mpi bash /opt/maker/docker/smoke_test.sh
```

Either smoke test should end with `gene models: 1` and `PASS`.

### 3. Work inside the container (interactive shell)

The container starts a **bash shell** and runs nothing on its own. Mount your project folder at `/data` and work as you would on a Linux machine. MAKER, its helper tools and all external programs are already on `PATH`:

```bash
cd my_project
docker run -it --rm -v "$PWD":/data --user "$(id -u):$(id -g)" maker:3.01.04
```

Then, at the container's prompt (you start in `/data`):

```bash
maker -CTL                 # write control files
nano maker_opts.ctl        # or edit them on the host; it's the same folder
maker -cpus 4
gff3_merge -d genome.maker.output/genome_master_datastore_index.log
exit                       # leaves the container; results stay in my_project/
```

**MPI image:** start it the same way with the `-mpi` tag, set `cpus=1` in `maker_opts.ctl`, and launch MAKER with `mpiexec`:

```bash
docker run -it --rm -v "$PWD":/data --user "$(id -u):$(id -g)" maker:3.01.04-mpi
```

```bash
maker -CTL
nano maker_opts.ctl        # set cpus=1; MPI supplies the parallelism
mpiexec -n 4 maker         # 4 processes; use up to the number of cores
gff3_merge -d genome.maker.output/genome_master_datastore_index.log
exit
```

> **Don't run `mpiexec` in the standard image.** An `mpiexec` exists there (OpenMPI, pulled in by `hmmer`), but MAKER isn't built for MPI in that image, so `mpiexec -n 4 maker` starts 4 separate copies all doing the same work. Use `maker -cpus 4` there instead.

### 4. Or run single commands from the host


```bash
mkdir my_project && cd my_project
cp /path/to/genome.fasta /path/to/est.fasta /path/to/proteins.fasta .
```

```bash
docker run --rm -v "$PWD":/data --user "$(id -u):$(id -g)" maker:3.01.04 maker -CTL
```

Edit `maker_opts.ctl`. Paths are **inside the container**, so files in your project folder are under `/data/`:

```
genome=/data/genome.fasta
est=/data/est.fasta
protein=/data/proteins.fasta
est2genome=1        # first pass: build gene models straight from EST evidence
protein2genome=1    # ...and from protein alignments
cpus=4              # standard image; use cpus=1 with the MPI image
```

For the MPI image, use `cpus=1` instead.

Run MAKER, then merge the per-contig results.

**Standard image:**

```bash
docker run --rm -v "$PWD":/data --user "$(id -u):$(id -g)" maker:3.01.04 maker
```

**MPI image:**

```bash
docker run --rm -v "$PWD":/data --user "$(id -u):$(id -g)" maker:3.01.04-mpi mpiexec -n 4 maker
```

The merge commands are the same for both images (swap in the `-mpi` tag if that's the only one you built):

```bash
docker run --rm -v "$PWD":/data --user "$(id -u):$(id -g)" maker:3.01.04 \
  gff3_merge -d genome.maker.output/genome_master_datastore_index.log
```

```bash
docker run --rm -v "$PWD":/data --user "$(id -u):$(id -g)" maker:3.01.04 \
  fasta_merge -d genome.maker.output/genome_master_datastore_index.log
```

`--user` makes the output files belong to you rather than to the container's user.

**Apple Silicon Macs:** the image is `linux/amd64` only, because bioconda's arm64 builds of RepeatMasker and Augustus are incomplete. Docker Desktop runs it under emulation. It works, but expect it to be slower than on a native x86-64 Linux machine.

More on MPI is in [Running on a cluster (MPI)](#running-on-a-cluster-mpi). Docker details (how MPI is set up in the image, repeat libraries, how the image is built) are in [`docker/README.md`](docker/README.md).

---

## Installing without Docker

### Option A: conda / micromamba (Linux x86-64)

The Docker image is just a conda environment plus MAKER's own installer, so you can do the same steps on a Linux machine:

```bash
micromamba create -n maker -f docker/environment.yml
micromamba activate maker
cd src
PERL_MM_USE_DEFAULT=1 perl Build.PL     # accepts defaults (no MPI); for MPI see "Running on a cluster (MPI)"
./Build install
cd ..
export PATH="$PWD/bin:$PATH"
export AUGUSTUS_CONFIG_PATH="$CONDA_PREFIX/config"
export ZOE="$CONDA_PREFIX/share/snap"
maker --version
```

The environment file includes `procps-ng` because MAKER calls `ps` when the Perl module `Proc::ProcessTable` isn't installed.

> This route has been tested only inside the Docker image (Debian, linux/amd64). Native macOS isn't recommended: several of the tools have no osx-arm64 build on bioconda.

### Option B: MAKER's own installer (legacy)

```bash
cd src
perl Build.PL          # configure; say yes to MPI if wanted
./Build installdeps    # installs missing Perl modules into maker/perl/lib
./Build installexes    # downloads and builds BLAST, RepeatMasker, Exonerate, SNAP, ...
./Build install        # installs maker into maker/bin
./Build status         # shows what is still missing
```

The download links come from [`src/locations`](src/locations), which this branch partly fixed. Some versions are still old (RepeatMasker 4.1.2, Augustus 3.4.0, MPICH 3.4.2), and the old Utah download server (`weatherby.genetics.utah.edu`) no longer exists. Its two uses are handled: the installer's fallback list of download links now comes from this repository on GitHub, and the legacy Apollo desktop app (`./Build apollo`) can no longer be installed because it had no other source. The installer knows only `Linux_x86_64` and `Darwin_x86_64`; other platforms fall back to building from source. Older Perl modules such as `forks` and `Perl::Unsafe::Signals` often fail to build on recent macOS. Use this route only if you have to, and follow [`INSTALL`](INSTALL) for manual steps.

### Requirements at a glance

| Required | Optional |
|---|---|
| Perl ≥ 5.8.8 (5.32 tested) and BioPerl ≥ 1.7.8 | Augustus (gene predictor; included in Docker) |
| Perl modules: DBI, DBD::SQLite, forks, forks::shared, File::Which, Perl::Unsafe::Signals, Bit::Vector, Inline::C, IO::All, IO::Prompt, Want | GeneMark-ES/ET, FGENESH (licensed separately; not included) |
| NCBI BLAST+ | tRNAscan-SE, Snoscan |
| RepeatMasker + RMBlast + Dfam/RepBase library | EvidenceModeler |
| Exonerate 2.2+ | MPICH 3.x for MPI (OpenMPI 5 and MPICH 5 crashed in testing; MVAPICH2 unsupported) |
| SNAP | |

---

## Running MAKER

MAKER is driven by three control files in the working directory:

```bash
maker -CTL                     # write maker_opts.ctl, maker_bopts.ctl, maker_exe.ctl (+ maker_evm.ctl)
# edit maker_opts.ctl
maker                          # finds the control files in the current directory
maker -base myrun -cpus 8      # name the output and set BLAST/RepeatMasker threads
```

Useful options (`maker -h` lists them all):

| Option | Effect |
|---|---|
| `-genome <file>` | Override `genome=` from the control file |
| `-base <name>` | Base name for the output folder (`<name>.maker.output/`) |
| `-cpus <n>` | Threads for BLAST and RepeatMasker (leave at 1 when using MPI) |
| `-RM_off` | Turn off all repeat masking |
| `-force` | Delete earlier results and rerun everything |
| `-tries <n>` | Retry failed contigs up to *n* times |
| `-again` | Recalculate annotations and output files even if inputs didn't change (alignments are reused) |
| `-CTL` | Write blank control files |

MAKER **reuses earlier results**. Rerunning in the same folder picks up where it left off and skips BLAST and alignments already done. Use `-force` to start over.

### A typical annotation strategy

1. **Round 1 — evidence only.** Provide `est=` (or assembled mRNA-seq) and `protein=`, and set `est2genome=1` and `protein2genome=1`. MAKER builds gene models directly from the alignments.
2. **Train SNAP** on the round 1 models (see [Gene predictors and training](#gene-predictors-and-training)), and Augustus if you can.
3. **Round 2 and later — predictors guided by evidence.** Set `snaphmm=` and/or `augustus_species=`, turn `est2genome`/`protein2genome` back to `0`, and pass round 1 results back in through `maker_gff=` with `est_pass=1`, `protein_pass=1` and `rm_pass=1` to avoid realigning. Retrain and repeat, usually 2–3 rounds.

---

## Control files

Lines are `key=value`, with **no spaces around `=`**. Anything after `#` is a comment. Values that are files may be comma-separated lists, may use environment variables (`genome=$HOME/genome.fa`), and may carry a label for the GFF3 source column (`est=fly.fa:fly,worm.fa:worm`).

| File | Holds |
|---|---|
| `maker_opts.ctl` | Inputs and behaviour: genome, evidence, repeat masking, predictors, thresholds |
| `maker_bopts.ctl` | BLAST and Exonerate filtering thresholds (percent identity, coverage, e-values) |
| `maker_exe.ctl` | Paths to the external programs, filled in automatically from `PATH` |
| `maker_evm.ctl` | EvidenceModeler weights (only used with `run_evm=1`) |

Main `maker_opts.ctl` settings:

| Section | Keys |
|---|---|
| Genome | `genome`, `organism_type` (`eukaryotic`/`prokaryotic`) |
| Transcript evidence | `est`, `altest` (related species), `est_gff`, `altest_gff` |
| Protein evidence | `protein`, `protein_gff` |
| Repeat masking | `model_org`, `rmlib`, `repeat_protein`, `rm_gff`, `softmask` |
| Gene prediction | `snaphmm`, `augustus_species`, `gmhmm`, `fgenesh_par_file`, `pred_gff`, `model_gff`, `est2genome`, `protein2genome`, `trna`, `run_evm` |
| Re-annotation | `maker_gff` with `est_pass`, `protein_pass`, `rm_pass`, `model_pass`, `pred_pass`, `other_pass` |
| Behaviour | `cpus`, `max_dna_len`, `min_contig`, `pred_flank`, `AED_threshold`, `min_protein`, `alt_splice`, `always_complete`, `keep_preds`, `split_hit`, `single_exon`, `TMP` |

Data MAKER can't compute itself can be **passed through as GFF3**: put each kind in its own file and use the matching key (`est_gff`, `protein_gff`, `rm_gff`, `pred_gff`, `other_gff`). Don't mix kinds of data in one file.

---

## Output

For a run with base name `genome`:

```
genome.maker.output/
├── genome_master_datastore_index.log   # one line per contig: id, folder, status
├── genome_datastore/XX/YY/<contig>/     # per-contig results (two-level hashed folders)
│   ├── <contig>.gff                     # annotations + evidence (GFF3)
│   ├── <contig>.maker.transcripts.fasta
│   ├── <contig>.maker.proteins.fasta
│   ├── <contig>.maker.<predictor>.*.fasta
│   └── theVoid.<contig>/                # raw BLAST/Exonerate/RepeatMasker/predictor output
├── mpi_blastdb/                          # indexed evidence databases
└── maker_opts.log, maker_bopts.log, maker_exe.log   # control files actually used
```

Contig status values in the index log are `STARTED`, `FINISHED`, `DIED`, `RETRY`, `DIED_SKIPPED_PERMANENT` and `SKIPPED_SMALL`.

Combine the per-contig files with the bundled utilities:

```bash
gff3_merge  -d genome.maker.output/genome_master_datastore_index.log            # -> genome.all.gff
gff3_merge  -n -d genome.maker.output/genome_master_datastore_index.log         # without FASTA
fasta_merge -d genome.maker.output/genome_master_datastore_index.log            # -> genome.all.maker.*.fasta
```

Each gene model carries an **AED** score (Annotation Edit Distance: 0 means perfectly supported by evidence, 1 means no support) and a **QI** (quality index) in its GFF3 attributes. Use `AED_cdf_generator.pl` to plot the AED distribution, and `quality_filter.pl` to filter on it.

Sequence IDs become file names, so make sure they are unique in multi-FASTA input.

---

## Repeat masking

MAKER masks repeats in two ways: **RepeatMasker** (`model_org`, `rmlib`) and **RepeatRunner**, a BLASTX search against transposable-element proteins (`repeat_protein`, which defaults to the bundled `data/te_proteins.fasta`).

| Setting | What happens |
|---|---|
| `model_org=simple` (**new default**) | Masks low-complexity and simple repeats only |
| `model_org=<taxon>` | Masks known transposable elements for that clade from Dfam, e.g. `model_org=Drosophila` |
| `rmlib=/path/lib.fa` | Uses your own library, for example one from RepeatModeler. Recommended for new genomes |
| `rm_gff=` | Uses repeats you have already identified, in GFF3 |
| all blank, or `-RM_off` | No repeat masking |

**Dfam data in the Docker image.** RepeatMasker 4.2 splits Dfam into partitions by clade. The image includes only **partition 0** (237 families). Most taxa need another partition; for example *Drosophila* is in partition 1 and human in partition 7. RepeatMasker names the missing partition in its error. Download it from Dfam's FamDB release folder (`https://www.dfam.org/releases/Dfam_3.9/families/FamDB/`; several GB each), make it available under `/opt/conda/share/RepeatMasker/Libraries/famdb/` (a derived image or a mounted volume), and rerun RepeatMasker's `configure`. This last step isn't tested yet; see [`docker/README.md`](docker/README.md).

---

## Gene predictors and training

**SNAP**, from MAKER gene models:

```bash
maker2zff -n genome.all.gff          # or: maker2zff -x 0.25 ... to keep only models with AED <= 0.25
fathom genome.ann genome.dna -categorize 1000
fathom uni.ann uni.dna -export 1000 -plus
forge export.ann export.dna
hmm-assembler.pl genome . > genome.snap.hmm
```

Then set `snaphmm=/data/genome.snap.hmm` in `maker_opts.ctl`.

**Augustus**: set `augustus_species=` to an existing model (`augustus --species=help` lists them), or train a new one with `train_augustus.pl` or BUSCO. `AUGUSTUS_CONFIG_PATH` must point to a writable copy of the config folder if you train inside the container.

**GeneMark and FGENESH** need their own licences and aren't included. Install them yourself and give the paths in `maker_exe.ctl`.

---

## Running on a cluster (MPI)

MAKER can spread contigs across several processes with MPI. Use it for genomes with many contigs on a machine with many cores. For small jobs the standard setup (`cpus=N`) is simpler.

### Docker: standard vs MPI image

| | Standard image | MPI image |
|---|---|---|
| Build | `docker build --platform linux/amd64 -f docker/Dockerfile -t maker:3.01.04 .` | `docker build --platform linux/amd64 --build-arg MPI=1 -f docker/Dockerfile -t maker:3.01.04-mpi .` |
| `maker_opts.ctl` | `cpus=4` (threads for BLAST/RepeatMasker) | `cpus=1` (parallelism comes from `-n`) |
| Run, in the container shell | `maker` | `mpiexec -n 4 maker` |
| Run, from the host | `docker run --rm -v "$PWD":/data --user "$(id -u):$(id -g)" maker:3.01.04 maker` | `docker run --rm -v "$PWD":/data --user "$(id -u):$(id -g)" maker:3.01.04-mpi mpiexec -n 4 maker` |
| Smoke test | `docker run --rm maker:3.01.04 bash /opt/maker/docker/smoke_test.sh` | `docker run --rm -e MPI_PROCS=2 maker:3.01.04-mpi bash /opt/maker/docker/smoke_test.sh` |

Merge the output the same way for both (`gff3_merge -d …`). Keep `-n` at or below the CPUs Docker may use (Docker Desktop → Settings → Resources).

> **Don't run `mpiexec` in the standard image.** An `mpiexec` is present there (OpenMPI, pulled in by `hmmer`), but MAKER isn't built for MPI in that image, so `mpiexec -n 4 maker` starts 4 separate copies doing the same work.

The MPI image uses **MPICH 3.4** in a separate environment. OpenMPI 5 and MPICH 5 (with UCX) both made MAKER segfault, because their background threads receive signals Perl can't handle. The MPI image supports one machine; using several machines needs your cluster's MPI launcher. Full details are in [`docker/README.md`](docker/README.md#mpi-image).

### Without Docker

Answer **yes** to the MPI question in `perl Build.PL` and give the paths to `mpicc` and the folder containing `mpi.h`. Use MPICH (built with shared libraries; 3.x is the tested generation), not MVAPICH2. With OpenMPI, MAKER's INSTALL says to set `LD_PRELOAD` to `libmpi.so` and `OMPI_MCA_mpi_warn_on_fork=0`, but OpenMPI 5 crashed in testing. Set `cpus=1` and run `mpiexec -n <N> maker`.

On HPC systems that don't allow Docker, the image can be converted for Apptainer/Singularity (`apptainer build maker.sif docker-daemon://maker:3.01.04-mpi`). That hasn't been tested yet.

## Bundled utilities

Installed into `bin/` next to `maker` (and on `PATH` in the image):

| Tool | Purpose |
|---|---|
| `gff3_merge`, `fasta_merge` | Merge per-contig output into genome-wide files |
| `maker_map_ids`, `map_gff_ids`, `map_fasta_ids`, `map_data_ids` | Rename genes and transcripts to short stable IDs |
| `maker_functional_gff`, `maker_functional_fasta` | Add BLASTP-based functional names |
| `iprscan2gff3`, `ipr_update_gff` | Add InterProScan domains |
| `maker2zff`, `cegma2zff`, `zff2genbank.pl` | Build SNAP training sets and format conversions |
| `train_augustus.pl` | Augustus training helper |
| `AED_cdf_generator.pl`, `quality_filter.pl` | AED statistics and filtering |
| `split_gff3`, `map2assembly`, `match2gene.pl` | GFF3 manipulation |
| `cufflinks2gff3`, `tophat2gff3`, `genemark_gtf2gff3` | Convert other tools' output to GFF3 evidence |
| `maker2jbrowse`, `maker2chado`, `chado2gff3`, `maker2wap`, `maker2eval_gtf` | Export to browsers, databases and evaluation tools |
| `fasta_tool` | General FASTA manipulation |

---

## Repository layout

| Path | Contents |
|---|---|
| `src/` | Installer (`Build.PL`, `inc/lib/MAKER/Build.pm`), tool download list (`locations`) and sources of the `bin/` scripts |
| `lib/` | MAKER's Perl libraries. Core logic is in `GI.pm`, `Process/MpiChunk.pm`, `maker/auto_annotator.pm` and `Gene_obj.pm`; tool wrappers are in `Widget/` |
| `data/` | Example inputs: `dpp_*` (*Drosophila*), `hsap_*` (human), `te_proteins.fasta` |
| `docker/` | Dockerfile, conda environment, smoke test, Docker docs (**new**) |
| `GMOD/` | Display configuration for Apollo, GBrowse and JBrowse |
| `MWAS/` | Legacy web interface (**insecure, don't deploy**; see below) |
| `bin/`, `perl/`, `exe/` | Created by `./Build install` (not in git) |

---

## Troubleshooting

| Symptom | Cause / fix |
|---|---|
| `ERROR: failed to build: resolve : lstat docker: no such file or directory` | `docker build` was run from inside `docker/`. Run it from the repository root, or use `-f Dockerfile ..` from inside `docker/`. |
| `ERROR: Could not determine if RepBase is installed` | Fixed in this branch (`lib/GI.pm`). If you see it, you're running an older MAKER, or RepeatMasker has no `Libraries/` folder. |
| `Taxon "X" is in partition N of the current FamDB however, this partition is absent` | Download Dfam partition *N* (see [Repeat masking](#repeat-masking)), or use `model_org=simple` or `rmlib=`. |
| `Taxon "all" is not defined…` | Old control file. Change `model_org=all` to `simple` or a real taxon. |
| `Can't locate object method "new" via package "Proc::ProcessTable"` | Neither `Proc::ProcessTable` nor the `ps` command is available. Install `procps` (already in the image). |
| `ERROR: You are running MAKER from the src directory` | Run `./Build install`, then use `maker/bin/maker`. |
| Contigs marked `DIED` | Look in that contig's `theVoid.*` folder and the run log. Rerun with `-tries 3`, or `-force` to start fresh. |
| Output files owned by root | Add `--user "$(id -u):$(id -g)"` to `docker run`. |

---

## Known limitations

- **The image is `linux/amd64` only**, and runs under emulation (slower) on Apple Silicon.
- **The MPI image supports one machine only**, and has been tested with 2 processes on the bundled example.
- **No automated tests** beyond `docker/smoke_test.sh`.
- **MWAS** (`MWAS/`, the optional web interface) has SQL injection, plaintext passwords and shell-injection problems. It's excluded from the image and must not be exposed to a network.
- The legacy installer still points at some old tool versions and at a Utah mirror that may be gone.
- The comment MAKER writes next to `model_org` in `maker_opts.ctl` still says "RepBase", although the library is now Dfam.

---

## License and support

MAKER is available for **academic use** under the Artistic License 2.0 or the GNU GPL; **commercial use requires a licence** from the University of Utah. See [`LICENSE`](LICENSE).

- Upstream source and issues: https://github.com/Yandell-Lab/maker
- User forum: https://groups.google.com/forum/#!forum/maker-devel
- Tutorial: http://gmod.org/wiki/MAKER_Tutorial
