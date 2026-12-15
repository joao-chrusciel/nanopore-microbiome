# Running on Atria

This guide explains how we run nanopore-microbiome on Atria, the Slurm cluster where we basecall and process our Oxford Nanopore Technologies (ONT) data. It is written for a reader who has never used a cluster, so each section says what to do, why we do it that way and which output tells us that it worked. What each step computes is described in the [README](../README.md), in [`pipeline_notes.md`](pipeline_notes.md) and in [`outputs.md`](outputs.md); here we deal only with running those steps on Atria without running out of disk, memory or walltime (the maximum time a job may run).

The sections follow the order of a first run: understanding the machine, preparing the account, building the container images, downloading the databases, planning the disk, submitting one job per step, testing on a small part of the pilot flow cell (the chip on which the DNA is sequenced), and then monitoring, cleaning and moving results off the cluster. Some values can only be confirmed on Atria itself (the GPU driver, the version of Apptainer, the container system that runs each tool from a fixed image, and where large files should live), so we mark them "check on Atria" where they appear and list them again in [section 12](#12-open-items-to-check-on-atria), keeping assumptions apart from measured facts.

## Contents

1. [What Atria is](#1-what-atria-is)
1. [Job scripts and line endings](#2-job-scripts-and-line-endings)
1. [First-time setup](#3-first-time-setup)
1. [Building the four images](#4-building-the-four-images)
1. [Downloading the databases](#5-downloading-the-databases)
1. [Disk plan for one flow cell](#6-disk-plan-for-one-flow-cell)
1. [Job templates for each step](#7-job-templates-for-each-step)
1. [Small real test on the pilot flow cell](#8-small-real-test-on-the-pilot-flow-cell)
1. [Monitoring a run](#9-monitoring-a-run)
1. [Resuming and cleaning the work directory](#10-resuming-and-cleaning-the-work-directory)
1. [Moving results off Atria](#11-moving-results-off-atria)
1. [Open items to check on Atria](#12-open-items-to-check-on-atria)

## 1. What Atria is

Atria is a single compute node (one machine, named `atria`) managed by Slurm, the scheduler that queues jobs from several research groups and gives each job a fixed share of CPUs (central processing units), memory (RAM) and GPUs (graphics processing units, the cards that Dorado uses to turn the raw ONT signal into DNA sequence). Our jobs go to the partition `CIACD`, named after the PUCRS Artificial Intelligence and Data Science Center, and run under the QOS (quality of service, the set of limits that Slurm applies to a class of users) called `normal`. The table gathers what we know about the machine and its limits.

| Item | Value | What it means for us |
|---|---|---|
| Node | one node, `atria`, partition `CIACD` | every job lands on the same machine, next to the jobs of other groups |
| CPUs | 2 Intel Xeon Gold 5320, 104 threads | the QOS lets us use at most 50 |
| Memory | 128 GB; at most 112000 MB per job, with 2 GB reserved | the QOS lets us use at most 56 GB |
| GPUs | 5 NVIDIA RTX A6000, 48 GB of GPU memory each | the QOS lets us use at most 4, and they are often all taken by other groups |
| QOS `normal` | 50 CPUs, 56 GB, 4 GPUs, 4 days of walltime, at most 2 submitted jobs per user | running and waiting jobs both count toward the 2 |
| Default memory | 120 MB when a job does not ask for memory | every script must pass `--mem` |
| Disk | about 250 GB per user (an informal agreement), inside a shared group quota with no grace period | going over the quota blocks writing at once, probably for the whole group |
| Internet | the compute node can reach the internet | downloads and uploads can run inside jobs |
| Shared storage | no filesystem shared with Antares (another server our lab uses) | data leaves Atria by network copy only |

We do not know whether the CPU, memory and GPU limits of the QOS apply to each job or to the sum of a user's running jobs (check on Atria). If they apply to the sum, two jobs running at the same time share 50 CPUs and 56 GB, which matters whenever we try to overlap, for example, the preprocessing of one flow cell with the basecalling of the next.

The login node (the machine we reach when we connect to Atria) is meant for editing files, using git, submitting jobs and watching them, and it kills processes that run for long. Hence `nextflow run`, `apptainer build`, database downloads and any other heavy command run inside a job, never at the login prompt. A long file transfer to the login node may be killed too; if that happens, the transfer can be started from inside a CPU job instead, since the compute node has outbound internet (the previous lab pipeline fetched and uploaded files from jobs, with rclone).

Each pipeline step runs as one Slurm job, and inside that job Nextflow (the workflow manager that chains the tools) shares the job's CPUs, memory and GPUs among the tasks, without ever submitting jobs of its own. Technically, this is the `atria` profile in [`src/configs/atria.config`](../src/configs/atria.config): the local executor reads the number of CPUs from `SLURM_CPUS_PER_TASK` and the memory from `SLURM_MEM_PER_NODE` minus 4096 MB, keeping those 4 GB of the job for Nextflow itself ([section 3.2](#32-nextflow-and-java)) and never going below 1024 MB; if those variables are missing, it falls back to 16 CPUs and 28 GB. It also runs at most 8 tasks at once, caps every task at 96 hours, runs GPU tasks one at a time with the Apptainer options `--nv --nvccli`, and publishes results as hard links (second names for the same data on disk; `publish_mode = "link"`) instead of copies. Finally, it runs `umask 077` (the shell setting that decides who may read the files a program creates) before the four processes that write reads still containing human DNA, `BASECALL`, `DEMUX`, `MERGE_DEDUP` and `HOST_DEPLETION`, so the files they write can be opened by our own account only ([section 6](#6-disk-plan-for-one-flow-cell)). In other words, the 2-job limit never constrains Nextflow itself, because a whole step lives inside a single allocation (the CPUs, memory and GPUs that Slurm reserves for one job).

## 2. Job scripts and line endings

We keep the job scripts outside the repository, in `~/slurm_jobs/nanopore-microbiome/`, following the pattern of the previous lab pipeline (`~/slurm_jobs/nanopore/`), because they hold paths that only make sense on Atria. Slurm writes the log files of each job into a `logs/` folder next to the scripts, but it does not create that folder, so we create it once:

```sh
mkdir -p ~/slurm_jobs/nanopore-microbiome/logs
cd ~/slurm_jobs/nanopore-microbiome
```

A script is submitted from that folder with `sbatch`, which prints the job ID (the number we later use to monitor or cancel the job):

```sh
sbatch basecalling.sbatch
```

Windows and Linux end lines differently. Windows editors write two invisible characters at the end of each line, CR and LF (carriage return and line feed, hence "CRLF" or "DOS line breaks"), while Linux expects LF alone. `sbatch` rejects a script with DOS line breaks, and a shell that did run it would read the stray CR as part of each command. Since we often write scripts on Windows, we save them with LF (in VS Code, clicking "CRLF" in the status bar switches it to "LF"), write them directly on Atria with `nano`, or convert them on Atria:

```sh
file basecalling.sbatch
sed -i 's/\r$//' basecalling.sbatch
```

`file` reports "with CRLF line terminators" when the problem is present, and `sed` removes the CR at the end of every line. The repository itself is protected by `.gitattributes`, which stores every text file with LF, but the scripts in `~/slurm_jobs/` are not under git, so that protection does not reach them. The samplesheet reader in `src/main.nf` already copes with Windows line endings and with the byte-order mark that Excel adds to CSV files, so in practice the problem is limited to the job scripts.

## 3. First-time setup

### 3.1 Where things live

Where the repository, the staged POD5 files (the raw signal files that MinKNOW, ONT's sequencing software, writes during a run) and the databases should live on Atria is still an open decision (check on Atria; see [Current status and pending decisions](../README.md#current-status-and-pending-decisions)). In the templates we write this location as `/path/to/project/storage` and store it in the variable `STORE`, to be replaced with the real path in every script. Our suggestion is to clone the repository inside `STORE` and keep the default paths of `src/nextflow.config`, which all point inside the repository and are ignored by git:

```txt
/path/to/project/storage/
    nanopore-microbiome/              git clone; Nextflow is launched from here
        data/raw/<run_id>/<part>/     staged POD5 files, one part at a time
        databases/                    references (see section 5)
        images/                       the four Apptainer images (.sif)
        results/                      published outputs
        work/                         Nextflow task directories
    samplesheets/                     samplesheets, outside git
    apptainer/tmp/                    Apptainer build space
    apptainer/cache/                  Apptainer download cache
```

Keeping `results/` and `work/` on the same filesystem matters, because the `atria` profile publishes results as hard links, and hard links cannot cross filesystems. If the databases or the images live somewhere else, such as the shared read-only lab directory that [`databases.md`](databases.md) recommends, every job adds `--databases_root` or `--images_dir` with that path, on the command line or in the parameter file. Writing `images_dir` inside a profile such as `src/configs/atria.config` would not work, because the label settings that point each task to its image read `images_dir` when the configuration is parsed, before the profile is applied. The repository is not on GitHub yet, so for now it is copied to Atria; once it is published, a `git clone` inside `STORE` is enough.

### 3.2 Nextflow and Java

Nextflow is installed once, in `~/.local/bin`, following the installation page of the Nextflow documentation (docs.seqera.io/nextflow), which provides a self-installing `nextflow` launcher. Whether the launcher fetches the rest of Nextflow while it is installed or the first time it runs depends on how it is downloaded (check on Atria); if the login node kills that download, it can be repeated inside a short CPU job, such as the check job of [section 3.4](#34-check-job-versions-and-the-gpu-driver). Once the `nextflow` file is downloaded:

```sh
mkdir -p ~/.local/bin
mv nextflow ~/.local/bin/
chmod +x ~/.local/bin/nextflow
```

Batch jobs on Atria do not see `~/.local/bin` on their own, so a job that calls `nextflow` without preparing the PATH (the list of folders where the shell looks for programs) fails with "command not found". Every template therefore starts with:

```sh
export PATH="$HOME/.local/bin:$PATH"
```

The pipeline requires Nextflow 24.10.0 or newer (`nextflowVersion = '!>=24.10.0'` in the manifest of `src/nextflow.config`, where the `!` makes Nextflow stop instead of only warning). We ran the stub tests of v0.1.0 on Nextflow 25.04.6 and those of the current code on 26.10.7 (with its default strict syntax parser and with `NXF_SYNTAX_PARSER=v1`), while the current code has not been rerun on 24.10 or 25.04, so the `nextflow -version` line of the check job is our record of which release ran. Nextflow runs on Java, and the [README](../README.md) asks for Java 17 or later, so `java -version` on the compute node must report 17 or newer, in a release that the Nextflow documentation lists as supported for the version we install. We have not checked which Java Atria provides (check on Atria); if none fits, the administrators have to be asked.

Nextflow, being a Java program, runs inside the same allocation as the tasks it launches, and its own memory is not counted in the task requests. Hence the `atria` profile hands the tasks the job's memory minus 4096 MB (section 1), and we cap the heap (the memory that the JVM, the Java virtual machine, may use for its own data) at those same 4 GB in every job:

```sh
export NXF_OPTS="-Xms1g -Xmx4g"
```

These values (1 GB at start, 4 GB at most) are our starting choice, not a measurement, and the JVM also uses some memory outside its heap. After the small test of section 8, `sacct` shows the peak memory of the whole job (section 9), which tells us whether they need to change. If they do, the heap and the 4096 MB kept by the profile change together, the second through a pull request, since it is written in `src/configs/atria.config`.

### 3.3 Apptainer cache and temporary directories

Apptainer runs every tool from an image (a `.sif` file holding the tool and its exact version), so the versions stay the same on any machine. By default, Apptainer keeps downloaded base-image layers in a cache inside the home directory and builds in a temporary folder under `/tmp`, where the 3.47 GB Dorado download unpacks during the build, so either default can run out of space. We point both directories to `STORE` once:

```sh
mkdir -p /path/to/project/storage/apptainer/tmp /path/to/project/storage/apptainer/cache
```

and export them in every job:

```sh
export APPTAINER_TMPDIR="$STORE/apptainer/tmp"
export APPTAINER_CACHEDIR="$STORE/apptainer/cache"
```

If Atria has a scratch area meant for large temporary files, it is a better place for both (check on Atria).

### 3.4 Check job: versions and the GPU driver

Before building anything, we submit a short GPU job that prints the versions the pipeline depends on, as the compute node sees them; the login node may have different software installed, and only the compute node runs our jobs. The job asks for one GPU, which is enough to read the driver and easier to get when the cards are busy. Its last line runs the stub test of the basecalling step (no containers, no GPU, no real data), confirming that Nextflow can run our code.

```sh
#!/bin/bash
#SBATCH --job-name=nm_check
#SBATCH --partition=CIACD
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

STORE="/path/to/project/storage"

export PATH="$HOME/.local/bin:$PATH"
export NXF_OPTS="-Xms1g -Xmx4g"

hostname
echo "CUDA_VISIBLE_DEVICES=${CUDA_VISIBLE_DEVICES:-unset}"
nvidia-smi
apptainer --version
command -v nvidia-container-cli || echo "nvidia-container-cli not found"
java -version
nextflow -version

cd "$STORE/nanopore-microbiome"
nextflow run src/main.nf -profile test -stub-run --step basecalling
```

The script deliberately has no `set -e`, so one missing tool does not hide the checks after it. Some programs print to the error stream (`java -version`, for instance), so both `logs/nm_check_<jobid>.out` and `logs/nm_check_<jobid>.err` have to be read. What to look for:

- **GPU driver.** Dorado 2.x is built for a recent release of CUDA (NVIDIA's toolkit for programs that run on GPUs), and an older driver on Atria would refuse to run it. *Technically:* the header of `nvidia-smi` shows "Driver Version" and "CUDA Version" (the highest CUDA release the driver supports). Pass = CUDA Version 12.8 or higher, which needs driver 570.26 or newer. A driver from 525 up to 570.26 reports a lower CUDA Version; it may still run Dorado through CUDA minor-version compatibility (NVIDIA gives that path for drivers from 525 up to, but not including, 580), and the Dorado README accepts drivers from 525.105, but we have not tested that path; the small test of section 8 settles it. If the driver is older, the fallback is a Dorado 1.x release (1.4.0 is the newest 1.x feature release, 1.3.4 a backport release), which lacks the HAC v6.0.0 models (HAC, the high accuracy model, is one of the two basecalling models we still have to choose between, see section 5) and means changing `containers/versions.txt` and rebuilding the image. The RTX A6000 is also not on Dorado's list of tested GPUs (V100, A100 and H100), although its README expects other recent cards with at least 8 GB to work, which again only the small test confirms.
- **GPUs granted to the job.** Slurm should set `CUDA_VISIBLE_DEVICES` to the cards it gave the job, and Dorado, which the pipeline runs with `--device cuda:all`, uses every card it can see. *Technically:* pass = the line shows one GPU index (for example `0`), not `unset`. If it says `unset`, we stop before any basecalling and ask the administrators, because `cuda:all` would then take all five cards, including those of other groups. `nvidia-smi` may still list all five cards if Atria does not hide the others; the variable is what Dorado follows.
- **Apptainer.** The images are built with `--build-arg-file`, which exists only from Apptainer 1.2.0 on. *Technically:* pass = `apptainer --version` reports 1.2.0 or newer (the newest upstream release is 1.5.5).
- **nvidia-container-cli.** The `atria` profile passes `--nv --nvccli` to GPU tasks, and `--nvccli` is an experimental Apptainer option that needs this program and is not allowed when Apptainer runs in setuid mode. *Technically:* pass = a path is printed. If the program is not found, GPU tasks will fail and `--nvccli` has to be removed from `src/configs/atria.config` (a code change, through a pull request). The previous lab pipeline used the same pair of options, which suggests it works on Atria, but the container check below is what confirms it.
- **Java and Nextflow.** Pass = `java -version` reports 17 or newer, `nextflow -version` prints 24.10.0 or newer, and the stub run ends with no failed tasks.

After building the images (section 4), we add these lines to the end of the same script and submit it again, checking that the GPU is visible from inside the Dorado container with the options the pipeline uses:

```sh
apptainer exec --nv images/dorado.sif nvidia-smi
apptainer exec --nv --nvccli images/dorado.sif nvidia-smi
apptainer exec --nv images/dorado.sif dorado --version
apptainer exec --nv --nvccli images/dorado.sif printenv CUDA_VISIBLE_DEVICES
```

Pass = both `nvidia-smi` calls list the granted GPU, `dorado --version` reports 2.1.2, and the `printenv` line shows the same GPU index as the `CUDA_VISIBLE_DEVICES=` line printed outside the container, since Dorado, running with `--device cuda:all`, uses whatever cards the container sees. If only the line without `--nvccli` works, that option is the problem (see the item above).

## 4. Building the four images

The pipeline uses four images, split by step and by license: `dorado.sif` (Debian 12 with Dorado 2.1.2 and samtools), `preprocessing.sif` (samtools 1.24, minimap2 2.31, Hostile 2.0.2, Deacon 0.18.0, SeqKit 2.14.0, NanoPlot 1.48.0, plus wget 1.25.0, which the `databases` step uses for its downloads), `profiling.sif` (Kraken2 2.17.2, taxpasta 0.7.0, sylph 1.0.0, sylph-tax 1.9.2, with Python 3.12 and pandas 2.2.3) and `multiqc.sif` (MultiQC 1.35). In these lists, Kraken2 assigns each read to a taxon, sylph is a second profiler used as a cross-check, minimap2 is the aligner used against the human genome and Hostile is the host-removal tool. Every version is pinned in [`containers/versions.txt`](../containers/versions.txt), and the reasons for the split are in [`pipeline_notes.md`](pipeline_notes.md). Building is heavy (the Dorado tarball alone is a 3.47 GB download) and needs internet, so it runs as a CPU job, never on the login node. The resources below are our starting guess, not a measurement.

```sh
#!/bin/bash
#SBATCH --job-name=nm_build
#SBATCH --partition=CIACD
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=08:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail

STORE="/path/to/project/storage"

export APPTAINER_TMPDIR="$STORE/apptainer/tmp"
export APPTAINER_CACHEDIR="$STORE/apptainer/cache"

cd "$STORE/nanopore-microbiome"
mkdir -p images

for name in dorado preprocessing profiling multiqc; do
    apptainer build --build-arg-file containers/versions.txt --warn-unused-build-args \
        "images/${name}.sif" "containers/${name}.def"
done

ls -lh images/
sha256sum images/*.sif
```

`--build-arg-file` fills the `{{ VARIABLE }}` placeholders of each `.def` file with the versions listed in `containers/versions.txt`, and `--warn-unused-build-args` is needed because one shared versions file always carries variables that a given image does not use (Apptainer would otherwise stop with an error). Each `.def` file has a `%test` section that starts every tool once (with `--version`, except `seqkit version` in `preprocessing.sif`, and `sylph-tax --help` and `python -c "import pandas"` in `profiling.sif`) and also runs `ps --version`, and Apptainer runs it at the end of the build, so a build that finishes means that every tool in that image at least starts. The `ps` command is there for Nextflow rather than for us: Nextflow calls it inside every task container to record the time and memory of the task for the trace, report and timeline files (section 9), and a task whose container lacks it fails with exit status 1. `dorado.sif` takes it from the Debian `procps` package and the other three images from procps-ng 4.0.6.

A rebuild of the same `.def` file is not guaranteed to give the same image. *In plain words:* we pin the tools we name, but each of them pulls in other packages, and those are chosen again at every build, so an image built months later may hold slightly different software. *Technically:* the base images are pinned by digest (`DEBIAN_DIGEST` and `MICROMAMBA_DIGEST` in `versions.txt`, with the readable tags kept next to them and in the `%labels` of each image), and each image writes its full package list during the build, to `/opt/conda/environment.lock` (`micromamba env export --explicit`) in the three micromamba images and to `/opt/dpkg.lock` (`dpkg-query -W`) in `dorado.sif`. Hence the record we keep is the built `.sif` files themselves, with the sha256 that the last line of the build job prints. To compare a rebuild with an older image, `apptainer exec images/<name>.sif cat /opt/conda/environment.lock` (or `/opt/dpkg.lock` for `dorado.sif`) prints the package list of each, and `diff` between the two lists shows what changed. When an image has to be rebuilt (after a version change in `versions.txt`), we move the old `.sif` aside first, since `apptainer build` does not silently replace an existing image, which also keeps the old image for that comparison.

Without root privileges, Apptainer builds from a definition file in its fakeroot mode, which it turns on by itself for normal users from version 1.1.0 on. This can still fail if user namespaces or subuid mappings (kernel settings that let a normal user act as root inside the build) are disabled on Atria; in that case we ask the administrators, or we build the images on another Linux machine with Apptainer and copy the `.sif` files into `images/`. No image has been built yet, so none of the four sizes has been measured; we expect `dorado.sif` to be about 3.5 GB, the size of the Dorado tarball it unpacks. Dorado is distributed under the Oxford Nanopore Technologies PLC Public License 1.0, which allows research use only and forbids combining it with software under the GPL (GNU General Public License), so `dorado.sif` stays inside the lab and is never shared publicly.

## 5. Downloading the databases

The `databases` step downloads every reference that the later steps read, checks it and writes a manifest. With `parameters/human_stool/databases.yaml` it fetches four groups: the Dorado models (the basecalling model `dna_r10.4.1_e8.2_400bps_sup@v5.2.0`, that is, SUP or super accuracy version 5.2.0, plus its `4mC_5mC@v1` and `6mA@v1` modified-base models, which detect methylated bases); the Kraken2 database `human-gut_v3.0`, built by MGnify (the microbiome resource of the European Bioinformatics Institute) from UHGG v3.0 (the Unified Human Gastrointestinal Genome catalog) with names from GTDB r232 (the Genome Taxonomy Database, release 232); the sylph database `gtdb-r232-c200-dbv2` with its taxonomy file; and the human host reference `human-t2t-hla-argos985`, which the step indexes with minimap2 (`-x map-ont`). According to [`databases.md`](databases.md), this default set takes about 43 GB plus the minimap2 index (not measured), and the recommended core set, which adds UHGG v2.0.2 for the comparison with the July pilot and PlusPF-16 (a general Kraken2 database capped at 16 GB), takes about 75 GB plus the index. The largest single file is the Kraken2 `hash.k2d` (22.0 GB), which Kraken2 loads into memory for every sample.

The step needs internet, and indexing the host reference uses a task of 16 CPUs and 32 GB (label `cpu_high`, a label being a named CPU and memory request shared by several tasks), so it runs as a CPU job with the template of [section 7.1](#71-databases). Files sit in `work/` while they download and are then moved to `databases/`, so `work/` needs room for every file being fetched at the same time (for the default human stool run, the 22 GB `hash.k2d` and the 20 GB sylph file together; for PlusPF-16, the archive and the extracted index; see [`databases.md`](databases.md#recommended-core-set-and-disk-budget)). Each file is checked against the fingerprint (checksum) listed in [`references/database_catalog.tsv`](../references/database_catalog.tsv) whenever the provider publishes one. *In plain words:* a checksum is a short code computed from every byte of a file, so a file that changed by a single byte gives a different code. *Technically:* md5 or sha256, computed after the download and compared with the catalog; pass = identical, otherwise the task fails. The UHGG v3.0 Kraken2 files come with no checksum at all, because MGnify released v3.0 on its FTP (file transfer protocol) site without them. For these files the only record is the manifest written at the end, `databases/db_manifest_<timestamp>.tsv`, with the size in bytes and the sha256 of every file downloaded in that launch (for each Dorado model, one combined hash of the whole model folder, marked `tree_sha256`). We keep every manifest with the results of every run, since the manifests are the only way to show later which snapshot of UHGG v3.0 we used.

Running the step again downloads only what is missing. *In plain words:* before downloading anything, the step looks under `databases_root` for each file it was asked for, leaves alone whatever is already there and names it in the log, so a launch that stopped halfway is repeated with the same command and fetches only what is missing. *Technically:* the log prints `Already in <databases_root>, not downloaded again: ...` for each such file; the host reference counts as present only when both its `.fa.gz` and its `.mmi` exist, a Kraken2 archive such as PlusPF only when `hash.k2d`, `opts.k2d` and `taxo.k2d` exist, a Dorado model when its folder exists, and any other file when it sits at its place in the layout. We rely on this check instead of `-resume`, which cannot reuse a finished download, because the step moves each file out of `work/` (`publishDir` mode `move`) and leaves nothing there for the cache to point to. Two consequences follow. First, the manifest of a launch lists only what that launch downloaded, and a launch that finds every file in place writes no manifest at all, so the earlier manifests stay the record of the earlier downloads. A launch that fails writes no manifest either, although the files it finished are already in `databases/`, so after a failure we follow [`databases.md`](databases.md#the-manifest) to record or delete them. Second, the check asks only whether a file exists, not whether it is intact, so a file damaged or replaced after its download would pass it; what verifies the content is the sha256 in the manifest of the launch that downloaded the file. The group names are checked too: `--databases` accepts only `dorado_models`, `kraken2`, `sylph` and `host`, separated by commas, and any other name, or an empty value, stops the step before anything is downloaded. [`databases.md`](databases.md) gives the details.

Two variations come up often. To benchmark the HAC model (high accuracy, version 6.0.0) against SUP, which is still an open decision (section 8), its models are added to the same `dorado_models/` folder by running the step again with `--databases dorado_models --basecall_model dna_r10.4.1_e8.2_400bps_hac@v6.0.0`; the default `basecall_mods` (`4mC_5mC@v1,6mA@v1`) exist for HAC v6.0.0 as well. If the optional Deacon second host pass is chosen (also open, for data-protection reasons), running the step again with `--host_deacon_name panhuman-1` downloads its index (the `host` group must be among the requested groups, as it is in the parameter file, and the files already present are skipped), and the same `--host_deacon_name panhuman-1` has to be passed to the preprocessing job for the second pass to run. The mouse and cell-culture parameter sets name other databases, which [`databases.md`](databases.md) describes, together with a warning that the MGnify FTP server was slow during our checks.

## 6. Disk plan for one flow cell

The disk is the tightest constraint on Atria. One flow cell of POD5 takes about 253 GiB, and since 1 GiB (gibibyte, 2^30 bytes) is about 1.074 GB, that is about 272 GB, more than the whole informal 250 GB we have. The table puts the other occupants of the disk next to it. BAM (binary alignment map) is the compressed format in which Dorado writes the reads, here unaligned and carrying the methylation tags (the fields of each read where Dorado records which bases it called as methylated). Dorado writes one BAM per barcode (the short DNA tag that marks each sample's reads, so that several samples, eight in the pilot, share one flow cell), and the BAM sizes in the table are an estimate that the first basecalled part should confirm with `du`.

| Item | Size | Status |
|---|---|---|
| POD5 of one flow cell | about 253 GiB (about 272 GB) | estimate |
| Our share of the disk | about 250 GB | informal limit |
| Databases, recommended core set | about 75 GB plus the minimap2 index | only if they sit in our own quota (open decision) |
| `dorado.sif` | about 3.5 GB (estimate from the 3.47 GB tarball) | not measured; the other three images not estimated |
| Per-barcode BAMs of one flow cell (`results/<run_id>/basecalling/bam/`) | about 18 to 23 GB | estimate, to confirm |
| Per-batch BAMs in `work/` until it is cleaned | about the same as the row above | inference from the code |
| Preprocessing copies of one flow cell: the merged BAM of each sample in `work/`, and the clean BAM and FASTQ (the plain-text format that stores each read with its quality scores) in `results/<run_id>/preprocessing/` | not measured; each is roughly the size of the basecalling BAMs, since every step removes only part of the reads (inference from the code) | to measure in the small test |

The per-batch row follows from how the basecalling step works: each batch of 100 POD5 files is first basecalled into one BAM, which stays in `work/`, and is then split by barcode into the BAMs that are published, so until `work/` is cleaned both copies exist. Taken together, if the databases share our quota, the room left for POD5 at any moment is roughly 250 - 75 - 3.5 - (2 x 23), about 125 GB, which is less than half a flow cell.

Hence we never stage a whole flow cell. We stage one part, basecall it, check its BAMs, delete that part's POD5, and only then stage the next part, all under the same `run_id` (one library loading on one flow cell, for example `FBG78390_L01`), because preprocessing later merges every BAM found under `results/<run_id>/basecalling/bam/`:

1. **Stage one part.** A part is one MinKNOW run if it fits in the free space, or otherwise a set of its folders (for example `pod5_pass/barcode01` to `pod5_pass/barcode04`). The pilot flow cell FBG78390 was one library loading recorded as two MinKNOW runs (`Micro_01` and `RUN_02`), so it gives at least two parts; with about 125 GB free, a flow cell probably needs three parts of about 90 GB each. Each part goes to its own folder, `data/raw/<run_id>/<part>/`, and the basecalling job points at it with `--pod5_path`. Which folders to stage at all (pass, fail, skip, unclassified, mixed, recovered, the two oversize files, the recoverable `.tmp` files) is still an open decision; the `pod5_recovered` folders may repeat reads that exist elsewhere, which preprocessing removes by read ID but which still cost disk while staged.

   The copy runs with `rsync` over SSH (secure shell, the encrypted connection we use to log in to Atria) from the machine that holds the POD5, or from a CPU job on Atria if the login node kills the transfer (where the POD5 come from is an open decision, check on Atria). Before basecalling, we check the staged copy with the same `sha256sum` and `sha256sum -c` pair as in [section 11](#11-moving-results-off-atria), computed on the source and checked on Atria; pass = every line reports `OK`. Without this check, a partial or truncated copy could basecall without error and pass the BAM checks, since these compare the BAMs only with the files that were staged, and the missing reads would go unnoticed.
1. **Basecall it** with the template of [section 7.2](#72-basecalling).
1. **Check its BAMs.** The template ends with three checks, explained right below it. We go on only when all three pass.
1. **Delete that part's POD5** from `data/raw/<run_id>/<part>/`. This deletes the staged copy on Atria only; the original POD5 files must stay on the lab storage they came from, which is what allows us to delete them here at all.
1. **Clean the work directory** of that basecalling run ([section 10](#10-resuming-and-cleaning-the-work-directory)), freeing the per-batch BAMs while keeping the published ones.
1. **Stage the next part** and repeat.

Before staging a second part, one more check protects us from a silent loss. *In plain words:* the name of each basecalling batch is built from the folder name and the name of the first POD5 file in that batch, so if two parts held a file with the same name inside folders with the same name, the second part's BAMs would replace the first part's without any error. Within one launch the pipeline catches this itself and stops before basecalling anything, but it does not compare a new part with the parts basecalled in earlier launches, which is exactly our staged case. *Technically:* the batch name is `<parent folder>_<file name without extension>`, the `DEMUX` process publishes with `overwrite: true`, and the check in `src/main.nf` covers only the batches of the current launch. On the source storage, from a Linux shell, the command below prints every POD5 file name that occurs more than once across the parts; pass = it prints nothing.

```sh
find Micro_01 RUN_02 -name '*.pod5' -printf '%f\n' | sort | uniq -d
```

Preprocessing and profiling of a flow cell start only after its last part is basecalled. Without any POD5 staged, about 171 GB remain after the databases and images (250 - 75 - 3.5); a staged part of about 90 GB leaves about 80 GB, which holds the basecalling BAMs of three or four flow cells, or fewer once each flow cell's clean BAM and FASTQ are added. Preprocessing itself also needs room for the merged BAM of each sample, which stays in `work/` until it is cleaned, and for the temporary FASTQ files that host depletion writes inside each task folder and deletes when the task ends. Host depletion keeps only a list of the read IDs that passed (`<sample_id>.keep_ids.txt`), and the filter then writes the clean BAM from the merged BAM in one pass, so no separate host-free BAM takes space in between. Profiling adds a temporary copy too, since each Kraken2 task decompresses the sample's FASTQ into its task folder and deletes it when it ends. For a study of ten flow cells, the cycle therefore has to close per flow cell: all parts basecalled, then preprocessing and profiling, then the large files moved off Atria or deleted ([section 11](#11-moving-results-off-atria)), then the next flow cell. The `study` step needs only small per-run files (Kraken2 reports, sylph tables and metrics) plus the `taxonomy/` folder of the Kraken2 database, so those stay on Atria until the study step has merged the last flow cell. Whether files that still contain human reads (POD5, basecalling BAMs) may be kept at all, and where, is a decision under the ethics approval (CEP, the research ethics committee) and the LGPD (Brazil's General Data Protection Law), which this plan does not settle; [`outputs.md`](outputs.md#which-files-contain-human-reads) lists which files contain human reads.

Until that decision is made, the `atria` profile keeps the files that the pipeline itself writes from those reads private to the account that runs it (the staged POD5 files are not covered, since the pipeline only reads them). *In plain words:* the four processes that write reads with human DNA make every file they create readable only by their owner, and other users of Atria, members of our own group included, cannot read them. *Technically:* `umask 077` runs before `BASECALL`, `DEMUX`, `MERGE_DEDUP` and `HOST_DEPLETION`, which covers the per-batch BAMs, the per-barcode BAMs and basecalling summaries, the merged BAMs, the temporary FASTQ that host depletion writes and deletes inside its task folder, the lists of read IDs, and the Hostile, Deacon and metrics files of those processes. The published hard links are the same files, so they carry the same mode, and `ls -l results/<run_id>/basecalling/bam/` shows `-rw-------` for each BAM. Files written by the other processes, and the databases, keep the default permissions of our account. Whether the group may read any of the private files is part of pending decision 3 in the [README](../README.md#current-status-and-pending-decisions).

## 7. Job templates for each step

The five templates share one skeleton. The `#SBATCH` lines ask Slurm for resources, `set -euo pipefail` makes the script stop at the first failing command, the exports prepare Nextflow and Apptainer (sections 3.2 and 3.3), and `nextflow run` starts one step with the `atria` profile, the parameter file of the study and `-resume`, which reuses every task that already finished when the same job is submitted again. Parameters given on the command line (`--run_id`, `--samplesheet`) override those in the parameter file. We always pass `--mem` and `--cpus-per-task`, because the `atria` profile reads `SLURM_MEM_PER_NODE` and `SLURM_CPUS_PER_TASK`, which Slurm sets from these two options (with `--mem-per-cpu` instead of `--mem`, the memory variable is missing and the profile falls back to 28 GB).

The CPU and memory values come from the task labels in `src/nextflow.config` (for example, `cpu_mid` asks for 8 CPUs and 16 GB), and the times are our guesses. The tasks share `--mem` minus the 4 GB that the `atria` profile keeps for the Nextflow heap (section 3.2), so a job with `--mem=56G` gives its tasks 52 GB, and each template below is sized for that share. All these values are starting points, not measurements; after the small test (section 8) we adjust them with `sacct`. The templates use the human stool parameter files; for another sample type, `parameters/mouse_stool/` or `parameters/cell_culture/` replaces `parameters/human_stool/`.

### 7.1 Databases

With `--mem=48G` the tasks get 44 GB, so the host index task (16 CPUs, 32 GB) runs next to up to three download tasks (2 CPUs and 4 GB each; the task that unpacks a Kraken2 archive such as PlusPF asks for 8 CPUs and 16 GB). The time is a guess, since the download speed from Atria to the providers has not been measured. The `-resume` flag stays for uniformity with the other templates, but in this step it is the check of section 5, not `-resume`, that keeps a second launch from downloading again what is already in `databases/`.

```sh
#!/bin/bash
#SBATCH --job-name=nm_databases
#SBATCH --partition=CIACD
#SBATCH --cpus-per-task=24
#SBATCH --mem=48G
#SBATCH --time=1-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail

STORE="/path/to/project/storage"

export PATH="$HOME/.local/bin:$PATH"
export NXF_OPTS="-Xms1g -Xmx4g"
export APPTAINER_TMPDIR="$STORE/apptainer/tmp"
export APPTAINER_CACHEDIR="$STORE/apptainer/cache"

cd "$STORE/nanopore-microbiome"

nextflow run src/main.nf \
    -profile atria \
    -params-file parameters/human_stool/databases.yaml \
    -resume

ls -lh databases/db_manifest_*.tsv
```

Pass = the run ends with no failed tasks and a new `db_manifest_<timestamp>.tsv` appears, with a header line, one line per file downloaded, extracted or built in this launch (the minimap2 index included), and one line per Dorado model folder downloaded in this launch. Every file that the job log lists after `Already in <databases_root>, not downloaded again` is absent from the new manifest by design, and its record is in the manifest of the launch that downloaded it, unless that launch failed (section 5); a launch that finds everything in place ends with no new manifest at all.

### 7.2 Basecalling

The Dorado task (label `gpu`: 8 CPUs, 32 GB) basecalls one batch at a time on every GPU granted to the job, while the demultiplexing task (which splits the previous batch's reads by barcode; label `cpu_mid`: 8 CPUs, 16 GB) runs next to it; with 16 CPUs and 56 GB, the 52 GB left to the tasks hold both (48 GB), and the remaining 4 GB go to the Nextflow heap. `--gres=gpu:4` asks for the QOS maximum, and since the GPUs are often taken by other groups, asking for fewer (`gpu:2` or `gpu:1`) may start the job sooner, at the cost of a slower run. Some Slurm installations expect `--gpus=4` instead, which is the form the previous lab pipeline used (check on Atria which one works). How much host memory Dorado needs with four GPUs and two modified-base models is not documented, so the first jobs should be watched with `sacct` (MaxRSS, section 9).

Our own estimate from Dorado's speed table for the RTX A6000 is about 10 GPU-hours per flow cell (taking the 20.65 Gb yield of the pilot) for SUP v5.2.0 and about 2 GPU-hours for HAC v6.0.0, before the cost of the modified-base models, which nobody has published. Until the small test gives a real number, we ask for the full 4 days per part.

```sh
#!/bin/bash
#SBATCH --job-name=nm_basecalling
#SBATCH --partition=CIACD
#SBATCH --gres=gpu:4
#SBATCH --cpus-per-task=16
#SBATCH --mem=56G
#SBATCH --time=4-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail

STORE="/path/to/project/storage"
RUN_ID="FBG78390_L01"
PART="part1"

export PATH="$HOME/.local/bin:$PATH"
export NXF_OPTS="-Xms1g -Xmx4g"
export APPTAINER_TMPDIR="$STORE/apptainer/tmp"
export APPTAINER_CACHEDIR="$STORE/apptainer/cache"

cd "$STORE/nanopore-microbiome"

nextflow run src/main.nf \
    -profile atria \
    -params-file parameters/human_stool/basecalling.yaml \
    --run_id "$RUN_ID" \
    --pod5_path "data/raw/$RUN_ID/$PART" \
    -resume

echo "POD5 files in $PART: $(find "data/raw/$RUN_ID/$PART" -name '*.pod5' | wc -l)"
echo "Summaries for $RUN_ID so far: $(ls "results/$RUN_ID/basecalling/summaries" | wc -l)"
apptainer exec images/dorado.sif samtools quickcheck -u -v "results/$RUN_ID/basecalling/bam/"*.bam
echo "samtools quickcheck passed for every BAM"
du -sh "results/$RUN_ID/basecalling/bam"
```

The three checks at the end decide whether the part's POD5 can be deleted:

- **Batch count.** *In plain words:* the pipeline cuts the staged POD5 files into batches of 100 and writes one summary per batch, so the number of summaries tells us whether every batch reached the end. *Technically:* `pod5_batch_size = 100`; after a part, the number of files in `summaries/` should equal the sum, over all parts basecalled so far, of the POD5 count of each part divided by 100 and rounded up (a part with 250 files adds 3 summaries). Pass = equal.
- **Integrity.** *In plain words:* a BAM cut short by a killed job lacks its end marker, and this check reads only the start and the end of each file, so it catches truncated files quickly but not damage in the middle. *Technically:* `samtools quickcheck -u -v` on every published per-barcode BAM. The `-u` tells samtools that the files are unaligned (Dorado's BAMs have no `@SQ` lines, the header lines that list reference sequences), and without it the samtools 1.16.1 inside `dorado.sif` rejects every one of them. The `BASECALL` task already ran the same check on each batch BAM, and `DEMUX` stops if a batch gives no BAM at all (for example, when no read passed the quality threshold) or a barcode folder whose name is neither `barcodeNN` nor `unclassified`. Pass = no file names printed and the line "samtools quickcheck passed for every BAM" in the log; because of `set -e`, a failing check ends the job with an error instead.
- **Size.** *In plain words:* the BAMs should be roughly proportional to the share of the flow cell that the part represents. *Technically:* `du -sh` against about 18 to 23 GB per flow cell, so a part holding a third of the POD5 should give roughly 6 to 8 GB. Dorado discards reads with a mean quality below 9 here (`qscore_thresh`), so the BAMs are smaller than a basecalling that keeps every read; a size far from the expected one is a reason to look closer before deleting anything.

### 7.3 Preprocessing

Host depletion is the largest task (label `cpu_high`: 16 CPUs, 32 GB, although Hostile peaks at about 13 to 14 GB of memory for long reads), merging, filtering and NanoPlot use `cpu_mid` (8 CPUs, 16 GB), and the statistics use `cpu_low` (2 CPUs, 4 GB). With 32 CPUs and 56 GB (52 GB for the tasks), host depletion runs next to one `cpu_mid` and one `cpu_low` task, or next to several `cpu_low` tasks. The samplesheet has the columns `run_id,barcode,sample_id` ([`references/samplesheet_template.csv`](../references/samplesheet_template.csv) shows the format); the real one stays outside git, in `STORE/samplesheets/` (the `.gitignore` also blocks every `.csv` file inside the repository except the template and the test samplesheet). One samplesheet can hold every run of the study, since the step keeps only the rows of the given `run_id`.

Before starting, the step compares the barcodes of that run in the samplesheet with the barcodes that have BAMs in `results/<run_id>/basecalling/bam/`. A samplesheet barcode with no BAM gives a warning in the job log and its sample is left out (it appears with the status `missing` in `barcode_counts.tsv`), while a run in which no samplesheet barcode has a BAM stops at once, with an error that lists the barcodes found. A sample can also lose every read along the way, to host depletion or to the length and quality filter, and this does not stop the run either. *Technically:* `FILTER_READS` writes an empty clean BAM, no FASTQ and a warning in its `.command.err`, NanoPlot skips the sample, and the sample stays in `preprocessing/reports/read_accounting.tsv` with `clean_reads` 0, which is what the profiling step reads to leave it out (section 7.4). Hence, after each preprocessing job we read the warnings of the log (section 9) and look for zeros in `clean_reads` before going on.

```sh
#!/bin/bash
#SBATCH --job-name=nm_preprocessing
#SBATCH --partition=CIACD
#SBATCH --cpus-per-task=32
#SBATCH --mem=56G
#SBATCH --time=2-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail

STORE="/path/to/project/storage"
RUN_ID="FBG78390_L01"
SAMPLESHEET="$STORE/samplesheets/samplesheet_human_stool.csv"

export PATH="$HOME/.local/bin:$PATH"
export NXF_OPTS="-Xms1g -Xmx4g"
export APPTAINER_TMPDIR="$STORE/apptainer/tmp"
export APPTAINER_CACHEDIR="$STORE/apptainer/cache"

cd "$STORE/nanopore-microbiome"

nextflow run src/main.nf \
    -profile atria \
    -params-file parameters/human_stool/preprocessing.yaml \
    --run_id "$RUN_ID" \
    --samplesheet "$SAMPLESHEET" \
    -resume
```

### 7.4 Profiling

Kraken2 (label `kraken2`: 8 CPUs, 32 GB) classifies one sample at a time, since each Kraken2 task loads the 22 GB database into memory, while sylph (`cpu_mid`, about 5 GB of memory in practice) and the small table and MultiQC tasks run next to it. With 24 CPUs and 56 GB (52 GB for the tasks), Kraken2, one sylph task and one small task fit together. A larger Kraken2 database needs `--kraken2_memory` on the command line or in the parameter file (`profiling.yaml` sets `32 GB`); like `images_dir`, it would not reach the `kraken2` label from inside a profile.

The step does not take every file it finds in the published folders of the run. *In plain words:* a rerun of preprocessing never empties those folders, so files of a sample that was renamed in the samplesheet, or left over from an older run, may still sit there, and profiling them would mix old and new samples. *Technically:* the step reads `results/<run_id>/preprocessing/reports/read_accounting.tsv`, written from the outputs of the latest preprocessing run, as the list of samples (the sample manifest), and stops if that file does not exist. Files of samples not in that list are ignored, with a warning that names them; samples with `clean_reads` 0 are not profiled, also with a warning; and a sample of the list that has reads but no clean FASTQ stops the step with an error.

```sh
#!/bin/bash
#SBATCH --job-name=nm_profiling
#SBATCH --partition=CIACD
#SBATCH --cpus-per-task=24
#SBATCH --mem=56G
#SBATCH --time=2-00:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail

STORE="/path/to/project/storage"
RUN_ID="FBG78390_L01"

export PATH="$HOME/.local/bin:$PATH"
export NXF_OPTS="-Xms1g -Xmx4g"
export APPTAINER_TMPDIR="$STORE/apptainer/tmp"
export APPTAINER_CACHEDIR="$STORE/apptainer/cache"

cd "$STORE/nanopore-microbiome"

nextflow run src/main.nf \
    -profile atria \
    -params-file parameters/human_stool/profiling.yaml \
    --run_id "$RUN_ID" \
    -resume
```

### 7.5 Study

The `study` step only merges tables (every task is `cpu_low`), so a small job is enough. `STUDY_RUNS` lists the run IDs to combine, separated by commas and without spaces; sample IDs must be unique across those runs, otherwise the step stops with an error naming the repeated ones. Each run is read through its own sample manifest, as in profiling (section 7.4): files of samples that are not in that run's `preprocessing/reports/read_accounting.tsv` are ignored with a warning, and a run with no Kraken2 report at all stops the step. The output goes to `results/study_human_stool/`, named after `project_name` in the parameter file. `--mem=8G` leaves 4 GB to the tasks after the 4 GB kept for Nextflow, so the `cpu_low` tasks (2 CPUs and 4 GB each) run one at a time; `--mem=12G` lets two of them run together.

```sh
#!/bin/bash
#SBATCH --job-name=nm_study
#SBATCH --partition=CIACD
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=04:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail

STORE="/path/to/project/storage"
STUDY_RUNS="FBG78390_L01"

export PATH="$HOME/.local/bin:$PATH"
export NXF_OPTS="-Xms1g -Xmx4g"
export APPTAINER_TMPDIR="$STORE/apptainer/tmp"
export APPTAINER_CACHEDIR="$STORE/apptainer/cache"

cd "$STORE/nanopore-microbiome"

nextflow run src/main.nf \
    -profile atria \
    -params-file parameters/human_stool/study.yaml \
    --study_runs "$STUDY_RUNS" \
    -resume
```

With only two submitted jobs allowed, the steps of one flow cell usually run one after the other. Slurm can hold the next step back until the current one succeeds (`sbatch --dependency=afterok:<jobid> profiling.sbatch`), which keeps one running job and one waiting job, exactly the limit.

## 8. Small real test on the pilot flow cell

The stub test of [`CONTRIBUTING.md`](../CONTRIBUTING.md) checks that the steps connect, and it runs the real table code of three processes (the barcode report, the check of read IDs shared between samples and the read accounting), but none of the sequencing tools. Before the full run, we therefore process a few POD5 files per barcode from the pilot flow cell FBG78390, which costs little and answers what the stub test cannot: whether the driver runs Dorado, whether `--nvccli` works, how much memory and time each task takes, and how large the BAMs are per gigabyte of POD5. This subset is also the "small real test" that `CONTRIBUTING.md` asks us to rerun, reporting before and after numbers, whenever a change affects results.

1. **Stage the subset.** From one MinKNOW run of FBG78390, copy a few POD5 files from each `pod5_pass/barcodeNN` folder (for example three per barcode) to `data/raw/FBG78390_test/part1/`, keeping the barcode folders.
1. **Write a test samplesheet**, `STORE/samplesheets/samplesheet_FBG78390_test.csv`, with `run_id` set to `FBG78390_test`, the eight barcodes used on that flow cell and their sample IDs, taken from the wet-lab sheet.
1. **Basecall** with the template of section 7.2, changing `RUN_ID="FBG78390_test"`, `--gres=gpu:1` (easier to get), `--time=1-00:00:00`, and adding `--pod5_batch_size 4` to the `nextflow run` line, so that the few files still make several batches and the merge across batches is exercised.
1. **Preprocess and profile** with the templates of sections 7.3 and 7.4, using `RUN_ID="FBG78390_test"` and the test samplesheet.

What to look at once the three jobs end:

- **Completion.** Each job log ends with no failed tasks, and `results/pipeline_info/<step>_report_<timestamp>.html` lists every task as completed.
- **Barcodes.** `results/FBG78390_test/preprocessing/reports/barcode_counts.tsv` should show every expected barcode, almost no unexpected ones (barcodes that are not in the samplesheet, our check for carryover from a previous library) and a share of unclassified reads. For the whole pilot flow cell, about 15% of the bases were not assigned to any barcode; that figure counts bases rather than reads, so it is only a rough reference. A barcode with the status `missing` received no reads and therefore has no BAM, which the preprocessing log also reports as a warning; with files copied from every barcode folder, we expect none.
- **Samples with no read left.** A sample with `clean_reads` 0 in `preprocessing/reports/read_accounting.tsv` lost all its reads to host depletion or to the length and quality filter, and profiling left it out with a warning (sections 7.3 and 7.4). With only a few POD5 files per barcode this may happen by chance; in the full run, it deserves a look before the sample is dropped from the analysis.
- **Host removal and classification.** The read accounting tables (`preprocessing/reports/read_accounting.tsv` and `profiling/reports/read_accounting.tsv`) and the MultiQC report give the fraction of reads removed as human and the fraction classified by Kraken2. In the July 2026 pilot (two stool replicates, previous pipeline), host removal took about 0.04% of the reads and Kraken2 classified 81 to 82% of them with UHGG (probably v2.0.2), against 22 to 23% with PlusPF-16. Those runs used other references and other code, so a different number is expected; a classified fraction far below that range, however, deserves a look before the full run.
- **Memory and time.** The trace file `results/pipeline_info/<step>_trace_<timestamp>.txt` gives, for every task, `realtime` (how long it ran) and `peak_rss` (the most memory it used), and `sacct` gives the peak of the whole job (section 9). These numbers set `--mem`, `--cpus-per-task` and `--time` for the full run.
- **Speed and size.** Dorado reports its speed ("Basecalled @ Samples/s") in the `.command.err` file of each `BASECALL` task, inside the task folder under `work/` (the `hash` column of the trace file, such as `3f/983445`, is the start of that folder's path). Dividing the BAM size and the basecalling time by the size of the staged POD5 and multiplying by about 253 GiB gives a rough projection for a whole flow cell, rough because files differ in content and size.

The same subset serves the open decision between SUP v5.2.0 and HAC v6.0.0. After downloading the HAC models (section 5), we repeat basecalling, preprocessing and profiling under the run ID `FBG78390_test_hac`, adding `--basecall_model dna_r10.4.1_e8.2_400bps_hac@v6.0.0` and pointing `--pod5_path` at the same subset (`--pod5_path "data/raw/FBG78390_test/part1"` in place of the line built from `$RUN_ID`, and the same path in the POD5 count check), so both models read the same files. The HAC run gets a samplesheet whose sample IDs differ from the SUP run (for example with a `_hac` suffix), since the samplesheet reader refuses a sample ID that appears under two run IDs in the same samplesheet, and distinct IDs keep the two runs apart in every table. Comparing speed, reads per barcode and the classified fraction answers the practical side of the decision. The methylation side (a single user reported that the v5.2.0 6mA model missed the methylated adenines at EcoRI sites, GAATTC, in control DNA, while the v6.0.0 model found them) needs a modified-base analysis that this pipeline does not run.

The test run IDs never go into `--study_runs`. When the test is over, we delete its POD5 (only after the HAC run has been basecalled, since both runs read the same files) and clean its work directories, keeping its small results as the reference for later changes.

## 9. Monitoring a run

Slurm and Nextflow each keep their own record, and we usually need both:

- **`squeue -u $USER`** lists our jobs with their state (`PD` waiting, `R` running), the time used so far and, for a waiting job, the reason in the last column (for example, waiting for resources while the GPUs are taken).
- **`scancel <jobid>`** cancels a job; finished tasks stay in the cache, so the job can be resubmitted later with `-resume`.
- **`sacct -j <jobid> --format=JobID,JobName,State,Elapsed,MaxRSS,ReqMem,AllocTRES`** shows a job's final state (for example `COMPLETED`, `FAILED`, `TIMEOUT` or `OUT_OF_MEMORY`), how long it ran, its peak memory (MaxRSS) against what it asked for (ReqMem) and what it received (AllocTRES). MaxRSS close to ReqMem means `--mem` should grow; far below it means the job can ask for less and probably start sooner.
- **`tail -f logs/nm_basecalling_<jobid>.out`** follows Nextflow's progress, one line per task as it is submitted, while the job runs (Ctrl+C stops `tail`, not the job).
- **`.nextflow.log`**, in the repository folder, is the detailed log of the most recent run; older ones are kept as `.nextflow.log.1`, `.nextflow.log.2` and so on. When a task fails, the log names its folder under `work/`, where `.command.sh` holds the exact command, and `.command.err` and `.command.log` hold what it printed.
- **Warnings** from the pipeline itself appear in the job log and in `.nextflow.log` as lines starting with `WARN`: a samplesheet barcode without a BAM, a sample with no read left after filtering, files ignored because their sample is not in the latest preprocessing run. A warning does not stop the run, so we read them before accepting a step. Two warnings stay inside the task folders, in `.command.err`: the one of `FILTER_READS` for a sample with no clean read (which `read_accounting.tsv` also shows, with `clean_reads` 0) and the one of the sylph taxonomy task when sylph finds no genome above its ANI (average nucleotide identity) threshold in a sample.
- **`results/pipeline_info/`** receives three files per launch, named after the step and the launch time: `<step>_report_<timestamp>.html` (resource use per task), `<step>_timeline_<timestamp>.html` (when each task ran) and `<step>_trace_<timestamp>.txt` (one table row per task). The HTML files open in a browser after copying them to a computer.

When a task fails, Nextflow lets the tasks already running finish and then stops, without retrying the failed task (technically, `errorStrategy = 'finish'` in `src/nextflow.config`), so a failed job usually leaves several completed tasks behind for `-resume` to reuse.

## 10. Resuming and cleaning the work directory

**Resuming.** If a job fails, hits the walltime or is canceled, we fix the cause and submit the same script again; `-resume` makes Nextflow reuse every task that already completed with the same inputs and parameters. *Technically:* the task cache lives in `.nextflow/` inside the launch folder (the repository) and points to the task folders in `work/`, so resuming requires the same launch folder, the same `work/` and unchanged inputs. Because basecalling is split into batches of 100 POD5 files, a basecalling job killed at the walltime loses only the batches that were running, not the whole part. The `databases` step is the exception, since its finished files leave `work/`; there, the check of section 5 skips what is already in `databases/`, and only the downloads that had not finished start again.

Two details of `-resume` matter on Atria. First, `-resume` without a value resumes the most recent run launched from that folder. To resume an older one (for example, basecalling of a part after preprocessing of another flow cell was launched), we pass its session ID, which `nextflow log` lists for every run: `-resume <session_id>`. Second, two Nextflow jobs running at the same time from the same folder would share that `.nextflow/` cache and history, which we avoid by launching the second one from its own folder, for example `$STORE/launch_<run_id>/`. The default data, results, databases and images paths are relative to `src/main.nf`, not to the launch folder, so the outputs still land in the repository; that second run gets its own `work/` inside its launch folder, which keeps it on the same filesystem as long as the folder is under `STORE`. Paths written by hand in a template, however, resolve against the launch folder, so the second job needs the full path to `src/main.nf`, to the parameter file and to `--pod5_path` (for example `$STORE/nanopore-microbiome/data/raw/$RUN_ID/$PART`), and the same prefix on the relative paths of the three checks at the end of the basecalling template (`data/raw/...`, `results/...` and `images/dorado.sif`).

**Cleaning.** *In plain words:* every task runs in its own folder under `work/`, and those folders keep intermediate files that nothing needs once a step has been checked; with the `atria` profile, the published results are second names (hard links) for the same data, so deleting a task folder removes only what was never published. *Technically:* we list the runs with `nextflow log`, preview what would be deleted for one run with `nextflow clean -n <run_name>`, and delete it with `nextflow clean -f -k <run_name>`, where `-k` keeps the task logs; the previous lab pipeline set `cleanup = true`, which its README describes as equivalent to this command after a successful run. Pass = `du -sh work` drops by about the size of the unpublished intermediates, and the files under `results/` are untouched.

```sh
nextflow log
nextflow clean -n <run_name>
nextflow clean -f -k <run_name>
du -sh work
```

Once a run is cleaned, its tasks can no longer be resumed, so we clean only after the checks of that step have passed: after each verified basecalling part, and after preprocessing and profiling of a flow cell have been reviewed. On a large `work/` folder, `nextflow clean` may run for a while, so it goes inside a short CPU job (the skeleton of section 7 with these commands in place of `nextflow run`) rather than on the login node. Cleaning is also a data-protection step, because `work/` holds the per-batch BAMs and the merged BAM of each sample from before host depletion, all of which contain human reads.

## 11. Moving results off Atria

Atria shares no filesystem with Antares, and we know of no lab storage mounted on it, so results leave by network copy; where they go is still an open decision. What we move out for each flow cell, once preprocessing and profiling are reviewed:

- `results/<run_id>/profiling/` (count tables, Kraken2 reports and per-read tables, sylph tables, MultiQC report, read accounting);
- `results/<run_id>/preprocessing/` without the sequence files that must stay behind (reports, metrics, read statistics, NanoPlot reports, Hostile reports and, when the second pass ran, Deacon reports), plus `bam_clean/` and `fastq_clean/` (the host-depleted reads, as BAM and as FASTQ);
- `results/study_<project_name>/` at the end of the study;
- the provenance of every run: `results/pipeline_info/`, every `databases/db_manifest_<timestamp>.tsv` (each one covers only the files downloaded in its own launch), the sha256 of the four images printed by the build job, the parameter files, the samplesheet (to restricted storage) and the commit of the repository that ran (`git rev-parse HEAD`).

A few of these small files come from the private processes of section 6, namely the Hostile and Deacon reports in `preprocessing/host_depletion/` and the `*.metrics_1_dedup.tsv` and `*.metrics_3_host.tsv` files in `preprocessing/metrics/`, so they are readable by our account only. `rsync -a` keeps that mode at the destination, which matters if other people are meant to read the copy there.

POD5, `results/<run_id>/basecalling/bam/`, `results/<run_id>/preprocessing/bam_raw/` (written only with `--publish_raw_bam true`) and `work/` contain human reads, so they do not leave Atria until the ethics and data-protection decision says where they may go, if anywhere. Host-depleted reads are the only read-level files meant to be shared, and even those follow the data-protection plan ([`outputs.md`](outputs.md#which-files-contain-human-reads)).

There are two ways out. From the destination machine, `rsync` pulls the files over SSH, with `USER@ATRIA_ADDRESS` standing for our login on Atria (check on Atria). Alternatively, a CPU job on Atria pushes the files to a cloud destination, as the previous lab pipeline did with rclone (uploading to Drive and verifying with `rclone check`); for anything derived from participants, the destination must first be allowed by the data-protection plan.

Before deleting anything on Atria, we confirm that the copy is identical. *In plain words:* we compute a checksum for every file on Atria before the copy, copy the list next to the files and recompute it at the destination. *Technically:* `sha256sum` on Atria and `sha256sum -c` at the destination; pass = every line reports `OK`. The list is written first, on Atria:

```sh
cd /path/to/project/storage/nanopore-microbiome/results/FBG78390_L01
find profiling -type f -exec sha256sum {} + | sort -k 2 > profiling.sha256
```

Then, from the destination machine, `rsync` copies the folder and the list:

```sh
rsync -av --progress USER@ATRIA_ADDRESS:/path/to/project/storage/nanopore-microbiome/results/FBG78390_L01/profiling/ ./FBG78390_L01/profiling/
rsync -av USER@ATRIA_ADDRESS:/path/to/project/storage/nanopore-microbiome/results/FBG78390_L01/profiling.sha256 ./FBG78390_L01/
```

Finally, the list is checked at the destination:

```sh
cd FBG78390_L01
sha256sum -c profiling.sha256
```

Only after this check do we delete the moved files on Atria, keeping the small per-run files that the `study` step reads, and the Kraken2 `taxonomy/` folder under `databases/`, until the study step has merged the last flow cell.

## 12. Open items to check on Atria

These are the values this guide assumes but that only Atria, or the first real run, can confirm:

1. **NVIDIA driver and CUDA.** Read `nvidia-smi` in the check job; Dorado 2.1.2 needs CUDA 12.8 (driver 570.26 or newer natively). Decides whether we keep Dorado 2.1.2 or fall back to 1.x.
1. **GPUs visible to a job.** `CUDA_VISIBLE_DEVICES` must be set by Slurm for `--device cuda:all` to stay within our allocation.
1. **Apptainer version and unprivileged builds.** At least 1.2.0 on the compute node, and fakeroot builds must work.
1. **`nvidia-container-cli`.** Needed by the `--nvccli` option in `src/configs/atria.config`; otherwise that option must be removed.
1. **GPU request syntax.** Whether Atria expects `--gres=gpu:N` or `--gpus=N`.
1. **QOS scope.** Whether the 50 CPUs, 56 GB and 4 GPUs apply per job or to the sum of our running jobs.
1. **Storage.** Where the repository, the staged POD5 and the databases live, which machine holds the original POD5 and how they reach Atria, whether a scratch area exists for `work/` and the Apptainer folders, and how large the home quota is.
1. **Java.** Which Java Atria provides, whether it is 17 or newer, and whether it suits the Nextflow release we install.
1. **Nextflow memory.** Whether the 4 GB heap and the 4096 MB that the `atria` profile keeps outside the tasks are enough for Nextflow; the peak of the whole job in `sacct`, during the small test, tells.
1. **Dorado host memory.** Undocumented for four GPUs and two modified-base models; measure it with `sacct` in the small test.
1. **Sizes.** The POD5 size of each MinKNOW run of FBG78390 (`Micro_01` and `RUN_02`), the BAM size per flow cell (estimated at 18 to 23 GB), and the size of the four images (`dorado.sif` estimated at about 3.5 GB from its tarball).
1. **Runtimes.** The time of every step on real data, starting with the small test, to replace the guesses in the templates.
1. **Login address and transfer speed.** The address used in `rsync`, and the download speed from Atria to the database providers.
