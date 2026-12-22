# Contributing

Thank you for helping us improve this pipeline. This file explains how we propose, review and record changes, so that anyone using the pipeline (including people who are not bioinformaticians) can follow what changed and why.

## Before you start

1. Read the [README](README.md) and the design notes in [`docs/`](docs/), especially [`docs/specification.md`](docs/specification.md) (what each step does and why) and [`docs/pipeline_notes.md`](docs/pipeline_notes.md) (module-level details and known pitfalls).
1. Open an issue describing the problem or the change you want (a bug, a new parameter, a new tool, a documentation gap). Small typo fixes can skip this step.

## Branches

Every change starts in its own branch, so that `main` stays runnable at all times, and the branch is named after the kind of change and a short description:

```txt
feat/sylph-profiling
fix/demux-barcode-parsing
docs/readme-slurm-section
```

## Commits

Commit messages are short, direct and instructional: they say what is added, changed, removed or fixed, without long explanations (those go in the pull request, in `CHANGELOG.md` or in `docs/`). We follow The Turing Way for the shape of the message: a summary line of 50 characters or fewer in the imperative mood ("add", not "added"), and, when a body is needed, a blank line followed by lines wrapped at about 72 characters that explain what changed and why.

The Turing Way does not define commit prefixes, so the prefixes below are the convention of this repository. The first five are the ones we already use; `remove:` and `security:` mirror the categories of [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), the changelog format that The Turing Way recommends; `docs:`, `test:` and `build:` are types recommended by @commitlint/config-conventional, which the [Conventional Commits 1.0.0](https://www.conventionalcommits.org/en/v1.0.0/) specification cites as examples (the specification itself mandates only `feat:` and `fix:`), and they are optional.

| Prefix | Use it when you... | Example |
|---|---|---|
| `add:` | add a new file, module, parameter file or reference | `add: deacon second host pass` |
| `feat:` | add a new capability to the pipeline | `feat: study step merging flow cells` |
| `up:` | update something that already exists (versions, defaults, wording) | `up: dorado to 2.1.2 in versions.txt` |
| `fix:` | fix a bug or a wrong result | `fix: barcode label parsing in demux` |
| `deprecated:` | mark something as obsolete that still works | `deprecated: kraken2_memory in favor of labels` |
| `remove:` | delete a file, parameter or feature | `remove: unused chopper image` |
| `security:` | fix something that exposes data or credentials | `security: stop publishing raw BAMs by default` |
| `docs:` | change only documentation | `docs: explain host depletion in README` |
| `test:` | add or change tests and test data | `test: stub fixtures for study step` |
| `build:` | change container definitions or how images are built | `build: split multiqc into its own image` |

Keep one logical change per commit (an atomic commit), so a single commit can be reverted without undoing unrelated work. Stage files by name (`git add src/modules/kraken2.nf`) instead of `git add .`, and never commit generated files (`work/`, `results/`, images), except small test fixtures under `tests/`.

## Code style

- Nextflow DSL2, one process per tool step, grouped in `src/modules/` and wired in `src/sub_workflows/`.
- No comments inside code. The reason behind a choice is written in [`docs/pipeline_notes.md`](docs/pipeline_notes.md), under the section named after the module, in the same commit that introduces the choice.
- Every tool runs from an Apptainer image defined in `containers/`, with its version pinned in `containers/versions.txt`.
- Every process has a `stub:` block (a placeholder command that writes empty or minimal output files), so the wiring can be tested without data (see [Testing](#testing)). The exceptions are `BARCODE_REPORT`, `CROSS_SAMPLE_DUPLICATES` and `READ_ACCOUNTING`, which need only shell tools (awk, `sort`, `join`, `grep`), and `MAG_TABLES`, which needs only Python 3 without extra packages, and they have no stub; in other words, the stub run executes their real code on the placeholder files, with the tools installed on the machine.
- Files use LF line endings (enforced by `.gitattributes`); Slurm rejects scripts with Windows (CRLF) line breaks.

## Testing

Before opening a pull request, run the stub test from the repository root. It checks that every step connects correctly, without containers, GPUs or real data:

```sh
nextflow lint src/
nextflow run src/main.nf -profile test -stub-run --step databases --databases_root tests/results/databases --databases dorado_models,kraken2,sylph,host,checkm2,gtdbtk,kofam
nextflow run src/main.nf -profile test -stub-run --step basecalling
nextflow run src/main.nf -profile test -stub-run --step preprocessing
nextflow run src/main.nf -profile test -stub-run --step profiling
nextflow run src/main.nf -profile test -stub-run --step study
nextflow run src/main.nf -profile test -stub-run --step mags
```

The `--databases_root` override keeps the stub downloads out of `tests/data/databases`, which holds the empty placeholder files the other steps read. Nextflow 26.10 parses scripts with the strict syntax parser by default, so run the stub test there as is, and once more with `NXF_SYNTAX_PARSER=v1` if a change touches directives or closures: the two runs should publish the same files under `tests/results/`. Run the six commands from bash, or type each one in full: in zsh, an option kept in an unquoted shell variable reaches Nextflow as a single word, so a `--databases_root` passed that way is silently ignored and the databases stub writes into `tests/data/databases`.

When a change affects results (a new tool version, a different threshold), also run it on a small real subset, as described in [`tests/README.md`](tests/README.md), and report the before and after numbers in the pull request.

## Pull requests and review

1. Push your branch and open a pull request against `main`.
1. Describe what changed, why, and how you tested it (stub run, real subset, numbers).
1. At least one reviewer other than the author approves it before merging. Scientific choices (databases, thresholds, tools) are reviewed by the project lead.

## Data protection

Never commit sequencing data, samplesheets with participant information, or any file with human reads. The `.gitignore` blocks the common formats, but it is the author's responsibility to check `git status` before each commit.
