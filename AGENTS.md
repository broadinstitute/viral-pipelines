# AGENTS.md

This file provides guidance to AI coding agents when working with code in this repository.

## Overview

viral-pipelines is a collection of WDL (Workflow Description Language) workflows and tasks for analyzing viral NGS data. The repository contains workflows and tasks that can be executed on various platforms including local machines (miniWDL/Cromwell), cloud platforms (Terra, DNAnexus, AWS, GCP, Azure), and HPC systems.

## Repository Structure

- `pipes/WDL/workflows/` - Main WDL workflow definitions
- `pipes/WDL/tasks/` - Reusable WDL task modules organized by function:
  - `tasks_assembly.wdl` - De novo and reference-based assembly tasks
  - `tasks_read_utils.wdl` - BAM/FASTQ processing utilities
  - `tasks_taxon_filter.wdl` - Taxonomic classification and filtering
  - `tasks_intrahost.wdl` - Variant calling and iSNV analysis
  - `tasks_interhost.wdl` - Phylogenetics and multi-sample analysis
  - `tasks_ncbi.wdl`, `tasks_ncbi_tools.wdl` - GenBank/SRA submission
  - `tasks_sarscov2.wdl` - SARS-CoV-2 specific tools
  - `tasks_nextstrain.wdl` - Nextstrain/Augur integration
  - `tasks_reports.wdl`, `tasks_utils.wdl`, `tasks_terra.wdl`, etc.
- `test/input/` - Test data and input JSON files
- `github_actions_ci/` - CI/CD scripts for validation and testing
- `docs/` - Sphinx documentation (published to ReadTheDocs)
- `docker-versions.txt` - Docker image versions for all dependencies
  (deliberately not named `requirements*.txt`, which Dependabot's pip parser claims by glob)
- `.dockstore.yml` - Dockstore registry configuration

## Development Commands

### WDL Validation

```bash
# Validate all workflows with miniwdl
miniwdl check pipes/WDL/workflows/*.wdl

# Validate with womtool (requires Java 11 and Cromwell installed)
github_actions_ci/install-wdl.sh  # First-time setup
github_actions_ci/validate-wdl-womtool.sh
```

### Testing Workflows

```bash
# Test workflows locally with miniwdl
# Test inputs are in test/input/WDL/miniwdl-local/
miniwdl run pipes/WDL/workflows/assemble_refbased.wdl \
  -i test/input/WDL/miniwdl-local/test_inputs-assemble_refbased-local.json

# Run all miniwdl tests (as done in CI)
github_actions_ci/tests-miniwdl.sh

# Run all Cromwell tests (as done in CI)
github_actions_ci/install-wdl.sh  # Install Cromwell first
github_actions_ci/tests-cromwell.sh
```

### Testing Individual Tasks

```bash
# Test a single task in isolation (useful for debugging)
miniwdl run --task task_name pipes/WDL/tasks/tasks_assembly.wdl \
  input1=value1 \
  input2=value2
```

### List Workflow Inputs

```bash
# List required and optional inputs for any workflow
miniwdl run pipes/WDL/workflows/assemble_refbased.wdl
```

### Documentation

```bash
# Build documentation locally
github_actions_ci/install-pip-docs.sh  # First-time setup
github_actions_ci/build-docs.sh
```

### Docker Image Management

The `docker-versions.txt` file specifies exact Docker image versions for all dependencies. To bump a
version, edit `docker-versions.txt`, then update the matching `docker = "..."` defaults in
`pipes/WDL/tasks/*.wdl` by hand — preserving any flavor suffix (e.g. `viral-ngs:3.0.21-core`) — and
validate:

```bash
# Validate that WDL runtime Docker versions match docker-versions.txt
github_actions_ci/check-wdl-runtimes.sh
```

There is no bulk-update script. `version-wdl-runtimes.sh` was removed in `a6c39b94` because it stripped
flavor suffixes during bulk rewrites. Pins that intentionally diverge from the global version are
annotated with `#skip-global-version-pin` (see `tasks_metagenomics.wdl`, `tasks_megablast.wdl`).

### Running tasks without external IPs (`noAddress`)

On Terra, `noAddress: true` starts the task VM without an external IP. The VM can then reach only Google
endpoints, through Private Google Access: GCS, Google container registries, and `mirror.gcr.io`. Terra
rewrites Docker Hub images to `mirror.gcr.io`, so Docker Hub images still pull, but quay.io and ghcr.io
images don't. Other engines ignore `noAddress`. Background and test results are in
https://github.com/broadinstitute/viral-pipelines/pull/691.

Every task whose `command` doesn't need the network gets a `noAddress` line right after `docker:` in
`runtime`:

- **`docker` is a task input:** add this private declaration right after the `input` block, copied
  **byte-for-byte** from an existing task so a future change can be made with one `sed`, and set
  `noAddress: no_address` in `runtime`:
  ```wdl
  # No external IP when the image is pullable without internet: Docker Hub (Terra pulls it via
  # mirror.gcr.io) or a Google registry. Other registries (quay.io, ghcr.io, ...) need an external IP.
  Boolean no_address = sub(docker, "^([^/.:]+(:[^/]*)?$|[^/.:]+/|(docker[.]io|index[.]docker[.]io|registry-1[.]docker[.]io|([a-z0-9-]+[.])?gcr[.]io|[a-z0-9-]+-docker[.]pkg[.]dev)/)", "") != docker
  ```
  It's true for Docker Hub images (bare names or `docker.io/...`) and Google registries (`*gcr.io`,
  `*-docker.pkg.dev`), and false for everything else. So it turns itself on when an image moves to Docker
  Hub, and off when a caller overrides `docker` with a quay.io image.
- **Don't put the `sub()` call directly in `runtime`.** womtool and Cromwell fail to import the file with
  an unhandled `SubPosix` expression error. The private declaration is required.
- **Offline only for some inputs:** put the condition first, as in
  `Boolean no_address = (!update_dbs_now) && (sub(...) != docker)` (pangolin) or
  `Boolean no_address = (defined(taxonomy_db_tgz) && length(standard_libraries) == 0) && (sub(...) != docker)`
  (`build_kraken2_db`).
- **Docker Hub image hardcoded in `runtime`** (e.g. `docker: "python:slim"`): `noAddress: true`.
- **Non-Docker-Hub image hardcoded in `runtime`:** leave `noAddress` out.

Never add `noAddress` to a task that needs the network. That includes:
- NCBI/Entrez/SRA access, including viral-ngs `ncbi fetch_*`
- snpEff annotation (`isnvs_vcf`, `annotate_vcf_snpeff`), which builds its database from GenBank records
- Terra/Rawls API calls, gisaid uploads, and http/ftp/s3 downloads (`wget`, `curl`)
- runtime `apt-get`/`pip`/`conda` installs
- `nextclade dataset get`, `pangolin --update-data`, and `kraken2-build --download-*`

Inputs to `noAddress` tasks must be `gs://` files. Terra doesn't support https File inputs, and `drs://`
inputs haven't been tested.

## Git Practices

- **Never amend commits that have already been pushed.** Create a new commit instead.
- **No agent attribution in commit messages.** Do not add `Co-Authored-By` or similar agent/bot attribution lines to commit messages. Agent attribution is appropriate in PR descriptions, issue comments, and other discussion contexts, but not in the permanent commit log.
- Prefer specific `git add <file>` over `git add -A` or `git add .` to avoid accidentally staging unrelated files.

## Development Guidelines

### Syntax Validation
- Use `miniwdl check` for WDL syntax validation
- Run validation after any WDL edits before committing

### Passing String Inputs to Commands
A `~{x}` placeholder pastes `x` into the command script before bash (or a Python heredoc) runs, so a
`String` input is parsed as code. Quoting the placeholder does not help: `"~{x}"` still runs `$(...)`,
and a quote in the value breaks out of `'~{x}'` or a Python string literal. Many String inputs come from
data tables, sample sheets, BAM headers or NCBI records, so treat them as untrusted. Render only an
engine-generated file path into the script and read the value from it:

```bash
SAMPLE_NAME="$(< "~{write_lines([sample_name])}")"                 # then use "$SAMPLE_NAME"
OPT="$(< "~{write_lines(select_all([optional_string]))}")"          # empty if not given
mapfile -t IDS < "~{write_lines(id_array)}"                         # then "${IDS[@]}"
# a free-form option string: split into words, but never evaluated
xargs -r printf '%s\n' < "~{write_lines(select_all([extra_opts]))}" > extra_opts.argv || exit 1
mapfile -t EXTRA_OPTS < extra_opts.argv                             # then "${EXTRA_OPTS[@]}"
```

xargs splits on whitespace; single and double quotes group words, and a backslash escapes the next
character only outside quotes (inside double quotes it is literal, unlike bash). `$VAR`, `$(...)`,
globs and `~` are never expanded. On unbalanced quotes xargs prints the words it parsed so far and
exits 1. `set -e` already stops the task there, but keep the `|| exit 1` so the idiom also fails safely
in tasks without `set -e` or where `set -e` is suppressed (inside `if`, `&&` or `||`).

To test whether an optional input was given, use WDL's `defined()` (`if ~{defined(x)}; then`), not a
file test: Cromwell writes `write_lines([])` as a single newline while miniwdl writes an empty file.
For the same reason, `mapfile` of an array that may be empty gives one `""` element on Cromwell; if
that matters, filter blank lines: `mapfile -t IDS < <(grep -v '^[[:space:]]*$' "~{write_lines(ids)}" || true)`.

In Python heredocs, use a quoted delimiter (`<<'CODE'`) and load values with
`json.load(open("~{write_json(x)}"))`. Cromwell cannot parse a map, object or struct literal *inside*
a command placeholder (it reads the literal's `}` as the end of the placeholder), so declare it in the
task body (`Map[String,String] cfg = {...}`) and write `~{write_json(cfg)}`.

`File` inputs need the same care in an unquoted heredoc: engines keep a file's basename when they
localize it, and names often carry sample names (from BAM headers or data tables), so pass
`Array[File]` paths with `write_lines()` too. Some tools also run parts of their own command line
through a shell (`lofreq call-parallel`, `augur tree --tree-builder-args`, VADR's `v-annotate.pl`,
which re-shells its file names and, with `--split`, its option values). For those, give the tool fixed
file names and rename afterwards, and restrict option values to characters that can't be shell syntax.

`github_actions_ci/check-wdl-string-interpolation.py` flags new String placeholders in task commands
(CI job `validate_wdl_miniwdl`). Its allowlist holds existing findings and may only shrink:
when you fix one, delete its line.

### Testing Requirements
- Use `miniwdl run` for integration testing workflows
- Use `miniwdl run --task` to test individual tasks in isolation when debugging
- After editing any WDL task, verify all existing integration tests for workflows that depend on that task
- Any newly created tasks or workflows must include short/basic integration test cases in the existing testing framework:
  - Add test input JSON to `test/input/WDL/miniwdl-local/`
  - Follow the naming convention: `test_inputs-{workflow_name}-local.json`
  - Optionally add expected outputs: `test_outputs-{workflow_name}-local.json`

### Workflow Testing After Task Changes
When editing a task file (e.g., `tasks_assembly.wdl`):
1. Identify workflows that import the edited task
2. Run integration tests for those workflows with `miniwdl run`
3. Verify outputs match expected results

## WDL Architecture

### Workflow Organization

Workflows import tasks from the `tasks/` modules and compose them into pipelines. Common workflow patterns:

1. **Single-sample assembly**: `assemble_refbased.wdl`, `assemble_denovo.wdl`
2. **Classification**: `classify_kraken2.wdl`, `classify_kaiju.wdl`
3. **Phylogenetics**: `augur_from_assemblies.wdl`, `mafft_and_snp.wdl`
4. **SARS-CoV-2 pipelines**: `sarscov2_illumina_full.wdl`, `sarscov2_nextstrain.wdl`
5. **Data submission**: `submit_genbank.wdl`, `submit_sra.wdl`

### Task Structure

Tasks in `tasks/*.wdl` files define:
- Docker images (specified in `docker` input parameter)
- Resource requirements (`machine_mem_gb`, `cpu`, `disk`)
- Command execution (in `command` blocks)
- Input/output parameters with metadata

### Import Paths

WDL imports use relative paths from workflows to tasks:
```wdl
import "../tasks/tasks_assembly.wdl" as assembly
```

## Testing

Test configurations are in `test/input/WDL/`:
- `test_inputs-{workflow_name}-local.json` - Cromwell test inputs
- `miniwdl-local/test_inputs-{workflow_name}-local.json` - miniWDL test inputs
- `test_outputs-{workflow_name}-local.json` - Expected outputs for validation

Not all workflows have test configurations; only those with corresponding JSON files in the test directory are tested in CI.

## CI/CD

GitHub Actions (`.github/workflows/build.yml`) runs on all PRs and pushes:
1. `validate_wdl_miniwdl` - Validates WDL syntax with miniwdl
2. `validate_wdl_womtool` - Validates WDL with Cromwell's womtool
3. `test_docs` - Builds Sphinx documentation
4. `test_miniwdl` - Runs workflows with test inputs using miniwdl
5. `test_cromwell` - Runs workflows with test inputs using Cromwell
6. `deploy_dnanexus` - Deploys to DNAnexus (on master branch or releases)

## Key Workflows

- **assemble_refbased.wdl**: Reference-based consensus calling from BAM files
  - Aligns reads to reference, trims primers (optional), calls consensus
  - Supports minimap2 (default) or bwa aligners
  - Primary workflow for viral genome assembly

- **assemble_denovo_metagenomic.wdl**: De novo metagenomic assembly with SPAdes

- **classify_single.wdl**: Taxonomic classification and depletion pipeline

- **nextclade_single.wdl**: Nextclade analysis for single samples

- **genbank_single.wdl**: GenBank submission preparation for single samples

- **augur_from_assemblies.wdl**: Nextstrain phylogenetic analysis from assemblies

## Docker Images

All compute tasks run in Docker containers. The primary runtime images are multiflavored builds of `viral-ngs` referenced in WDL by their Docker Hub name, `broadinstitute/viral-ngs:{version}-{flavor}` (no registry prefix, so Terra pulls them through `mirror.gcr.io` and `noAddress` applies); they are also published to `ghcr.io` and `quay.io`. Dockerfiles and build definitions live in `github.com/broadinstitute/viral-ngs`. `py3-bio` is also referenced by its Docker Hub name (`broadinstitute/py3-bio:{version}`); other images (ncbi-tools, etc.) are accessed from `quay.io/broadinstitute/{image-name}`.

Flavored images include:
- `viral-ngs:{version}-core` - Core bioinformatics tools
- `viral-ngs:{version}-assemble` - Assembly tools (SPAdes, etc.)
- `viral-ngs:{version}-classify` - Classification tools (Kraken2, etc.)
- `viral-ngs:{version}-phylo` - Phylogenetics tools (Augur, etc.)
- `ncbi-tools` - NCBI submission tools (separate image on quay.io)

Image versions are pinned in `docker-versions.txt` and must be kept in sync with WDL files.

## Dockstore Integration

Workflows are registered on Dockstore for easy import to Terra, DNAnexus, and other platforms. The `.dockstore.yml` file defines all published workflows and their test parameter files.

## Terra Performance Analysis

When analyzing workflow performance from Terra submissions, use the Terra MCP tools for structure/status queries and direct GCS access for log analysis.

### Timing Methodology for WDL Tasks

**Preferred method - use `get_batch_job_status`:**

The Terra MCP's `get_batch_job_status` tool returns timing data directly from the Google Batch API:

```
get_batch_job_status(
  workspace_namespace="<namespace>",
  workspace_name="<workspace>",
  submission_id="<submission-uuid>",
  workflow_id="<workflow-uuid>",
  task_name="<task_name>",
  shard_index=<optional>,
  attempt=<optional>
)
```

Returns timing in the `batch_job.timing` field:
- **run_duration**: Actual task execution time (what you usually want for performance analysis)
- **pre_run_duration**: Queue and setup time (VM provisioning, Docker pull, etc.)

This is more accurate than log-based methods because it captures the complete execution including post-script I/O operations.

**Alternative method - log-based timing (for detailed analysis):**

When you need finer-grained timing within a task (e.g., timing individual steps):

1. **Start time**: Use first Python log timestamp in stderr
   - Pattern: `^(\d{4}-\d{2}-\d{2} \d{2}:\d{2}:\d{2}),\d+`

2. **End time**: Use GCS file modification timestamp of stderr
   - Get via: `gcloud storage ls -l <path>/stderr`
   - This captures ALL execution including post-Python BAM I/O

3. **Why not use Python log end time?**
   - Many tasks run external tools (Java, pysam) after Python logging ends
   - Python logs don't capture full execution time

### Efficient GCS Queries with Wildcards

**Always use `gcloud storage` instead of `gsutil`** - it's faster, more reliable, and the preferred CLI for GCS operations.

Use wildcards to batch GCS queries instead of iterating:
```bash
# Get all stderr files from a submission with timestamps in one query
gcloud storage ls -l "gs://bucket/submissions/<sub_id>/classify_single/*/call-deplete/stderr"
gcloud storage ls -l "gs://bucket/submissions/<sub_id>/classify_single/*/call-deplete/attempt-*/stderr"
```

### Handling Preemption Retries

When a task is preempted, Cromwell creates `attempt-*` directories:
```
call-deplete/
  stderr           # First attempt (may be incomplete)
  attempt-2/       # Second attempt
    stderr         # Final successful run
```

**Always use the final (highest-numbered) attempt** for performance analysis - preemption time shouldn't count against code performance.

### Sample Identification

To identify which workflow corresponds to which sample:
1. Read first few KB of stderr from each workflow
2. Look for sample name in BAM file paths (e.g., `/S20.l1.xxxx.bam`)
3. Cache the sample-to-workflow mapping for reuse

### Debugging Infrastructure-Level Failures

Some workflow failures have errors that aren't visible in standard stderr logs. These include:
- Docker pull failures (rate limits, image not found, auth errors)
- VM provisioning failures
- Preemption before task execution started
- Network connectivity issues during container setup

**First, rule out a missing output file.** The signature "Batch reports exit code 0
but the task is marked failed" is more often *not* an infrastructure problem. If the
call directory's `rc` file contains `0`, the command script succeeded and a
**required** output file was simply never created, so delocalization failed. Check
this before reaching for Batch logs:

1. Read `rc` in the call directory. If it is `0`, this is the delocalization case.
2. Read `gcs_delocalization.sh` in the same directory for the list of outputs and
   their `required`/`optional` flags.
3. List the call directory and diff it against that list. Delocalization runs in
   parallel and aborts partway, so several files may be absent — the *unproduced*
   one is the cause, the rest are collateral.
4. Then grep stderr for a swallowed warning about that file. viral-ngs tools
   sometimes log `WARNING - Failed to generate ... / Continuing with ...` and exit 0,
   which leaves a required output missing with no error anywhere near the end of the
   log.

Tasks whose outputs are only produced on a best-effort path should declare them
`File?` or `touch` a fallback in the command block.

**Signs you need Batch logs instead of stderr:**
- Batch reports exit code 0 (success) but task is marked as failed ("GCP Batch task exited with Success(0)") — **but check `rc` first, see above**
- Error message says "The job was stopped before the command finished"
- stderr is empty or very short
- Error message says "Executor error" without details
- Task failed instantly (0 seconds runtime)
- `get_job_metadata` summary shows failure but no useful error message

**Use `get_batch_job_status` to diagnose infrastructure failures:**

The Terra MCP provides `get_batch_job_status` which queries the Google Batch API directly:

```
get_batch_job_status(
  workspace_namespace="<namespace>",
  workspace_name="<workspace>",
  submission_id="<submission-uuid>",
  workflow_id="<workflow-uuid>",
  task_name="<task_name>",
  shard_index=<optional>,  # For scattered tasks
  attempt=<optional>       # For retried tasks
)
```

The tool returns:
- **Batch job status**: QUEUED, SCHEDULED, RUNNING, SUCCEEDED, or FAILED
- **Timing**: run_duration and pre_run_duration (queue/setup time)
- **Resources**: machine_type, CPU, memory, disk sizes
- **Status events**: State transitions with timestamps
- **Detected issues**: Auto-detected problems with severity and suggestions
- **Cloud Logging query**: Ready-to-use gcloud command for deeper debugging

**Recommended debugging workflow:**
1. `get_submission_status` → identify failed workflows
2. `get_job_metadata` (summary mode) → identify failed tasks and error messages
3. `get_workflow_logs` → check stderr for application errors
4. `get_batch_job_status` → check infrastructure issues if logs don't explain failure

**Common failure patterns detected:**
- `"Failed to pull image"` - Check image name, tag, and registry auth
- `"429 Too Many Requests"` - Registry rate limit, retry later
- `"manifest unknown"` - Image tag doesn't exist
- `"unauthorized"` - Service account lacks permission to pull from registry
- `"PREEMPTED"` - VM was preempted, usually retried automatically
- `"exit code 137"` - OOM killed (out of memory)
- `"exit code 1"` - Application error in the task script
