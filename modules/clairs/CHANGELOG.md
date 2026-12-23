# Changelog

All notable changes to the `clairs` module will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [1.1] - 2026-09-14

This release was authored by Giuliano Banco.

Variant calling is now parallelized by chromosome instead of one whole-genome `run_clairs` invocation per sample. A checkpoint reads the reference chromosome list, `_clairs_call_variants` runs once per chromosome via ClairS's `--bed_fn`, and the resulting per-chromosome VCFs are merged (`bcftools concat`/`sort`/index) into one VCF before filtering. The chromosome list defaults to `reference_files`' `main_chromosomes.txt` (chr1-22 + chrX, no chrY), overridable via `options.chromosomes_file` if you need chrY or a different contig set.

`--bed_fn` is ClairS's only region-restriction mechanism, so it's reused for two purposes: restricting to a target panel (`options.target_regions_bed` — leave `""` for unrestricted whole-chromosome calling), and the chromosome split itself. Every per-chromosome job gets its own BED, either the target BED intersected with that chromosome, or (if none given) that chromosome's own full extent read from `genome.fa.fai`. Do not also pass `--bed_fn` via `clairs_args` — it will conflict with the one the module adds automatically.

`run_clairs`'s own `--output_dir` (raw per-chromosome scratch: `tmp/`, `tmp_TUMOR/`, `logs/`, the pre-combine VCFs) can be redirected onto different storage via `options.intermediate_results_dir_base`, e.g. to avoid heavy small-file traffic on a disk that shouldn't take it. This must be shared/network-visible storage, not node-local (`/tmp`, `/var/tmp`) — per-chromosome jobs and their cleanup jobs can land on different compute nodes, and a node-local path is invisible from any node other than the one that wrote it, which would silently break cleanup. Results are always written to the module's own output directories, whatever this is set to.

`threads`/`resources` config keys changed: `clairs` (previously sized for one whole-genome job per sample) is now `clairs_run` (sized per chromosome — expect ~23 concurrent jobs per sample for hg38's default contig list), and a new `clairs_merge_vcfs` key was added for the merge step.

`_clairs_call_variants` now runs only from the `hkubal/clairs:v0.4.5` container, which bundles the ClairS models, so the module must be run with containers enabled (`--use-apptainer` or `--use-singularity`). The calling rule has no conda fallback; the model-download rules and the `clairs_path`, `model_path` and `modsdir` options were removed. The `bcftools` rules still support both conda and containers.

`options.filters` is now a set of named thresholds rather than a single `bcftools` expression, and the defaults are stricter than in 1.0, so results will differ. Calls now require at least 10 reads in the normal with a normal VAF below 0.05 (1.0 also kept calls where the normal had fewer than 10 reads), plus minimum alt-read counts for SNVs and indels.

`get_platform()` was fixed. In 1.0 it returned the first sample's platform for every sample, so any sample whose platform differed from the first sample's was called with the wrong model.

## [1.0] - 2025-10-14

This release was authored by Giuliano Banco.

This module is designed to only work with a sample table that includes the columns 'chemistry' and 'platform'. These are required by schemas.

This module only works with PromethION and hg38 data, as of version 1.0.