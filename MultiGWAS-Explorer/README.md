# MultiGWAS-Explorer Workflow

For platform setup and practical examples, see the
[installation and usage guide](../docs/README.md). Scientific revision history
and reviewer-related validation notes are in its
[revision section](../docs/README.md#reviewer-driven-scientific-revision).
For a shorter overview, return to the [project homepage](../README.md).
For the AOA rerun failure modes and verification commands, see
[README4Debugging.md](README4Debugging.md).

This repository combines a Perl MCP server, GWAS preprocessing utilities, and
SAS OnDemand for Academics plotting wrappers into one workflow for differential
GWAS analysis. It is designed to take one or more GWAS summary-statistics
tables, normalize them into a common layout, compute pairwise differential
effects, and generate shareable genome-wide and local visualizations.

## What This Repository Does

- Merges raw GWAS summary-statistics files into a long comparison table.
- Sorts and prepares coordinate-aware outputs for downstream extraction.
- Computes pairwise differential effect sizes and standardized Z/P signals.
- Builds wide-format GWAS subsets for plotting.
- Produces genome-wide Manhattan plots, local Manhattan plots, and local GTF
  gene-track plots through SAS ODA.
- Produces the same genome-wide Manhattan, local Manhattan, and local GTF plot
  families through the alternative gnuplot / PDL backend.
- Produces top-hit forest plots through both the SAS ODA and gnuplot paths for
  either one inquiry SNP or multiple common / differential top hits.
- Lets users render either the default multi-GWAS comparison view or a custom
  displayed GWAS subset, including a single selected GWAS track.
- Lets users render those same plot families for explicit inquiry SNPs through
  `--target-snps`.
- Supports both direct command-line use and MCP-driven orchestration.

## Cleaning temporary files

After pipeline jobs finish, preview disposable local intermediates with:

```bash
perl clean_pipeline_temporary_files.pl --workdir .
```

The default minimum age is 24 hours. To clean immediately after **all jobs
using that directory have stopped**, preview and then apply:

```bash
perl clean_pipeline_temporary_files.pl --workdir . --min-age-hours 0
perl clean_pipeline_temporary_files.pl --workdir . --min-age-hours 0 --apply
```

Deletion is permanent and limited to recognized generated scripts, temporary
subsets, helper JSON files, flat upload staging directories, and timestamped
`run_local_hits_with_gtf_YYYYMMDD_HHMMSS` diagnostic directories (including
their `_partN` directories). Final figures and reports stored outside those run
directories, inputs, configurations, reusable caches, Git-tracked files, and
symlinks are preserved. Run this command separately for each output directory;
it does not clean remote SAS ODA storage. Keep the run directories when
investigating a failed run. The script does not detect running jobs; do not
invoke cleanup concurrently with the pipeline.

### Clean nonempty directories in SAS ODA

Preview matching immediate child directories under remote home:

```bash
perl run_sas_codes_or_files_in_SAS_ODA.pl \
  --delete-dir '~' --delete-directory-rgx '^tmp_.*$' \
  --delete-directory-dry-run --persistent --session-id cleanup
```

Remove `--delete-directory-dry-run` to recursively delete the matching
directories and their contents. The canonical
`run_sas_codes_or_script_in_ODA.pl` supports the same options. Quote remote
`~` paths so the local shell does not expand them. Patterns use SAS PRX
syntax and match directory basenames; matching regular files are excluded.
Repeat `--delete-directory-rgx` to combine patterns. Run cleanup separately
from `--code` or `--file`.

The helper explicitly loads `~/Macros/Del_Dir_Recursive.sas`, uses a parent
lock, refuses an existing `_DELETE_` staging path, and verifies removal.
MCP accepts `delete_directory_rgx` (string or array), `delete_dir` (default
`~`), and `delete_directory_dry_run` (boolean). See
[SAS ODA reliability and cleanup](docs/sas_oda_reliability_and_cleanup.md)
for commands, safeguards and live verification.

Targeted macro loading also resolves case-only filename differences:
`%my_macro` can load `My_Macro.SAS` from remote home or `~/Macros`.
Exact-case paths are preferred; otherwise a unique case-insensitive match
is included using its actual Linux spelling. Ambiguous matches are reported
as errors. See the cleanup guide for search precedence and live checks.

## Main Entry Points

The SAS ODA runner includes the [current MCP4SAS runtime improvements](docs/SAS_RUNTIME_UPDATE_20261121.md):
verified dependency uploads, recursive local macro staging, archive batching,
faster large-program preflight, detailed failure diagnostics and explicit HTML
opening controls. All existing runner spellings delegate to the same canonical
CLI. The [source manifest](docs/SAS_RUNTIME_PORT_MANIFEST.json) records the exact
upstream version and project adaptations.

The workflow also accepts **explicit local Windows or Linux SAS selection**:
`--saspy-cfgname winlocal` or `--saspy-cfgname linuxlocal`, together with the
matching `--saspy-cfgfile`. ODA remains the default. See
[selecting the SAS runtime](docs/SELECT_SAS_RUNTIME.md) for commands, shared
staging folders and persistent-session isolation. `--local-sas-only` retains
its separate meaning of emitting debug scripts without executing them.

### Import an existing AOA combined / meta-analysis table

Use `--input-merged` to select one existing table directly, without supplying
separate cohort GWAS files or relying on directory auto-detection:

```bash
perl auto_prepare_and_run_diff_gwas.pl \
  --input-merged /path/to/DS_ALL_and_MP2PRT_plus_meta.gz \
  --spec-out configs/aoa_merged.json --generate-spec-only
perl auto_prepare_and_run_diff_gwas.pl \
  --spec configs/aoa_merged.json --skip-plots

# Plot the supplied meta-analysis P values directly with gnuplot:
perl auto_prepare_and_run_diff_gwas_with_gnuplot.pl \
  --input-merged /path/to/DS_ALL_and_MP2PRT_plus_meta.gz \
  --spec-out configs/aoa_gnuplot.json \
  --plots manhattan --display-gwas Meta

# Or detect the same table in a directory, including a relative directory:
perl auto_prepare_and_run_diff_gwas_with_gnuplot.pl \
  --gwas-dir AOA_GWAS_Data --plots manhattan --display-gwas Meta
```

The generated spec also works with the existing SAS and gnuplot plotting
commands. Omit `--generate-spec-only` to proceed directly with the pipeline.
`--input-merged` cannot be combined with `--spec` or `--gwas-dir`.
The gnuplot entry point also accepts `--input-merged` and `--gwas-dir` directly. It saves the
generated spec at `--spec-out` when provided and writes preprocessing configs
beside that spec. `--display-gwas Meta` selects the supplied meta-analysis
track for plotting. Relative GWAS directories are resolved before generating
plot paths, and concatenated gzip streams are read in full.

When two separate cohort GWAS files provide allele-aligned BETA and positive
SE values, the pipeline can add a `META` track with `--compute-meta`.
Calculated meta-analysis is off by default because input cohorts may overlap.
Its BETA, SE, Z,
and two-sided P use inverse-variance fixed-effect meta-analysis for independent
cohorts, as described by [GWAMA](https://pmc.ncbi.nlm.nih.gov/articles/PMC2893603/).
When the spec sets a nonzero `rho` for correlated cohorts, the calculation
uses the corresponding two-study covariance matrix.
The combined P can retain a SNP even when neither cohort P is below 0.05.
Missing BETA or SE leaves that SNP's computed meta values blank. The merged
AOA workflow continues to use supplied meta-analysis values without
recalculation. Set `"compute_meta": 1` in a separate-cohort spec to enable
the calculation, or pass `--compute-meta` for a single invocation. To keep
the computed values but omit them only from the genome-wide figure, pass
`--exclude-manhattan-tracks META` instead. For auto-generated specs, the
`--compute-meta` or `--no-compute-meta` choice is saved for later `--spec` runs.

GWAS Catalog harmonised `.h.tsv.gz` files can be passed directly to
`--gwas-dir`: `base_pair_location`, `rsid`, and the other standard headers are
resolved without rewriting or decompressing the input files. Accession-only
filenames cannot identify study ancestry or sample overlap. For the anemia
comparison, provide `--group-label GCST90018574=EAS` and
`--group-label GCST90018794=EUR+EAS` when generating the spec. Both entry points accept
these labels. Check the study metadata before assigning labels. The
[GWAS Catalog harmonisation documentation](https://www.ebi.ac.uk/gwas/docs/methods/summary-statistics/)
describes the harmonised file format. The Catalog metadata for
[GCST90018574](https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90018001-GCST90019000/GCST90018574/harmonised/GCST90018574.h.tsv.gz-meta.yaml)
and [GCST90018794](https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90018001-GCST90019000/GCST90018794/harmonised/GCST90018794.h.tsv.gz-meta.yaml)
list East Asian participants in both studies, so treating the two inputs as
independent would be unsafe without additional cohort provenance.

```bash
perl auto_prepare_and_run_diff_gwas.pl --gwas-dir /path/to/original_gz_only \
  --group-label GCST90018574=EAS --group-label GCST90018794=EUR+EAS \
  --generate-spec-only
```

For comparisons involving a combined cohort such as `EUR_plus_EAS.assoc.txt`,
auto-detection retains the label `EUR+EAS` instead of shortening it to `EUR`.
If `EAS` is also analyzed separately, the samples may overlap. Set a justified
`rho` in the spec for differential testing; do not interpret an independent
fixed-effect meta-analysis of overlapping groups as a valid new cohort.

New local GTF plots use a 250 kb half-window and omit the `META` scatter track
by default. An existing spec's explicit window or exclusion still takes
precedence. Use `--local-gtf-window-bp N` to expand the locus, or set
`"exclude_local_gtf_tracks": ""` in the spec to include `META` again.
The gnuplot entry point accepts the same meta-analysis, strand filter,
frequency filter, and `--local-ld-*` option names as the SAS entry point.

The differential step excludes strand-ambiguous A/T and C/G SNPs by default.
For a verified, allele-aligned comparison, pass
`--no-exclude-strand-ambiguous` when generating the spec (or set
`"exclude_strand_ambiguous": 0`). The optional allele-frequency difference
filter is off by default because ancestry-specific frequency differences can
be real biology. Use `--max-eaf-abs-diff 0.2` only when that QC rule is
appropriate; it does nothing when neither source contains usable frequency
fields. If PLINK2 reports no LD proxies for a target,
the single-target SAS GTF runner logs a warning and draws the Z-score view.

This is the combined-table format used by the old local AOA workflow: a
tab-separated file (plain or gzip compressed) with `CHR`, `BP`, `SNP`, and at
least two cohort `BETA_<cohort>`, `SE_<cohort>`, `P_<cohort>` blocks. Optional
`PR_meta`, `BETAR_meta`, and `WEIGHTED_Z_meta` columns are imported as
`META_P`, `META_BETA`, and `META_Z`. Supplied meta-analysis values are retained;
the pipeline computes the existing cohort differential comparison separately.
When both `PR_meta` and `PWZ_meta` exist, the old workflow's `PR_meta` selection
is preserved. A custom `merged_gwas_table` spec can explicitly select a
different meta-analysis P column through `merged_extra_tracks`.

This option does not accept a standalone PLINK meta-analysis-only table with
no cohort BETA/SE/P blocks. It preserves the old combined AOA input contract.

Regression check: `perl install/test_merged_meta_import.pl`.

- `auto_prepare_and_run_diff_gwas.pl`
  High-level automation entry point for config generation, preprocessing, and
  plot submission. It now also accepts `--gwas-dir` for auto-detecting either
  raw multi-file GWAS inputs or a single merged-wide GWAS table and can emit
  an inferred spec through `--preview-spec` / `--generate-spec-only`.
- `auto_prepare_and_run_diff_gwas_with_gnuplot.pl`
  Parallel non-SAS visualization pipeline for genome-wide Manhattan, combined
  local Manhattan, local GTF-style plots, and forest plots rendered through
  gnuplot / PDL, with the same displayed-GWAS and inquiry-SNP flexibility as
  the SAS ODA path.
- `server.pl`
  Local Perl MCP server that exposes reusable tools, including the automated
  differential-GWAS runner.
- `DiffGWASDeps/`
  Helper Perl, Bash, and SAS scripts used by the automation layer.

The non-SAS renderer uses `DiffGWASDeps/gnuplot/` and the top-level wrapper
`auto_prepare_and_run_diff_gwas_with_gnuplot.pl`. Its helper scripts use the
`pdl_gnuplot_` prefix, the MCP tool is `run_gnuplot_wrapper`, and configuration
keys and plot filenames use `GNUPLOT`. Local GTF data are cached in
`.gnuplot_gtf_cache`.

## Merged-Wide GWAS Support

The automation entrypoint now recognizes a merged-wide GWAS table as its own
source mode:

- `source_mode=merged_gwas_table`
- one shared locus table with columns such as `CHR`, `BP`, `SNP`, `A1`, `A2`
- one association block per cohort or GWAS, such as:
  - `BETA_DS_ALL`, `SE_DS_ALL`, `P_DS_ALL`
  - `BETA_MP2PRT`, `SE_MP2PRT`, `P_MP2PRT`
- optional extra association tracks such as meta-analysis `P` / `Z` columns

The merged-table path normalizes that input into the same plotting-wide schema
used elsewhere in the repository, then drives:

- genome-wide Manhattan plots
- local Manhattan panels
- local GTF plots
- top-hit forest plots

The auto-detector also skips generated artifacts such as prior
`*.merged_plotwide.tsv.gz`, `gnuplot`, `png`, and `html` outputs so a rerun
against a directory like `AOA_GWAS_Data/` keeps pointing back to the original
merged input table instead of recycling derived files.

## Top-Hit MAF Safeguard

Top common or differential SNP selection supports an optional minor-allele-frequency
safeguard before the local Manhattan and local GTF plotting stages:

- default rule: do not filter top-hit candidates by MAF when no cutoff was
  requested; studies without frequency data otherwise lose every candidate
- first choice: use the matching GWAS frequency columns already carried through
  the standardized and wide differential tables, such as
  `*_GROUP1_FRQ_A`, `*_GROUP1_FRQ_U`, `*_GROUP2_FRQ_A`, and
  `*_GROUP2_FRQ_U`
- fallback: if those GWAS frequencies are absent, use an optional local
  gnomAD lookup table provided through:
  - spec key `gnomad_freq_file`
  - spec key `gnomad_population_map`
- if both GWAS frequencies and a configured gnomAD lookup are unavailable,
  the selector marks `maf_source=UNKNOWN` and retains the candidate at the
  default zero cutoff
- optional 1KG fallback: set `top_hit_1kg_maf_filter` to `1` in the spec,
  or pass `--top-hit-1kg-maf-filter` to either pipeline. For candidates with
  `maf_source=UNKNOWN`, PLINK2 estimates MAF separately in AFR, AMR, EAS,
  EUR, and SAS from the build-matched 1000 Genomes Phase 3 panel. The rsID
  must occur at the GWAS position in that build. A candidate
  is excluded only when **all five** MAFs are below `top_hit_1kg_maf_threshold`
  (default `0.01`). A missing SNP or incomplete population data remains
  UNKNOWN and is retained at the default zero MAF cutoff. The maximum of the
  five MAFs is recorded as `selected_maf`, with each population's value in
  `maf_filter_reason`. This reference check is off by default, especially for
  cross-ancestry analyses where population-enriched signals may be real
- optional safeguard: set `top_hit_maf_threshold` to `0.01` (or another
  justified cutoff) in the spec; with a positive cutoff, unknown-MAF
  candidates are filtered

The SAS ODA local-top-hit wrappers now generate the requested top-hit CSV
locally with `DiffGWASDeps/generate_requested_top_hits_csv.pl` before the SAS
submit, so the MAF-aware locus list is reused consistently by both the SAS ODA
and gnuplot paths instead of being recomputed differently inside SAS.

Those requested top-hit CSVs now preserve the MAF provenance used for each
retained locus:

- `selected_maf`
- `maf_source`
- `gwas_group1_maf`
- `gwas_group2_maf`
- `gwas_pair_maf_min`
- `gnomad_maf`
- `gnomad_pops`
- `maf_filter_decision`
- `maf_filter_reason`

Important refresh note:

- older wide plotting subsets created before this change may not contain the
  `*_FRQ_A` / `*_FRQ_U` columns yet
- older auto-generated runner configs may also predate the new pair metadata
  used by the common-association MAF filter
- if so, rerun at least:

```bash
perl ./auto_prepare_and_run_diff_gwas.pl \
  --spec configs/spec_pgc_scz_sex_common_automation.json \
  --step extract_wide_subset \
  --force
```

Current schizophrenia validation note:

- on 2026-06-12, the real PGC sex-differential schizophrenia validation
  retained lead SNP `rs185665940` with GWAS-derived `selected_maf = 0.013`
  (`gwas_group1_maf = 0.0135`, `gwas_group2_maf = 0.013`)
- the default differential top-hit selector now uses a two-step ladder of
  `1e-6` then `1e-5`; if no MAF-passing loci survive `1e-6`, the selector
  automatically retries at `1e-5` unless the caller already provided an
  explicit multi-threshold ladder
- on the same validation run, the real common-association selection retained
  `15` loci and every retained locus had `selected_maf > 0.01`
- because the current PGC runner config leaves `TOP_HIT_GNOMAD_FREQ_FILE`
  empty, candidates without usable GWAS frequency fields are conservatively
  filtered instead of being kept without an MAF check
- the rare-variant rejection branch and the gnomAD-fallback branch are covered
  by the regression harness:

```bash
perl DiffGWASDeps/test_top_hit_maf_filter.pl --no-real --keep-workdir
```

For a full real-data rerun, use the same helper without `--no-real`, or run the
two real checks separately when you want clearer timing and logs:

```bash
perl DiffGWASDeps/generate_requested_top_hits_csv.pl \
  --input /mnt/e/LongCOVID_HGI_GWAS/PGC_Large_GWASs/PGC_SCZ_Sex_Stratified_GWASs/PGC_SCZ_female_vs_male_diff_effects.stdized.wide_beta_se_p_p_lt_0p05.final.tsv.gz \
  --output tmp_maf_validation_20260612/real_pgc_differential_top_hits.csv \
  --runner-config configs/auto_PGC_SCZ_female_vs_male_diff_effects_runner.json \
  --maf-threshold 0.01

perl DiffGWASDeps/generate_requested_top_hits_csv.pl \
  --input /mnt/e/LongCOVID_HGI_GWAS/PGC_Large_GWASs/PGC_SCZ_Sex_Stratified_GWASs/PGC_SCZ_female_vs_male_diff_effects.stdized.wide_beta_se_p_p_lt_0p05.final.tsv.gz \
  --output tmp_maf_validation_20260612/real_pgc_common_top_hits.csv \
  --runner-config configs/auto_PGC_SCZ_female_vs_male_diff_effects_runner.json \
  --top-hit-mode common_association \
  --top-hit-signal-thrshds "5e-8 1e-6 1e-5" \
  --maf-threshold 0.01
```

## LD-Clumped Lead Selection

Automatic common- and differential-hit selection now defaults to greedy,
direct PLINK2 LD clumping against phased 1000 Genomes genotypes. HaploReg4 is
retained only as a fallback when the local genotype reference is unavailable.
Candidates are ranked by the applicable raw P value. After each lead is
selected, candidates at or above the configured r-squared threshold are
removed and written to an edge-level audit table.

Default configuration:

```json
{
  "top_hit_selection_method": "ld",
  "top_hit_ld_source": "PLINK2_1KG",
  "top_hit_ld_pfile": "cache/plink2_1kg_phase3/all_phase3",
  "top_hit_ld_plink2": "cache/plink2_bin/plink2.exe",
  "top_hit_ld_window_kb": 1000,
  "top_hit_ld_r2_threshold": "0.1",
  "top_hit_ld_populations": "EUR EAS",
  "top_hit_ld_population_rule": "ANY",
  "top_hit_ld_query_failure_action": "KEEP"
}
```

Equivalent command-line overrides are:

```bash
perl auto_prepare_and_run_diff_gwas.pl \
  --spec configs/spec_pgc_scz_sex_common_automation.json \
  --top-hit-selection-method ld \
  --top-hit-ld-source PLINK2_1KG \
  --top-hit-ld-pfile cache/plink2_1kg_phase3/all_phase3 \
  --top-hit-ld-r2-threshold 0.1 \
  --top-hit-ld-populations "EUR EAS" \
  --top-hit-ld-population-rule ANY
```

Audit outputs distinguish `SELECTED_LEAD` and `PRUNED_LD`, and label selected
variants as `ESTIMABLE`, `PARTIAL_ESTIMABLE`, or `NOT_ESTIMABLE`. An absent or
monomorphic reference variant is retained and reported as not estimable; it is
never converted to r²=0 or treated as independent. These are LD-clumped lead
variants, not proof of conditional independence or genotype-by-stratum
interaction.

The direct top-hit command extracts candidate variants once and computes only
the lead-to-candidate pairs needed by greedy clumping:

```bash
perl DiffGWASDeps/select_ld_pruned_top_hits.pl \
  --candidates common_assoc_verify.candidates.tsv \
  --pfile cache/plink2_1kg_phase3/all_phase3 \
  --plink2 cache/plink2_bin/plink2.exe \
  --signal-column common_assoc_p --signal-threshold 5e-8 \
  --populations "EUR EAS" --r2-threshold 0.1 \
  --output-leads common.plink2_1kg.leads.tsv \
  --output-audit common.plink2_1kg.audit.tsv
```

When the complete PLINK reference triplet or PLINK2 executable is unavailable,
a configured HaploReg cache can be supplied as the backup:

```bash
bash DiffGWASDeps/build_haploreg_ld_candidate_cache.sh \
  --candidates benchmark/pgc_common_ld_candidates.csv \
  --populations "EUR ASN" \
  --min-r2 0.2 \
  --output benchmark/pgc_common_haploreg_candidate_ld.tsv
```

The official archives contain edges from r-squared 0.2 upward. A configured
cache therefore requires an LD threshold of at least 0.2; lower cutoffs remain
available through live HaploReg queries. Cache misses use the web path by
default and may instead be configured to fail explicitly.

Focused comparator, QC, power, LD, and MCP-interface commands are
collected in:

```bash
bash benchmark/run_differential_gwas_revision_benchmarks.sh --help
bash benchmark/run_differential_gwas_revision_benchmarks.sh validate-results
```

## Forest Plot Support

Top-hit forest plots are now supported in both rendering backends:

- SAS ODA forest plots are driven by the existing
  `DiffGWASDeps/beta2OR_forest_plot.sas` macro.
- gnuplot forest plots are rendered through
  `DiffGWASDeps/gnuplot/pdl_gnuplot_forest.pl` and are intentionally styled to
  stay close to the SAS ODA forest output.

Current behavior:

- `--plots forest` in the gnuplot wrapper, or `--step plot_forest` in the SAS
  ODA wrapper, renders a forest plot artifact family instead of Manhattan /
  local-GTF families.
- For a single SNP, the forest plot uses cohort names on the y-axis and
  `OR and 95% CI` on the x-axis.
- For multiple SNPs, the forest output uses one panel per displayed GWAS /
  cohort track, puts SNP IDs on the left y-axis, puts adjacent gene labels on
  the right y-axis, separates differential and common hits with a horizontal
  dashed divider, and adds a significance star for genome-wide significant
  points (`P < 5e-8`).
- The same top-hit CSV generation and MAF-aware requested-hit selection are
  reused by both the SAS ODA and gnuplot forest paths.

Example gnuplot single-SNP forest rerun:

```bash
perl ./auto_prepare_and_run_diff_gwas_with_gnuplot.pl \
  --spec configs/spec_pgc_scz_sex_common_automation.json \
  --plots forest \
  --target-snps rs185665940
```

Example gnuplot multi-SNP forest rerun:

```bash
perl ./auto_prepare_and_run_diff_gwas_with_gnuplot.pl \
  --spec configs/spec_pgc_scz_sex_common_automation.json \
  --plots forest \
  --target-snps rs185665940,rs4950119
```

Example SAS ODA forest rerun:

```bash
perl ./auto_prepare_and_run_diff_gwas.pl \
  --spec ./configs/spec_pgc_scz_sex_common_automation.json \
  --step plot_forest \
  --target-snps rs185665940 \
  --forest-title "PGC schizophrenia sex-differential forest plot"
```

### Plot titles and local genomic windows

Both the SAS ODA and gnuplot entry scripts accept the same plot-specific CLI
overrides: `--manhattan-title`, `--local-manhattan-title`,
`--local-gtf-title`, and `--forest-title`. The local Manhattan half-window can
be supplied with `--local-manhattan-window-bp` (or its shorter alias
`--local-window-bp`); `--local-gtf-window-bp` independently controls the
Manhattan+GTF half-window. For example:

```bash
# SAS ODA: regenerate only the local Manhattan plot, +/- 2.5 Mb around each hit.
perl ./auto_prepare_and_run_diff_gwas.pl \
  --spec configs/spec_pgc_scz_sex_common_automation.json \
  --step plot_local_manhattan \
  --local-manhattan-window-bp 2500000 \
  --local-manhattan-title "Sex-differential loci: local Manhattan plots"

# gnuplot: the same plot-only request and options, without SAS ODA.
perl ./auto_prepare_and_run_diff_gwas_with_gnuplot.pl \
  --spec configs/spec_pgc_scz_sex_common_automation.json \
  --step plot_local_manhattan \
  --local-manhattan-window-bp 2500000 \
  --local-manhattan-title "Sex-differential loci: local Manhattan plots"
```

Use `--step` for a plot-only rerun. Use `--plots` for a normal preprocessing
plus plotting run, especially the first run; do not combine `--step` and
`--plots`. A cached plot is reused only when its relevant title, window,
targets, track selection, and input identity still match. SAS ODA forest HTML
is self-contained: downloaded panel images are embedded in the HTML, so moving
or opening the HTML without its original sidecar PNG no longer produces a
blank page.

### Forest gene labels

Explicit `--target-snps` requests also annotate missing genes from the cached
GTF for the resolved reference build (for example, hg19 uses
`cache/gtf/gencode.v49lift37.annotation.gtf.gz`). Manual
`--target-snp-genes rs185665940:GENE` labels take priority. Otherwise the lookup
prefers overlapping protein-coding genes, then other overlapping genes, then
the nearest protein-coding gene, then the nearest other gene on that chromosome.
These are positional annotations, not evidence of a causal gene. Missing
annotation remains `NA`; chromosome 23 is matched to GTF chromosome X.

When a single-SNP forest title or HTML caption contains its annotated gene
symbol, the pipeline renders only the gene symbol in italics (for example,
`rs185665940 (`*`CYP26B1`*`)`). This applies to both SAS ODA and gnuplot
forest figures. Plain-text metadata, manifests, and image alternative text
retain the unformatted gene symbol for portability and accessibility.

The SAS right-side labels share the SNP row coordinates, so repeated genes or
`NA` values appear on each corresponding row instead of collapsing into one
category. Both SAS and gnuplot forest steps regenerate their top-hit CSV by
default, including CSVs created before explicit-SNP annotation was enabled.
The gnuplot path also refreshes panels when that CSV changes. Rerun an old
plot with `--force` to refresh annotations; set `REUSE_FOREST_TOP_HITS_CSV=1`
only when intentionally retaining an existing CSV. The GTF must already be
cached, for example by the local-GTF plotting step.

## Supplementary Table Regeneration

The manuscript-table helper now treats the supplementary common-hit and
differential-hit tables as full-strata exports by default.

Canonical outputs:

- `manuscript_assets/tables/Table_S1_all_common_association_loci.csv`
- `manuscript_assets/tables/Table_S2_differential_loci.csv`

Those standard filenames now include:

- association `P`, `BETA`, and `SE` for all pooled and ancestry-specific GWAS
  strata currently carried by the standardized wide table
- pairwise differential `P`, `BETA`, and `SE` for `ALL`, `EUR`, and `ASN`
- standardized differential `P` columns such as
  `ALL_STD_DIFF_P`, `EUR_STD_DIFF_P`, and `ASN_STD_DIFF_P`
- retained MAF QC fields such as `selected_maf` and `maf_source`

For compatibility with downstream manuscript editing, the same regeneration
step also writes mirrored convenience copies:

- `manuscript_assets/tables/Table_S1_all_common_association_loci_full_strata.csv`
- `manuscript_assets/tables/Table_S2_differential_loci_full_strata.csv`

The main-text tables remain intentionally narrower:

- `manuscript_assets/tables/Table_2_representative_common_loci.csv`
- `manuscript_assets/tables/Table_1_top_differential_locus.csv`

Recommended rerun:

```bash
perl DiffGWASDeps/regenerate_manuscript_hit_tables.pl \
  --config configs/spec_pgc_scz_sex_common_automation.json \
  --wide /mnt/e/LongCOVID_HGI_GWAS/PGC_Large_GWASs/PGC_SCZ_Sex_Stratified_GWASs/PGC_SCZ_female_vs_male_diff_effects.stdized.wide_beta_se_p_p_lt_0p05.final.tsv.gz \
  --common-loci tmp_common_verify_postfix_1e6.tsv \
  --gtf cache/gtf/gencode.v49lift37.annotation.gtf.gz \
  --output-dir manuscript_assets/tables
```

Legacy-output recovery helpers:

- `DiffGWASDeps/augment_common_hits_table_s1.pl`
  Backfills an older compact `Table_S1_all_common_association_loci.csv` into a
  richer full-strata CSV when the original regeneration step was not rerun.
- `DiffGWASDeps/export_augmented_table_s1_excel.ps1`
  Writes a Windows `.xlsx` workbook from a regenerated or backfilled full
  strata `Table_S1` CSV when a manually editable Excel version is needed.

## One-Command Installation

The repository now ships platform-specific bootstrap scripts plus shared Perl
and Python dependency manifests:

- `install/install_windows_portable_cygwin.ps1`
- `install/install_windows_portable_cygwin.cmd`
- `install/install_cygwin.sh`
- `install/install_ubuntu.sh`
- `install/test_ubuntu_docker_gnuplot.sh`
- `install/install_macos.sh`
- `Dockerfile`
- `install/singularity/MultiGWAS-Explorer_pipeline.def`
- `install/singularity/build_apptainer_image.sh`
- `cpanfile`
- `install/requirements-pipeline.txt`

These installers set up a repo-local runtime instead of depending on a user's
personal `PERL5LIB` or a globally preconfigured Python:

- Perl modules are installed under platform-specific repo-local trees such as
  `local/perl5-cygwin/`, `local/perl5-linux/`, or `local/perl5-darwin/`
- Python packages such as `saspy` and `Pillow` are installed under
  `.venv-pipeline/`
- `bgzip` and `tabix` are never shipped as platform-specific binaries; each
  platform uses its system package or native copies built under `local/bin/`
  by `install/build_local_htslib.sh`

Recommended entry points:

Windows portable Cygwin bootstrap from PowerShell:

```powershell
powershell -NoProfile -ExecutionPolicy Bypass `
  -File .\install\install_windows_portable_cygwin.ps1
```

This Windows bootstrap is built around
`MachinaCore/CygwinPortable`. By default it creates an isolated portable root
under `%USERPROFILE%\CygwinPortablePipeline`, refreshes the required Cygwin
packages there, and then runs the same repo-local phase-2 installer that the
normal Cygwin path uses. You can still choose a different location explicitly:

```powershell
powershell -NoProfile -ExecutionPolicy Bypass `
  -File .\install\install_windows_portable_cygwin.ps1 `
  -PortableRoot "$env:USERPROFILE\CygwinPortablePipeline"
```

The repository intentionally does not include Windows `bgzip.exe` or
`tabix.exe` binaries because they cannot run in Ubuntu containers. The Windows
package list includes the Cygwin headers needed to build native local htslib:
`libbz2-devel`, `libcurl-devel`, `liblzma-devel`, `libssl-devel`, and
`zlib-devel`. If `tools/htslib-1.20.tar.bz2` is not already present, the
installer downloads the expected upstream htslib release before building
`local/bin/bgzip.exe` and `local/bin/tabix.exe`.

The generated Cygwin executables are local installation artifacts and are
excluded from Git. Cygwin and Linux htslib tools receive POSIX paths and use
threaded bgzip compression. Do not copy `local/` between operating systems;
rerun the platform installer so compiled tools and Perl modules match the host.

If the machine sits behind TLS interception and Cygwin `curl` reports a
self-signed certificate chain while bootstrapping `cpanm` or htslib, rerun with
the explicit insecure-download opt-in:

```powershell
powershell -NoProfile -ExecutionPolicy Bypass `
  -File .\install\install_windows_portable_cygwin.ps1 `
  -AllowInsecureDownloads
```

That switch sets `PIPELINE_CURL_INSECURE=1` only for the repo-local phase-2
downloads. Use it only when you understand the local network trust boundary.

After installation, the portable Cygwin terminal is under:

```text
C:\Users\<username>\CygwinPortablePipeline
```

The easiest launcher is:

```text
C:\Users\<username>\CygwinPortablePipeline\CygwinPortable.exe
```

If that launcher does not open a shell, start the terminal directly from
PowerShell:

```powershell
& "$env:USERPROFILE\CygwinPortablePipeline\App\Runtime\Cygwin\bin\mintty.exe" -
```

Or open Cygwin bash in the current PowerShell window:

```powershell
& "$env:USERPROFILE\CygwinPortablePipeline\App\Runtime\Cygwin\bin\bash.exe" -l
```

Inside the Cygwin terminal, Windows drives are available under `/mnt/<drive>`.
Both pipeline entry points resolve configured Windows drive aliases against the
active Cygwin mount. Each correction is written to the log with the JSON field,
the original path, and the resolved path. The correction applies to the run in
memory. The source spec stays on disk as written.

To inspect configured inputs, output locations, and optional references before submitting a job:

```bash
perl auto_prepare_and_run_diff_gwas.pl \
  --spec configs/spec_pgc_scz_sex_common_automation.json --check-paths
```

The gnuplot wrapper accepts the same flag. For either MCP pipeline tool, pass
`check_paths: true` with `spec_file` and inspect the job log. The check reports
missing source files, planned output directories, and unavailable optional
references without generating a runner config or launching a GWAS stage.
A regular plot run can use prepared data even if the original raw files are offline.
For example, a repository on `C:\Users\...` is reached through `/mnt/c/...`.
Change into the pipeline directory before running commands:

```bash
cd /mnt/c/Users/<username>/Desktop/MultiGWAS-Explorer-main/MultiGWAS-Explorer-main/MultiGWAS-Explorer
bash install/check_pipeline_install.sh
```

Then run the pipeline from that same Cygwin terminal, for example:

```bash
perl ./auto_prepare_and_run_diff_gwas_with_gnuplot.pl \
  --spec configs/spec_pgc_scz_sex_common_automation.json \
  --plots local_manhattan,local_gtf \
  --target-snps rs185665940
```

If you are already inside that portable shell, or inside another supported
Cygwin shell, run the phase-2 installer directly:

```bash
bash install/install_cygwin.sh
```

The PowerShell entry point is preferred for a first install because it refreshes
the portable Cygwin runtime before starting a Cygwin shell. The in-shell script
adds missing packages but intentionally does not globally upgrade a running
Cygwin runtime, which avoids locked-DLL failures. The Windows package set now
uses prebuilt `perl-DBI`, `perl-DBD-SQLite`, and `perl-Text-CSV` packages for
the SQLite-backed HaploReg cache tools.

The Windows/Cygwin install path keeps its repo-local Perl modules separate from
Linux and macOS builds. It also records the complete Perl binary ABI in
`local/perl5-cygwin/.perl-abi`, including the Perl version, API version,
architecture, thread/multiplicity settings, compiler, and linked Perl library.
Checking only the architecture is insufficient: Perl 5.40 and 5.44 can both
report `x86_64-cygwin-threads-multi` while their compiled CPAN modules require
different `cygperl` DLLs.

If portable Cygwin upgrades or replaces Perl, rerun the installer before
starting the pipeline. An unstamped or ABI-mismatched local dependency tree is
moved intact to `local/perl5-cygwin.incompatible-<timestamp>/`; the installer
then rebuilds the complete `cpanfile` dependency set with the active Perl. This
global reset covers all compiled dependencies, including transitive modules,
rather than trying to predict each incompatible XS module from the first error.
It explains why a clean GitHub Actions Windows runner can pass while a local
installation upgraded in place fails successively in Zlib, File::Map, PDL, or
another module. Confirm the rebuilt environment with:

```bash
bash install/check_pipeline_install.sh
bash install/run_plotting_example.sh
```

To perform the ABI check, rebuild when required, and run both checks in one
pass, use `bash install/repair_and_test_cygwin.sh`. Complete output is retained
in `cygwin-repair-test.log` for troubleshooting. Installer and validation
environment activation refuses a mismatched tree and prints this repair
command. Run one of those entry points after changing Cygwin Perl and before
launching a pipeline Perl script, so stale DLLs cannot be loaded first.

Pipeline entry points also defend against nested or copied checkouts. They
walk up the directory tree looking for `local/perl5-cygwin` or `local/perl5`,
then load a candidate only after a subprocess successfully imports the full
compression, GD, and PDL stack needed by that entry point. Rejected paths are
removed from inherited `PERL5LIB`. This prevents a stale inner checkout from
loading (for example) a `Compress::Raw::Zlib` DLL built for another Cygwin
Perl. Set `PIPELINE_PERL_LOCAL_DIR` only when selecting a specific compatible
installation; the same probe still applies.

Portable Cygwin can also inherit unrelated Windows `bgzip.exe` and
`tabix.exe` programs from the global Windows PATH. The installer, installation
check, and Perl extractors require tools linked to the active `cygwin1.dll` and
prefer `local/bin`, `/usr/bin`, and `/usr/local/bin`. The compression command
uses `bgzip -c` so it works with htslib versions that do not support the `-@`
thread option. Run `bash install/repair_and_test_cygwin.sh` to build native
copies under `local/bin`; `bash install/check_pipeline_install.sh` prints the
exact executables it accepted. Do not manually delete command options or rely
on a Windows executable found later in PATH.

SASPy ODA also needs a Java runtime. Install a Windows JDK and set `JAVA_HOME`
or `SASPY_JAVA_WIN` before installing. The smoke test runs Java and reports a
missing or unusable executable, but does not open an actual ODA session.

The Cygwin repair harness also regenerates `saspy/sascfg_personal.py` for the
current checkout. Moving or copying a local Python environment can leave an
empty Java setting or absolute JAR paths pointing at the previous checkout;
Perl imports can pass while SASPy login hangs. The installation check now
verifies the Java setting and every configured JAR path. After repair, test
your saved ODA credentials without putting passwords on the command line:

```bash
source install/common.sh
activate_perl_env
activate_python_env
perl run_sas_codes_or_script_in_ODA.pl --check-sas-oda-login-only
```

For a prepared public sex-GWAS test directory, validate all four remote SAS
plot families and downloaded PNGs with:

```bash
perl install/run_public_sex_gwas.pl --output-dir public-gwas-test \
  --phase plots --backend sas
```

This test disables gnuplot fallback. The SAS local-GTF runner passes the
resolved reference build to the annotation extractor, including `hg19` for
the public schizophrenia data and the GENCODE GRCh37/lift37 annotation.

The public schizophrenia GTF example requires the official phased 1000
Genomes Phase 3 GRCh37 reference for reproducible EUR LD. Put the native
PLINK2 binary at `cache/plink2_bin/plink2` on macOS/Linux or
`cache/plink2_bin/plink2.exe` on Windows, then download and prepare the full
reference (roughly 10 GB including the decompressed PGEN):

```bash
bash DiffGWASDeps/prepare_plink2_1kg_phase3_reference.sh \
  --whole \
  --output-dir cache/plink2_1kg_phase3 \
  --plink2 cache/plink2_bin/plink2
```

The files come from the official [PLINK2 resources page](https://www.cog-genomics.org/plink/2.0/resources)
and remain outside Git. The public example auto-detects these standard cache
paths and either platform-specific executable name during `--phase prepare`;
custom paths can be supplied explicitly with `--plink2-1kg-pfile` and
`--plink2`.

### Ubuntu / Linux Pipeline Install

Recommended host systems:

- Ubuntu LTS or current supported Ubuntu releases, such as 22.04 LTS, 24.04
  LTS, or newer supported releases
- Debian-like Linux distributions with equivalent packages available through
  the system package manager
- Docker or Singularity / Apptainer when the host Linux distribution is old,
  locked down, or has mixed package repositories

Run these commands from the repository root on Ubuntu:

```bash
sudo bash install/install_ubuntu.sh
bash install/check_pipeline_install.sh
```

The installer creates repo-local runtimes under `.venv-pipeline/` and
`local/perl5-linux/`, so the pipeline does not depend on your global Python,
Conda, or Perl module paths after installation.

The Perl dependency contract includes `DBI`, `DBD::SQLite`, and `Text::CSV`.
The SQLite-backed helper scripts also discover `local/perl5-linux/` directly
when launched from a fresh shell.

What the Ubuntu installer installs with `apt-get`:

- build/runtime tools: `bash`, `build-essential`, `curl`, `git`, `make`,
  `pkg-config`, `unzip`, `wget`, and `zip`
- plotting/conversion tools: `gnuplot-nox` and `imagemagick`
- Perl/Python/Java runtime pieces: `perl`, `python3`, `python3-dev`,
  `python3-pip`, `python3-venv`, and `default-jre-headless`
- native library headers for CPAN/Python/htslib builds: `libbz2-dev`,
  `libcurl4-openssl-dev`, `libgd-dev`, `liblzma-dev`, and `zlib1g-dev`
- genomic indexing tools: `tabix` (provides `bgzip`/`tabix` on Ubuntu)

For non-Ubuntu Linux systems, install the equivalent packages with the native
package manager first, then run the repo-local phase with:

```bash
PIPELINE_SKIP_APT=1 bash install/install_ubuntu.sh
bash install/check_pipeline_install.sh
```

Equivalent package names vary by distribution, but the required capabilities
are: Bash, Perl, a C/C++ build toolchain, Python 3 with `venv`/`pip`/headers,
Java, gnuplot, ImageMagick, curl/wget, htslib tools or htslib build headers,
and development headers for zlib, bzip2, lzma, curl, and GD/libgd.

The successful smoke test should report the active Perl architecture, `gnuplot`
path/version, Python imports, SASPy ODA config names, `GD`/`PDL` versions, and
syntax checks for the main Perl and shell entry points.

If you are not root, the installer uses `sudo`. In noninteractive shells or
agent-driven terminals, authenticate first from a real terminal:

```bash
sudo bash install/install_ubuntu.sh
```

The Ubuntu installer intentionally uses `/usr/bin/python3` by default so an
active Conda environment does not accidentally select an older Python. This
avoids failures such as:

```text
ERROR: Could not find a version that satisfies the requirement Pillow>=10
```

Override the Python only when needed:

```bash
PIPELINE_UBUNTU_PYTHON_BIN=/path/to/python3 bash install/install_ubuntu.sh
```

If the apt package phase already completed and you only need to resume the
repo-local Python/Perl dependency setup, skip apt:

```bash
PIPELINE_SKIP_APT=1 bash install/install_ubuntu.sh
```

For install debugging, enable shell tracing and send the trace to a separate
log:

```bash
PIPELINE_INSTALL_DEBUG=1 \
PIPELINE_INSTALL_DEBUG_LOG=install_ubuntu.debug.log \
bash install/install_ubuntu.sh
```

The normal installer output still goes to the terminal; the trace log records
each shell command with source file and line number.

Common Ubuntu fixes:

- `sudo: a terminal is required`: run `sudo -v` in an interactive terminal, or
  rerun with `PIPELINE_SKIP_APT=1` if apt already finished.
- `apt-get update` fails with `404`, `does not have a Release file`, or
  dependency versions that do not match: first check that the operating system
  release is still supported and that `apt-get update` succeeds outside this
  pipeline. For most future users, the best fix is to use a supported Ubuntu
  LTS/current release or the Docker/Singularity install path below.
- Legacy Ubuntu 22.10 / `kinetic` only: Ubuntu 22.10 is end-of-life, so active
  `archive.ubuntu.com` and `kinetic-proposed` entries return `404`, old
  installer media can leave an active `cdrom:` source, and third-party 22.10
  repositories may also disappear. Disable those stale apt entries or move them
  to `old-releases.ubuntu.com`, make sure the matching `kinetic-updates` and
  `kinetic-security` pockets are enabled, then rerun
  `sudo bash install/install_ubuntu.sh`. For example, on a 22.10 machine with
  stale CD-ROM, archive, proposed, and MEGA entries:

  ```bash
  sudo cp /etc/apt/sources.list /etc/apt/sources.list.pipeline.bak
  sudo sed -i \
    -e 's|^deb cdrom:|# deb cdrom:|' \
    -e 's|^deb http://archive.ubuntu.com/ubuntu kinetic |# deb http://archive.ubuntu.com/ubuntu kinetic |' \
    -e 's|^deb-src http://archive.ubuntu.com/ubuntu kinetic |# deb-src http://archive.ubuntu.com/ubuntu kinetic |' \
    -e 's|^deb http://archive.ubuntu.com/ubuntu kinetic-proposed |# deb http://archive.ubuntu.com/ubuntu kinetic-proposed |' \
    /etc/apt/sources.list
  sudo sed -i 's|^deb |# deb |' /etc/apt/sources.list.d/megasync.list
  printf '%s\n' \
    'deb http://old-releases.ubuntu.com/ubuntu/ kinetic-updates main restricted universe multiverse' \
    'deb http://old-releases.ubuntu.com/ubuntu/ kinetic-security main restricted universe multiverse' |
    sudo tee /etc/apt/sources.list.d/kinetic-old-releases-updates.list
  sudo apt-get update
  sudo bash install/install_ubuntu.sh
  ```
- `Pillow>=10` cannot be resolved: remove the failed venv with
  `rm -rf .venv-pipeline` and rerun `bash install/install_ubuntu.sh`; the
  installer will use `/usr/bin/python3` unless you override it.
- `Required command not found: gnuplot`: rerun the full installer so
  `gnuplot-nox` is installed, or install the Ubuntu package manually.

If an Ubuntu smoke test cannot be launched through the bundled Vagrant harness,
the same installer can be validated through Docker Desktop with an isolated
`ubuntu:24.04` container. During the current validation cycle, that Docker
fallback confirmed:

- `bash install/install_ubuntu.sh`
- `bash install/check_pipeline_install.sh`
- the top-level gnuplot wrapper for `manhattan`, `local_manhattan`, and
  `local_gtf`

To validate with Vagrant on a host with hardware virtualization enabled:

```powershell
cd install\vagrant\ubuntu
vagrant up --provider=hyperv
vagrant ssh -c "cd /home/vagrant/MultiGWAS-Explorer && bash install/check_pipeline_install.sh"
```

Vagrant installs into `/home/vagrant/MultiGWAS-Explorer` on the VM filesystem.
It does not place Linux `.venv-pipeline` or native Perl modules in the Windows
shared checkout. See `INSTALLATION_EVALUATION_20260908.md` for the latest
portable-Cygwin, Ubuntu, Vagrant, and real PGC validation record.

During the same 2026-06-08 Docker validation, the SAS ODA login probe inside
the image did not complete successfully, so the containerized SAS ODA path
should still be treated as unresolved until the SASPy/IOM startup issue is
fixed:

- `perl ./DiffGWASDeps/run_sas_codes_or_script_in_ODA.pl --check-sas-oda-login-only`
- current observed failure: `SASIOConnectionTerminated: No SAS process attached.
  SAS process has terminated unexpectedly.`

Practical Ubuntu/Docker note:

- keep a repo-local Gencode cache at:
  - `cache/gtf/gencode.v49.annotation.gtf.gz`
  so local-GTF reruns are not blocked by transient EBI download errors
- under Docker, SAS ODA housekeeping calls such as remote upload verification
  and remote file deletion can be slower than on portable Cygwin, so a valid
  local-GTF figure may already exist even if a host-side Docker command later
  times out during cleanup
- for validation reruns, `KEEP_REMOTE_PLOT_DATA=1` is recommended, and any
  final `PGC_SCZ_SAS_local_top_hits_with_gtf_common.html` /
  `PGC_SCZ_SAS_local_top_hits_with_gtf_common.png` output should be checked
  before treating the whole run as failed

Why Ubuntu/Docker validation can feel slow:

- the first uncached image build installs Ubuntu packages, Java, gnuplot,
  ImageMagick, Python development headers, and repo-local Perl/Python
  dependencies inside the container; on the 2026-06-08 validation of this
  repository, `docker build -t multigwas-explorer-pipeline:latest .` took about
  4.2 minutes end to end
- once the image already exists, the post-build validation check is quick; the
  same 2026-06-08 run completed
  `bash install/check_pipeline_install.sh` inside the built image in about
  10 seconds
- the slowest scientific stage in Ubuntu Docker is usually the genome-wide
  gnuplot Manhattan render rather than the local plots; on the same date, a
  one-SNP containerized gnuplot validation of
  `manhattan,local_manhattan,local_gtf` took about 9 minutes 43 seconds total,
  and about 9 minutes 10 seconds of that time came from `plot_manhattan`
- the reason is data volume and bind-mounted I/O: the bundled schizophrenia
  wide subset contains 2,417,954 rows, the Docker Manhattan run scanned all of
  them, kept 2,396,261 rows across 9 plotted P columns, and wrote a
  ~110 MB intermediate `.plot.tsv` before gnuplot rendered the final PNG
- by contrast, the same Docker validation completed the one-locus
  `local_manhattan` and `local_gtf` stages in about 12 seconds and 11 seconds,
  respectively

macOS:

The macOS installer is intended to be run from the nested pipeline directory on either
Apple Silicon or Intel macOS. It creates a repo-local Python and Perl runtime,
uses Homebrew on Apple Silicon and MacPorts on Intel macOS 15 for compiled
tools, configures SASPy for SAS OnDemand for Academics, and runs the same
dependency smoke test used by the other native installers. Current Homebrew
releases no longer support Intel macOS, so the Intel path installs a pinned
MacPorts package only after verifying its published SHA-256 checksum.

Prerequisites:

- Xcode Command Line Tools:

```bash
xcode-select --install
```

- Homebrew on Apple Silicon. The installer prefers ARM Homebrew under
  `/opt/homebrew`; if only Intel Homebrew under `/usr/local` is available, the
  script warns and uses that detected install.
- On Intel macOS 15, the installer provisions MacPorts automatically. Set
  `PIPELINE_MACOS_PACKAGE_MANAGER=homebrew` only if you separately maintain a
  working Intel Homebrew installation.
- The installer provisions OpenJDK through the selected package manager. Set
  `SASPY_JAVA` or `JAVA_HOME` to use a different JDK. SASPy uses Java to start
  the SAS ODA IOM bridge.
- A SAS OnDemand for Academics account if you want to run the SAS-backed
  plotting path. The local gnuplot path does not need SAS ODA credentials.

Run the installer:

```bash
bash install/install_macos.sh
```

What this script does:

- installs or verifies the required Homebrew or MacPorts packages, including
  Bash, curl, GD, htslib, ImageMagick, OpenJDK, OpenSSL, pkg-config, Python,
  wget, and gnuplot
- reuses gnuplot if it supports `pngcairo`; otherwise builds a checksum-verified
  gnuplot 6.0.4 locally with Cairo/Pango and without Qt. This avoids long GUI
  dependency builds on Intel Macs. Set `PIPELINE_MACOS_GNUPLOT=brew` to request
  the full Homebrew gnuplot package instead.
- creates `.venv-pipeline/` and installs Python packages from
  `install/requirements-pipeline.txt`
- installs repo-local Perl modules into `local/perl5-darwin/`
- uses the standalone Python SAS ODA session server; Perl `Inline::Python` is
  not required
- copies SASPy Java assets from
  `install/saspy-java-supplement/java/` into the active repo-local SASPy
  install before writing `saspy/sascfg_personal.py`
- uses `bgzip` / `tabix` from the selected package manager when available
- runs `install/check_pipeline_install.sh`

The bundled SASPy Java supplement is important on macOS. Some current SASPy
installs can ship a Java asset set that starts but fails SAS ODA during the IOM
encryption handshake with messages like:

```text
An exception was thrown during the encryption key exchange.
SAS process has terminated unexpectedly.
```

The installer therefore refreshes the repo-local SASPy `java/` directory from
the known-working supplement before generating the SASPy ODA classpath. If you
need to override the supplement, set one of these before running the installer:

```bash
export PIPELINE_SASPY_REFERENCE_DIR=/path/to/site-packages/saspy
# or
export PIPELINE_SASPY_REFERENCE_SITEPKG=/path/to/site-packages
```

Post-install smoke test, if you want to rerun it separately:

```bash
bash install/check_pipeline_install.sh
```

Validate the SAS ODA connection:

```bash
perl ./run_sas_codes_or_script_in_ODA.pl --codes "proc setinit;run;"
```

On first SAS-backed use, the helper looks for an authinfo entry named `oda` in
`~/.authinfo` or `~/_authinfo`. If no entry exists, it can prompt for your SAS
ODA account and password and save:

```text
oda user YOUR_EMAIL password YOUR_PASSWORD
```

Keep that file private:

```bash
chmod 600 ~/.authinfo
```

For noninteractive setup, provide credentials once:

```bash
perl ./run_sas_codes_or_script_in_ODA.pl \
  --codes "proc setinit;run;" \
  --sas-oda-account YOUR_EMAIL \
  --sas-oda-password YOUR_PASSWORD
```

Successful validation prints `SAS Connection established` and writes a debug
summary under `SAS_Output_RandID*/output.html.info.txt`.

Common macOS troubleshooting:

- If SAS ODA fails before producing a SAS log, rerun
  `bash install/install_macos.sh` so the bundled SASPy Java supplement is copied
  again and `sascfg_personal.py` is regenerated.
- If SAS ODA fails before producing a SAS log, rerun
  `bash install/install_macos.sh` so the bundled SASPy Java supplement is copied
  again and `sascfg_personal.py` is regenerated.
- If `gnuplot`, `bgzip`, `tabix`, or ImageMagick are not found in a manually
  opened shell, add Homebrew to `PATH` or rerun through the installer, which
  evaluates Homebrew's shell environment.

## Container Images

The repository also now ships a saved containerized installation path for users
who prefer Docker or Singularity / Apptainer instead of a host-native install.

Docker:

```bash
docker build -t multigwas-explorer-pipeline:latest .
docker run --rm -it multigwas-explorer-pipeline:latest \
  bash -lc "cd /opt/MultiGWAS-Explorer && bash install/check_pipeline_install.sh"
```

For real plotting runs, mount your GWAS data directories plus the SAS ODA
authinfo file into the container, for example:

```bash
docker run --rm -it \
  -e PIPELINE_WORKDIR=/opt/MultiGWAS-Explorer \
  -v /path/to/_authinfo:/root/_authinfo:ro \
  -v /path/to/gwas_drive_e:/mnt/e \
  -v /path/to/gwas_drive_g:/mnt/g \
  multigwas-explorer-pipeline:latest bash
```

Keep `PIPELINE_WORKDIR=/opt/MultiGWAS-Explorer` when running from the image. This
forces the wrappers to use the Linux-installed repository inside the container
even if you also mount a Windows `G:` drive for data. Avoid mounting a host
repository checkout over `/opt/MultiGWAS-Explorer`, because that would hide the
image's Linux `.venv-pipeline/` and repo-local Perl modules.

Singularity / Apptainer:

```bash
bash install/singularity/build_apptainer_image.sh
apptainer exec MultiGWAS-Explorer_pipeline.sif \
  bash -lc "cd /opt/MultiGWAS-Explorer && bash install/check_pipeline_install.sh"
```

The Apptainer definition is stored in:

- `install/singularity/MultiGWAS-Explorer_pipeline.def`

and should be built from the repository root because it copies the current repo
tree into `/opt/MultiGWAS-Explorer` inside the image.

Validation status:

- the Docker image build and post-build runtime smoke test were both completed
  successfully on the current workstation
- the Singularity / Apptainer definition is saved for users who need that HPC
  path, but it was not executed on the current workstation in this validation
  cycle

Portable Cygwin validation note:

- the top-level `auto_prepare_and_run_diff_gwas_with_gnuplot.pl` wrapper was
  validated from an isolated portable Cygwin install under the user profile
  portable root
- `bash install/check_pipeline_install.sh` now also reports the active Perl
  archname and GD version, which helped confirm that the portable shell was
  using `x86_64-cygwin-threads-multi` plus the Cygwin GD build rather than a
  leaked Linux repo-local module
- the wrapper now prefers `gnuplot` from the active shell `PATH` before trying
  older Windows-specific fallback locations
- in a healthy portable-Cygwin run, you should see:
  - `Using gnuplot executable: gnuplot`
- a practical wrapper-level validation command after installation is:

```bash
perl ./auto_prepare_and_run_diff_gwas_with_gnuplot.pl \
  --spec configs/spec_pgc_scz_sex_common_automation.json \
  --plots manhattan,local_manhattan,local_gtf
```

Ubuntu Docker validation note:

- the same gnuplot wrapper command above was also validated from an isolated
  Ubuntu Docker image after `bash install/install_ubuntu.sh`
- the repository now also ships a convenience smoke-test entry point for that
  path:

```bash
bash install/test_ubuntu_docker_gnuplot.sh
```

- by default, that script reproduces the top differential schizophrenia SNP
  `rs185665940` with `local_manhattan,local_gtf`; add
  `--include-manhattan` when you also want the slower genome-wide gnuplot
  Manhattan panel in the same Docker validation run
- on 2026-06-08, the rebuilt Ubuntu Docker image also validated the updated
  gnuplot layout defaults:
  - genome-wide gnuplot Manhattan now prints the GWAS track labels at the top
    of each subplot, matching the SAS ODA-style multi-track layout more
    closely
  - combined gnuplot local Manhattan now defaults to a bottom gene-track view
    instead of the older vertical SNP/gene text labels
  - if you still prefer the old compact text-label style for local Manhattan,
    override it with:
    - `--local-manhattan-annotation labels`
- in the same 2026-06-08 Docker validation cycle, the repo-local SAS ODA
  helper bootstrap did not complete successfully inside the image:

```bash
perl ./DiffGWASDeps/run_sas_codes_or_script_in_ODA.pl \
  --check-sas-oda-login-only
```

- current observed failure: `SASIOConnectionTerminated: No SAS process attached.
  SAS process has terminated unexpectedly.`

- for a quick Docker gnuplot verification, prefer a one-SNP local run first:

```bash
cp configs/spec_pgc_scz_sex_common_automation.json \
  /tmp/spec_pgc_scz_sex_common_automation.docker_gnuplot.json
perl ./auto_prepare_and_run_diff_gwas_with_gnuplot.pl \
  --spec /tmp/spec_pgc_scz_sex_common_automation.docker_gnuplot.json \
  --plots local_manhattan,local_gtf \
  --target-snps rs185665940
```

- when you also include `manhattan`, expect that genome-wide stage to dominate
  runtime; in the 2026-06-08 Ubuntu Docker validation, a full
  `manhattan,local_manhattan,local_gtf` run for `rs185665940` finished
  successfully, but `plot_manhattan` alone took about 9 minutes 10 seconds
- after the 2026-06-08 layout update and image rebuild, the focused smoke
  tests completed in:
  - about 13 seconds for `--plots local_manhattan`
  - about 9 minutes 6 seconds for `--plots manhattan`
- after the 2026-06-11 Manhattan style refresh, a rebuilt Docker image again
  validated the genome-wide gnuplot panel against the schizophrenia dataset:
  - the repeating chromosome palette now follows the same SAS ODA-style color
    family across chromosomes instead of coloring by track index
  - the per-track GWAS sublabels remain at the top of each subplot
  - the PNG no longer injects an extra plot title above the panel, which makes
    the default output closer to the manuscript SAS figure
  - measured timing for that rerun was about 231 seconds for the image rebuild
    and about 8 minutes 46 seconds for the `--plots manhattan` smoke stage
- if you do not want to overwrite existing figure basenames in the mounted data
  directory, make a temporary copy of the spec inside the container and change
  `output_prefix`, `local_output_prefix`, `local_top_hits_csv_basename`, and
  `output_html_basename` before running the wrapper
- when that Docker smoke-test script is launched from a Windows portable-Cygwin
  shell, it now converts the repository path into a Docker-friendly host build
  context automatically; this avoids the older `path "/mnt/g/.../perlMCP4Gemini_Paper" not found`
  build failure under Docker Desktop

Container validation note:

- the Docker image path now uses the same `install/install_ubuntu.sh` logic as
  the host Ubuntu installer rather than a separate custom package recipe
- the current repository also saves a matching Singularity / Apptainer
  definition so the same Linux stack can be reproduced on HPC-style systems

Genome-wide gnuplot cache-safety note:

- during validation, a stale interrupted rerun left a corrupted cached
  genome-wide wide subset on disk, which made the gnuplot Manhattan figure look
  drastically different from the SAS ODA figure
- the gnuplot wrapper now validates the cached wide subset against its manifest
  before reuse instead of trusting file existence alone
- `DiffGWASDeps/extract_significant_diff_gwas.pl` now writes the wide subset
  and its manifest atomically, which reduces the chance of leaving a
  half-overwritten genome-wide input behind after an interrupted rerun
- if a future genome-wide gnuplot Manhattan plot suddenly looks truncated or
  structurally wrong, rerun:

```bash
perl ./auto_prepare_and_run_diff_gwas.pl \
  --spec configs/spec_pgc_scz_sex_common_automation.json \
  --step extract_wide_subset \
  --force
```

Reference-build-aware local GTF note:

- both the SAS ODA and gnuplot entry scripts now accept:
  - `--reference-build hg19|hg38|t2t`
- the same setting can also be stored in the spec JSON as:
  - `reference_build`
- when no explicit override is given, the pipeline tries to infer the build in
  this order:
  - explicit spec fields such as `reference_build`
  - header tokens such as `POS_HG38` or `BP_HG19`
  - filename/path tokens such as `hg19`, `grch38`, `hs1`, or `chm13`
  - final fallback to `hg38`
- the built-in local-GTF profiles currently map to:
  - hg19 / GRCh37: GENCODE v49 lift37
  - hg38 / GRCh38: GENCODE v49
  - T2T / hs1 / CHM13v2.0: UCSC hs1 RefSeq GTF
- during validation on 2026-06-11, temporary spec reruns verified that
  explicit `reference_build=hg19` selected `FM.GTF_HG19` / `gtf_hg19`, and
  `reference_build=t2t` selected `FM.GTF_T2T` / `gtf_t2t`
- the bundled PGC schizophrenia sex example is now pinned explicitly to
  `hg19` because the older DANER-style source files do not carry an explicit
  build token in their headers
- the bundled PGC schizophrenia ancestry example is also treated as `hg19`;
  its raw PGCsumstatsVCF headers directly report `##genomeReference="GRCh37"`
- if your filenames and headers do not clearly encode the build, set
  `reference_build` explicitly instead of relying on the fallback

Genome-wide SAS-style gnuplot note:

- the genome-wide gnuplot Manhattan renderer now follows the same repeated
  chromosome palette family and top-of-panel GWAS label placement used by the
  SAS ODA multi-track figure
- small visual differences can still remain because SAS ODA and gnuplot do not
  rasterize points identically
- in practice, the remaining differences after the 2026-06-11 refresh were
  mostly limited to backend-specific point packing and antialiasing rather than
  different chromosome color logic or misplaced subplot labels

First SAS ODA login behavior:

- on the first SAS-backed run, if no saved SASPy authinfo entry for authkey
  `oda` is present, `run_sas_codes_or_script_in_ODA.pl` now prompts for the
  SAS ODA account/email and password
- the helper validates those credentials immediately with:
  - `proc setinit;run;`
- if validation fails, the helper warns that the supplied account/password may
  be wrong and does not keep the failed credentials
- if validation succeeds, the helper saves the working credentials into the
  SASPy authinfo file and later SAS ODA runs reuse them automatically
- for noninteractive use, the same bootstrap can be supplied explicitly with:
  - `--sas-oda-account EMAIL`
  - `--sas-oda-password PASS`
- to force a credential refresh even when a saved authinfo entry already
  exists, use:
  - `--prompt-sas-oda-auth`
- to validate the saved login directly without running a plot, use:

```bash
perl ./DiffGWASDeps/run_sas_codes_or_script_in_ODA.pl \
  --check-sas-oda-login-only
```

## VS Code + Codex Workflow Across Operating Systems

This repository can be used directly from VS Code with Codex while keeping the
same repo-local scripts and MCP tools underneath.

Shared pattern:

1. open this repository as the VS Code workspace;
2. finish the matching platform installer first;
3. open an integrated terminal rooted in the repository;
4. start the server on the loopback address in one terminal and keep it running.

```bash
perl server.pl daemon -l http://127.0.0.1:8080
```

5. register the local MCP endpoint with Codex.

```bash
codex mcp add perl-bio --url http://127.0.0.1:8080/mcp
codex mcp list
```

6. start a fresh Codex session in that same workspace; and
7. ask Codex to run either the SAS ODA workflow or the alternative local
   gnuplot workflow through the repository scripts.

With the server running, use the Perl client to check initialization,
tool discovery, and basic calls from a second terminal in the same checkout.

```bash
perl tests/test_mcp_http.pl
```

Add `--oda` to submit a small program through the configured SAS OnDemand
account. Add `--winlocal-config /path/to/sascfg_winlocal_sasjava.py` to test
licensed Windows SAS with the matching native Python and SASPy configuration.
The Windows tool is `run_sas_codes_or_script_on_local_Windows`. Submit
`sas_codes_or_file` and poll with just the returned `pid` when the result is
`RUNNING`. The terminal response includes the SAS exit code and full log path.

Windows through portable Cygwin:

- preferred bootstrap:
  - `powershell -NoProfile -ExecutionPolicy Bypass -File .\install\install_windows_portable_cygwin.ps1`
- inside the Cygwin terminal, use repository paths such as:
  - `/cygdrive/g/NGS_lib/Linux_codes_SAM/Conda_and_Docker_Related_Scripts/perlMCP4Gemini_Paper`
- you can either launch VS Code from that shell or point the VS Code
  integrated terminal profile to the portable Cygwin `bash.exe`

macOS:

- install with:
  - `bash install/install_macos.sh`
- see the macOS subsection under "One-Command Installation" for Homebrew,
  SASPy Java supplement, authinfo, and SAS ODA validation details
- use the VS Code integrated `zsh` or `bash` terminal for both `server.pl`
  and any direct command-line validation

Ubuntu Linux:

- install with:
  - `bash install/install_ubuntu.sh`
- use the VS Code integrated `bash` terminal in the same way

This editor-centered pattern is also summarized in the manuscript supplement so
that the same VS Code plus Codex workflow can be reproduced across Windows,
macOS, and Ubuntu Linux.

The same repo-local runtime is then reused by:

- `auto_prepare_and_run_diff_gwas.pl`
- `auto_prepare_and_run_diff_gwas_with_gnuplot.pl`
- `server.pl`
- `run_sas_codes_or_script_in_ODA.pl`

When these repo-local environments exist, the main entry scripts, MCP server,
and SAS ODA helper stack now prefer them automatically.

For the gnuplot wrapper specifically, the runtime now prefers a real `gnuplot`
command from the active shell `PATH` before trying older Windows-specific
fallback binaries. This keeps portable Cygwin, Ubuntu, and macOS installs
self-contained instead of silently borrowing a developer-specific
`gnuplot.exe`. It now also validates cached genome-wide wide subsets against
their manifest row counts before reuse, so a stale interrupted rerun is less
likely to poison later Manhattan plots.

## Pipeline Overview

The default workflow is:

1. Start from raw GWAS files or a precomputed differential GWAS table.
2. Validate headers and infer or load the expected column mappings.
3. Merge compatible raw inputs by group when needed.
4. Sort and standardize the differential GWAS signals.
5. Extract a smaller wide-format subset for plotting.
6. Upload only the compact plotting subset to SAS ODA.
7. Generate one or more plots:
   genome-wide Manhattan
   local top-hit Manhattan
   local top-hit GTF
8. Download HTML/PNG artifacts and optionally clean remote SAS ODA inputs.

## Parallel Gnuplot Pipeline

The repository also keeps a separate gnuplot workflow in parallel with the SAS
ODA pipeline:

- `auto_prepare_and_run_diff_gwas_with_gnuplot.pl`

This pipeline should stay independent from `auto_prepare_and_run_diff_gwas.pl`.
Use it when you want local rendering without SAS ODA, or when you want to
prototype layout logic without modifying the SAS ODA workflow.

### Choose the renderer and run only the intended plots

Use `auto_prepare_and_run_diff_gwas.pl` for the SAS ODA renderer. It uploads the
compact plotting input and downloads the SAS-generated artifacts. Use
`auto_prepare_and_run_diff_gwas_with_gnuplot.pl` for local gnuplot / PDL
rendering without a SAS ODA session. Running both entry points is useful for a
backend comparison, but is not required to make one requested plot.

The two selection controls have different purposes:

- `--plots manhattan,local_manhattan,...` selects plot families during a normal
  preprocessing + plotting run. This is most useful for the first run.
- `--step plot_manhattan` selects an exact plot stage. Use it for a focused
  plot-only rerun so unrelated plot stages are not executed. Repeat `--step`
  when several exact plot stages are wanted.

Do not combine `--plots` and `--step` in the same command. In the gnuplot
wrapper, any `--step` replaces `--plots`; keeping them separate also makes the
SAS ODA request unambiguous.

| Intended output | SAS ODA exact step | gnuplot exact step |
| --- | --- | --- |
| Genome-wide Manhattan only | `--step plot_manhattan` | `--step plot_manhattan` |
| Local Manhattan only | `--step plot_local_manhattan` | `--step plot_local_manhattan` |
| Local GTF only | `--step plot_local_gtf` | `--step plot_local_gtf` |
| Forest plot only | `--step plot_forest` | `--step plot_forest` |

For example, this rerenders only the SAS ODA genome-wide Manhattan plot and
excludes every track matched by the `META` group:

```bash
perl auto_prepare_and_run_diff_gwas.pl \
  --spec configs/spec_pgc_scz_sex_common_automation.json \
  --step plot_manhattan \
  --exclude-manhattan-tracks META \
  --force
```

The corresponding local gnuplot-only request is:

```bash
perl auto_prepare_and_run_diff_gwas_with_gnuplot.pl \
  --spec configs/spec_pgc_scz_sex_common_automation.json \
  --step plot_manhattan \
  --exclude-manhattan-tracks META \
  --force
```

To render exactly two local plot types, repeat the explicit step and provide
the inquiry SNPs needed by those plots:

```bash
perl auto_prepare_and_run_diff_gwas_with_gnuplot.pl \
  --spec configs/spec_pgc_scz_sex_common_automation.json \
  --target-snps rs2070788,rs383510 \
  --step plot_local_manhattan \
  --step plot_local_gtf \
  --force
```

`--force` regenerates the selected plot stages while retaining valid prepared
data. In the gnuplot wrapper, use `--force-upstream` to rebuild upstream data.
If an older manifest omits allele-filter settings, `--reuse-legacy-preprocessing`
allows plotting from the existing wide table after validating its manifest
and row count. For automatic plots, a manifest that records different GWAS
pairs or allele filters requires a rebuild. The MCP tool exposes these as
`force_upstream` and `reuse_legacy_preprocessing`. A focused SAS ODA plot step expects its prepared
inputs to exist; for a first run, use `--plots`, or prepare the missing stage
explicitly before the plot-only command. During a normal full SAS ODA run, the
summary may list the complete pipeline plan and print `[skip]` for inactive plot
families; those skipped plots were not executed. When a requested SAS ODA plot
is reused from its matching cache, the orchestrator prints each declared,
nonempty local artifact as `[output] plot_NAME artifact (reused): PATH`. Fresh SAS plot runs
use the same line with `(generated)`. The gnuplot wrapper continues to print
its complete path list under `Generated gnuplot outputs`.

Both pipelines now share one track-selection model:

- use pair prefixes such as `ALL`, `EUR`, or `ASN` to display differential
  standardized-difference tracks
- use GWAS labels such as `ALL_FEMALE`, `ALL_MALE`, `EUR_FEMALE`, or
  `EUR_MALE` to display single-GWAS association tracks
- use `--display-gwas` to request any subset or ordering of those tracks
- combine `--display-gwas` with `--target-snps` when you want inquiry-SNP local
  Manhattan or local GTF panels for specific rsIDs

Examples:

SAS ODA single-GWAS plot set:

```bash
perl auto_prepare_and_run_diff_gwas.pl \
  --spec ./configs/spec_pgc_scz_sex_common_automation.json \
  --display-gwas ALL_FEMALE \
  --step plot_manhattan \
  --step plot_local_manhattan \
  --step plot_local_gtf
```

The SAS ODA and gnuplot genome-wide Manhattan runners prepare a cached,
sorted input locally. By default it keeps only `CHR`, `BP`, and the displayed
P columns, and retains a SNP only when at least one displayed P is `< 0.05`.
This avoids
loading and sorting the full GWAS-wide table in SAS `WORK` and speeds up the
genome-wide gnuplot scan. Local Manhattan, local GTF, top-hit, and forest inputs
are unchanged. The compact file, its import schema, and a row-count manifest
are in `cache/sas_manhattan/`.
Long-running pipeline steps print an immediate `[progress]` message and then an
elapsed-time heartbeat every 60 seconds, including `extract_wide_subset`. Use
`--step-heartbeat-seconds N` with either automation entry point to change the
interval, or set it to `0` to disable heartbeat messages. Child-process stderr,
including SAS ODA upload and submission status, is streamed live while still
being retained for failure classification.
Pass `--manhattan-all-snps` to either automation entry point to plot every
coordinate-valid SNP in the genome-wide Manhattan plot. The all-SNP mode uses
a separate cache and disables gnuplot's background point thinning; omitting
the option restores the default P filter.
Genomewide Manhattan plots exclude chromosome X / 23 by default, including in
all-SNP mode. Pass `--include-x-chr` to either automation entry point, or set
`"include_x_chr": true` in the spec, to include chromosome X / 23. The source
GWAS table is unchanged, and explicit local target windows remain available
either way.
For raw or precomputed differential GWAS input, all-SNP mode also builds a
separate unfiltered wide table from the standardized results; it can take
substantially more time and disk space. The default filtered wide table is
reused on ordinary runs.
The [public PGC schizophrenia female/male validation](docs/PUBLIC_SCZ_SEX_VALIDATION_20260926.md)
records a full default Manhattan rerun and a targeted signed-LD GTF rerun.
The SAS genomewide Manhattan width defaults to at least 2.4 times its height,
with a minimum width of 1800 pixels. An explicit `manhattan_fig_width` or
`--manhattan-fig-width` controls the width directly.

Each plot can independently remove several tracks and put selected tracks
first. Lists are comma-separated; omitted tracks retain their original order.
The listed order runs from the bottom panel upward in both renderers.
`DIFFERENTIAL` names all differential-P tracks, while `META` names the
computed or supplied meta track. Track IDs are listed in the generated runner
config's `DISPLAY_GWAS_AVAILABLE` field. These options work with both the SAS
and gnuplot automation entry points:

```bash
perl auto_prepare_and_run_diff_gwas.pl --spec my_gwas.json \
  --exclude-manhattan-tracks DIFFERENTIAL,ALL_MALE \
  --manhattan-track-order META,ALL_FEMALE \
  --exclude-local-manhattan-tracks META,DIFFERENTIAL \
  --local-manhattan-track-order ALL_MALE,ALL_FEMALE \
  --exclude-local-gtf-tracks DIFFERENTIAL,ALL_MALE \
  --local-gtf-track-order META,ALL_FEMALE
```

Every inclusion, exclusion, and ordering list above also accepts Perl regular
expressions written as `/pattern/[imsx]`. Regex tokens may be mixed with exact
track IDs and the `META` or `DIFFERENTIAL` groups. The matcher checks canonical
track IDs, associated P/Z/BETA/SE variable names, and labels. Separators inside
the slash-delimited pattern, including alternation with `|`, are preserved:

```bash
perl auto_prepare_and_run_diff_gwas.pl --spec my_gwas.json \
  --plots manhattan \
  --display-gwas '/^(?:ALL|EUR)(?:_FEMALE|_MALE)?$/i' \
  --exclude-manhattan-tracks '/_META$/i' \
  --manhattan-track-order '/^EUR(?:_|$)/i' \
  --exclude-local-manhattan-tracks '/^ASN_/i' \
  --local-manhattan-track-order '/^ALL(?:_|$)/i' \
  --exclude-local-gtf-tracks '/_META$/i' \
  --local-gtf-track-order '/^ASN(?:_|$)/i'
```

For a standalone genome-wide exclusion pattern, the convenience option
`--exclude-manhattan-track-regex '/_META$/i'` and persistent spec value
`"exclude_manhattan_track_regex": "/_META$/i"` are also available. An invalid
expression or a pattern that matches no applicable track stops before plotting.
Before any processing step starts, the pipeline prints each supplied inclusion,
exclusion, or ordering condition together with the concrete tracks selected,
excluded, retained, or prioritized by that condition.

The equivalent spec keys are `exclude_manhattan_tracks`,
`exclude_manhattan_track_regex`, `manhattan_track_order`, `exclude_local_manhattan_tracks`,
`local_manhattan_track_order`, `exclude_local_gtf_tracks`, and
`local_gtf_track_order`. These change displayed scatter tracks only; top-hit
selection and local LD calculation still use their configured inputs.
Set `MANHATTAN_SUBSET_THRESHOLD` to change the threshold for both genome-wide
backends. For SAS ODA only, `MANHATTAN_COMPACT_INPUT=0` restores the original
full-input behavior.

For local gnuplot Manhattan and GTF plots, a direct merged-wide meta-analysis
input has no indexed long-format GWAS source. The runner builds and reuses a
BGZF/tabix index of the merged-wide table under `cache/gnuplot_wide_index/`,
then queries the selected SNP windows, retaining every row in each window
regardless of P value. Indexed long-format GWAS inputs still use their existing
tabix path. Gencode annotation intervals use tabix separately.

Noninteractive first-run SAS ODA credential bootstrap:

```bash
perl auto_prepare_and_run_diff_gwas.pl \
  --spec ./configs/spec_pgc_scz_sex_common_automation.json \
  --step plot_manhattan \
  --sas-oda-account your_email@example.com \
  --sas-oda-password 'your_password'
```

gnuplot single-GWAS plot set:

```bash
perl auto_prepare_and_run_diff_gwas_with_gnuplot.pl \
  --spec ./configs/spec_pgc_scz_sex_common_automation.json \
  --display-gwas ALL_FEMALE \
  --plots manhattan,local_manhattan,local_gtf
```

gnuplot forest plot for one inquiry SNP:

```bash
perl auto_prepare_and_run_diff_gwas_with_gnuplot.pl \
  --spec ./configs/spec_pgc_scz_sex_common_automation.json \
  --plots forest \
  --target-snps rs185665940
```

Fast Docker-first gnuplot validation:

```bash
perl auto_prepare_and_run_diff_gwas_with_gnuplot.pl \
  --spec ./configs/spec_pgc_scz_sex_common_automation.json \
  --plots local_manhattan,local_gtf \
  --target-snps rs185665940
```

If that succeeds and you want the full genome-wide figure too, add
`manhattan`. On Ubuntu Docker, the genome-wide step is usually much slower than
the single-locus steps because it has to scan and thin millions of rows before
rendering.

Inquiry-SNP local panels with a custom displayed GWAS subset:

```bash
perl auto_prepare_and_run_diff_gwas_with_gnuplot.pl \
  --spec ./configs/spec_pgc_scz_sex_common_automation.json \
  --display-gwas EUR,EUR_FEMALE,EUR_MALE \
  --target-snps rs185665940 \
  --plots local_manhattan,local_gtf
```

Example:

```bash
perl auto_prepare_and_run_diff_gwas_with_gnuplot.pl \
  --spec ./configs/spec_pgc_scz_sex_common_automation.json \
  --target-snps rs17425819,rs185665940 \
  --plots local_manhattan \
  --local-manhattan-columns 2 \
  --local-manhattan-annotation gtf
```

Important gnuplot local-Manhattan implementation detail:

- the default combined local-Manhattan annotation mode is now `gtf`, so the
  final combined figure prefers a bottom gene track instead of the older
  vertical SNP/gene label pair
- if you prefer the previous compact label mode, override it with:
  - `--local-manhattan-annotation labels`
- when `--local-manhattan-annotation gtf` is used, the combined local
  Manhattan panel is now driven by one unified scaled dataset rather than by
  stitching together unrelated x coordinates afterward
- the renderer first combines association rows from all loci, then combines
  the matching GTF rows, tags both with locus membership, and rescales genomic
  position into one shared panel x system
- the resulting artifact is:
  - `*.combined_scaled.tsv`
- that table contains both association and gene/exon rows and is the preferred
  debugging artifact for the combined gnuplot local-Manhattan GTF mode
- older artifacts such as `*.combined.tsv` or `*.combined.gp` may still exist
  from the label-only renderer, but for the GTF annotation mode the
  `*.combined_scaled.tsv` table is now the source of truth

Both pipelines now also support optional user-designated adjacent-gene labels
for target SNPs:

```bash
perl auto_prepare_and_run_diff_gwas.pl \
  --spec ./configs/spec_pgc_scz_sex_common_automation.json \
  --target-snps rs17425819,rs185665940,rs2564978 \
  --target-snp-genes rs17425819:JAK2,rs185665940:FANCL,rs2564978:CR1 \
  --step plot_local_manhattan
```

The same `target_snp_genes` mapping can also be stored in the spec JSON. In
both the SAS ODA and gnuplot paths, these user-supplied labels now override the
automatic HaploReg / nearest-GTF fallback and are exported as `gene_source=USER`
in the top-hit CSV.

## PGC SCZ chrX Notes

For the PGC schizophrenia sex-stratified example in this repository, missing
chromosome X data can come from two different causes, and they should be
distinguished carefully.

Expected source-data behavior:

- `ALL_FEMALE` and `ALL_MALE` are autosome-only in the current input bundle.
- `EUR_FEMALE`, `EUR_MALE`, `ASN_FEMALE`, and `ASN_MALE` each have a separate
  chrX supplement file in addition to their autosomal file.

Concrete evidence in this repository:

- [configs/spec_pgc_scz_sex_common_automation.json](/g:/NGS_lib/Linux_codes_SAM/Conda_and_Docker_Related_Scripts/perlMCP4Gemini_Paper/configs/spec_pgc_scz_sex_common_automation.json)
  wires `ALL_*` to one autosome file each, while `EUR_*` and `ASN_*` each use
  an extra `chrX` file.
- [merge_scz_sex_stratified_long.pl](/g:/NGS_lib/Linux_codes_SAM/Conda_and_Docker_Related_Scripts/perlMCP4Gemini_Paper/merge_scz_sex_stratified_long.pl)
  labels the pooled strata as `*_AUTOSOME`, while EUR/ASN groups include the
  chrX supplements explicitly.
- [PGC_SCZ_female_vs_male_diff_effects_merged_long.manifest.tsv](</e:/LongCOVID_HGI_GWAS/PGC_Large_GWASs/PGC_SCZ_Sex_Stratified_GWASs/PGC_SCZ_female_vs_male_diff_effects_merged_long.manifest.tsv>)
  records the same source-file composition.

Observed row counts from the raw source files:

- `daner_PGC_SCZ_w3_81_0618a_all_female.gz`: `0` chrX rows
- `daner_PGC_SCZ_w3_81_0618a_all_male.gz`: `0` chrX rows
- `daner_scz_w3_HRC_chrX_eur_fem_deduped_0518e.gz`: `231,908` chrX rows
- `daner_scz_w3_HRC_chrX_eur_mal_deduped_0518e.gz`: `232,899` chrX rows
- `daner_scz_w3_HRC_chrX_asn_fem_run2.gz`: `193,305` chrX rows
- `daner_scz_w3_HRC_chrX_asn_mal_run2.gz`: `195,213` chrX rows

Important debugging implication:

- if chrX is missing from `ALL_*`, that is expected from the current source
  data bundle
- if chrX is missing from `EUR_*` or `ASN_*` downstream, suspect a pipeline
  artifact rather than the raw inputs

For this project, one concrete failure mode has already been seen:

- the sorted merged long file still contained EUR/ASN chrX rows
- but a later `PGC_SCZ_female_vs_male_diff_effects.tsv.gz` on disk was
  inconsistent with its own manifest and had been rewritten later with fewer
  rows than expected
- in that state, downstream standardized and wide outputs can appear to have
  lost chrX even though the raw and merged-long inputs still contain it

Recommended checks when chrX seems to disappear:

1. inspect the input composition in the spec and merged-long manifest first
2. verify whether chrX exists in the merged long sorted table before blaming
   plotting
3. compare the differential output row count against its manifest; if the file
   was partially regenerated or overwritten later, rebuild the differential,
   standardized, and wide descendants from the sorted merged long input

One plotting note:

- the gnuplot pipeline now removes chrX from final figures by default unless
  `--no-remove-X-chr` is supplied
- that affects plotting only, not the upstream merged or differential data

## Supported Input Modes

- `raw_pgc_vcf_sumstats`
  Use this when starting from raw GWAS summary-statistics files that need to be
  merged, contrasted, and standardized.
- `precomputed_diff`
  Use this when pairwise differential effects already exist but still need
  standardization and plotting.
- `precomputed_diff_stdized`
  Use this when the standardized long differential GWAS table already exists
  and only extraction plus plotting remain.

## Header Detection and New GWAS Formats

The raw-input workflow can recognize several common header families and now
accepts GEMMA-style outputs such as `chr`, `rs`, `ps`, `allele1`, `allele0`,
`beta`, `se`, and `p_lrt`.

When automatic header guessing is not enough, you can provide extra aliases:

```bash
perl auto_prepare_and_run_diff_gwas.pl \
  --gwas-dir /mnt/e/path/to/gwas_dir \
  --raw-column-alias-config ./raw_aliases.json \
  --generate-spec-only
```

Example alias file:

```json
{
  "ID": ["MARKER_ID"],
  "POS": ["GENOMIC_POS"],
  "PVAL": ["PVALUE_LRT"]
}
```

## Quick Start

Generate a draft spec from a GWAS directory:

```bash
perl auto_prepare_and_run_diff_gwas.pl \
  --gwas-dir /mnt/e/path/to/gwas_dir \
  --generate-spec-only
```

Preview the inferred merged-wide spec for the AOA dataset without writing it:

```bash
perl auto_prepare_and_run_diff_gwas.pl \
  --gwas-dir AOA_GWAS_Data/ \
  --preview-spec \
  --generate-spec-only
```

Write the inferred AOA merged-wide spec to disk:

```bash
perl auto_prepare_and_run_diff_gwas.pl \
  --gwas-dir AOA_GWAS_Data/ \
  --spec-out configs/auto_aoa_merged.spec.json \
  --generate-spec-only
```

Run the merged-wide AOA plotting workflow from the same directory scan:

```bash
perl auto_prepare_and_run_diff_gwas.pl \
  --gwas-dir AOA_GWAS_Data/ \
  --spec-out configs/auto_aoa_merged.spec.json \
  --plots manhattan,local_manhattan,local_gtf,forest
```

When the default top-hit threshold leaves no eligible loci in merged-wide mode,
prefer rerunning a targeted stage with explicit SNPs instead of assuming the
merged table was parsed incorrectly:

```bash
perl auto_prepare_and_run_diff_gwas.pl \
  --spec configs/auto_aoa_merged.spec.json \
  --target-snps 1_790112_GATTT_G \
  --step plot_forest
```

Preview the inferred spec without writing it:

```bash
perl auto_prepare_and_run_diff_gwas.pl \
  --gwas-dir /mnt/e/path/to/gwas_dir \
  --preview-spec \
  --generate-spec-only
```

Run the full pipeline from a spec:

```bash
perl auto_prepare_and_run_diff_gwas.pl \
  --spec ./configs/your_spec.json
```

Generate only the derived config files:

```bash
perl auto_prepare_and_run_diff_gwas.pl \
  --spec ./configs/your_spec.json \
  --mode configs
```

Rerun only one plotting stage:

```bash
perl auto_prepare_and_run_diff_gwas.pl \
  --spec ./configs/your_spec.json \
  --step plot_local_gtf
```

For a plot-only rerun, the generated `*.merged_plotwide.manifest.tsv` is
optional when the existing `*.merged_plotwide.tsv.gz` is present and its header
contains the required GWAS columns. The pipeline warns and uses that verified
header, avoiding a full wide-table conversion just to replace a removed
manifest. Rerun `--step extract_wide_subset` only when the wide table itself
needs rebuilding; that step recreates both files.

## SAS ODA Wrapper Utilities

The low-level SAS ODA helper:

- `run_sas_codes_or_script_in_ODA.pl`

The helper now owns first-run SAS ODA credential bootstrap too:

- it checks whether the SASPy authinfo file already has an `authkey=oda` entry
- if not, it prompts interactively for the SAS ODA account/password
- it validates that login with `proc setinit;run;`
- only a successful login is written back to the authinfo file
- later SAS ODA wrapper calls then reuse that saved entry automatically

The helper supports bulk file operations in a single invocation. Repeated uploads or
downloads are dispatched through one SASPy/ODA session, including the existing
size-based upload reuse and post-transfer verification. This avoids opening a
new ODA connection for every file.

When a manifest contains two or more uploads or downloads, the helper now also
uses one ZIP archive by default. Uploads are compressed locally, transferred
once, extracted into SAS HOME with a fixed-record binary stream copy, and
verified against the original byte sizes. This avoids the SAS ODA `FCOPY`
failure seen when a ZIP-member fileref is copied directly to an external file.
Downloads are staged under collision-resistant names,
packed with SAS `ODS PACKAGE`, transferred once, safely extracted to the
requested local paths, and byte-size verified. Temporary ZIP and staging files
are deleted automatically on both sides, including failure paths. If an ODA ZIP
operation fails, the same run falls back to verified individual transfers.
Use `--no-archive-transfers` or `SAS_ODA_ARCHIVE_TRANSFERS=0` for diagnostic
comparison with the individual-transfer path.

The local-GTF wrapper builds its complete upload inventory before opening
SASPy. Static SAS support files, the target/top-hit CSV, the compact GTF
subset, and the compact GWAS subset are then uploaded or reused together. Use
the following dry-run diagnostic to inspect that inventory without connecting
to ODA:

```bash
ODA_TRANSFER_MANIFEST_ONLY=1 \
perl ./auto_prepare_and_run_diff_gwas.pl \
  --spec configs/spec_pgc_scz_sex_common_automation.json \
  --target-snps rs17425819 \
  --target-snp-genes rs17425819:JAK2 \
  --step plot_local_gtf --force
```

After SAS finishes, every result whose path is then known (HTML, CSV, LD audit,
and the PNG path reported by SAS) is likewise downloaded in one invocation.
The PNG name cannot always be known before submission because the plotting
macro creates it dynamically, so the wrapper parses the completed SAS log
before constructing the download manifest.

Practical remote-path lessons from the recent SAS ODA debugging:

- quote remote home-directory paths like `'~/a.txt'` in shell examples so the
  literal `~` reaches the helper unchanged
- the helper now normalizes both `~/...` and absolute SAS home paths such as
  `/home/...` consistently for download, delete, and file-info operations
- when the ODA login is an email address, the helper derives the remote SAS
  home from the authenticated user name before `@`; this avoids fresh sessions
  accidentally resolving `~/...` to the service account `/home/admin`
- delete requests now verify that the target path no longer resolves after the
  helper reports success

Examples:

```bash
perl -S run_sas_codes_or_script_in_ODA.pl \
  --upload-file a.tsv.gz \
  --upload-file b.tsv.gz
```

```bash
perl -S run_sas_codes_or_script_in_ODA.pl \
  --download-file '~/a.txt' \
  --download-file '~/b.txt' \
  --download-local-path ./a.txt \
  --download-local-path ./b.txt
```

```bash
perl -S run_sas_codes_or_script_in_ODA.pl \
  --delete-file old_a.tsv.gz \
  --delete-file old_b.tsv.gz
```

```bash
perl -S run_sas_codes_or_script_in_ODA.pl \
  --delete-file-rgx '.*\.png$'
```

Regex-based deletes now match both:

- the bare basename, such as `plot.png`
- the resolved remote path, such as `~/plot.png`

Matched regular files are bulk-deleted. Matched immediate-child directories
and all of their contents are deleted recursively through the guarded
`Del_Dir_Recursive` workflow. Explicit `--delete-file` remains file-only.

So both of these are valid:

```bash
perl -S run_sas_codes_or_script_in_ODA.pl --delete-file-rgx '.*\.png$'
perl -S run_sas_codes_or_script_in_ODA.pl --delete-file-rgx '~\/.*\.png'
```

The low-level SAS ODA helper now also supports hard submit timeouts through:

- `SAS_ODA_RUN_TIMEOUT_SECONDS`
- `SAS_ODA_RUN_TIMEOUT_GRACE_SECONDS`

Example:

```bash
SAS_ODA_RUN_TIMEOUT_SECONDS=300 \
SAS_ODA_RUN_TIMEOUT_GRACE_SECONDS=20 \
perl -S run_sas_codes_or_script_in_ODA.pl \
  --file ./run_sas_oda_local_top_hits_with_gtf.sas
```

Important implementation detail from debugging this project:

- the timeout path in `run_sas_codes_or_script_in_ODA.pl` now runs the real
  SAS submit in a fresh worker process instead of forking an already-loaded
  SASPy session
- this matters because the older in-process fork path could return an empty
  SAS result payload even for trivial code like `%put HELLO;`
- if a direct `SAS_ODA_Runner->run_file(...)` replay succeeds but the helper
  reports empty log/output, suspect the helper transport layer first, not the
  SAS macro stack
- after the worker-process fix, timeout-enabled submits and direct replays
  should agree much more closely

For `%include`-heavy SAS debugging, the same helper now also auto-detects
submissions that contain `%include` and switches into a safer debug path:

- it tries to refresh remote `~/macro.sas` files from matching local project
  copies before running the include
- it can run the resolved included file as a standalone debug submit before the
  parent script, so failures can be isolated to the included SAS file itself
- it runs a local preflight scan for likely compile blockers such as unmatched
  `/* */` comment structure or unterminated quotes
- for remote paths such as `~/SNP_Local_Manhattan_With_GTF.sas`, it checks the
  project `DiffGWASDeps/` directory directly before any recursive fallback;
  this prevents a small syntax check from walking a large GWAS results tree
- it records line-numbered source context for suspicious lines in
  `output.html.info.txt`
- it attempts remote `PROC PRINTTO` log capture for the included file
- it fails fast instead of hanging silently when the include looks broken
- it keeps the `=== Submitted SAS Codes or file ===` section clean: helper
  `%include` diagnostics now live under `=== Dependency Logs ===` instead of
  being appended as bracketed banners to the submitted file/code display

Example:

```bash
SAS_ODA_RUN_TIMEOUT_SECONDS=60 \
SAS_ODA_RUN_TIMEOUT_GRACE_SECONDS=10 \
perl -S run_sas_codes_or_script_in_ODA.pl \
  --output-prefix lattice_compile_check \
  --code "%include '~/Lattice_gscatter_over_bed_track.sas'"
```

The resulting debug bundle is written to:

- `./lattice_compile_check/output.html.info.txt`

and now includes:

- local include-preflight findings
- refreshed-remote-file notes when a local replacement was uploaded first
- remote source excerpts around flagged lines when available
- the remote `PROC PRINTTO` log status if SAS ODA managed to create one

The include-debug wrapper now also uses a valid short SAS fileref for
`PROC PRINTTO`. This avoids a false compile failure from overlong fileref names
inside the helper-generated debug prologue.

Important SAS macro debugging lesson from this project:

- do not try to disable a macro abort with `*%abort 255;`
- in SAS macro code, that form can still execute `%abort`
- use either `/*%abort 255;*/` or `%* %abort 255;` instead
- this matters especially for `%include`-driven ODA runs, because a hidden
  macro abort can make the SAS ODA job fail while returning no useful inline
  log text through saspy
- when that happens, `output.html.info.txt` may show:
  - normal include-preflight notes
  - an empty `=== SAS Log ===` section
  - an empty `=== Output ===` section
- treat that pattern as "SAS ODA returned no usable log artifact", not as proof
  that the submitted SAS script ran successfully
- the right next steps are:
  - inspect the included macro for macro-statement comments like `*%abort ...;`
  - rerun through `run_sas_codes_or_script_in_ODA.pl` so include preflight can
    refresh the remote macro copy and save a debug bundle
  - preserve rendered runner inputs with `KEEP_RENDERED_DEBUG_FILES=1` when the
    failure happened inside the full plotting pipeline

Another practical lesson from the local-GTF reruns:

- a top-level automation command can time out in the outer terminal even after
  the actual SAS ODA plot has already completed and written local artifacts
- before concluding the plot failed, inspect the newest:
  - `run_local_hits_with_gtf_*/output.html.info.txt`
  - downloaded HTML or PNG outputs
  - selected top-hit CSV
- if the saved SAS log contains repeated markers like:
  - `The final figure is put here`
  - `Lattice gscatter plot is completed!`
  then treat the local GTF stage itself as successful, even if the parent
  automation process is still busy in a later post-run step

Scientific lesson from the merged-AOA genome-wide Manhattan rerun:

- when building a compact custom SAS plotting subset, normalize chromosome
  labels before the final sort and SAS import
- strip an optional `chr` prefix, map `X -> 23`, map `Y -> 24`, and drop rows
  whose chromosome or base-pair position still cannot be parsed
- sort on those normalized coordinate fields, not on the raw chromosome text
- otherwise SAS can import a literal `CHR='X'` as numeric missing `.`, which
  sorts before `chr1` and creates a false extra chromosome block at the far
  left of the genome-wide Manhattan plot
- for this repository, the safer pattern is to keep the genome-wide upload
  compact, retain only required plotting columns, and either normalize the
  subset upstream or do the `CHR_RAW -> CHR` conversion explicitly in the SAS
  import data step before plotting

Recommended `run_sas_codes_or_script_in_ODA.pl` file-handling debug process:

1. Validate the saved SAS ODA login first:

```bash
perl ./DiffGWASDeps/run_sas_codes_or_script_in_ODA.pl \
  --check-sas-oda-login-only
```

2. If the issue is listing or remote file existence, stay in file-management
   mode and probe that path before any SAS code submit:

```bash
perl ./DiffGWASDeps/run_sas_codes_or_script_in_ODA.pl \
  --output-prefix oda_file_probe \
  --dir4listing '~' \
  --file-info '~/some_remote_file.txt'
```

3. If upload/download behavior looks suspicious, test transfer-only mode with a
   small file and an explicit output prefix:

```bash
perl ./DiffGWASDeps/run_sas_codes_or_script_in_ODA.pl \
  --output-prefix oda_transfer_probe \
  --upload-file ./small_test.txt \
  --download-file '~/small_test.txt' \
  --download-local-path ./small_test.roundtrip.txt
```

4. If stale remote files may be confusing the rerun, explicitly check both the
   basename and the resolved remote path, then remove only the exact target you
   intend to refresh:

```bash
perl ./DiffGWASDeps/run_sas_codes_or_script_in_ODA.pl \
  --output-prefix oda_stale_remote_probe \
  --file-info 'Lattice_gscatter_over_bed_track.sas' \
  --file-info '~/Lattice_gscatter_over_bed_track.sas'
```

5. Only after listing, file-info, upload, and download succeed should you move
   on to SAS code execution probes:

```bash
perl ./DiffGWASDeps/run_sas_codes_or_script_in_ODA.pl \
  --output-prefix oda_code_probe \
  --code "%put HELLO_FROM_ODA;"
```

6. If the real failure involves `%include`, rerun the include target or the
   parent code with a short timeout and a dedicated output prefix so the debug
   bundle is easy to find:

```bash
SAS_ODA_RUN_TIMEOUT_SECONDS=60 \
SAS_ODA_RUN_TIMEOUT_GRACE_SECONDS=10 \
perl ./DiffGWASDeps/run_sas_codes_or_script_in_ODA.pl \
  --output-prefix include_debug_probe \
  --code "%include '~/Lattice_gscatter_over_bed_track.sas';"
```

7. Inspect the generated debug bundle, especially:
   - `<output-prefix>/output.html.info.txt`
   - `=== Dependency Logs ===`
   - `=== SAS Log ===`
   - `=== Output ===`

What to look for:

- listing or `--file-info` failures before any submit
  - likely SAS ODA home-directory / control-plane / session-side file-handling
    problem, not a plotting-macro bug
- upload succeeds but download or `--file-info` for the same path fails
  - likely remote-path mismatch, stale-home collision, or transfer/control-plane
    issue
- empty `=== SAS Log ===` plus empty `=== Output ===`
  - likely helper transport failure, early `%abort`, or early SAS ODA abort
- populated `=== Dependency Logs ===`
  - include-preflight findings, refreshed remote include notes, or remote
    compile-log clues
- remote file-info failures after submit
  - likely transfer/control-plane issue rather than a plotting macro bug

For file-handling-only incidents, do not start by debugging `%include`,
graphics macros, or SAS compile logs. First confirm:

- login works
- `--dir4listing` works
- `--file-info` works for the exact remote path you care about
- upload and download both work on a small round-trip file
- quoted `~/...` paths and absolute `/home/...` paths both resolve the same
  way for the helper action you are testing

Pay attention to SAS macro loading as a separate layer:

- file-only helper actions such as listing, `--file-info`, upload, download,
  and delete should not be diagnosed first as SAS macro problems
- when a new SAS ODA session is created, the runner auto-loads macros from
  `~/Macros` once via `importallmacros_ue(...)`
- before running that expensive bootstrap, the runner evaluates
  `%sysmacexist(debug_macro)`. If `%debug_macro` is already available in the
  live SAS ODA session, the macro library is treated as loaded and the
  redundant `importallmacros_ue(...)` submit is skipped. The run status records
  both `debug_macro_exists` and `macro_bootstrap_skipped` for auditing.
- when global macro autoload is enabled, unresolved remote macro calls are left
  to that `importallmacros_ue(...)` pass. The helper no longer injects
  targeted loaders for submacros such as `FileOrDirExist`,
  `del_file_with_fullpath`, or `list_files4dsd`, because those are expected to
  be loaded together from `~/Macros`.
- before that global macro autoload path runs, the wrapper checks the local
  `importallmacros_ue.sas` helper against the copy in SAS ODA `~`. When the
  remote copy already has the same size and timestamp, the upload is skipped;
  otherwise the local helper is uploaded. This check is also performed for
  reused persistent sessions so local helper edits are not hidden by an older
  remote copy. The helper check/upload has a short timeout,
  `SAS_ODA_MACRO_HELPER_UPLOAD_TIMEOUT_SECONDS`, defaulting to `30`, because
  this file is tiny and a longer wait usually means the local SASPy/IOM bridge
  is wedged.
- if the submitted code calls a macro that exists as a local `.sas` file, the
  wrapper compares the local file timestamp against the matching
  `~/Macros/<macro>.sas` copy in SAS ODA. If the local file is newer, the ODA
  copy is missing, or the timestamp cannot be compared, the wrapper uploads the
  local file into SAS ODA `~` and adds a `%include` for that uploaded copy after
  the global `~/Macros` bootstrap. This lets local macro edits override a stale
  ODA macro for that submit, while unresolved submacros are still handled by the
  global `~/Macros` autoload.
- for normal macro work, do not set `SAS_ODA_AUTOLOAD_MACROS=0`; that mode is
  only for narrow bootstrap debugging because it skips the full interconnected
  `~/Macros` library.
- when a persistent session is reused, that global macro bootstrap is not run
  again
- for direct macro debugging, prefer a named persistent session so the expensive
  global `~/Macros` bootstrap is paid once:

```bash
./run_sas_codes_or_script_in_ODA.pl \
  --persistent \
  --session-id mc2 \
  --codes "%macroparas(macrorgx=GTEx);"
```

- without `--persistent --session-id`, each direct run creates a fresh
  `oneshot_...` SAS session and can appear quiet while it uploads
  `importallmacros_ue.sas` and loads every macro in `~/Macros`
- the client prints wait heartbeats every 20 seconds by default while it waits
  for the SAS ODA session server; override with
  `SAS_ODA_CLIENT_HEARTBEAT_SECONDS=10` for noisier debugging
- persistent-session submits wait for the SAS ODA session server response for
  as long as the wrapper run timeout allows. In other words,
  `--run-timeout-seconds 7200` also gives the persistent-session submit socket
  enough time for a two-hour SAS job. If `--no-run-timeout` is used, the
  persistent submit response wait is also unbounded.
- set `SAS_ODA_SESSION_SUBMIT_TIMEOUT_SECONDS=<seconds>` only when you want a
  separate lower-level socket cutoff for debugging a wedged SASPy Java/IOM
  bridge or SAS ODA control plane. Set it to `0` to disable that socket cutoff.
- the full `importallmacros_ue` bootstrap itself also has its own timeout,
  `SAS_ODA_MACRO_BOOTSTRAP_TIMEOUT_SECONDS`, defaulting to `420`. In local
  debugging on 2026-07-01, a full `~/Macros` bootstrap took about 215 seconds,
  so this default gives ODA room to finish while still preventing a stuck
  SASPy/IOM bridge from blocking the wrapper forever. If the timeout fires, the
  local persistent session server is restarted so the next run starts cleanly.

```bash
SAS_ODA_MACRO_BOOTSTRAP_TIMEOUT_SECONDS=420 \
SAS_ODA_MACRO_HELPER_UPLOAD_TIMEOUT_SECONDS=30 \
SAS_ODA_RUN_TIMEOUT_SECONDS=480 \
./run_sas_codes_or_script_in_ODA.pl \
  --code "%macroparas(macrorgx=Lattice);proc print;run;" \
  --persistent \
  --session-id mc1
```

For a long SAS program, prefer an explicit wrapper timeout:

```bash
OPEN_RESULT=0 ./run_sas_codes_or_script_in_ODA.pl \
  --file long_job.sas \
  --run-timeout-seconds 7200 \
  --persistent \
  --session-id long_job
```

  If that returns `timed out waiting for session server response while reading
  response header`, the submitted code is still blocked inside the local
  session-server/SAS ODA response path rather than in local Perl. Clean up the
  session and retry with a fresh `--session-id`, or explicitly opt into
  one-shot fallback with `SAS_ODA_ALLOW_PERSISTENT_SUBMIT_FALLBACK=1` when you
  do not need to preserve WORK tables or macro state.
- if a tiny test such as `proc print data=sashelp.class;run;` appears to hang
  while printing a heartbeat like this, the SAS program itself has usually not
  started yet:

```text
Waiting for SAS ODA session server response while reading response header (elapsed=60s, timeout=3675s)...
```

  That message means the helper is still waiting for the local SASPy Java/IOM
  bridge to create or answer through an ODA session. Healthy session startup is
  often around 8-15 seconds; much longer waits usually point to a wedged local
  bridge process, transient SAS ODA/network delay, or a shell environment that
  is using the wrong Python/SASPy stack.
- for clean direct helper tests, activate the repo-local runtime first,
  especially if your prompt is inside Conda `(base)`. The helper now also
  tries to force the repo-local SASPy/Python path for its background session
  server automatically, but explicit activation keeps command-line diagnostics
  easier to interpret:

```bash
. install/common.sh
activate_perl_env
activate_python_env
SAS_ODA_RUN_TIMEOUT_SECONDS=90 \
./run_sas_codes_or_script_in_ODA.pl --code "proc print data=sashelp.class;run;"
```

- if a SASPy/SAS ODA session is wedged for too long, open another terminal and
  stop the active wrapper job, local session server, and SASPy Java bridge
  processes:

```bash
./run_sas_codes_or_script_in_ODA.pl --kill-saspy-sessions
```

  If that helper action is unavailable in the broken shell, use the direct
  process cleanup and then rerun the test from the repo-local environment:

```bash
pkill -f 'DiffGWASDeps/sas_oda_session_server.py'
pkill -f 'pyiom.saspy2j'
. install/common.sh
activate_perl_env
activate_python_env
SAS_ODA_RUN_TIMEOUT_SECONDS=90 \
./run_sas_codes_or_script_in_ODA.pl --code "proc print data=sashelp.class;run;"
```

  Then rerun production work with a fresh `--session-id`.
- on Linux, the helper now prefers real browser binaries such as
  `google-chrome-stable`, `google-chrome`, `chromium`, and `firefox` before
  falling back to `xdg-open`. This avoids LXDE/`xdg-open` cases where the
  command returns successfully but only prints a terminal-emulator warning or
  hands the file to a browser that does not visibly focus. To force a specific
  browser for result HTML:

```bash
OPEN_RESULT_BROWSER=google-chrome-stable \
./run_sas_codes_or_script_in_ODA.pl --code "proc print data=sashelp.class;run;"
```

  To suppress browser launching completely, use `OPEN_RESULT=0`; the helper
  still prints the saved HTML path.
- when Chrome Remote Desktop or another remote desktop starts LXDE/openbox on a
  different X display than the terminal, the helper tries to detect that desktop
  display and prints it, for example `Requested browser open on DISPLAY=:20`.
  Override manually when needed:

```bash
OPEN_RESULT_DISPLAY=:20 \
OPEN_RESULT_BROWSER=google-chrome-stable \
./run_sas_codes_or_script_in_ODA.pl --code "proc print data=sashelp.class;run;"
```
- when the submitted SAS program already contains self-contained `%include`
  usage, the helper disables the global `importallmacros_ue` bootstrap for that
  submit and relies on the included files instead
- if logs mention `Macro load may have failed`, first decide whether the
  failing operation was actually a file-handling step or a true SAS-code step
- if the failure is a true SAS-code step, also inspect for open-code macro
  control statements such as `%if`, `%do`, `%end`, `%else`, `%goto`, or
  `%return` outside a `%macro/%mend` block, because the helper now flags those
  patterns during preflight
- do not add redundant `%importallmacros_ue` calls inside pipeline-generated
  SAS scripts unless you are deliberately debugging macro bootstrap behavior

Helpful extras:

- `--dry-run`
  - print resolved session settings without connecting
- `--prompt-sas-oda-auth`
  - force credential refresh
- `KEEP_RENDERED_DEBUG_FILES=1`
  - preserve rendered runner inputs when the failure occurred inside a higher
    level plot wrapper
- `output.run.status.json`
  - live status sidecar for the current helper run
- `<output-prefix>/output.macro_bootstrap.log.txt`
  - bootstrap-only trace/log file for the global `~/Macros` autoload path
  - it is created as soon as macro bootstrap starts, so even a timeout should
    still leave a partial trace file behind

Quick AI Debug Ladder for `run_sas_codes_or_script_in_ODA.pl`
-------------------------------------------------------------

For future AI-driven debugging, start with the smallest possible probe and only
move to `%include` or plotting code after the lower layer succeeds.

1. login-only probe:

```bash
perl ./DiffGWASDeps/run_sas_codes_or_script_in_ODA.pl \
  --check-sas-oda-login-only
```

2. file-only probe:

```bash
perl ./DiffGWASDeps/run_sas_codes_or_script_in_ODA.pl \
  --output-prefix oda_file_probe \
  --dir4listing '~' \
  --file-info '~/importallmacros_ue.sas'
```

3. small upload/download round trip:

```bash
perl ./DiffGWASDeps/run_sas_codes_or_script_in_ODA.pl \
  --output-prefix oda_transfer_probe \
  --upload-file ./small_test.txt \
  --download-file '~/small_test.txt' \
  --download-local-path ./small_test.roundtrip.txt
```

4. minimal no-macro SAS submit:

```bash
perl ./DiffGWASDeps/run_sas_codes_or_script_in_ODA.pl \
  --output-prefix oda_code_probe \
  --code "%put HELLO_FROM_ODA;"
```

5. minimal HTML-producing SAS submit:

```bash
cat > codex_proc_print_smoke.sas <<'EOF'
proc print data=sashelp.class;
run;
EOF

perl ./DiffGWASDeps/run_sas_codes_or_script_in_ODA.pl \
  --output-prefix oda_proc_print_probe \
  --file codex_proc_print_smoke.sas
```

6. forced default `~/Macros` bootstrap timing probe:

```bash
cat > codex_put_smoke.sas <<'EOF'
%put HELLO_FROM_ODA;
EOF

SAS_ODA_AUTOLOAD_MACROS=1 \
perl ./DiffGWASDeps/run_sas_codes_or_script_in_ODA.pl \
  --output-prefix oda_macro_bootstrap_probe \
  --file codex_put_smoke.sas \
  --run-timeout-seconds 30
```

7. manual in-SAS `~/Macros` load timing probe:

```bash
cat > codex_manual_importallmacros_smoke.sas <<'EOF'
%let _pipeline_start=%sysfunc(datetime());
%let _home=%sysfunc(pathname(HOME));
%include "&_home/importallmacros_ue.sas";
%importallmacros_ue(MacroDir=&_home/Macros,fileRgx=.,verbose=0);
%let _pipeline_end=%sysfunc(datetime());
%put MACRO_LOAD_ELAPSED_SECONDS=%sysfunc(round(%sysevalf(&_pipeline_end-&_pipeline_start),0.01));
%put HELLO_AFTER_MACRO_LOAD;
EOF

SAS_ODA_AUTOLOAD_MACROS=0 \
perl ./DiffGWASDeps/run_sas_codes_or_script_in_ODA.pl \
  --output-prefix oda_manual_macro_probe \
  --file codex_manual_importallmacros_smoke.sas
```

How to read the new bootstrap diagnostics:

- `Upload step: macro bootstrap helper: importallmacros_ue.sas ...`
  - the tiny helper file is being uploaded, or it is being skipped because the
    remote copy already matches local size/timestamp
  - this is not the actual macro bootstrap submit
- `SAS ODA macro bootstrap started at ...`
  - the wrapper has entered the real global `~/Macros` autoload submit
- `output.run.status.json`
  - inspect `bootstrap_started_at`, `bootstrap_finished_at`,
    `bootstrap_elapsed_seconds`, `bootstrap_ok`, and `bootstrap_log_path`
- `output.macro_bootstrap.log.txt`
  - inspect this first when the run times out during macro bootstrap
  - if only `Bootstrap Start:` is filled and the file still says
    `Status: running`, the wrapper reached bootstrap entry but never got a
    completed `sess.submit(...)` return
- `output.html.info.txt`
  - inspect `=== Status Snapshot ===` and `=== Dependency Logs ===` together

Practical interpretation:

- if the manual in-SAS macro timing probe is fast but the forced default
  bootstrap probe stalls, the problem is in the helper bootstrap path rather
  than in the `~/Macros` library itself
- if `%put HELLO_FROM_ODA;` fails while macro autoload is skipped, fix the base
  SAS ODA submit path before touching macro bootstrap logic
- when debugging from PowerShell on Windows, prefer `--file` for multi-token
  SAS code because quoting through PowerShell into Cygwin can silently truncate
  inline `--code` payloads
- `SAS_ODA_RUN_TIMEOUT_SECONDS` and `SAS_ODA_RUN_TIMEOUT_GRACE_SECONDS`
  - keep failed probes short and reproducible

## Plot Types

- Genome-wide Manhattan
  Uses standardized differential P values plus per-GWAS association P tracks.
- Local top-hit Manhattan
  Selects lead loci and renders focused multi-track local views.
- Local GTF
  Adds a bottom gene track around the selected local region using a region-
  limited Gencode subset generated inside SAS ODA.

## Common-Association Top-Hit Mode

The pipeline supports a second local-hit selection mode focused on loci with
replicable single-GWAS association:

```bash
perl auto_prepare_and_run_diff_gwas.pl \
  --spec ./configs/your_spec.json \
  --step plot_local_manhattan \
  --get-common-associations
```

This mode keeps loci where:

- one GWAS provides the strongest association signal
- another GWAS shows at least nominal association
- both GWASs point in the same effect direction

Important selector details:

- `top_hit_dist_bp` is the total exclusion span, not the half-window. The
  selector internally prunes within `BP +/- 0.5 * top_hit_dist_bp`.
- The common-association selector now defaults to `top_hit_dist_bp=1e6`
  unless your spec overrides it.
- The local-top-hit wrappers no longer hard-cap the helper at `15` loci.
  Use `--top-hit-max-loci N` with either pipeline, `top_hit_max_loci` in the
  spec, or `TOP_HIT_MAX_LOCI` in the runner environment when you want an
  explicit cap; `0` means "no hard limit". Auto-generated specs now show
  `"top_hit_max_loci": 0` so the setting is easy to find.
- In the bundled PGC schizophrenia sex-stratified validation on
  2026-06-14, the shared-association verifier found `11,703` candidates at
  `COMMON_ASSOC_P < 5e-8` and retained `103` loci after MAF QC and
  `1e6`-span pruning. The earlier undercount came from an overly broad
  `1e8` pruning span plus a hidden wrapper cap of `15` loci.

## Local GTF Gene-Track Options

Local GTF plots are protein-coding-only by default. The plotting scripts build
a region-limited Gencode subset so local gene tracks can still be made more
informative even when the original SAS ODA gene table is sparse or uses a
different schema. If you want non-coding genes too, enable them explicitly in
the config/spec.

The local GTF wrappers now also prefer the in-repo plotting macro:

- `DiffGWASDeps/SNP_Local_Manhattan_With_GTF.sas`

instead of relying only on whatever copy may already exist inside SAS ODA.
This makes local GTF reruns more reproducible and gives the pipeline a single
versioned place to patch local-axis and label behavior.

For large windows, the local top-hit GTF path now pre-extracts the requested
Gencode region locally and uploads only that subset to SAS ODA. This avoids the
older failure mode where SAS `WORK` had to materialize an oversized GTF table
for the selected locus window.
For automatic signed-LD heatmaps from a merged wide table, the runner first
finishes the `prepare_top_hit_ld` stage and dispatches only the lead table
selected by PLINK2 with 1000 Genomes Phase 3. It never treats the unpruned
MAF/significance candidate list as independent loci. Lead windows that overlap
are grouped into one locus before SAS ODA is called. Each SAS ODA job uploads
only its tabix-extracted GWAS window and GTF subset; successful per-locus jobs
remove their remote inputs. A rerun reuses each completed per-locus PNG/HTML
only when its request key matches. Older results without a key are generated
once more.
For a multi-hit signed-LD run, the first locus that actually needs SAS ODA
uploads and verifies the five shared plotting macros. Later loci in that run
reuse those remote files without resending or rescanning them; each still
uploads its own tabix-extracted GWAS window and GTF subset. A cached plot does
not count as the first upload. The first successful locus also verifies the
`importallmacros_ue.sas` bootstrap helper; later loci skip its remote-file
check. Fresh SAS sessions still load their required global macro definitions,
so this avoids redundant transfers and preflights without assuming session
state persists between loci.
Plot reuse is evaluated for each stage separately. Changing local-GTF or LD
display options does not invalidate a completed genome-wide Manhattan plot,
and a missing output in one stage does not force later stages to rerun.
In the October 2026 AOA check, the old combined transfer contained 147
candidate windows and a 109.6 MB archive; the transfer stopped at 89% without
an established cause. A 5 Mb single-locus rerun for `rs12028518` transferred
2.4 MB, generated a nonempty PNG/HTML plot, and removed its remote inputs.
That uploaded subset is now gzip-compressed before transfer, and the SAS import
path reads it explicitly through:

```sas
filename gtfdata zip "~/local_gtf_subset_*.tsv.gz" gzip;
```

The local SNP/GTF plotting path now also separates:

- gene-search expansion distance
- final displayed x-axis bounds

For local GTF plots, the displayed x-axis is now forced back to the observed
association-signal span from the uploaded GWAS subset, so a large gene-search
window no longer causes the final chr axis to start at `0` just because the
expanded gene-track window crosses the chromosome start.

The local GTF wrapper is also more resilient for long SAS ODA runs:

- it defaults to one-shot ODA submits instead of relying on the slower local
  persistent-session relay
- if the first submit returns an incomplete control-plane result, it retries
  once automatically
- if SASPy does not return its own HTML artifact, the wrapper still downloads
  the plot's remote HTML5 file and extracts its embedded PNG
- the wrapper writes a compact figure-first HTML page referencing that PNG;
  raw SAS HTML is a recovery input and the final `.sasraw.html` sidecar is
  removed

For signed-LD local GTF top hits, the pipeline submits one merged genomic locus
per SAS ODA job. Non-overlapping lead loci remain separate and resumable.
Each successful HTML/PNG pair receives a request checksum. If ODA disconnects,
rerun the same command; the dispatcher verifies completed plots, skips those
SNPs, and starts with the first unfinished hit. It writes
`<plot-stem>.progress.json` after each hit with `complete`, `remaining`, and
per-SNP status, plus `<plot-stem>.partial.html` linking plots finished so far.
The normal `<plot-stem>.html` index appears only after all hits complete.
On Windows, a viewer or file scanner can briefly lock the partial index.
The dispatcher retries its replacement, then warns and continues plotting if
that optional status page remains locked. HTML/PNG outputs and request
checksums still control reuse; a partial-index write failure does not mean a
SAS job failed.
Plot checksums use the GWAS inputs, plot configuration, LD cache, and SAS plot
source contents, so changing only the launcher or dispatcher does not repeat
finished plots. Changing a scientific plot input does rerender the affected
request. Older plots without a matching checksum are generated once under this
scheme. Explicit multiple-SNP signed-LD requests use the same resume path.
The outer automation leaves signed-LD request markers to the per-locus
dispatcher; writing a second parent key beside a single-locus HTML would
overwrite the matching key and rerender that locus on every run.
Within one invocation, shared SAS macros are uploaded and checked for the
first fresh hit, then reused for later hits; after a disconnect or a new
invocation, the first fresh hit verifies them again.

If a local GTF job stops with `WORK._TGT_POS_.DATA does not exist`,
`MARKERS_POS not resolved`, or `Missing numeric suffix on a numbered variable
list (u1-u)`, inspect the first error in `run_single_snp_with_gtf_*/output.html.info.txt`.
For AOA `rs72679403`, SAS formatted the expanded chromosome-4 lower bound in
scientific notation. A plain macro `%if` compared that bound as text and
excluded the target SNP from the GWAS region; the later spacing code then
received zero labels. The gene-range comparison now uses numeric `%sysevalf`,
and zero or one label skips the spacing adjustment. A 1 Mb SAS ODA rerun for
that SNP completed and produced a signed-LD PNG. Because this changes which
variants can appear in a locus plot, the scientific request checksum changes;
previous plots are rendered again on the next full batch run.

### SAS ODA local-GTF rendering and session loss

For this plot family, the SAS ODA wrappers open one `ODS HTML5` destination
with `image_dpi=150` by default and `bitmap_mode='inline'`. The spec field
`gtf_image_dpi` can change the resolution; lowering it may reduce raster
memory use but does not guarantee a large plot will finish. The wrappers skip the
`%OpenSVG_Printer` call inside `SNP_Local_Manhattan_With_GTF.sas` and the
additional `ODS HTML` destination inside
`Lattice_gscatter_over_bed_track.sas`. Standalone callers keep the original
printer behavior. The old ODA path rendered an extra 300-DPI PNG at
2968 × 3125 pixels and warned that the image size could exhaust Java memory.
The corrected 2.65 Mb AOA `rs12028518` run rendered one 150-DPI image at
1484 × 1562 pixels, with no SAS error or Java size warning. [SAS documents
the memory cost of higher-resolution graphics](https://documentation.sas.com/api/collections/pgmsascdc/9.4_3.5/docsets/grstatproc/content/grstatproc.pdf).

An HTML5-only local-GTF run may have **no separate PNG file on SAS ODA**.
Download the HTML and decode its embedded PNG, then verify both the saved PNG
and compact final HTML. Do not interpret an absent remote PNG path or the
low-level SASPy message `finished without a downloadable HTML artifact` as a
plot failure by itself; check the completion marker, run status, SAS log, and
the wrapper's final downloaded files. The latter message can describe SASPy's
own result while the plot HTML is still available for download.

After a completed SAS ODA run and verification of the downloaded plot files,
the runners remove their timestamped local `run_*` and paired `upload_*`
helper folders. Failed runs keep their run logs for diagnosis. Set
`KEEP_LOCAL_ODA_ARTIFACTS=1` (or `KEEP_RENDERED_DEBUG_FILES=1`) to retain the
folders from a successful run when debugging. The finished PNG, HTML, and
top-hit CSV remain in the pipeline work directory.

For a long run that ends with `No SAS process attached`, inspect
`run_single_snp_with_gtf_*/output.run.status.json` and
`output.html.info.txt`. If `failure_class=sas_oda_remote_session_termination`
and SAS returned no diagnostic log, WORK exhaustion, Java memory, and ODA
service failure remain possibilities rather than confirmed causes. Do not
repeat the identical large submit. Choose the smallest half-window that
contains the requested SNPs and rerun, or use the full-window gnuplot output.
For AOA `rs12028518`, half-windows of 1–5 Mb, including 4.5 Mb, completed,
while one 10 Mb attempt containing 69,807 variants lost its ODA session. A
separate 10 Mb run rendered but exposed an axis that extended past chr1's end;
the plotting macro now strips padding from the SAS chromosome value and quotes the
comma-separated chromosome-length list before applying the reference bound.
A small SAS ODA macro probe confirmed that chr1 now stops at 248,956,422 bp;
the full 10 Mb plot has not been rerun after that correction. These are
observed cases, not a universal size limit. Keep all SNPs in the chosen local
window; the nominal-`P < 0.05` filter is for
genome-wide Manhattan plots only.

An AOA `rs145760339` run illustrates why the status file matters. An older
auto-generated spec still requested a 5 Mb half-window. The SAS submit ended
with `No SAS process attached` and no definitive SAS log (helper exit `74`);
a later SASPy connection attempt printed `We failed in getConnection` and
`The application could not log on to the server`. Neither message confirms
WORK exhaustion or bad credentials as the original cause. The local gnuplot
fallback completed. A later `--check-sas-oda-login-only` probe succeeded, but
that establishes login availability only at probe time.

After regenerating the AOA spec with the current code, `local_gtf_window_bp`
was `1e6`. A targeted SAS ODA rerun extracted 8,284 GWAS rows from the
chr1:219888757-221888757 window and completed in about 4 minutes 10 seconds;
the PNG and HTML were verified and the per-locus remote inputs were deleted.
This successful smaller rerun does not establish why the earlier 5 Mb job lost
its session. Auto-generated specs written before the new default can retain
`5e6`; regenerate them or pass an explicit window override before a rerun:

```bash
# From the directory containing auto_prepare_and_run_diff_gwas.pl:
perl auto_prepare_and_run_diff_gwas.pl \
  --gwas-dir ../../AOA_GWAS_Data --generate-spec-only
perl auto_prepare_and_run_diff_gwas.pl \
  --spec configs/auto_AOA_GWAS_Data_diff_merged_from_dir.spec.json \
  --step plot_local_gtf --target-snps rs145760339 \
  --local-gtf-window-bp 1e6 --no-gnuplot-fallback-on-sas-failure
```

```bash
perl auto_prepare_and_run_diff_gwas.pl \
  --spec configs/your_spec.json --step plot_local_gtf \
  --target-snps rs12028518 --local-gtf-window-bp 2650000 --force
```

For explicit target SNPs, the wrapper first generates the requested MAF-filtered
target/top-hit CSV and uses that file as the authoritative region source for
GTF extraction. It does not run the genome-wide common-association verifier for
that request. This ordering prevents a one-locus request from scanning an
unrelated large verifier table.
An explicit `--target-snps rs2564978` local-GTF run writes a separate
`*_SAS_local_top_hits_with_gtf_target_rs2564978.html` and PNG. A multi-target
request receives a stable `*_targets_<digest>.html` index. These names keep
the completed automatic top-hit HTML index intact. For one-shot SAS ODA
downloads, the `Pipeline SAS connection lifecycle` block identifies the
subprocess ID, action, result, closure reason, and next local validation step;
normal closure after a download is not a plot failure. For a one-shot `--codes`
submission such as `proc print data=sashelp.class;run;`, SASPy's `SAS Connection
terminated` line means the pipeline called `endsas()` after capturing the
response. The lifecycle block now names that trigger and reports whether the
shutdown call returned normally, plus counts of `ERROR` and `WARNING` lines in
the returned SAS log. A normal shutdown is not evidence that SAS stopped the
job. If the returned SAS log contains `ERROR` lines, the lifecycle result
reports that separately from connection shutdown; inspect the saved SAS log
and status file for the program failure.

When two or more explicit target SNPs have overlapping SNP-centered windows on
the same chromosome, both the SAS ODA and gnuplot local-plot runners merge them
into one displayed locus and label every requested rsID in that plot. Overlap
is transitive: if window A overlaps B and B overlaps C, all three belong to one
locus even when A does not overlap C directly. For example, with a `1e6`
half-window, `rs2070788` (chr21:41470061) and `rs383510` (chr21:41486440) are
rendered together rather than as two nearly identical figures. The first
requested or most-significant lead remains the named LD reference, and the
displayed half-window expands enough to contain the union of all member SNP
windows. A previously
generated target CSV is reused only after its SNPs, coordinates, optional gene
overrides, and freshness relative to the compact GWAS subset are validated.
Targets on different chromosomes or in nonoverlapping windows produce separate
plots. Their index lists the chromosome and target-coordinate range beside
each plot link, so a figure with two labels is identifiable within a larger
four-target request.

High-LD marker overlays are disabled by default because dense proxies can
obscure association points in a wide locus. Enable them only when requested:

```bash
perl auto_prepare_and_run_diff_gwas.pl \
  --spec configs/your_spec.json \
  --target-snps rs2070788,rs383510 \
  --step plot_local_gtf \
  --highlight-high-ld-snps \
  --ld-population EUR \
  --ld-r2-threshold 0.8 \
  --ld-marker-symbol diamond \
  --ld-marker-color '#6A0DAD'
```

The gnuplot entry point accepts the same highlighting, population, threshold,
symbol, and color controls. Supplying `--ld-snps` explicitly also enables the
overlay. Supported symbols are `star`, `plus`, `cross`, `circle`, `square`,
`triangle`, and `diamond`; colors may be named colors or `#RRGGBB`. When the
configured phased 1000 Genomes reference is available, both plotters calculate
local LD directly with PLINK2 and persist a compact normalized cache. HaploReg4
is queried only as a backup when the local genotype reference is unavailable.
In gnuplot `heatmap` and `both` modes, PLINK2 is requested with minimum r² 0,
so every estimable pair in the configured window is retained for coloring.
`--ld-r2-threshold` controls only the optional high-LD marker symbols; it does
not remove lower-r² values from the color map. The normalized sidecar and plot
manifest record the complete available row count and a provenance signature.

The gnuplot local Manhattan and `local_gtf` plots default to a signed-LD
heatmap when Z scores and LD values are available. For GRCh38/hg38
GWAS it downloads the matching chromosome from the official
[PLINK2 1000 Genomes Phase 3 resources](https://www.cog-genomics.org/plink/2.0/resources)
on first use; GRCh37/hg19 GWAS use the configured hg19 panel. It calculates
phased r2 against each plotted target SNP. Downloaded reference files and the
PLINK2 binary are cached locally and excluded from Git. Use
`--ld-display-mode none` to turn off the gnuplot heatmap, or `both` to add
LD markers. Both local plot families color each point by `r² × sign(Z)` on a
diverging scale from -1 to 1. A
SAS ODA `plot_local_gtf` run with explicit target SNPs also defaults to the
signed-LD heatmap when no LD display mode is set. For a merged-wide GWAS, it sorts and
tabix-indexes the wide table once, reuses that index on later runs, and
extracts the full local SNP window before applying 1KG Phase 3 PLINK2 LD.
The local window retains nonsignificant SNPs. On hg38, the build-matched
chromosome reference and LD cache are prepared automatically. For example:

```bash
perl auto_prepare_and_run_diff_gwas.pl \
  --gwas-dir AOA_GWAS_Data \
  --step plot_local_gtf \
  --target-snps rs75761054 \
  --local-gtf-window-bp 500000
```

Set `--local-ld-display-mode none` to disable the SAS heatmap explicitly.
With targets in multiple nonoverlapping loci, SAS creates a separate indexed
local window, LD reference, and signed colorbar for each locus.

For an explicit LocusZoom-like LD view in SAS ODA, request
`--local-ld-display-mode heatmap`.
The pipeline carries phased PLINK2 r2 values into both SAS ODA and gnuplot
local Manhattan/GTF renderers. Heatmap mode plots `r2 * sign(Z)` on a
diverging scale from -1 through 0 to 1. Negative values mean a negative GWAS
Z score, positive values mean a positive Z score, and the absolute value is
the PLINK2 LD r2. Each locus is calculated against its own target SNP. A
multi-locus SAS run builds one audited cache containing separate `query_snp`
rows for every target. The reference panel and build are recorded in the LD
cache. For example:

```bash
perl auto_prepare_and_run_diff_gwas.pl \
  --spec configs/your_spec.json \
  --target-snps rs185665940,rs10166057,rs4852780 \
  --step plot_local_gtf \
  --local-gtf-window-bp 650000 \
  --local-gtf-fig-width 1500 \
  --local-gtf-fig-height 1395 \
  --local-ld-display-mode heatmap \
  --local-ld-reference-snp rs10166057 \
  --local-ld-population MAJOR4 \
  --local-ld-r2-threshold 0
```

The equivalent local renderer is:

```bash
perl auto_prepare_and_run_diff_gwas_with_gnuplot.pl \
  --spec configs/your_spec.json \
  --target-snps rs185665940,rs10166057,rs4852780 \
  --step plot_local_gtf \
  --local-gtf-window-bp 650000 \
  --local-gtf-fig-width 1500 \
  --local-gtf-fig-height 1395 \
  --ld-display-mode heatmap \
  --ld-reference-snp rs10166057 \
  --ld-population MAJOR4 \
  --ld-r2-threshold 0
```

When `--target-snps` is supplied and only `local_manhattan` and/or `local_gtf`
is requested, both the SAS ODA driver and the gnuplot wrapper skip the
genome-wide plotting-wide table. They generate the runner configuration, reuse
or create the sorted BGZF/Tabix long-GWAS cache, and query only the requested
intervals. The SAS ODA runners upload the resulting compact locus table instead
of the genome-wide table. Successful extraction reports `REGION_QUERY_MODE
tabix`; GTF extraction reports `GTF_ACCESS_MODE TABIX`. The full plotting-wide
table is still required for genome-wide Manhattan plots, forest plots, and
automatic top-hit selection because those operations must inspect genome-wide
results.

Cached GTF indexes are validated with the active `tabix` executable before
reuse. If an index is corrupt or incompatible, the local plot runner repairs it
automatically and then continues with the indexed interval query.
On Cygwin, paths passed to native Windows `tabix` binaries are converted to
Windows form before long-GWAS and GTF index checks or region queries.
For explicit local Manhattan targets, previously generated locus manifests are
also reused as SNP coordinate hints. This avoids rescanning the long GWAS merely
to translate an rsID into a chromosome and base-pair position before the Tabix
interval query.

`MAJOR4` expands to `EUR,AFR,AMR,EAS`. The default r2 threshold is zero for
local LD, so every estimable query-to-variant pair in the PLINK2 window is
available to the colormap.

`--local-gtf-window-bp` restricts the local GTF half-window around each
requested SNP. Overlapping SNP-centered intervals are merged into one shared
locus. In this three-SNP example, the panel is centered on the first SNP;
650,000 bp is the smallest rounded half-window that includes all three SNPs
while substantially reducing the displayed region and the number of genes in
the lower track.
The value must be positive. Both entry points print the effective half-window
and maximum total span before rendering, so the restriction is visible in the
run log. It controls only `plot_local_gtf`; use
`--local-manhattan-window-bp` for the separate local-Manhattan plot family.

New specs and bundled configs default the local-GTF half-window to 1,000,000
bp; the separate local-Manhattan window is unchanged. When the configured
local-GTF half-window exceeds 5,000,000 bp (a total displayed span
of more than approximately 10 Mb), both entry points print a performance
warning with the potential SAS ODA helper failure codes. Helper exit `73`
identifies explicit space exhaustion; helper exit `74` identifies a remote
session termination whose server-side cause is unconfirmed. On failure, the
code is also saved in `output.run.status.json` and its non-retryable failure
marker. The warning alone does not change the exit status. Large intervals
require more association and GTF records and can substantially increase SAS
ODA upload size, memory use, and rendering time. For fast local-GTF plots, use
the smallest half-window that contains the requested variants.

For explicit `--target-snps` runs, the compact top-hit CSV no longer scans the
entire GENCODE file merely to fill missing nearest-gene labels; the plotted gene
track still comes from the interval-specific GTF subset. Supply
`--target-snp-genes rs1:GENE1,rs2:GENE2` when explicit SNP-to-gene labels are
required in the target CSV.

All SAS ODA and gnuplot entry points accept the same publication-sizing
interface. `--figure-width` and `--figure-height` apply to every requested
plot; the following plot-specific options take precedence:

- `--manhattan-fig-width` and `--manhattan-fig-height`
- `--local-manhattan-fig-width` and `--local-manhattan-fig-height`
- `--local-gtf-fig-width` and `--local-gtf-fig-height`
- `--forest-fig-width` and `--forest-fig-height`

Dimensions are pixels in the range 200–10,000. In the gnuplot wrapper,
`--force` now regenerates plot artifacts while reusing a valid upstream wide
table; use the separate `--force-upstream` only when that large table must also
be rebuilt.

Genome-wide differential Manhattan panels use the directly calculated raw
`PREFIX_DIFF_P` columns by default. This is explicit in generated runner files
as `MANHATTAN_DIFFERENTIAL_P_MODE=RAW` and can be set in a spec with
`"manhattan_differential_p_mode": "raw"`. The command-line equivalent for
both SAS ODA and gnuplot is `--manhattan-differential-p-mode raw`.
`standardized` is available only to reproduce legacy visualizations; top-hit
selection and inferential thresholds continue to use raw differential P
values in either plotting mode.

Gnuplot genome-wide Manhattan figures draw a `P = 5e-8` reference line in
every displayed track. The reference is independent of the top-hit selection
cutoff. A runner config can override it with `MANHATTAN_REFERENCE_P`; direct
calls to `pdl_gnuplot_manhattan.pl` can use `--sig`.
Both the SAS ODA and gnuplot entry points accept `--manhattan-top-logp N` to
draw any larger `-log10(P)` value at `N` in each genome-wide track. The default
is `8`; `N` must be an integer of at least `8` so the reference line remains
visible. The same setting can be saved as `"manhattan_top_logp": 10` in a
comparison spec. It does not change local plot caps or top-hit selection.

To show standardized differential P beside the raw differential and cohort
tracks in genome-wide Manhattan, local Manhattan, and local GTF plots, pass
`--standardized-p-tracks` to either pipeline entry point. It is off by default;
`--no-standardized-p-tracks` turns it off explicitly. This changes displayed
tracks, not top-hit selection. The added track has ID `PREFIX_STD_P`, so the
existing track order and exclusion options can place or remove it separately.

Local top-hit selection can use standardized differential P instead of raw
differential P by passing `--top-hit-differential-p-mode standardized` to either
pipeline, or by setting `"top_hit_differential_p_mode": "standardized"` in the
comparison spec. The cutoff still comes from `top_hit_signal_thrshd` (for
example, `"1e-5"`). The default mode is `raw`. This selection setting applies
to local Manhattan, local GTF, and forest top-hit discovery; it does not change
the displayed tracks or genomewide Manhattan filtering. Standardized
differential P is derived for visualization, so thresholds on it are exploratory
and should not be interpreted as calibrated association significance. Explicit
`--target-snps` bypasses automatic top-hit discovery.

For automatic SAS combined local Manhattan plots using the default
`PLINK2_1KG` LD source, the runner now clumps candidates locally with the
build-matched 1KG panel and uploads only selected leads to SAS ODA. The full
candidate CSV and local LD audit remain in the local cache, so a rerun can
reuse the clumping result. An `UNRESOLVED_NO_LD` audit entry means the reference
panel could not estimate LD for that variant. For a nearby pair lacking jointly
estimable LD, the stronger P-value hit is kept and the other is marked
`PRUNED_DISTANCE_FALLBACK` in the audit. The fallback uses `top_hit_dist_bp`
(default 1 Mb total span); a measured low LD r2 still permits close leads.
Set `top_hit_max_loci` in the spec
when the unrestricted lead count is too large for one combined plot.

The default remains `none`; no LD query or overlay is performed unless the
user requests `markers`, `heatmap`, or `both`. Explicit proxy lists can supply
values with `--local-ld-r2-values rs1:0.92,rs2:0.81`. The gnuplot equivalent is
`--ld-r2-values`, and its inset palette can be changed with a comma-separated
`--ld-heatmap-colors` list of `#RRGGBB` values.

`DiffGWASDeps/extract_gencode_gtf_subset.pl` requires indexed extraction by
default. It locates platform-native `tabix` and `bgzip` in `local/bin/` or
`PATH`, builds a sorted BGZF GTF plus `.tbi` once when needed,
and queries only the merged target regions. Use `--no-use-tabix` only as an
explicit slow compatibility fallback. The exact overlap is still checked by
the extractor after the tabix GFF query, so an additional bedtools pass is not
needed for a single indexed locus.

Local-GTF output reuse is request-aware. The automation stores an MD5 request
key beside the final HTML and reuses an existing result only when the current
runner configuration and target-specific output match that key. Changing
`--target-snps`, `--target-snp-genes`, or another rendered runner setting now
reruns `plot_local_gtf` without requiring `--force`.

The SAS ODA plotting wrappers now use the same timeout/retry pattern across:

- `DiffGWASDeps/run_sas_oda_local_top_hits_with_gtf_download_html.sh`
- `DiffGWASDeps/run_sas_oda_local_top_hits_manhattan_download_png.sh`
- `DiffGWASDeps/run_sas_oda_single_snp_with_gtf_download_html.sh`

Shared wrapper controls:

- `ODA_HELPER_TIMEOUT_SECONDS`
- `ODA_HELPER_TIMEOUT_GRACE_SECONDS`
- `ODA_DATA_UPLOAD_TIMEOUT_SECONDS` overrides the timeout for a large GWAS
  upload. When it is unset, the local Manhattan and local-GTF wrappers compute
  a size-aware timeout as `ODA_UPLOAD_TIMEOUT_BASE_SECONDS` (default 300)
  plus `ODA_UPLOAD_TIMEOUT_SECONDS_PER_MB` (default 10) for every MiB. This
  prevents the Cygwin 300-second metadata timeout from terminating a healthy
  large SAS ODA upload near completion.

On Cygwin, the local Manhattan wrapper uses an atomic directory lock instead
of `flock`. A timed-out SASPy/Java descendant can inherit an open `flock` file
descriptor and keep the pipeline locked after the wrapper exits. The directory
lock records its owning PID, cannot be inherited as a descriptor, and removes
itself on normal exit; a later run also reclaims it when the owner is gone.

Stage-specific submit controls:

- local top-hit GTF:
  - `GTF_SUBMIT_TIMEOUT_SECONDS`
  - `GTF_SUBMIT_TIMEOUT_GRACE_SECONDS`
  - `GTF_SUBMIT_MAX_ATTEMPTS`
- local top-hit Manhattan:
  - `LOCAL_MH_SUBMIT_TIMEOUT_SECONDS`
  - `LOCAL_MH_SUBMIT_TIMEOUT_GRACE_SECONDS`
  - `LOCAL_MH_SUBMIT_MAX_ATTEMPTS`
- single-SNP local GTF:
  - `SINGLE_SNP_GTF_SUBMIT_TIMEOUT_SECONDS`
  - `SINGLE_SNP_GTF_SUBMIT_TIMEOUT_GRACE_SECONDS`
  - `SINGLE_SNP_GTF_SUBMIT_MAX_ATTEMPTS`

These wrappers now fail fast or retry when SAS ODA stalls during:

- upload/download/list/file-info helper calls
- the actual SAS submit

Local GTF tracks are protein-coding-only by default:

```bash
perl auto_prepare_and_run_diff_gwas.pl \
  --spec ./configs/your_spec.json \
  --step plot_local_gtf
```

If you explicitly want non-coding genes too, set it in the spec:

```json
{
  "include_non_protein_coding_genes_in_local_gtf": 1
}
```

When a locus has many overlapping genes, the local GTF stage now keeps the
figure width and height unchanged and instead slightly increases the lower
gene-track share by auto-tuning the SAS `pct4neg_y` ratio.

The current SAS local-GTF wrappers now start from the same larger lower-track
base before that auto-tuning runs:

- `DiffGWASDeps/run_sas_oda_local_top_hits_with_gtf_download_html.sh`
- `DiffGWASDeps/run_sas_oda_single_snp_with_gtf_download_html.sh`

Both wrappers now default `GTF_PCT4NEG_Y` to `1.4`, which keeps the bottom
gene/exon track visibly larger in manuscript-scale figures and one-locus debug
reruns alike.

The default local-GTF half-window is 250 kb (about 500 kb total span) for both
auto-generated runs and direct SAS ODA single-locus runs. Existing explicit
`local_gtf_window_bp` settings and `--local-gtf-window-bp` overrides take
precedence; the local Manhattan window remains separate.

Use a dedicated local-GTF window without changing the local Manhattan window:

```bash
perl auto_prepare_and_run_diff_gwas.pl \
  --spec ./configs/your_spec.json \
  --step plot_local_gtf \
  --local-gtf-window-bp 5e6
```

`local_gtf_window_bp` now controls two things together:

- the genomic half-window used to extract the local GTF subset
- the actual displayed x-axis half-window passed into the final
  `SNP_Local_Manhattan_With_GTF` call

For a single centered local-GTF window, the direct SAS ODA wrapper now also
supports labeling multiple SNPs on top of that same locus without changing the
window center. In that mode:

- `TARGET_SNP` still defines the centered window and the extracted local GWAS
  subset
- `GTF_LABEL_SNPS` supplies one or more comma-separated rsIDs to annotate
  within that same plot
- this is useful when several inquiry SNPs fall in one shared locus and you
  want one figure centered on the lead SNP rather than one panel per target

Example:

```bash
TARGET_SNP=rs185665940 \
LOCAL_WINDOW_BP=1e6 \
GTF_LABEL_SNPS=rs4852780,rs185665940,rs10166057 \
RUNNER_CONFIG_JSON=./configs/auto_PGC_SCZ_female_vs_male_diff_effects_runner.json \
./DiffGWASDeps/run_sas_oda_single_snp_with_gtf_download_html.sh
```

The higher-level automation wrapper still supports the batched local-GTF path
through `--target-snps rs123` plus
`--local-gtf-label-snps rs123,rs456,rs789`.

The older batched GTF macro can keep three or fewer labels horizontal with
`auto_rotate2zero=1`. For signed-LD target plots, `plan_local_gtf_labels.pl`
estimates the width of every rsID at the configured font size, spreads labels
within the visible locus, and keeps them horizontal only when they fit without
overlap after spacing. It uses balanced block adjustments, similar to
`my_spaceAdjust`, and restores each adjusted position to its SNP by name.
It plans vertical labels only when the total horizontal text width and gaps
cannot fit. It passes the adjusted label positions to SAS; the GWAS and LD
marker coordinates stay at their true genomic positions. The four chr21 targets
`rs2070788,rs383510,rs462687,rs429442` stay horizontal even though their
labels need long leader lines; eight long labels that exceed the available
width rotate. Use `--local-gtf-label-layout horizontal` or
`vertical` to override the automatic choice, and
`--local-gtf-label-font-size 12` (or spec key
`local_gtf_label_font_size`) when changing the label font. The planner also
sets the top headroom from the chosen text height and centers labels within
that space. Four CD55-region targets within 31 bp also fit horizontally after
spacing; longer or more numerous labels rotate when their combined width
exceeds the plot. If Perl cannot plan a locus, the uploaded
`Plan_Local_GTF_Target_Labels.sas` macro makes the same decision from the
compact GWAS rows in SAS ODA. To exercise that fallback deliberately during
debugging, set `GTF_LABEL_PLAN_BACKEND=sas` for one run.

The direct single-SNP extractor now also records target-row diagnostics in the
emitted manifest, including whether the target row survived and which prefix
blocks were actually present, for example:

- `target_row_found_in_window=1`
- `target_row_groups_present=ALL,EUR`
- `target_row_groups_missing=ASN`

That matters for sparse loci: a single-SNP local GTF rerun can still be valid
even when one ancestry / pair block is blank in the wide row, as long as the
target SNP itself is present and centered correctly.

So if you request `--local-gtf-window-bp 1e9`, the final local GTF plot is
expected to render approximately `+/-1e9 bp` around the selected top hit,
rather than silently staying near the older default display distance.

For SAS ODA, choose the smallest half-window containing the requested SNPs
before increasing the span. Even a 10 Mb half-window disconnected in one AOA
test, so a `1e8` or `1e9` stress test is not a good first rerun. See
[SAS ODA local-GTF rendering and session loss](#sas-oda-local-gtf-rendering-and-session-loss)
for a tested smaller-window example and failure checks.

Genome-wide track labels have separate controls in both entry points:
`--manhattan-gwas-label-size 4 --manhattan-gwas-label-halo-size 4`.
Both default to `4`. Persist them as `manhattan_gwas_label_size` and
`manhattan_gwas_label_halo_size` in the comparison spec, or use the environment
variables `MANHATTAN_GWAS_LABEL_SIZE` and `MANHATTAN_GWAS_LABEL_HALO_SIZE`.
Command-line values override environment values, which override the spec.
SAS uses graph-percent label sizes; gnuplot converts the same percentage of
image height to font points and draws a white background under the label.
Changing either parameter automatically refreshes the genome-wide plot cache.
These controls do not change local-plot labels.

## Local Manhattan Layout Controls

Local top-hit Manhattan panels now support manual label-placement overrides for
cases where SNP-gene labels are hard to optimize automatically.
The combined SAS panels now use the same physical x-axis span of
`2 * local_window_bp` around each hit. Near chromosome ends the window shifts
inward, so its displayed width is preserved without extending past the
chromosome. Panel labels and separator lines use fixed panel centers and
boundaries. Gnuplot locus plots use the same bounded-window rule.
When the final SAS batch contains fewer loci, its image width shrinks while
preserving the horizontal pixel width per locus and the scatter-point size.
The HTML wrapper scales all batches together, so a two-window final batch
does not stretch to the width of a fifteen-window batch. A single batch still
uses the requested figure width.

Available CLI overrides:

- `--local-max-hits-per-fig N`
  Sets the requested maximum number of local top-hit columns per figure. The
  pipeline now allows up to `30` columns per panel.
- `--local-manhattan-angle4xaxis-label N`
  Rotates the SNP-gene x-axis labels.
- `--local-manhattan-xgrp-y-pos N`
  Moves the SNP-gene label row vertically.
- `--local-manhattan-yoffset-top N`
  Adjusts the label offset for the upper local track.
- `--local-manhattan-yoffset-bottom N`
  Adjusts the label offset for the lower local track.
- `--local-manhattan-fontsize N`
  Changes local SNP-gene label font size.
- `--local-manhattan-y-axis-label-size N`
  Changes local Manhattan y-axis title size.
- `--local-manhattan-y-axis-value-size N`
  Changes local Manhattan y-axis tick-label size.

Example rerun with manual label tuning:

```bash
perl auto_prepare_and_run_diff_gwas.pl \
  --spec ./configs/your_spec.json \
  --step plot_local_manhattan \
  --local-max-hits-per-fig 30 \
  --local-manhattan-xgrp-y-pos -2.5 \
  --local-manhattan-yoffset-top 14 \
  --local-manhattan-yoffset-bottom 0.5 \
  --local-manhattan-angle4xaxis-label 60 \
  --local-manhattan-fontsize 3.0
```

The same values can be stored in the spec JSON:

```json
{
  "local_max_hits_per_fig": 30,
  "local_manhattan_xgrp_y_pos": "-2.5",
  "local_manhattan_yoffset_top": "14",
  "local_manhattan_yoffset_bottom": "0.5",
  "local_manhattan_angle4xaxis_label": "60",
  "local_manhattan_fontsize": "3.0",
  "local_manhattan_y_axis_label_size": "2.8",
  "local_manhattan_y_axis_value_size": "2.2"
}
```

## SAS ODA Strategy

This project intentionally keeps most heavy GWAS processing local and reserves
SAS ODA for compact plotting inputs. That reduces upload time, avoids oversized
remote jobs, and makes reruns more practical.

The automation layer can also reuse one shared wide-format plotting subset
across multiple plot stages in the same run. When `keep_remote_plot_data` is
enabled in the spec, later reruns can skip re-uploading the same large plot
input file.

For SAS local-Manhattan reruns with `target_snps`, the wrapper is now more
aggressive about staying compact:

- it can build a union local-window wide subset directly from `SOURCE_LONG_GZ`
  using `extract_single_snp_wide_diff_gwas.pl`
- it caches that compact subset under `cache/local_manhattan_reuse/`
- it uploads the compact target-window subset instead of the full wide plot
  input whenever that targeted path is available

This is especially helpful when the default wide plot input is hundreds of
megabytes and the run only needs a few local target SNP windows.

For local GTF plots, the safer default is now intentionally stricter than the
local Manhattan default:

- `local_max_hits_per_fig` continues to control local Manhattan batching
- `local_gtf_max_hits_per_fig` defaults to `1`
- if you set `--local-max-hits-per-fig N`, that explicit CLI override still
  applies to both local Manhattan and local GTF reruns
- if you want a local-GTF-only override in JSON without changing local
  Manhattan batching, use:

```json
{
  "local_gtf_max_hits_per_fig": 1
}
```

The local GTF shell runner now also auto-scales the default
`GTF_DESIGN_HEIGHT` from the number of stacked scatter tracks in
`GTF_ASSOC_PVARS`. If you leave `GTF_DESIGN_HEIGHT` unset, taller multi-track
plots get a modest height increase automatically; explicit user height settings
still win.

For the current manuscript-style local-GTF reruns, both SAS wrappers also now
share a practical baseline height of `1000` pixels before any explicit user
override. In other words, the default single-SNP and batched local-GTF paths
now start from the same larger canvas plus the same larger bottom gene-track
share, which produces more readable nearby-gene labels in the final PNGs.

For top SNP labels in the local GTF headroom, keep these two SAS macro
parameters in mind:

- `Yoffset4textlabels=2.5`
  Controls the SNP-label position within the top headroom. It moves the target
  SNP labels up or down in y-axis-value units, and the default `2.5` works for
  many cases.
- `yoffset4max_drawmarkersontop=0.15`
  Controls the height of the top headroom itself when SNP labels are drawn on
  top. In that mode, it overrides the normal `yaxis_offset4max` path and is
  internally adjusted again from the number of scatter tracks before the final
  `offsetmax` is assigned to the y-axis.

Important caveats:

- `Yoffset4textlabels` is also auto-tuned internally, so in very small label
  sets manual changes may appear weaker than expected.
- with `auto_rotate2zero=1` in the older batched macro, one to three top SNP
  labels stay horizontal; the single-SNP signed-LD runner uses `0` so its
  chosen vertical layout is preserved.
- if one to three top SNP labels still do not sit in the middle of the
  headroom, the lower-level fallback is to edit the small-label branch inside
  `Lattice_gscatter_over_bed_track.sas` near the `1000/&track_height` ratio
  and rerun the local GTF script for validation.

The SAS local-Manhattan shell runner is now also more informative when a step
fails before SAS submission:

- the outer automation wrapper captures shell-wrapper stderr
- it now reports the latest likely local log path, such as
  `run_local_hits_manhattan_png_*/output.html.info.txt`
- mid-upload failures are therefore easier to distinguish from SAS macro or ODA
  submit failures

## Local GTF Overflow Debugging

## Local PLINK2 LD Reference

The HaploReg resolver is an optional fallback when a local genotype panel is
unavailable. For a heatmap, the resolver requests threshold 0 and uses every
numeric r² value returned by HaploReg4. A persistent response is accepted as
complete only when its `cache_min_r2` metadata covers that request; otherwise
the query is refreshed. HaploReg4 may still omit variants that its service does
not report, so the build-matched local PLINK2 reference is the reproducible
source for complete estimable window-wide LD.

### Regression-prevention rule: colors and markers are separate datasets

The heatmap color map must retain all estimable r² values from 0 through 1.
The marker threshold is applied only when deciding which points receive the
star, diamond, or other marker. Do not pass the marker threshold to PLINK2 as
`--ld-window-r2` when producing a heatmap, and do not treat every row in the
R² sidecar as a high-LD marker. The gnuplot wrapper now creates a threshold-0
cache for heatmap modes, writes every non-reference pair to the sidecar, and
stores thresholded marker status in a separate `IS_MARKER` field. This also
avoids operating-system command-length limits at permissive thresholds.

The focused Perl regression test includes one proxy below the marker threshold
and one above it. It verifies that both receive their R² color while only the
second receives a marker:

```bash
perl DiffGWASDeps/test_ld_heatmap_rendering.pl
```

### Regression-prevention rule: one LD reference per plotted locus

A signed-LD heatmap has meaning only when every displayed r² value is measured
against one named reference SNP. For a list of target SNPs requested in one
SAS plotting step, the runner must therefore:

1. choose one explicit LD reference for each plotted locus;
2. run PLINK2 once for each reference;
3. retain that reference in `GTF_LD_REFERENCE_SNP`; and
4. calculate each panel's color as `r² * sign(Z)`, with a fixed range from
   `-1` through `0` to `1`.

Do not merge LD rows calculated from several query SNPs into one heatmap and
then clear the reference name. A value in that union no longer answers the
question "LD to which variant?" and can silently change the scientific meaning
of the color scale. The SAS automation therefore runs the single-target GTF
runner once per non-overlapping locus when heatmap mode and direct PLINK2 LD
are used. For an explicit `--target-snps` request, nearby targets are all
labeled in the same plot. A Perl layout planner adjusts their label positions
and selects horizontal or vertical text according to label widths and spacing.
The first input target is the LD reference unless `--local-ld-reference-snp`
names another target in that locus. The top headroom scales with the longest
vertical label, so short rsIDs do not reserve excess space. For automatically
selected genomewide top hits, a merged region labels only its lead with the
smallest available association P value; that lead is also its LD reference.
Separate loci retain their own LD
cache, reference label, signed colorbar, and adjacent gene track.

This command is the real-data regression check for the overlapping
`rs2070788`/`rs383510` locus:

```bash
perl auto_prepare_and_run_diff_gwas.pl \
  --spec configs/spec_pgc_scz_sex_common_automation.json \
  --target-snps rs2070788,rs383510 \
  --step plot_local_gtf \
  --local-ld-display-mode heatmap \
  --local-ld-population EUR \
  --local-ld-r2-threshold 0.2
```

The expected run produces one SAS PNG containing both labeled targets because
their 1 Mb windows overlap. The uploaded GWAS subset must contain numeric
`LD_R2`; the `rs2070788` reference row must have `LD_R2=1`; and the PNG must
show a signed colorbar titled for that reference, with limits `-1` and `1`.
Run the focused Perl contract and dispatch tests before submission:

```bash
perl DiffGWASDeps/test_ld_heatmap_contract.pl
perl install/test_auto_signed_ld_gtf_dispatch.pl
```

For complete window-wide LD, use the repository helper
`DiffGWASDeps/resolve_plink2_local_ld.pl` with a local PLINK2 1000 Genomes
fileset. It runs `--r2-phased` by default (or `--unphased` for dosage
correlation), applies the requested chromosome/window, and with `--min-r2 0`
retains every estimable pair for a heatmap. It
emits the same normalized `query_snp/proxy_snp/proxy_r2` format consumed by
the plotting pipeline:

```bash
perl DiffGWASDeps/resolve_plink2_local_ld.pl \
  --query-snp rs185665940 \
  --pfile /data/1kg/chr2_phase3 \
  --chr 2 --from-bp 71269028 --to-bp 73269028 \
  --window-kb 20000 --min-r2 0.1 \
  --output cache/plink2_ld/rs185665940_chr2.tsv
```

The [PLINK2 resource page](https://www.cog-genomics.org/plink/2.0/resources)
provides phased 1000 Genomes Phase 3 `.pgen`, `.pvar`, and `.psam` files in
GRCh37/hg19 and GRCh38/hg38, including chromosome-split downloads. The
`.pgen.zst` file must be decompressed before use; `.pvar.zst` can be read with
PLINK2's `vzs` modifier. Keep the reference build aligned with the GWAS. The
gnuplot GTF runner prepares the requested hg38 chromosome automatically;
`DiffGWASDeps/prepare_plink2_1kg_hg38_chr.pl --chr 1 --output-dir cache/plink2_1kg_hg38`
also prepares it independently. The downloaded genotype files are not
committed.
On Cygwin, the preparer passes Windows paths to native `plink2.exe` when
decompressing `.pgen.zst`. If an older run stopped with `Failed to open
/cygdrive/.../chrN_hg38.pgen.zst` even though that archive exists, rerun the
same pipeline command after updating the repository. The existing archive is
reused, and matching completed local-GTF plots are skipped by the per-locus
resume checks.
For chromosome X loci, indexed GWAS rows may retain `CHR=X` while the
plotting macros and GTF subset use numeric chromosome `23`. The single-locus
SAS upload converts X to 23 before plotting, and the local LD runner selects the
`chrX_hg38` PLINK2 panel even when a locus manifest reports 23. A `.psam`
error against `chr23_hg38` or missing numeric `CHR` values in a SAS log
indicates an older checkout; update it and rerun the same command to resume
the unfinished loci.

The public real-GWAS test accepts the same reference explicitly:

```bash
perl install/run_public_sex_gwas.pl \
  --output-dir public_gwas_demo/windows-full \
  --backend both \
  --plink2-1kg-pfile /data/1kg/all_phase3 \
  --plink2 /opt/plink2/plink2
```

For gnuplot, `local_ld_display_mode` and `local_ld_r2_threshold` in the spec
are honored unless command-line values override them. The public example also
passes `--ld-display-mode heatmap` explicitly and validates every local-GTF
manifest: signed coloring must be enabled, at least one non-reference proxy
must be plotted, and `ld_source_file` must identify a direct PLINK2 Phase 3
cache. This prevents a decoded but non-LD-colored PNG from being reported as a
successful scientific validation.

When a large-window local GTF rerun looks like it "finished" but the HTML
contains blank regions, check the saved `run_local_hits_with_gtf_*/output.html.info.txt`
before trusting the figure.

Important failure signature:

- `ERROR: Insufficient space in file WORK.FINAL.DATA.`
- related `_DOCTMP...` / insufficient-space / damaged-dataset messages
- very large scatter-group counts in the lattice macro path

Important interpretation:

- later markers such as `The final figure is put here` or
  `Lattice gscatter plot is completed!` do not prove the figure is valid after
  `WORK` overflow has already damaged the intermediate SAS datasets
- the local-GTF and local-Manhattan wrappers inspect each saved SAS log before
  any retry; a real
  ODA space-exhaustion record is classified as non-retryable, reported clearly,
  and stops the wrapper with exit code `73`
- the wrapper preserves the SAS log and writes
  `<log>.non_retryable_space_failure.txt` with `retryable=false`, while the
  low-level runner records `failure_class=sas_oda_space_exhaustion` in its JSON
  run status, writes `output.non_retryable_space_failure.txt`, and exits `73`
- persistent-session recovery no longer silently replays user SAS code after
  the SAS process terminates; file-transfer operations can still use their
  normal transport recovery
- a native SASPy/SAS process abort (exit `134` or `SIGABRT`) is also classified
  as a non-retryable infrastructure failure instead of blindly resubmitting the
  same plotting job
- when ODA drops the remote SAS process without returning a definitive SAS
  error (often an unexplained empty result or `No SAS process attached`), the
  run is classified as `sas_oda_remote_session_termination` with exit code
  `74` and a `*.non_retryable_remote_termination.txt` marker. This is a
  possible WORK/quota or memory exhaustion, but is deliberately reported as
  unconfirmed; preserve the status/log artifacts and reduce the input before
  rerunning. A subsequent `getConnection` or logon error can be secondary to
  the lost session; validate current login separately and do not retroactively
  label the original plot failure an authentication problem.
- deterministic SAS compile records such as `ERROR 180-322:` are preserved and
  stop immediately; they are not replayed by the bounded transport retry loop
- in that case, reduce at least one of:
  - local GTF window size
  - local GTF loci per run or per figure
  - stacked GTF track count

Do not rerun the same failed SAS script and inputs until ODA storage has been
freed or the plotting input/WORK footprint has been reduced. The guard treats
ordinary network timeouts as a different class, so they remain eligible for the
existing bounded retry policy.

For plotting requests, the high-level automation can run the equivalent local
gnuplot workflow once after classified ODA storage exhaustion or native exit
134. Disable these policies with `--no-gnuplot-fallback-on-sas-space` and
`--no-gnuplot-fallback-on-sas-failure`. SAS syntax, data, authentication, and
other ordinary program errors do not trigger this fallback.

An existing log can be checked locally without connecting to ODA:

```bash
perl run_sas_codes_or_script_in_ODA.pl --classify-sas-log output.html.info.txt
```

The command prints JSON. A detected space failure reports `retryable:false` and
returns exit code `73`; a remote-session termination reports
`failure_class=sas_oda_remote_session_termination` and returns `74`; a log
without either failure returns `0`.

The new safer defaults were added specifically to reduce this failure mode:

- local GTF defaults to one locus per figure or batch
- default local GTF height increases with stacked-track count

## MCP Server Integration

`server.pl` exposes the automation entry point as the MCP tool
`auto_prepare_and_run_diff_gwas`.

That tool supports:

- background execution with PID polling
- full pipeline runs or config-only runs
- targeted reruns by exact step name
- common-association local-hit mode
- local GTF window overrides that control both the extracted gene subset and
  the displayed local GTF plot range
- local-GTF-specific batching through `local_gtf_max_hits_per_fig`, which now
  defaults to `1` to reduce SAS ODA `WORK` overflow on large windows
- automatic default local GTF height scaling from the number of stacked
  `GTF_ASSOC_PVARS` tracks when `GTF_DESIGN_HEIGHT` is left unset
- gzipped local GTF subset upload for large-window local gene-track reruns
- local Manhattan label-placement overrides
- local top-hit column cap up to 30 panels per figure
- `target_snps` and optional `target_snp_genes` overrides for user-designated
  adjacent-gene labels in both SAS local Manhattan and local GTF outputs
- the local GTF protein-coding-only option

This keeps the MCP server focused on stable orchestration while scientific
logic stays in versioned project scripts.

## Repository Layout

- `auto_prepare_and_run_diff_gwas.pl`
  Main automation wrapper.
- `DiffGWASDeps/`
  Differential GWAS helpers, SAS templates, and shell wrappers.
- `configs/`
  Presets, generated configs, and example specs.
- `gwas-sas-oda-workflow/`
  Scientific skill documentation for Codex-assisted use.
- `server.pl`
  Perl MCP server.

## Example Outputs

Typical outputs include:

- merged long differential GWAS tables
- standardized long GWAS tables
- wide-format plot subsets
- genome-wide Manhattan PNG and HTML wrappers
- local top-hit Manhattan HTML wrappers
- local GTF HTML outputs
- local top-hit CSV exports
- manifest files describing generated artifacts

## Additional Documentation

- [GENERALIZE_DIFF_GWAS_PIPELINE.md](./GENERALIZE_DIFF_GWAS_PIPELINE.md)
  Deeper notes on the generalized pipeline contract, plotting behavior, and MCP
  wrapper behavior.
- [gwas-sas-oda-workflow/SKILL.md](./gwas-sas-oda-workflow/SKILL.md)
  Workflow guidance for Codex or other agents using this repository.

Journal manuscripts, response letters, supplementary tables/files, and
submission-facing benchmark reports are maintained in the separate submission
package and are intentionally not versioned in this source repository.

## SAS ODA reliability and cleanup

See [SAS ODA reliability and cleanup](docs/sas_oda_reliability_and_cleanup.md) for automatic scratch cleanup, debug retention, tested fixes, and Perl/Cygwin validation commands.

## Expression and mutation displays

The optional [visualization module](visualization/README.md) adds the author's clustergram and branch-review macros, aligned gene/protein mutation tracks, and MGXOncoPrint with callability-aware frequencies. Run its standalone examples in a separate SAS session; the GWAS pipeline does not automatically load its pinned dependency snapshots.

## Local Windows SAS from Cygwin

When local SAS 9.4 and native Windows SASPy are available, select the local
profile explicitly. Run from this project directory:

```bash
export PIPELINE_PYTHON_BIN="$(cygpath -m "$USERPROFILE/anaconda3/python.exe")"
export SASPY_CFGFILE="$(cygpath -m "$USERPROFILE/sascfg_winlocal_sasjava.py")"
export SASPY_CFGNAME=winlocal
export SAS_ODA_AUTOLOAD_MACROS=0
perl run_sas_codes_or_script_in_ODA.pl --check-saspy-connection-only
perl run_sas_codes_or_script_in_ODA.pl \
  --code 'proc print data=sashelp.class(obs=3);run;' \
  --output-prefix "SAS_Output_RandID_winlocal_$(date +%Y%m%d_%H%M%S)"
```

Adjust the Python and config paths to your installation. The winlocal profile
omits iomhost and remote credentials. Explicit target selection does not silently
fall back to ODA. Local selections skip ODA credential bootstrapping. Helper
paths are converted for the selected Python interpreter; Cygwin Python retains
POSIX paths. The installer also generates explicit `winlocal` and `winlocal_com`
profiles while keeping ODA as its default.

See [Windows IOM/SSPI troubleshooting](docs/WINDOWS_LOCAL_IOM_SSPI.md),
[GTEx cached/real-data plotting examples](docs/GTEX_LARGE_DOWNLOAD_RECOVERY.md),
and the [SAS ODA adaptation record](docs/SAS_ODA_ADAPTATION_20261103.md).
### Local SAS home and Linux STDIO

`--dir4local_sas_home DIR` supplies `~` for local Windows/Linux SAS; recognized
local profiles default to the HTML output directory. See
[local SAS home examples](docs/LOCAL_SAS_HOME.md) for file operations, persistent
sessions and the Linux `install/sascfg_linux_local.py` STDIO profile.
Windows saving/transfers were tested live; Linux selection and failure handling
were tested offline because no local Linux SAS was available.
