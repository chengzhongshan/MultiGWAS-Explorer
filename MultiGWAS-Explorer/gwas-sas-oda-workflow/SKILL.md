---
name: gwas-sas-oda-workflow
description: "Process stratified GWAS summary statistics with MultiGWAS-Explorer. Use for harmonization, bgzip/tabix indexing, lead selection with phased PLINK2 LD, HaploReg4, or physical distance, and regional or genome-wide plots using SAS OnDemand, local SAS, or gnuplot."
---

# GWAS SAS ODA Workflow

For the tested AOA failure cases, compact tabix local inputs, SAS session
termination diagnostics, and output verification, consult
[`README4Debugging.md`](../README4Debugging.md) before rerunning a large job.

For local Windows SAS, select the `winlocal` profile explicitly, use native
Windows Python with SASPy, and keep SAS staging separate from the input
data and macro library. Follow the
[Windows SAS workflow](references/windows-sas.md) for the connection check,
local Manhattan plot, and three-SNP signed LD GTF example.

## Strategy

Use this skill as the workflow brain. Keep MCP tools small and reliable.

- Put scientific orchestration, file naming, validation, and decision rules in this skill and project scripts.
- Put atomic capabilities in the Perl MCP server: run Cygwin bash/Perl, run/upload/download/delete/list SAS ODA files, inspect directories, and optionally wrap bgzip/tabix.
- Do not put one-off cohort-specific GWAS logic into `server.pl`; keep that logic in versioned Perl/SAS/Bash scripts.
- When a local Manhattan track is blank, count nonmissing values in that
  track's source P column within the exact locus window. A different track's
  missing P values must not gate the row before plotting; merged-wide allele
  rows can have meta P and differential P on separate rows.
- For raw paired inputs, local gnuplot columns use `PREFIX_GROUP1_P` and
  `PREFIX_GROUP2_P` even when plot labels are `EAS_P` or `EUR_P`. Resolve
  runner P and Z aliases from the generated preset for every source mode.
  Use `--standardized-p-tracks` only when the reader needs an additional
  standardized differential P panel across genome, local, and GTF figures;
  it is off by default and does not change raw-P top-hit thresholds.
- Before trusting SAS local Manhattan output, check chromosome-X input is
  numeric `23`, verify one lead entry per requested SNP, and inspect the
  downloaded panels and their SNP, gene, and chromosome labels.
- For automatic SAS local GTF plots, select candidate coordinates before
  extracting an indexed local GTF subset. With `TOP_HIT_LD_SOURCE=PLINK2_1KG`,
  clump automatic hits locally with build-matched 1KG PLINK2 data and send
  each selected locus separately to SAS ODA. An explicit HaploReg/SAS prep
  path must write its status HTML only after `ODS HTML5` releases that output
  path. A missing `indexed local GTF subset` upload entry or `REGION_CHRS`
  keyword error means that combined prep path reached an incompatible legacy
  full-GTF downloader.
- For automatic SAS combined local Manhattan plots with
  `TOP_HIT_LD_SOURCE=PLINK2_1KG`, keep the full MAF-passing candidate CSV in
  the local cache, LD-clump it with the build-matched 1KG panel, and upload
  only the selected lead CSV. Reuse the local clump cache on reruns. Check
  the audit for unresolved LD and distance fallback before using the lead
  list. Use the SAS HaploReg route for an explicit HaploReg analysis or a
  reproduction of that benchmark. For combined local Manhattan panels, give every lead the same
  chromosome-bounded `2 * local_window_bp` physical x-axis span; never reset
  each panel to its first observed SNP. Check the first and later batches.
  A final short batch must have a proportionally smaller image width while
  retaining the same plotting pixels per locus and visible scatter-point
  size. Preserve relative PNG widths in both SAS-generated and locally rebuilt
  HTML; independent `max-width:100%` images do not preserve this relationship
  on narrow screens. A single batch keeps the requested full figure width.
  `--top-hit-differential-p-mode standardized` selects with the physical
  `PREFIX_STD_DIFF_P` column, which is present in both the wide table and the
  locally selected CSV. The `PREFIX_STD_P` name is only a SAS display alias.
- If the LD-assessed lead count is too large for a combined plot, use
  `--top-hit-max-loci N` with either pipeline or set `top_hit_max_loci` in the
  spec. `0` means unlimited. This caps the number of selected leads after LD
  assessment; `local_max_hits_per_fig` only controls panel layout.

## Required Context

Before running a workflow, identify:

- Input GWAS directory and compression format.
- Whether the inputs are separate raw GWAS tables or one merged-wide GWAS
  table that already carries shared locus columns plus cohort-level
  `BETA_*` / `SE_*` / `P_*` blocks.
- Column mapping for chromosome, position, alleles, SNP ID, beta or OR, SE, P, and dataset tag.
- Whether chrX files must be vertically combined with sex/population-matched autosomal files.
- Whether the GWAS tables contain allele-frequency columns for top-hit MAF
  filtering, and whether a suitable population-matched lookup is available.
  With the default zero MAF cutoff, unknown-MAF candidates are retained;
  a requested positive cutoff excludes candidates with unknown MAF.
  If an explicit analysis requests the 1KG Phase 3 fallback, set
  `top_hit_1kg_maf_filter=1` and optionally `top_hit_1kg_maf_threshold=0.01`.
  For UNKNOWN MAF, exclude only if AFR, AMR, EAS, EUR, and SAS are all
  measured and all below the cutoff after matching rsID, chromosome, and BP
  in the build-matched panel. Retain missing or incomplete reference
  variants. Do not make this filter an ancestry-comparison default.
- Desired final products: long merged table, tabix-indexed coordinate table,
  differential effects, Manhattan subset, local GTF plot, forest plot, and
  SAS ODA or gnuplot PNG/HTML outputs.
- Cygwin path equivalents for Windows drives, usually `/mnt/e/...` and `/mnt/g/...`.
- Windows portable Cygwin and Intel macOS took the longest in two successful
  GitHub Actions runs. The clean installs took about 18 to 26 minutes on
  Windows Server 2022 and 19 to 25 minutes on Intel macOS 15. Local times
  vary with network speed, cached packages, and dependency compilation.
  [Earlier run](https://github.com/chengzhongshan/MultiGWAS-Explorer/actions/runs/47133286472)
  and [installation fix validation](https://github.com/chengzhongshan/MultiGWAS-Explorer/actions/runs/47193138901).
- Whether the user wants a fast install/render validation or a full
  genome-wide rerun. In Ubuntu Docker, those are very different time costs.
- On Windows, whether the user is installing through the portable Cygwin
  bootstrap or an existing Cygwin shell. The portable bootstrap defaults to
  `%USERPROFILE%\CygwinPortablePipeline`; pass `-PortableRoot` only when a
  different isolated root is needed.
- Whether the local network intercepts TLS. If Cygwin `curl` fails with a
  self-signed certificate chain during bootstrap, rerun the Windows portable
  installer with `-AllowInsecureDownloads` so phase-2 repo-local downloads use
  `PIPELINE_CURL_INSECURE=1`.
- SAS ODA size limits; avoid uploading large raw GWAS files.

## Choose SNP filters for the comparison design

Record the ancestry, sample overlap, genome build, effect-allele convention,
frequency source, and chromosome scope of **each** input before choosing filters.
Do not transfer thresholds from one comparison to another merely because the
same pipeline renders both. Inspect the differential manifest's exclusion counts
and the top-hit CSV's `maf_filter_decision`, `maf_filter_reason`, and `maf_source`
after each run.

| Comparison | Filter choice and interpretation |
| --- | --- |
| Female versus male within one ancestry, as in the public schizophrenia sex-stratified demo | Comparable ancestry makes a study-justified allele-frequency discordance check more interpretable after allele harmonization. The demo explicitly uses `max_eaf_abs_diff=0.2` and `top_hit_maf_threshold=0.01`; neither value is a universal default. Check sex-specific QC and treat chromosome X separately because ploidy differs. |
| Different ancestries, including EAS versus EUR+EAS | Keep the default `max_eaf_abs_diff=none` and `top_hit_maf_threshold=0` unless a documented analysis requires a filter. Large frequency differences and low MAF in one ancestry can be genuine, so positive cutoffs can remove population-enriched signals. Compare effect-allele frequencies only after allele alignment and against appropriate ancestry-matched reference data; inspect imputation INFO and sample size. |
| One group contained within another, such as EAS versus EUR+EAS | Do not calculate an independent-samples meta-analysis by default. Set `rho` only from a justified covariance model for the differential test. A positive frequency or MAF cutoff does not correct sample overlap. |

`--max-eaf-abs-diff` gates variants by the absolute difference in effect-allele
frequency across paired GWAS inputs. `top_hit_maf_threshold` is a **spec JSON**
setting for automatic top-hit selection; its positive cutoff tests the minimum
available MAF across the paired groups and excludes unknown-MAF candidates.
The default `--exclude-strand-ambiguous` separately removes A/T and C/G pairs
whose strand cannot be resolved from alleles alone; quantify their loss and
only disable it after independent orientation checks. Even with these filters
off, a variant present in only one GWAS cannot yield a paired differential
effect: inspect the manifest's `skipped_no_pair` count and each cohort's
association track to find such signals. Genome-wide Manhattan's default
`P < 0.05` subset is a plotting filter, not a differential or local-locus QC
rule.

Evidence: [sex-stratified GWAS QC and chromosome-X considerations](https://pmc.ncbi.nlm.nih.gov/articles/PMC10266536/),
[ancestry-specific association and frequency differences](https://www.nature.com/articles/s41467-024-47399-x),
and [GWAS Catalog allele/frequency harmonization](https://www.ebi.ac.uk/gwas/docs/methods/summary-statistics/).

## Workflow

1. Inspect inputs with Cygwin commands.
   Prefer `zcat file.gz | head`, `zcat file.gz | wc -l`, and header checks through the Perl MCP `run_perl_or_bash_cmd` tool.

   For merged-wide inputs in this repository:

   - first preview the inferred spec with:
     - `perl auto_prepare_and_run_diff_gwas.pl --gwas-dir AOA_GWAS_Data/ --preview-spec --generate-spec-only`
   - confirm the detector chose `source_mode=merged_gwas_table`
   - confirm the selected source file is the original merged study table, not a
     generated `*.merged_plotwide.tsv.gz` or prior plot artifact
   - confirm the inferred wide-column blocks match the real header, for example:
     - `BETA_DS_ALL`, `SE_DS_ALL`, `P_DS_ALL`
     - `BETA_MP2PRT`, `SE_MP2PRT`, `P_MP2PRT`
   - if the merged table uses nonstandard headers, add a
     `--raw-column-alias-config` JSON before attempting a full run

   For Ubuntu Docker validation in this repository:

   - keep `PIPELINE_WORKDIR=/opt/MultiGWAS-Explorer` so the wrapper uses the
     Linux-installed repo inside the image
   - do not mount a host checkout over `/opt/MultiGWAS-Explorer`, because that can
     hide the image's Linux `.venv-pipeline/` and repo-local Perl modules
   - expect the first uncached image build to take several minutes because the
     container installs Ubuntu packages, Java, gnuplot, ImageMagick, Python
     headers, and repo-local Perl/Python dependencies
   - after the image exists, run `bash install/check_pipeline_install.sh`
     first; that should be quick compared with a full plot rerun
   - for a quick renderer validation, prefer one inquiry SNP with:
     - `--plots local_manhattan,local_gtf`
     - `--target-snps rs185665940`
   - only add `manhattan` after the local plots succeed, because the
     genome-wide gnuplot stage is the main runtime hotspot
   - in the 2026-06-08 validation of this repository, the Ubuntu Docker
     genome-wide gnuplot step scanned 2,417,954 wide rows and wrote an
     intermediate `.plot.tsv` of about 110 MB; that single stage took about
     9 minutes, whereas the one-locus local Manhattan and local GTF panels each
     finished in about 10-12 seconds

   For Windows portable Cygwin installation in this repository:

   - run the PowerShell bootstrap from the repository root:
     - `powershell -NoProfile -ExecutionPolicy Bypass -File .\install\install_windows_portable_cygwin.ps1`
   - expect the installer to refresh Cygwin packages including the htslib build
     headers: `libbz2-devel`, `libcurl-devel`, `liblzma-devel`,
     `openssl-devel`, and `zlib-devel`
   - if `bgzip` and `tabix` are absent, the installer downloads htslib 1.20
     into `tools/` and builds repo-local tools under `local/bin/`
   - if TLS verification fails while downloading `cpanm` or htslib, rerun with:
     - `powershell -NoProfile -ExecutionPolicy Bypass -File .\install\install_windows_portable_cygwin.ps1 -AllowInsecureDownloads`
   - if the installer warns that it could not resolve `java.exe`, treat the
     dependency smoke test as valid but set `SASPY_JAVA_WIN` before launching
     SAS ODA sessions

2. Merge GWASs locally.
   Write or reuse a Perl script that streams gz files and outputs a normalized long-format table. Use stable keys such as `CHR`, `BP`, `A1`, `A2` only when those columns are explicitly available. Do not relabel A1/A2 as REF/ALT unless the source documentation says so.

3. Sort and index.
   Sort by chromosome and position, remove or quarantine non-coordinate rows, compress with `bgzip`, and index with `tabix -s <chr_col> -b <pos_col> -e <pos_col>`. For custom genome-wide Manhattan subsets, do not treat the original `CHR` text as already plot-safe; first normalize any `chr` prefix and sex-chromosome labels, then sort on the normalized coordinate fields that SAS will actually read.

4. Prepare plot subset locally.
   Transform long data to the wide format needed by the plotting macro. Keep only required columns and filter to a reasonable P threshold such as any selected P `< 0.05`, unless the user requests otherwise. Normalize chromosome labels before the final export that SAS will read:
   - strip an optional `chr` prefix
   - map `X -> 23`
   - map `Y -> 24`
   - drop rows whose chromosome or base-pair position still cannot be parsed
   - sort by the normalized chromosome/position fields, not the raw text labels
   A practical failure mode from this repository: if SAS imports `CHR` as numeric while the compact subset still contains a literal `X`, SAS converts that row to missing `.`, and the genome-wide Manhattan plot can show a false extra block before `chr1`.
   When top-hit reliability matters, preserve GWAS frequency/info fields in the
   wide subset too:
   - `GROUP1_FRQ_A`
   - `GROUP1_FRQ_U`
   - `GROUP2_FRQ_A`
   - `GROUP2_FRQ_U`
   - `GROUP1_INFO`
   - `GROUP2_INFO`
   For an explicitly requested top-hit MAF cutoff, apply the safeguard:
   - use GWAS-derived MAF first
   - fall back to a local gnomAD lookup only when GWAS frequency columns are
     absent
   - if neither source is available, expect `maf_source=UNKNOWN`; keep the
     candidate with the default zero cutoff rather than losing every hit
   - optionally use build-matched 1KG Phase 3 PLINK2 allele counts for UNKNOWN
     MAF; mark filtered only when all five superpopulations are below the
     configured cutoff, and record the population values in the audit reason
   - apply `MAF > 0.01` only when the user explicitly sets
     `top_hit_maf_threshold` to `0.01` (or another justified cutoff)
   If optional local top-hit selection produces no CSV, check file existence
   before SAS `PROC IMPORT` and let the internal selector run. In a SAS SQL
   export that joins hit tables, qualify dynamic columns with their source
   alias and exclude `hit_order` and other columns selected explicitly.
   The requested top-hit CSVs should preserve:
   - `selected_maf`
   - `maf_source`
   - `gwas_group1_maf`
   - `gwas_group2_maf`
   - `gwas_pair_maf_min`
   - `gnomad_maf`
   - `gnomad_pops`
   - `maf_filter_decision`
   - `maf_filter_reason`
   For merged-wide studies, prefer the in-repo converter path rather than
   hand-rolling a temporary wide table:
   - `DiffGWASDeps/convert_merged_gwas_to_plotwide.pl`
   - `DiffGWASDeps/generate_sas_wide_import_include.pl`

5. Run SAS ODA only on small subsets.
   Upload the gz subset and macro files. In SAS, read gz files using:

   ```sas
   filename mhgz zip "~/file.tsv.gz" gzip;
   ```

6. Render SAS ODA local-GTF plots once.
   After `ods _all_ close;`, the local-GTF wrappers open `ODS HTML5` with
   `image_dpi=150` by default and `bitmap_mode='inline'`. The spec field
   `gtf_image_dpi` can change the resolution; reducing it may lower raster
   memory use but does not guarantee that a large plot will finish. In this mode,
   `SNP_Local_Manhattan_With_GTF.sas` must skip `%OpenSVG_Printer` and its
   matching printer/listing cleanup; `Lattice_gscatter_over_bed_track.sas`
   must not open another `ODS HTML` destination. Otherwise SAS can render a
   second 300-DPI bitmap and warn about Java memory. Keep the printer macro
   available for standalone callers. Other plot families retain their own
   output destinations.

7. Download and verify outputs.
   For HTML5-only local-GTF output, download the remote HTML, decode its
   embedded PNG locally, and save both a non-empty PNG and a small final HTML
   page that references it. A separate remote PNG path is not expected in this
   mode. Treat raw SAS HTML as a temporary recovery input and remove the final
   `.sasraw.html` sidecar. For other plot families that emit standalone PNGs,
   download and verify those files explicitly. Open results only after checking
   the local outputs.
   After a completed run, the pipeline removes timestamped local SAS ODA run
   and paired upload-helper folders. It keeps run logs on failure. Set
   `KEEP_LOCAL_ODA_ARTIFACTS=1` or `KEEP_RENDERED_DEBUG_FILES=1` before a
   successful debugging run when those folders are needed afterward.
   For forest plots, also verify that:
   - a single-SNP run produced one manifest row with `track_id=single_snp`
   - a multi-SNP run produced one manifest row per displayed GWAS / cohort
   - the manifest panel labels are not blank
   - the PNG y-axis labels match the intended mode:
     - single SNP: cohorts on the y-axis
     - multi SNP: SNP IDs on the left, nearby genes on the right

8. Clean SAS ODA temporary data.
   Delete uploaded gz subsets and transient macro files after successful download, unless the user asks to keep them.
   Prefer the low-level SAS ODA wrapper's bulk operations when several remote
   files must be managed together. In this project,
   `run_sas_codes_or_script_in_ODA.pl` now accepts repeated upload, download,
   file-info, and delete arguments in one invocation, plus regex-based delete
   patterns. Regex deletes match both basenames like `plot.png` and resolved
   remote paths like `~/plot.png`, so either `.*\.png$` or `~\/.*\.png` is
   acceptable depending on what is clearer in context. When calling from
   PowerShell or another shell layer, quote remote home paths like
   `'~/plot.png'` so the literal `~` reaches the helper unchanged. The helper
   now also normalizes both `~/...` and absolute SAS home paths such as
   `/home/...` consistently for `download-file`, `delete-file`, and
   `file-info`, and it verifies deletes by checking that the target no longer
   resolves afterward.

   Build transfer manifests before opening SASPy whenever the required local
   paths can be determined in advance. Repeated `--upload-file` or
   `--download-file` arguments are handled in one ODA session, so queue the
   complete set instead of invoking the helper once per file. For local-GTF
   runs, inventory the static SAS support files, requested-hit CSV, compact GTF
   subset, and compact GWAS subset before submission. After submission, parse
   the SAS log for a generated PNG path only for renderers that create a
   separate remote PNG. For HTML5-only local-GTF runs, download the HTML and
   extract its PNG locally. Use `ODA_TRANSFER_MANIFEST_ONLY=1` to audit the
   planned uploads without connecting to ODA.
   With at least two transfers, keep the default archive mode so the manifest
   crosses the SASPy connection as one ZIP. Verify extracted byte sizes (or
   hashes in a smoke test) and allow the built-in individual-transfer fallback
   only when the archive operation fails. The upload extractor uses a
   fixed-record binary stream rather than direct ZIP-member `FCOPY`, which is
   not reliable in SAS ODA. For email-form ODA logins, resolve SAS HOME from
   the authenticated name before `@`, not from a transient `/home/admin`
   service-session fileref.

9. Preserve local GTF gene-track intent explicitly.
   When building local GTF plots, prefer a region-limited Gencode subset over a
   large prebuilt library table so the workflow can control whether
   non-protein-coding genes are included. In this project, local GTF plots are
   protein-coding-only by default; enable non-coding genes only by setting
   `include_non_protein_coding_genes_in_local_gtf: 1` in the spec JSON.
   For large local windows, prefer the project path that pre-extracts the GTF
   subset locally and uploads that compact subset to SAS ODA, rather than
   asking SAS `WORK` to materialize a very large GTF region on demand.
   For automatic signed-LD local-GTF plots, finish local candidate selection
   and dispatch each SNP to the single-SNP runner before constructing or
   uploading a combined GWAS/GTF table for all candidates. Upload one
   tabix-extracted GWAS window and its GTF subset per SAS job, then remove
   successful per-locus remote inputs. Do not describe an unpruned candidate
   list as LD-independent leads.
   On Cygwin, native `plink2.exe` needs Windows paths for `.pgen.zst`
   decompression. If preparation reports that an existing `/cygdrive/...`
   archive cannot be opened, update `prepare_plink2_1kg_hg38_chr.pl` and rerun
   the same command. The preparer reuses the downloaded archive and the
   signed-LD dispatcher skips completed loci whose request checksums match.
   For X loci, normalize a manifest's chromosome 23 to `X` when choosing the
   hg38 PLINK2 fileset (`chrX_hg38.pgen/.pvar.zst/.psam`). The tabix GWAS
   window can contain `CHR=X`; convert its chromosome field to numeric 23 in
   the compact single-locus SAS upload before target lookup, GTF joins, or
   plotting. Keep the indexed source unchanged so completed autosome plots
   remain reusable. If LD fails for a missing `chr23_hg38.psam`, check the
   runner's panel name. If SAS `%SYSEVALF` fails after showing `CHR=.`, check
   the uploaded wide-table chromosome before debugging the gene-track macro.
   In a multi-hit signed-LD run, upload and verify shared SAS plotting macros
   with the first locus that actually renders. Reuse those remote files for
   later loci in the same run, skipping repeated include-source preflight;
   continue uploading each locus's distinct GWAS/GTF data. Cached completed
   plots do not establish that the shared macros were uploaded in this run.
   After the first successful locus, skip the remote-file check for the
   already verified `importallmacros_ue.sas` helper too. Keep global macro
   bootstrap enabled for each fresh SAS ODA session unless session
   persistence has been verified explicitly.
   Preserve per-locus resume checkpoints for multi-hit signed-LD plots: a
   completed HTML and PNG plus a matching request checksum are required to
   skip a hit. The dispatcher writes `<plot-stem>.progress.json` after each
   hit and a partial HTML index while work remains. On ODA exit 74 or another
   failure, rerun the same command; do not repeat verified hits. Do not mark
   the full HTML index or parent plotting stage complete until all requested
   hits finish. The outer automation must not write its own request key to a
   dispatcher's per-locus marker: with one locus, the HTML basenames coincide
   and that overwrite defeats resume. Only the first fresh hit of a new invocation establishes
   shared remote macro readiness. Keep the checksum tied to scientific inputs
   and SAS plotting sources, not launcher timestamps or dispatcher edits.
   A Windows lock on the optional partial index or progress JSON must not stop
   SAS plotting. Retry status-file replacement, warn if it stays locked, and
   continue using per-locus HTML/PNG/checksum files as the resume authority.
   If SAS reports `WORK._TGT_POS_.DATA does not exist`, unresolved
   `MARKERS_POS`, or a missing `u1-u` array suffix, check whether the first
   error arose from an empty top-label set. In the AOA `rs72679403` run,
   genomic bounds formatted as scientific notation were compared with plain
   macro `%if`, which dropped the lead SNP from `signal_dsd`. Use numeric
   `%sysevalf(...,boolean)` for coordinate comparisons and bypass spacing
   logic for zero or one label. Validate with a real locus plot, including
   SNPs on both sides of the lead; a zero exit code alone is insufficient.
   A fix to the genomic selection or plotting macro changes the scientific
   request checksum, so previously completed plots may need regeneration.
   In signed-LD local GTF plots, distinguish automatically selected top hits
   from explicit `--target-snps`. When selected lead windows overlap, use the
   lead with the smallest available association P as the region's sole label
   and LD reference. For explicit targets, label every target in the shared
   region, default to the first input target as the LD reference, and honor an
   explicit `--local-ld-reference-snp` override. For multiple explicit targets,
   run the Perl local-GTF label planner before SAS submission. It estimates
   label widths at the configured font size, balances horizontal displacement
   in finite blocks, and selects vertical text only when the total horizontal
   widths and gaps cannot fit. Do not reject a feasible horizontal layout just
   because leader lines are long: the four-target chr21
   `rs2070788,rs383510,rs462687,rs429442` case fits horizontally. Match this
   decision in the SAS fallback. Pass its chosen angle and adjusted label positions
   to SAS; keep GWAS/LD marker coordinates at their true genomic positions.
   Pass its font-aware top headroom and text-height-relative center offset too.
   Size headroom against the full SAS design height; using only an assumed
   plot-area fraction left excess blank space above rotated labels.
   For requests spanning separate chromosomes or nonoverlapping windows, list
   each plot's chromosome and target-coordinate range in the result index.
   If Perl planning fails or target coordinates are unavailable locally, invoke
   `Plan_Local_GTF_Target_Labels.sas` against the compact imported locus in
   SAS ODA before drawing. `GTF_LABEL_PLAN_BACKEND=sas` forces that fallback
   for a regression check.
   Fit vertical top headroom to the longest label and design height; raster
   DPI must not inflate layout headroom. Keep adjusted labels paired with their
   genomic positions when merging SAS datasets.
   In this project, `--local-gtf-window-bp` now controls both the extracted GTF
   half-window and the displayed local GTF plot half-window.
   Default that half-window to 250 kb for newly generated runs and direct
   single-SNP SAS ODA runs. Preserve an explicit user-requested window;
   local Manhattan has its own separate default. Older generated spec JSON
   files can still contain an explicit `5e6`; regenerate with
   `--gwas-dir DIR --generate-spec-only` or pass
   `--local-gtf-window-bp 2.5e5` when a smaller window is intended.
   The subset upload path now gzip-compresses that local GTF table before
   transfer, and the SAS import block reads it through
   `filename ... zip ... gzip`. Start with the smallest half-window that
   contains the requested locus. For AOA `rs12028518`, 1–5 Mb half-windows,
   including 4.5 Mb, completed; one 10 Mb attempt (69,807 variants) lost its
   ODA session without a SAS log. The >5 Mb warning lists possible helper exit
   codes: 73 for explicit space exhaustion and 74 for remote session termination
   with no confirmed cause. On failure, check the status JSON and failure marker
   for the actual helper exit code. Do not treat this case as a universal limit
   or repeat the identical large submit. Keep all local SNPs; nominal-`P < 0.05` selection belongs to
   genome-wide Manhattan plots only.
   For EAS versus EUR+EAS anemia runs, inspect the differential manifest
   before changing filters. The observed run skipped zero variants for
   allele-frequency discordance and 1,737,232 strand-ambiguous variants;
   its source files had no frequency column. Preserve `EUR+EAS` in labels,
   keep calculated meta-analysis off for overlapping cohorts (the default), and
   allow `--no-exclude-strand-ambiguous` only after allele orientation is
   independently verified. If PLINK2 estimates no proxy LD for a target,
   log the reason and use the Z-score view for that target.
   GWAS Catalog harmonised `.h.tsv.gz` inputs use `base_pair_location`; accept
   those files directly. Accession filenames alone do not identify ancestry,
   so request `--group-label ACCESSION=LABEL` from study metadata. Do not
   filter variants by cross-ancestry EAF difference by default; the
   `--max-eaf-abs-diff` limit is an explicit QC choice. Enable computed
   meta-analysis only with `--compute-meta` after checking sample independence
   or modeling covariance with `rho`.
   AOA `rs145760339` lost its SAS ODA session at a 5 Mb half-window with
   `No SAS process attached` and no definitive SAS log. A later SASPy
   `getConnection`/logon error did not establish whether the initial failure
   was authentication, WORK, memory, or service related. A subsequent
   `--check-sas-oda-login-only` probe passed. After regenerating the spec and
   using a 1 Mb half-window, a targeted SAS ODA rerun extracted 8,284 GWAS
   rows, generated verified PNG/HTML in about 4 minutes 10 seconds, and
   deleted its remote locus inputs. Record this as a successful smaller rerun,
   not proof that 5 Mb is a universal SAS ODA limit. For a single-locus check,
   use `--step plot_local_gtf` with `--target-snps rs145760339`,
   `--local-gtf-window-bp 1e6`, and `--no-gnuplot-fallback-on-sas-failure`.
   Explicit target requests must have target-specific HTML/PNG names; never
   overwrite the completed automatic top-hit index with a one-locus plot.
   A one-shot bulk-download connection should print its subprocess ID, action,
   result, closure reason, and next validation step on the same output stream
   as SASPy's termination line. Normal connection closure after a completed
   transfer does not indicate a SAS plot failure. For a one-shot `--codes`
   submission, explain that the pipeline calls SASPy `endsas()` after it has
   captured the response; show the shutdown outcome and SAS log error/warning
   counts. Do not infer a remote SAS failure solely from SASPy's normal
   `SAS Connection terminated` message. If submission fails, inspect the
   saved SAS log and status file for the actual failure. Distinguish a
   successfully closed SASPy connection from `ERROR` lines in the SAS program
   log; the submit may return a response even when the SAS program fails.
   When many genes overlap one local locus, keep the overall figure size fixed
   and instead let the pipeline slightly increase the lower gene-track share by
   auto-tuning the SAS `pct4neg_y` parameter.
   In this repository, both the batched and the single-SNP SAS local-GTF
   wrappers now start from the same more readable defaults before that
   auto-tuning path runs:
   - `GTF_PCT4NEG_Y=1.4`
   - `GTF_DESIGN_HEIGHT=1000`
   Prefer raising `GTF_PCT4NEG_Y` first when the bottom gene/exon track still
   looks cramped, instead of immediately editing the SAS macro by hand.
   Prefer the in-repo `DiffGWASDeps/SNP_Local_Manhattan_With_GTF.sas` over an
   untracked remote copy in SAS ODA so local GTF reruns use the repository's
   patched plotting logic.
   When a large local GTF window causes the underlying macro to expand the gene
   search across chromosome start, preserve the final displayed x-axis by
   forcing it back to the min/max association-signal positions from the GWAS
   subset instead of accepting a left boundary of `0`.
   When capping an rsID-centered window at the reference chromosome end,
   strip the space padding SAS `PROC SQL` may leave in the chromosome macro
   value. Quote the comma-separated chromosome-length macro list with
   `%superq(...)` before passing it to `%scan`; otherwise SAS can treat the
   commas as macro argument separators. A small SAS ODA probe confirmed that
   padded `chr=       1` with a requested end of 251,321,905 is clipped to the
   hg38 chr1 end of 248,956,422 bp.
   If SASPy reports no downloadable HTML artifact, still download the plot's
   remote HTML5 file. Extract its embedded PNG, then rebuild the user-facing
   compact HTML around the saved PNG and remove the temporary raw SAS HTML;
   do not retain a final `.sasraw.html` sidecar. If the remote HTML itself is
   unavailable, check the run status and SAS log before retrying.

   For explicit target SNPs, generate the MAF-filtered requested-hit CSV before
   extracting the GTF subset and use it as the region source. Do not run the
   genome-wide common-association verifier merely to locate an explicitly
   supplied target. Local-GTF output reuse must include a request key derived
   from the rendered runner configuration so a different target cannot reuse
   an unrelated generic HTML result.

   Keep high-LD plot markers disabled unless the user explicitly asks for
   them. Dense proxy sets can hide association points in a wide locus. When
   requested, accept a population (EUR by default), r-squared threshold,
   marker symbol, and marker color; prefer a reusable local HaploReg cache and
   use the HaploReg web query only for cache misses. Supplying an explicit LD
   SNP list also counts as an explicit request to enable the overlay. Verify
   both the local-Manhattan and local-GTF outputs, and verify that an ordinary
   run without the option contains no LD-marker layer.

   Use tabix for GTF interval extraction by default. Resolve only host-native
   tools from `local/bin` or `PATH`: the installer builds htslib under Cygwin
   when needed, and Ubuntu uses its `tabix` package. Never commit or reuse
   `bgzip`/`tabix` binaries across operating systems. Build and cache a sorted
   BGZF GTF plus `.tbi` once, merge overlapping query regions, and retain an
   exact interval-overlap check on returned rows. Use the sequential gzip scan
   only when the caller explicitly requests `--no-use-tabix`.
   For the direct single-SNP SAS local-GTF wrapper, remember that
   `TARGET_SNP` still defines the centered local window while
   `GTF_LABEL_SNPS` can supply additional comma-separated rsIDs to label inside
   that same locus. Prefer this path when several inquiry SNPs fall in one
   shared window and you want one centered local-GTF figure instead of one
   locus per target. The older batched macro can use `auto_rotate2zero=1` to
   keep up to three labels horizontal. The single-SNP signed-LD runner uses
   the Perl-planned orientation for multiple explicit targets and disables
   SAS's count-only rotation override so nearby rsIDs remain distinct.
   The single-SNP extractor manifest now also reports whether the target row
   survived and which prefix blocks were present or missing. Use that manifest
   before blaming a sparse locus: a target row can still be valid for local GTF
   centering even when one ancestry / pair block is blank in the emitted wide
   row.
   If SAS reports that the target SNP was not found in the uploaded GWAS subset
   but the local manifest already says `target_row_found_in_window=1`, treat
   that first as a remote upload / helper integrity problem. In this project,
   the wrapper now verifies remote uploaded file sizes and can keep recovering
   the remote HTML when SAS finished but the helper failed late.

10. Treat local Manhattan layout tuning as a first-class rerun option.
   If the top-hit SNP-gene labels are crowded or visually unbalanced, rerun the
   local Manhattan stage with the pipeline overrides instead of patching SAS by
   hand. Prefer:
   - `--local-max-hits-per-fig` up to `30`
   - `--local-manhattan-angle4xaxis-label`
   - `--local-manhattan-xgrp-y-pos`
   - `--local-manhattan-yoffset-top`
   - `--local-manhattan-yoffset-bottom`
   - `--local-manhattan-fontsize`
   - `--local-manhattan-y-axis-label-size`
   - `--local-manhattan-y-axis-value-size`

11. Prefer GTF fallback gene assignment for local top-hit plots.
   When HaploReg does not return a valid nearby gene for a top hit, use the
   pipeline's region-limited Gencode fallback rather than leaving the label as
   `NA`. The same principle now applies to local Manhattan top-hit labeling and
   local GTF bottom tracks. If the top-hit CSV is missing locally during a
   local-GTF rerun, use the verified common-association or differential top-hit
   table as the fallback source of locus coordinates before building the local
   GTF subset.
   The same fallback principle now applies to multi-SNP forest plots when the
   right-side gene labels would otherwise be missing or `NA`.

12. Treat forest plots as first-class outputs in both backends.
   In this repository:
   - SAS ODA forest plots are driven by:
     - `DiffGWASDeps/beta2OR_forest_plot.sas`
     - `DiffGWASDeps/run_sas_oda_top_hits_forest_plot.sas`
   - gnuplot forest plots are driven by:
     - `DiffGWASDeps/gnuplot/pdl_gnuplot_forest.pl`
     - `auto_prepare_and_run_diff_gwas_with_gnuplot.pl --plots forest`
   Prefer these conventions:
   - single-SNP forest plot:
     - cohorts on the y-axis
     - `OR and 95% CI` on the x-axis
   - multi-SNP forest plot:
     - one panel per cohort / displayed GWAS track
     - SNP IDs on the left y-axis
     - nearby gene labels on the right y-axis
     - horizontal dashed divider between differential and common hits
     - significance star for `P < 5e-8`
   The gnuplot renderer is intentionally styled to stay close to the SAS ODA
   forest output, so small remaining differences should mostly be backend
   rasterization details rather than different ordering, labels, or grouping.

13. Regenerate manuscript tables from the same validated top-hit sources.
   When the user needs manuscript-ready supplementary tables, prefer:
   - `DiffGWASDeps/regenerate_manuscript_hit_tables.pl`
   Current default behavior in this repository:
   - `Table_S1_all_common_association_loci.csv` is now a full-strata common-hit
     table, not a pooled-only summary
   - `Table_S2_differential_loci.csv` is now a full-strata differential-hit
     table, not a pooled-only summary
   - both tables retain pooled and ancestry-specific association `P`, `BETA`,
     and `SE`, plus pairwise differential `P`, `BETA`, and `SE` for
     `ALL`, `EUR`, and `ASN`
   - both tables also preserve the MAF QC provenance needed for later review
   The helper also writes mirrored convenience copies:
   - `Table_S1_all_common_association_loci_full_strata.csv`
   - `Table_S2_differential_loci_full_strata.csv`
   Keep the narrower manuscript main-text outputs separate:
   - `Table_2_representative_common_loci.csv`
   - `Table_1_top_differential_locus.csv`
   If the user only has an older pooled-only `Table_S1` export and does not
   want to rerun the full regeneration step, use:
   - `DiffGWASDeps/augment_common_hits_table_s1.pl`
   If a Windows-editable workbook is needed afterward, use:
   - `DiffGWASDeps/export_augmented_table_s1_excel.ps1`

14. Choose the lead selection method before generating plots.
   - Prefer phased PLINK2 LD with a build-matched, population-matched genotype
     reference for new automatic lead selection. Check whether the job uses
     the current direct distance fallback or the earlier no-fallback policy.
   - Use HaploReg4 when requested, when reproducing a HaploReg analysis, or as
     a configured backup when the genotype reference is unavailable. Check
     the archive's minimum r-squared and the policy for cache misses.
   - Use distance-only selection for a requested physical spacing rule. Call
     its output distance-spaced leads. Genetically distinct signals may
     share a window and nearby variants may have strong or weak LD.
   - Keep the lead and pruning audit. Record the method, reference, ancestry
     populations, r-squared cutoff, ANY/ALL rule, and fallback policy. Leave
     absent or monomorphic variants labeled as unresolved LD.
   Read [LD pruning and distance selection](references/ld-lead-selection.md)
   for the exact flags and the PGC schizophrenia benchmark.

## Project Scripts

When working in this user's GWAS/SAS ODA project, prefer these existing scripts if present:

- `merge_scz_sex_stratified_long.pl`
- `bgzip_tabix_diff_gwas.pl`
- `standardize_diff_gwas_zscore.pl`
- `extract_significant_diff_gwas.pl`
- `prepare_sas_manhattan_subset.pl`
- `convert_merged_gwas_to_plotwide.pl`
- `run_sas_oda_manhattan4diffgwas.sas`
- `Manhattan4DiffGWASs_png.sas`
- `run_sas_oda_manhattan4diffgwas_download_png.sh`
- `run_sas_oda_local_top_hits_manhattan.sas`
- `run_sas_oda_local_top_hits_manhattan_download_png.sh`
- `run_sas_oda_local_top_hits_with_gtf_download_html.sh`
- `run_sas_oda_single_snp_with_gtf_download_html.sh`
- `get_top_signal_with_ld.sas`
- `QueryLD_SNPs_at_Haploreg4.sas`
- `build_haploreg_ld_candidate_cache.sh`
- `clump_top_hits_with_haploreg_cache.pl`
- `regenerate_manuscript_hit_tables.pl`
- `augment_common_hits_table_s1.pl`
- `auto_prepare_and_run_diff_gwas.pl`

For a new project, copy/adapt the script templates in this skill's `scripts/` folder only after checking the target column names and file sizes.

## Validation Checklist

- Report row counts at each major stage.
- Validate headers and column mappings before a full run.
- For merged-wide auto-detection, verify that `--gwas-dir` selected the
  original merged table instead of a generated `merged_plotwide`, `gnuplot`,
  `png`, or `html` artifact.
- For merged-wide spec generation, verify that the inferred `wide_columns`
  blocks match the cohort names you expect to display and compare.
- If top-hit MAF filtering is enabled, report whether the final hit list used
  GWAS frequencies or gnomAD fallback, and whether any candidates were removed
  because `maf_source=UNKNOWN`.
- Use `perl DiffGWASDeps/test_top_hit_maf_filter.pl --no-real --keep-workdir`
  for a quick synthetic regression of the MAF safeguard branches.
- Confirm the selected lead method and any LD source match the requested
  analysis. For LD mode, check the populations, cutoff, and fallback
  settings. Reconcile retained and pruned candidates with the audit before
  counting or plotting leads.
- Use `bash benchmark/run_differential_gwas_revision_benchmarks.sh
  validate-results` for the compact pipeline-revision syntax/result check.
- For the bundled PGC schizophrenia example, expect the real differential and
  common-association validations to take minutes rather than seconds; run them
  separately if you want clearer timing/logs.
- For tabix output, test at least one autosomal interval and chrX/23 interval.
- For an explicit target-SNP local-GTF run, confirm the requested-hit CSV is
  generated before the GTF subset and that the common-association verifier is
  skipped.
- For two nearby inquiry SNPs, confirm their windows are merged into one locus,
  both rsIDs are labeled once, and high-LD markers are absent by default. Then
  run one opt-in check with a non-default symbol/color if LD display is part of
  the requested analysis.
- Use `ODA_TRANSFER_MANIFEST_ONLY=1` to confirm all expected uploads are known
  before ODA access. For a real two-or-more-file transfer, confirm the SASPy log
  shows one session rather than one connection per file.
- For SAS ODA output, verify local PNG and HTML sizes. A tiny HTML wrapper is expected; a hundreds-of-MB HTML file means inline ODS output leaked into the result.
- For local-GTF failures, check `output.run.status.json` and
  `output.html.info.txt` before blaming Java. A large-image warning is a risk
  signal, not proof of why a later remote process disconnected. If ODA returns
  `sas_oda_remote_session_termination` with no SAS log, report the cause as
  unconfirmed. On success, confirm a saved PNG exists, the configured DPI and
  resulting dimensions are reasonable, and the compact HTML references it.
- For custom genome-wide Manhattan subsets, visually verify that the x-axis
  starts with `chr1` and does not contain a phantom pre-`chr1` block caused by
  unsorted rows or `CHR='X'` being imported as numeric missing `.` in SAS.
- Compare chromosome-colored genome-wide and combined local Manhattan panels:
  each chromosome must retain the same palette color across local batches.
  Build SAS GPLOT symbol colors from actual chromosome values in displayed
  group order, since symbol numbering restarts for each panel and can shift
  when chromosomes are absent. Check chrX/23 explicitly. Do not apply this
  check to local Z-score or signed-LD plots, whose colors encode those metrics.
- For local GTF reruns, also verify the SAS log reports a non-zero exon count.
- Keep LD rendering disabled unless the request explicitly asks for it. For an
  LD heatmap, preserve numeric HaploReg r2 values, use a sequential palette and
  a separately titled `LD r2 to reference (population)` inset, and retain the
  association Z-score palette/legend unchanged. For multiple query SNPs in one
  locus, use only one query as the LD reference (the first by default, or the
  explicit `--local-ld-reference-snp`/`--ld-reference-snp`) and never merge r2
  values from multiple references. Verify both legends when both encodings are
  present.
- For forest plots, verify the requested top-hit CSV, manifest TSV, PNG panel
  count, and left/right y-axis labeling mode.
- For manuscript-table regeneration, verify that:
  - `Table_S1_all_common_association_loci.csv` carries pooled plus ancestry
    strata columns instead of only pooled `ALL_*` fields
  - `Table_S2_differential_loci.csv` carries pooled plus ancestry strata
    columns instead of only pooled `ALL_*` fields
  - the full-strata mirrored CSVs were emitted
  - the row counts still match the selected common and differential loci
- Confirm SAS ODA cleanup by listing or checking the deleted paths.
- Before a long ODA submit, keep submission preflight enabled. It now treats a
  literal semicolon followed by prose on the same `%put` line as a compile
  blocker, because SAS terminates `%put` at that semicolon and otherwise
  reports `ERROR 180-322` only after the remote job has started.
- Do not diagnose `*/` as a stray comment close when it is the boundary of an
  unquoted PRX literal, for example `prxmatch(/\s*&linker\s*/,&value)`. The
  shared source analyzer recognizes that lexical context; preserve its focused
  regression cases when changing preflight parsing.
- SASPy directory listings mark directories with a trailing `/`. For
  `--delete-file-rgx`, route those matches through guarded recursive cleanup;
  never send them to file-only `fdelete`. Require the recursive matched/deleted
  summary and rerun the regex to verify no targets remain.
- For `run_sas_codes_or_script_in_ODA.pl` incidents, prefer this quick AI
  debug ladder before moving into `%include` or plotting macros:
  - `perl DiffGWASDeps/run_sas_codes_or_script_in_ODA.pl --check-sas-oda-login-only`
  - `perl DiffGWASDeps/run_sas_codes_or_script_in_ODA.pl --output-prefix oda_file_probe --dir4listing '~' --file-info '~/importallmacros_ue.sas'`
  - `perl DiffGWASDeps/run_sas_codes_or_script_in_ODA.pl --output-prefix oda_transfer_probe --upload-file ./small_test.txt --download-file '~/small_test.txt' --download-local-path ./small_test.roundtrip.txt`
  - `perl DiffGWASDeps/run_sas_codes_or_script_in_ODA.pl --output-prefix oda_code_probe --code "%put HELLO_FROM_ODA;"`
  - a minimal file-based `proc print` smoke script before any real plotting submit
  - `SAS_ODA_AUTOLOAD_MACROS=1 ... --file codex_put_smoke.sas --run-timeout-seconds 30` to isolate the default `~/Macros` bootstrap path
  - `SAS_ODA_AUTOLOAD_MACROS=0 ... --file codex_manual_importallmacros_smoke.sas` to time manual in-SAS `~/Macros` loading separately from the helper bootstrap path
- For the newer bootstrap instrumentation, inspect these artifacts together:
  - `<output-prefix>/output.run.status.json`
  - `<output-prefix>/output.macro_bootstrap.log.txt`
  - `<output-prefix>/output.html.info.txt`
- The runner uses `%sysmacexist(debug_macro)` as the live-session sentinel
  before calling `importallmacros_ue`. A true result skips the redundant macro
  bootstrap; confirm `debug_macro_exists` and `macro_bootstrap_skipped` in the
  status/bootstrap metadata when diagnosing session reuse.
- Interpret the newer debug lines carefully:
  - `Upload step: macro bootstrap helper: importallmacros_ue.sas ...`
    means the helper file upload finished; it is not the actual bootstrap
    submit
  - `SAS ODA macro bootstrap started at ...`
    means the wrapper has entered the real bootstrap submit
  - if the manual in-SAS macro probe is fast but the forced helper bootstrap
    probe stalls, treat that as evidence that the helper bootstrap path is the
    bottleneck rather than the `~/Macros` library contents
- When the user is debugging through PowerShell into Cygwin on Windows, prefer
  `--file` over inline `--code` for anything larger than the trivial
  `%put HELLO_FROM_ODA;` probe because shell quoting can silently truncate the
  SAS payload before submit.
- In Cygwin upload runners, call `/usr/bin/timeout` explicitly. A bare
  `timeout` can resolve to Windows `system32/timeout.exe` when PowerShell's
  PATH is inherited, causing `TIMEOUT /?` syntax errors before SAS runs.

## References

For slow SAS submission or collection, read `docs/SAS_RUNTIME_PERFORMANCE.md`
from the pipeline root. Distinguish local source inspection, transfer metadata,
actual SAS submit and result collection using timestamps. Confirm that the
actual persistent RPC is `bulk_transfer`, not only that the archive flag is
enabled. Profile frozen SAS source with `tools/profile_sas_source.pl`; preserve
dependency-result hashes as well as timings. This project uses
`run_sas_codes_or_script_in_ODA.pl` as the canonical runner, with thin aliases;
the MCP argument dispatcher is `DiffGWASDeps/SAS_ODA_MCP.pm`. Run
`bash install/check_sas_runtime.sh` after edits. Keep original warnings visible
and do not disable validation or change scientific calculations for speed.

Read `references/tooling-strategy.md` when deciding whether a workflow step belongs in a Codex skill, a project script, or a new Perl MCP server tool.
