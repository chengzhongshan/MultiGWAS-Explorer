# Run the pipeline with local Windows SAS

Use this workflow when the analysis must execute in installed Windows SAS. Run from the MultiGWAS-Explorer project directory in Cygwin. Use Cygwin Perl and native Windows Python with SASPy. The existing SASPy configuration must contain a working Windows IOM profile named `winlocal`. [Windows SAS setup and troubleshooting](../../docs/SELECT_SAS_RUNTIME.md)

The example uses the PGC schizophrenia specification. Check that its input, output, and PLINK2 reference paths match the current machine. Set `MULTIGWAS_SPEC` to your local copy if needed. Set `SAS_LOCAL_MACRO_DIR` to your SAS autocall library if you have one. This library is separate from the short, dedicated staging directory, which must be writable and outside the original GWAS and macro directories.

```bash
(
  set -e
  export PIPELINE_PYTHON_BIN="$(cygpath -am "${WINDOWS_SAS_PYTHON:-$USERPROFILE/anaconda3/python.exe}")"
  sas_cfg="$(cygpath -am "${WINDOWS_SAS_CFGFILE:-$USERPROFILE/sascfg_winlocal_sasjava.py}")"
  sas_stage="$(cygpath -am "${WINDOWS_SAS_STAGE:-$USERPROFILE/sas_stage/multigwas_pgc}")"
  spec="${MULTIGWAS_SPEC:-configs/spec_pgc_scz_sex_common_automation.json}"
  mkdir -p "$sas_stage"

  SAS_LOCAL_HOME_DIR="$sas_stage" perl ./run_sas_codes_or_files_in_ODA.pl \
    --saspy-cfgname winlocal --saspy-cfgfile "$sas_cfg" \
    --check-saspy-connection-only --no-open-html

  sas_args=(--saspy-cfgname winlocal --saspy-cfgfile "$sas_cfg" \
    --local-sas-home "$sas_stage" \
    --no-gnuplot-fallback-on-sas-failure --no-gnuplot-fallback-on-sas-space)
  if [[ -n "${SAS_LOCAL_MACRO_DIR:-}" ]]; then
    sas_args+=(--local-sas-macro-dir "$(cygpath -am "$SAS_LOCAL_MACRO_DIR")")
  fi

  perl ./auto_prepare_and_run_diff_gwas.pl \
    --spec "$spec" --step plot_local_manhattan "${sas_args[@]}"

  perl ./auto_prepare_and_run_diff_gwas.pl \
    --spec "$spec" --target-snps rs185665940,rs10166057,rs4852780 \
    --step plot_local_gtf --local-gtf-window-bp 650000 \
    --local-gtf-fig-width 1500 --local-gtf-fig-height 1395 \
    --local-ld-display-mode heatmap --local-ld-reference-snp rs10166057 \
    --local-ld-population MAJOR4 --local-ld-r2-threshold 0 --force \
    "${sas_args[@]}"
)
```

- The Manhattan command follows the specification's automatic lead policy. To request common hits at genome-wide significance, add `--get-common-associations 1 --common-association-top-hit-threshold 5e-8` to that command. The example specification's filename says “common,” but its `get_common_associations` setting is off by default. [LD lead selection guide](ld-lead-selection.md)
- The GTF command plots the three supplied SNPs with rs10166057 as the LD reference. Their overlapping windows form one locus. The half-window is 650 kb before any expansion needed to cover the grouped targets. `MAJOR4` uses EUR, AFR, AMR, and EAS in the Phase 3 reference. The heatmap colors use r² × sign(Z), with zero as the minimum available r². These are display settings. Automatic clumping has separate settings.
- The GTF command retains `--force` from the original launcher. Omit it to reuse valid results and LD caches. Automatic Manhattan discovery may need the prepared wide table. For explicit GTF targets, check the log for tabix extraction of the local window when an indexed GWAS input is available.

## Verify the local result

- Confirm the log names `winlocal` and the intended staging directory. The helper filename still contains “ODA” even when the selected profile runs locally. The two fallback flags require a SAS-rendered result.
- If you supplied an autocall library, check that the submit log identifies it. If it is unavailable or empty, the runner can use its standard macro bootstrap. Check the SAS log for the first real error before retrying.
- Verify the HTML links to a nonempty PNG. For GTF, inspect the three target labels, the signed LD legend, and the gene track. Check the SAS log for a nonzero exon count. A completed transport alone does not prove the figure was rendered.
- When benchmarking local SAS against OnDemand, hold the inputs and LD settings fixed and time preparation, staging, submission, and collection separately. Record whether indexed subsets or cached plots were reused.
