# LD pruning and distance selection

Choose the selection method and missing-LD policy explicitly when reproducing a result. Establish the candidate set first using the same harmonization, P-value cutoff, and MAF rule. Rank differential candidates by raw differential P unless the analysis explicitly requests another signal. Rank common-association candidates by the minimum within-stratum association P after the common-hit filters.

| Method | When to use it | What removes a candidate |
| --- | --- | --- |
| Phased PLINK2 LD | Build-matched and ancestry-matched genotypes are available | An earlier lead has measured LD at or above the cutoff in the requested population rule. The current direct clumper can also apply a labeled distance fallback. |
| HaploReg4 LD | A HaploReg analysis is requested, or a suitable genotype panel is unavailable and HaploReg is configured | A reported HaploReg proxy meets the cutoff. Cache-only and cache-plus-web runs can differ on unresolved queries. |
| Distance only | The analysis requests a physical spacing rule or lacks usable LD data | An earlier lead on the same chromosome is within half of the specified total exclusion span. |

Use `ANY` when one requested population meeting the r² cutoff is sufficient and `ALL` when each requested population must meet it. A variant can be absent or monomorphic in one population and estimable in another. Treat an unavailable value as unknown. Keep lead selection separate from signed LD coloring and from grouping overlapping plot windows. Report LD-clumped or distance-spaced leads. Neither procedure establishes conditional association.

## Direct LD with phased genotypes

For the standard SAS pipeline route, select `--top-hit-selection-method ld --top-hit-ld-source PLINK2_1KG` and point `--top-hit-ld-pfile` and `--top-hit-ld-plink2` at the reference and executable. Confirm the reference genome build, variant IDs, allele representation, and population labels. For a Phase 3 phased panel, preserve the PGEN fileset and its population metadata so the pipeline can use `--r2-phased` separately in each requested population. [PLINK 2 LD documentation](https://www.cog-genomics.org/plink/2.0/ld#r2)

The direct clumper's `--window-kb 1000` sets the LD search radius. Its default `--fallback-dist-bp 1000000` sets a separate total physical span, so the fallback only compares pairs within ±500 kb. It applies when a pair has no jointly estimable LD in the requested populations and records `PRUNED_DISTANCE_FALLBACK`. A jointly estimable low-LD pair can keep both leads. The SAS `--top-hit-dist-bp` option is separate from this direct-clumper setting.

To reproduce the PGC direct analysis that kept unresolved candidates, call the Perl clumper explicitly with `--fallback-dist-bp 0`. The example uses the verifier TSV with `CHR`, `BP`, `SNP`, and `common_assoc_p` columns. Set the executable and panel paths for the current machine.

```bash
perl DiffGWASDeps/clump_top_hits_with_plink2_1kg.pl \
  --candidates common.candidates.tsv --signal-column common_assoc_p \
  --signal-threshold 5e-8 --pfile "$phase3_prefix" --plink2 "$plink2_exe" \
  --populations 'EUR EAS' --population-rule ANY \
  --r2-threshold 0.10 --window-kb 1000 --fallback-dist-bp 0 \
  --output-leads common.direct.leads.tsv --output-audit common.direct.audit.tsv \
  --output-cache common.direct.ld.tsv --output-status common.direct.reference.tsv
```

Check the reference-status output and audit for `NOT_ESTIMABLE` and `UNRESOLVED_NO_LD` before interpreting retained leads.

## HaploReg4 and distance only

For the explicit SAS HaploReg route, use `--top-hit-selection-method ld --top-hit-ld-source HAPLOREG4`. HaploReg uses the East Asian label `ASN` in this workflow. Supply a normalized candidate LD cache with `--top-hit-ld-cache-tsv` and declare its coverage with `--top-hit-ld-cache-min-r2`. The downloadable v4 archive used by this project begins at r² = 0.20. Below that cutoff, use a suitable genotype reference or live HaploReg queries that can answer the requested threshold. [HaploReg4](https://pubs.broadinstitute.org/mammals/haploreg/haploreg.php) · [Project archive benchmark](../../benchmark/HAPLOREG_LD_SUMMARY.md)

The SAS hybrid uses `--top-hit-ld-cache-miss-action WEB` to query missing SNP/population entries. `FAIL` disables that web lookup. This setting controls lookup availability. The separate spec field `top_hit_ld_query_failure_action` controls how SAS handles leads with no usable LD response. `DISTANCE` applies the configured exclusion span and labels affected rows `PRUNED_DISTANCE_FALLBACK`. `KEEP` leaves those comparisons unresolved. Preserve partial coverage in the audit and avoid treating an absent edge as measured zero LD. Use the [hybrid SAS benchmark program](../../benchmark/run_real_pgc_common_ld_cached_r2ge0p2.sas) for the published cache-plus-web replay.

For physical spacing without any LD queries, use `--top-hit-selection-method distance --top-hit-dist-bp 1000000` with the SAS pipeline. This excludes lower-ranked candidates within ±500 kb of a retained lead on the same chromosome. It still needs the same input candidate filters and ranking as the LD modes for an interpretable comparison.

## PGC schizophrenia reference results

These rows use a minimum within-stratum P below 5 × 10⁻⁸ and MAF above 0.01. The direct candidate TSV includes two additional qualifying allele rows at positions already represented in the HaploReg candidate CSV. The benchmark compares selection policies, which can change both the reference and the candidate set.

| Observed workflow | Candidates | Leads | Pruned by observed LD | Pruned by distance fallback |
| --- | ---: | ---: | ---: | ---: |
| HaploReg4 archive plus web, EUR/ASN ANY, r² ≥ 0.20 | 11,701 | 206 | 8,947 | 2,548 |
| Direct phased PLINK2, EUR/EAS ANY, r² ≥ 0.10, fallback disabled | 11,703 | 265 | 11,438 | 0 |
| Direct phased PLINK2, same input and threshold, current 1 Mb fallback | 11,703 | 120 | 11,262 | 321 |

Distance-only verification on the 11,703 candidate rows retained 103 leads at a 1 Mb total span. The direct run without fallback retained 145 leads labeled as having unresolved LD. The HaploReg hybrid replay produced matching lead and audit tables on SAS OnDemand and local Windows SAS after line-ending normalization. [Published common-association benchmark](https://www.frontiersin.org/journals/genetics/articles/10.3389/fgene.2026.1922359/full) · [HaploReg audit](../../benchmark/pgc_common_ld_cached_r2ge0p2_audit.tsv) · [Direct no-fallback audit](../../benchmark/pgc_common_plink2_1kg_audit.tsv)

Before plotting, reconcile the candidate, lead, measured-LD prune, and fallback counts. Retain the audit, reference-status table when available, reference and input versions, and the exact parameters. Feed the selected lead table to automatic plotting so the renderer uses the same selection policy.
