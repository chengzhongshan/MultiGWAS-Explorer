#!/usr/bin/env perl
BEGIN {
    require File::Basename;
    require File::Spec;
    require Cwd;
    my $script_dir = Cwd::abs_path(File::Basename::dirname(__FILE__)) || File::Basename::dirname(__FILE__);
    my $bootstrap = File::Spec->catfile($script_dir, 'DiffGWASDeps', 'PipelineRuntimeEnv.pm');
    require $bootstrap;
    PipelineRuntimeEnv::bootstrap_local_perl(
        script_dir      => $script_dir,
        required_modules => [qw(
            Compress::Raw::Zlib
            IO::Compress::Gzip
            IO::Uncompress::Gunzip
            GD
            PDL
        )],
    );
}
use strict;
use warnings;

use FindBin qw($Bin);
use Getopt::Long qw(GetOptions);
use JSON::PP qw(decode_json encode_json);
use Scalar::Util qw(looks_like_number);
use GD;
use Text::ParseWords qw(parse_line);
use File::Spec;
use File::Basename qw(basename dirname);
use Digest::SHA qw(sha1_hex);
use File::Copy qw(copy);
use File::Path qw(make_path);
use File::Temp qw(tempfile);
use Fcntl qw(LOCK_EX LOCK_NB);
use POSIX qw(strftime ceil);
use Time::HiRes qw(time);
use IO::Uncompress::Gunzip qw($GunzipError);
use lib File::Spec->catdir($Bin, 'DiffGWASDeps');
use ChromosomeBounds qw(locus_window);
use StudyDesignFilters qw(cross_ancestry_filter_advisory);
use GWAS_Spec_Paths;

sub usage {
    return <<"USAGE";
Usage:
  perl auto_prepare_and_run_diff_gwas_with_gnuplot.pl --spec spec.json [options]
  perl auto_prepare_and_run_diff_gwas_with_gnuplot.pl --gwas-dir DIR [options]
  perl auto_prepare_and_run_diff_gwas_with_gnuplot.pl --input-merged combined.tsv.gz [options]

Plot selection for the local gnuplot / PDL backend:
  --plots LIST selects plot families for a normal preprocessing + plotting run.
  --step plot_NAME renders only the named plot stage; repeat --step for several.
  When any --step is supplied, it replaces --plots. Do not combine them.

Options:
  --gwas-dir DIR                Auto-detect GWAS inputs in this directory.
  --input-merged FILE           Import a combined cohort/meta GWAS table directly.
  --spec-out FILE.json          Save the generated spec at this path for reuse.
  --raw-column-alias-config FILE.json
                                With --gwas-dir, map unfamiliar raw headers to
                                canonical keys such as CHROM, ID, POS, BETA,
                                SE, PVAL. Example: {"ID":["MARKER_ID"]}.
  --group-label ACCESSION=LABEL Repeat for accession-only inputs such as
                                GCST90018574=EAS, GCST90018794=EUR+EAS.
  --plots LIST                  Plot families for a normal run. Comma list:
                                manhattan,local_manhattan,local_gtf,forest
  --manhattan-all-snps          Include every coordinate-valid SNP in genome-wide Manhattan.
                                Default: any displayed GWAS has P < 0.05.
  --manhattan-top-logp N        Cap -log10(P) in every genomewide track at N.
                                N is an integer of at least 8; default: 8.
  --include-x-chr               Include chromosome X / 23 in genomewide Manhattan.
                                Default: autosomes only.
  --manhattan-gwas-label-size N Genomewide track-label size; default 4.
  --manhattan-gwas-label-halo-size N
                                White label-underlay size; default 4, 0 disables.
                                Both use percent-of-image-height units, converted
                                to gnuplot points. Lowercase spec keys and matching
                                uppercase environment variables work too.
  --[no-]compute-meta           Calculated meta-analysis is OFF by default;
                                enable only for independent or covariance-modeled cohorts.
                                EAS versus EUR+EAS overlaps; justify rho first.
  --[no-]exclude-strand-ambiguous
                                Default: exclude A/T and C/G with uncertain strand;
                                inspect losses. Disable only after allele checks.
  --max-eaf-abs-diff N|none     Paired-GWAS effect-allele frequency difference.
                                Default: none. A positive limit may remove real
                                ancestry-enriched SNPs; harmonize alleles first.
  Spec key top_hit_maf_threshold
                                Default: 0; unknown-MAF top hits retained.
                                Positive cutoffs exclude unknown MAF and may
                                remove signals rare in one ancestry. The 0.01
                                EUR female/male demo cutoff is study-specific.
                                Missing-in-one-group SNPs cannot yield a paired
                                differential result even with filters off.
  --top-hit-differential-p-mode MODE
                                raw or standardized P for the local top-hit
                                cutoff top_hit_signal_thrshd (default: raw).
                                Spec key: top_hit_differential_p_mode. Applies
                                to local Manhattan/GTF and forest hit selection,
                                without changing plotted P tracks. Standardized
                                P is visualization-derived and exploratory.
  --top-hit-max-loci N          Stop after N automatic local top-hit leads.
                                Spec key: top_hit_max_loci; 0 means no limit.
                                Applies to local Manhattan/GTF and forest plots.
  --top-hit-1kg-maf-filter      For UNKNOWN top-hit MAF, exclude SNPs with MAF
                                below 0.01 in all 1KG Phase 3 superpopulations
                                (AFR, AMR, EAS, EUR, SAS). Default: off.
                                Missing reference SNPs remain UNKNOWN.
  --top-hit-1kg-maf-threshold N Change the optional 1KG cutoff; default 0.01.
  --step NAME                   Render only this plot stage; repeat for several:
                                plot_manhattan, plot_local_manhattan,
                                plot_local_gtf, or plot_forest.
  --force                       Force plot regeneration while reusing valid upstream data.
  --force-upstream              Explicitly rebuild upstream GWAS preparation.
  --check-paths                 Inspect configured local paths and exit.
  --reuse-legacy-preprocessing  Plot a validated prepared wide subset when the
                               older pairwise manifest omits allele-filter settings.
  --step-heartbeat-seconds N    Upstream progress interval. Default: 60; 0 disables.
  --display-gwas LIST           Comma-separated displayed GWAS tracks, shared with the
                                SAS ODA runner config. Use pair prefixes such as
                                ALL,EUR,ASN for differential tracks and GWAS labels
                                such as ALL_FEMALE or EUR_MALE for single-GWAS tracks.
                                LIST also accepts /PATTERN/[imsx] regex tokens.
  --exclude-manhattan-tracks LIST
                                Remove tracks from genomewide Manhattan only, e.g.
                                META,DIFFERENTIAL or ALL_FEMALE.
  --exclude-manhattan-track-regex REGEX
                                Remove genomewide tracks matching a Perl regex;
                                accepts PATTERN or /PATTERN/[imsx].
  --manhattan-track-order LIST  Put listed genomewide tracks first, bottom to top;
                                unlisted tracks retain their current order.
  --exclude-local-manhattan-tracks LIST  Remove local Manhattan scatter tracks.
  --local-manhattan-track-order LIST     Order local Manhattan scatter tracks.
  --exclude-local-gtf-tracks LIST        Remove local GTF scatter tracks.
  --local-gtf-track-order LIST           Order local GTF scatter tracks.
                                Every track LIST option accepts exact names,
                                META/DIFFERENTIAL, and /PATTERN/[imsx] regexes.
  --manhattan-differential-p-mode MODE
                                raw or standardized. Default: raw.
  --[no-]standardized-p-tracks
                                Add/remove standardized differential P tracks
                                in all three Manhattan/GTF plot families.
                                Default: off.
  --remove-X-chr / --no-remove-X-chr
                                Legacy aliases controlling X in gnuplot figures.
                                --no-remove-X-chr includes X, like --include-x-chr.
  --target-snps A,B,C           Override target SNP list.
                                With local plots only, explicit targets use the
                                indexed long GWAS directly and skip rebuilding
                                the genome-wide plotting-wide table.
                                Transitively overlapping SNP-centered windows
                                are combined and the shared plot window expands
                                to contain every member window.
  --target-snp-genes MAP        Optional SNP:GENE overrides, comma-separated. Example: rs17425819:JAK2,rs2564978:CR1
  --ld-snps A,B,C               Optional LD-linked SNPs to overlay with asterisks.
  --[no-]highlight-high-ld-snps Resolve and draw high-LD markers. Default: off.
                                Supplying --ld-snps also enables highlighting.
  --ld-marker-symbol NAME       star, plus, cross, circle, square, triangle, or diamond.
                                Default: star when highlighting is enabled.
  --ld-marker-color COLOR       Named or #RRGGBB marker color. Default: black.
  --ld-display-mode MODE        none, markers, heatmap, or both. Default: none.
                                heatmap maps r2*sign(Z) to a -1..1 diverging
                                colormap in the original colorbar position.
  --ld-r2-values MAP            Optional SNP:r2 pairs, comma-separated, for explicit
                                --ld-snps (example rs1:0.92,rs2:0.81).
  --ld-heatmap-colors LIST      Low-to-high #RRGGBB colors for the LD inset.
                                Default: #f7fbff,#6baed6,#54278f.
  --ld-cache FILE               Normalized direct-PLINK2 or HaploReg LD cache.
                                When omitted, configured 1KG data are used directly.
  --ld-reference-snp SNP       Use this target SNP as the LD reference when
                                several query SNPs share one locus. Default:
                                first target SNP in that locus.
  --ld-population POP           1KG population(s), or MAJOR4 for
                                EUR+AFR+AMR+EAS (default EUR).
  --ld-r2-threshold N           High-LD star threshold (default 0.8).
                                Heatmaps still use every estimable in-window r2;
                                this threshold does not discard color values.
  --[no-]ld-web-fallback        Query HaploReg only when the local cache misses
                                a query SNP (default enabled); successful queries
                                are saved in cache/haploreg_ld for reuse.
  --ld-audit-file FILE          Optional LD audit TSV; PRUNED_LD candidates linked
                                to a query lead SNP are marked automatically.
  --get-common-associations [VALUE]
                                Forward common-association mode to upstream preprocessing.
  --common-association-top-hit-threshold VALUE
                                Optional starting threshold for common-association mode.
  --reference-build BUILD      Override genome build for local GTF annotations:
                                hg19, hg38, or t2t. Default: auto-detect, then hg38 fallback.
  --local-manhattan-window-bp N Override local Manhattan half-window only.
                                Alias: --local-window-bp. Default: 1e7.
  --local-gtf-window-bp N       Override local GTF half-window only.
  --manhattan-title TEXT
  --local-manhattan-title TEXT
  --local-gtf-title TEXT
  --forest-title TEXT           Override the corresponding plot-family title.
  --figure-width N --figure-height N
                                Apply one pixel size to every requested plot type.
  --manhattan-fig-width N --manhattan-fig-height N
                                Genome-wide Manhattan dimensions in pixels.
  --local-manhattan-fig-width N --local-manhattan-fig-height N
                                Local Manhattan dimensions in pixels.
  --local-gtf-fig-width N --local-gtf-fig-height N
                                Local association-plus-GTF dimensions in pixels.
  --forest-fig-width N --forest-fig-height N
                                Forest-plot dimensions in pixels. Plot-specific
                                values override --figure-width/--figure-height.
  --local-max-hits-per-fig N    Override local Manhattan batch size.
  --local-manhattan-columns N   Override the number of loci columns per combined gnuplot local-Manhattan figure.
  --local-manhattan-annotation MODE  Under-column annotation for combined local Manhattan: labels, gtf, auto, none
                                     Default: gtf

If automatic spec generation fails (before gnuplot starts):
  1. Run the shared spec generator by itself to see candidate counts and
     'Skipped' reasons:
       perl auto_prepare_and_run_diff_gwas.pl --gwas-dir DIR --generate-spec-only
     Confirm DIR contains the original GWAS files, not just generated outputs.
  2. Check the first header row: gzip -dc FILE.gz | head -n 1 (or head -n 1
     FILE.tsv). Raw inputs need chromosome, SNP ID, position, effect/non-effect
     alleles, BETA or OR, SE, and P. Run the shared script with
     --print-columns-help for required columns in every supported input mode.
     A directory needs two compatible, distinguishable raw groups or one
     valid precomputed differential table.
  3. If raw headers use unfamiliar names, save aliases as JSON, e.g.
     {"ID":["MARKER_ID"],"POS":["GENOMIC_POS"],"PVAL":["PVALUE_LRT"]}
     Rerun this script with --gwas-dir DIR
     --raw-column-alias-config aliases.json --spec-out FILE.json. Alternatively,
     run the shared generator with those options plus --generate-spec-only,
     then run this script with --spec FILE.json. For accession-only names use
     --group-label GCST_ID=EAS (repeat for each group). Review inferred labels,
     pairs, genome build, and sample overlap before plotting.
  4. For one combined wide table use --input-merged FILE.gz; it needs
     CHR/BP/SNP plus at least two cohort BETA/SE/P blocks. If inference still
     fails, use the shared script's --print-spec-example to create a reviewed
     spec JSON, then run this script with --spec FILE.json. Save successful
     inference with --spec-out FILE.json for reuse.

Recommended interactive pattern:
  open this repository in VS Code, use the integrated shell for the current
  platform, and keep Codex in the same workspace if you are driving the local
  gnuplot pipeline through the MCP server.
USAGE
}

my $spec_file = '';
my $gwas_dir = '';
my $input_merged = '';
my $spec_out = '';
my $raw_column_alias_config = '';
my @group_label_args;
my $plots = 'manhattan,local_manhattan,local_gtf';
my @step_args;
my $force = 0;
my $force_upstream = 0;
my $check_paths = 0;
my $reuse_legacy_preprocessing = 0;
my $step_heartbeat_seconds = 60;
my $display_gwas_override = '';
my $exclude_manhattan_tracks_override = '';
my $exclude_manhattan_track_regex_override = '';
my $manhattan_track_order_override = '';
my $exclude_local_manhattan_tracks_override = '';
my $local_manhattan_track_order_override = '';
my $exclude_local_gtf_tracks_override;
my $local_gtf_track_order_override = '';
my $manhattan_differential_p_mode_override = '';
my $top_hit_differential_p_mode_override = '';
my $manhattan_top_logp_override;
my %manhattan_label_overrides;
my $standardized_p_tracks_override;
# Keep ancestry-overlap decisions in the shared spec; gnuplot forwards an
# explicit request but otherwise inherits the no-computed-meta default.
my $compute_meta_override;
my $exclude_strand_ambiguous_override;
my $max_eaf_abs_diff_override;
my $manhattan_all_snps;
my $target_snps_override = '';
my $target_snp_genes_override = '';
my $ld_snps_override = '';
my $ld_audit_file_override = '';
my $ld_cache_override = '';
my $ld_reference_snp_override = '';
my $ld_population_override = '';
my $ld_r2_threshold_override;
my $ld_web_fallback = 1;
my $highlight_high_ld_snps = 0;
my $ld_marker_symbol = 'star';
my $ld_marker_color = 'black';
my $ld_display_mode;
my $ld_r2_values_override = '';
my $ld_heatmap_colors = '#f7fbff,#6baed6,#54278f';
my $get_common_associations = '';
my $common_association_top_hit_threshold = '';
my $reference_build_override = '';
my $local_window_bp_override = '';
my $local_gtf_window_bp_override = '';
my $manhattan_title_override = '';
my $local_manhattan_title_override = '';
my $local_gtf_title_override = '';
my $forest_title_override = '';
my $figure_width_override = 0;
my $figure_height_override = 0;
my $manhattan_fig_width_override = 0;
my $manhattan_fig_height_override = 0;
my $local_manhattan_fig_width_override = 0;
my $local_manhattan_fig_height_override = 0;
my $local_gtf_fig_width_override = 0;
my $local_gtf_fig_height_override = 0;
my $forest_fig_width_override = 0;
my $forest_fig_height_override = 0;
my $local_max_hits_per_fig_override = 0;
my $top_hit_max_loci_override;
my $top_hit_1kg_maf_filter_override;
my $top_hit_1kg_maf_threshold_override;
my $local_manhattan_columns_override = 0;
my $local_manhattan_annotation_override = '';
my $remove_x_chr;
my $include_x_chr;
my $help = 0;

GetOptions(
    'spec=s'                  => \$spec_file,
    'gwas-dir=s'              => \$gwas_dir,
    'input-merged=s'          => \$input_merged,
    'spec-out=s'              => \$spec_out,
    'raw-column-alias-config=s' => \$raw_column_alias_config,
    'group-label=s@' => \@group_label_args,
    'plots=s'                 => \$plots,
    'manhattan-all-snps!'     => \$manhattan_all_snps,
    'step=s@'                 => \@step_args,
    'force!'                  => \$force,
    'force-upstream!'         => \$force_upstream,
    'check-paths'             => \$check_paths,
    'reuse-legacy-preprocessing!' => \$reuse_legacy_preprocessing,
    'step-heartbeat-seconds=i' => \$step_heartbeat_seconds,
    'display-gwas|display-tracks=s' => \$display_gwas_override,
    'exclude-manhattan-tracks|manhattan-exclude-tracks=s' => \$exclude_manhattan_tracks_override,
    'exclude-manhattan-track-regex|manhattan-exclude-track-regex=s' => \$exclude_manhattan_track_regex_override,
    'manhattan-track-order=s' => \$manhattan_track_order_override,
    'exclude-local-manhattan-tracks=s' => \$exclude_local_manhattan_tracks_override,
    'local-manhattan-track-order=s' => \$local_manhattan_track_order_override,
    'exclude-local-gtf-tracks|exclude-gtf-tracks=s' => \$exclude_local_gtf_tracks_override,
    'local-gtf-track-order|gtf-track-order=s' => \$local_gtf_track_order_override,
    'manhattan-differential-p-mode=s' => \$manhattan_differential_p_mode_override,
    'top-hit-differential-p-mode=s' => \$top_hit_differential_p_mode_override,
    'top-hit-max-loci=i' => \$top_hit_max_loci_override,
    'top-hit-1kg-maf-filter!' => \$top_hit_1kg_maf_filter_override,
    'top-hit-1kg-maf-threshold=f' => \$top_hit_1kg_maf_threshold_override,
    'manhattan-top-logp|genomewide-logp-cap=i' => \$manhattan_top_logp_override,
    'manhattan-gwas-label-size=f' => \$manhattan_label_overrides{manhattan_gwas_label_size},
    'manhattan-gwas-label-halo-size=f' => \$manhattan_label_overrides{manhattan_gwas_label_halo_size},
    'standardized-p-tracks!' => \$standardized_p_tracks_override,
    'compute-meta!'             => \$compute_meta_override,
    'exclude-strand-ambiguous!' => \$exclude_strand_ambiguous_override,
    'max-eaf-abs-diff=s' => \$max_eaf_abs_diff_override,
    'remove-x-chr!'            => \$remove_x_chr,
    'include-x-chr!'           => \$include_x_chr,
    'target-snps=s'           => \$target_snps_override,
    'target-snp-genes=s'      => \$target_snp_genes_override,
    'ld-snps|local-ld-snps=s' => \$ld_snps_override,
    'ld-audit-file|local-ld-audit-file=s' => \$ld_audit_file_override,
    'ld-cache|local-ld-cache=s' => \$ld_cache_override,
    'ld-reference-snp|local-ld-reference-snp=s' => \$ld_reference_snp_override,
    'ld-population|local-ld-population=s' => \$ld_population_override,
    'ld-r2-threshold|local-ld-r2-threshold=f' => \$ld_r2_threshold_override,
    'ld-web-fallback|local-ld-web-fallback!' => \$ld_web_fallback,
    'highlight-high-ld-snps|local-highlight-high-ld-snps!' => \$highlight_high_ld_snps,
    'ld-marker-symbol|local-ld-marker-symbol=s' => \$ld_marker_symbol,
    'ld-marker-color|local-ld-marker-color=s' => \$ld_marker_color,
    'ld-display-mode|local-ld-display-mode=s' => \$ld_display_mode,
    'ld-r2-values|local-ld-r2-values=s' => \$ld_r2_values_override,
    'ld-heatmap-colors|local-ld-heatmap-colors=s' => \$ld_heatmap_colors,
    'get-common-associations:s' => \$get_common_associations,
    'common-association-top-hit-threshold=s' => \$common_association_top_hit_threshold,
    'reference-build=s'       => \$reference_build_override,
    'local-manhattan-window-bp|local-window-bp=s' => \$local_window_bp_override,
    'local-gtf-window-bp=s'   => \$local_gtf_window_bp_override,
    'manhattan-title=s'       => \$manhattan_title_override,
    'local-manhattan-title=s' => \$local_manhattan_title_override,
    'local-gtf-title=s'       => \$local_gtf_title_override,
    'forest-title=s'          => \$forest_title_override,
    'figure-width|plot-width=i' => \$figure_width_override,
    'figure-height|plot-height=i' => \$figure_height_override,
    'manhattan-fig-width=i' => \$manhattan_fig_width_override,
    'manhattan-fig-height=i' => \$manhattan_fig_height_override,
    'local-manhattan-fig-width=i' => \$local_manhattan_fig_width_override,
    'local-manhattan-fig-height=i' => \$local_manhattan_fig_height_override,
    'local-gtf-fig-width=i' => \$local_gtf_fig_width_override,
    'local-gtf-fig-height=i' => \$local_gtf_fig_height_override,
    'forest-fig-width=i' => \$forest_fig_width_override,
    'forest-fig-height=i' => \$forest_fig_height_override,
    'local-max-hits-per-fig=i'=> \$local_max_hits_per_fig_override,
    'local-manhattan-columns=i'=> \$local_manhattan_columns_override,
    'local-manhattan-annotation=s'=> \$local_manhattan_annotation_override,
    'help!'                   => \$help,
) or die usage();

if ($help || (!$spec_file && !$input_merged && !$gwas_dir)) {
    print usage();
    exit($help ? 0 : 1);
}
die "Choose only one of --spec, --gwas-dir, or --input-merged\n"
    if (length($spec_file) && (length($input_merged) || length($gwas_dir)))
        || (length($input_merged) && length($gwas_dir));
die "--spec-out requires --gwas-dir or --input-merged\n"
    if length($spec_out) && !length($input_merged) && !length($gwas_dir);
die "--group-label applies only to --gwas-dir input\n"
    if @group_label_args && !length($gwas_dir);
die "--raw-column-alias-config applies only to --gwas-dir raw inputs; for --spec add raw_column_aliases to the spec JSON\n"
    if length($raw_column_alias_config) && !length($gwas_dir);
die "--manhattan-top-logp must be an integer of at least 8\n"
    if defined($manhattan_top_logp_override) && $manhattan_top_logp_override < 8;
die "--check-paths requires an existing --spec\n" if $check_paths && !length $spec_file;
if (length($input_merged) || length($gwas_dir)) {
    if (length $spec_out) {
        $spec_file = $spec_out;
    }
    else {
        my $fh;
        ($fh, $spec_file) = tempfile('gnuplot_merged_XXXX', SUFFIX => '.spec.json', TMPDIR => 1, UNLINK => 0);
        close $fh or die "Cannot close generated spec $spec_file: $!\n";
    }
    run_cmd([
        $^X,
        File::Spec->catfile($Bin, 'auto_prepare_and_run_diff_gwas.pl'),
        (length($input_merged) ? ('--input-merged', $input_merged) : ('--gwas-dir', $gwas_dir)),
        '--spec-out', $spec_file,
        '--generate-spec-only',
        (length($raw_column_alias_config) ? ('--raw-column-alias-config', $raw_column_alias_config) : ()),
        (map { ('--group-label', $_) } @group_label_args),
        (defined($compute_meta_override) ? ($compute_meta_override ? '--compute-meta' : '--no-compute-meta') : ()),
        (defined($exclude_strand_ambiguous_override) ? ($exclude_strand_ambiguous_override ? '--exclude-strand-ambiguous' : '--no-exclude-strand-ambiguous') : ()),
        (defined($max_eaf_abs_diff_override) ? ('--max-eaf-abs-diff', $max_eaf_abs_diff_override) : ()),
        (length($local_gtf_window_bp_override) ? ('--local-gtf-window-bp', $local_gtf_window_bp_override) : ()),
        (defined($exclude_local_gtf_tracks_override) ? ('--exclude-local-gtf-tracks', $exclude_local_gtf_tracks_override) : ()),
        (defined($standardized_p_tracks_override)
            ? ($standardized_p_tracks_override ? '--standardized-p-tracks' : '--no-standardized-p-tracks') : ()),
        (defined($manhattan_top_logp_override)
            ? ('--manhattan-top-logp', $manhattan_top_logp_override) : ()),
        (map { defined($manhattan_label_overrides{$_})
            ? ('--' . ($_ =~ s/_/-/gr), $manhattan_label_overrides{$_}) : () }
            qw(manhattan_gwas_label_size manhattan_gwas_label_halo_size)),
        (length($top_hit_differential_p_mode_override)
            ? ('--top-hit-differential-p-mode', $top_hit_differential_p_mode_override) : ()),
        (defined($top_hit_max_loci_override)
            ? ('--top-hit-max-loci', $top_hit_max_loci_override) : ()),
        (defined($top_hit_1kg_maf_filter_override)
            ? ($top_hit_1kg_maf_filter_override ? '--top-hit-1kg-maf-filter' : '--no-top-hit-1kg-maf-filter') : ()),
        (defined($top_hit_1kg_maf_threshold_override)
            ? ('--top-hit-1kg-maf-threshold', $top_hit_1kg_maf_threshold_override) : ()),
    ], 'auto-generate GWAS comparison spec');
    my $generated_spec = load_json($spec_file);
    $generated_spec->{configs_dir} = dirname(localize_path($spec_file));
    open my $generated_fh, '>', $spec_file
        or die "Cannot write generated spec $spec_file: $!\n";
    print {$generated_fh} encode_json($generated_spec), "\n";
    close $generated_fh or die "Cannot close generated spec $spec_file: $!\n";
    print "Generated reusable merged GWAS spec: $spec_file\n";
}
$ld_population_override = uc($ld_population_override || '');
die "--ld-population must be AFR, AMR, ASN/EAS, EUR, MAJOR4, or a comma/plus-separated list of those populations\n"
    if length($ld_population_override)
       && !valid_local_ld_population_spec($ld_population_override);
$manhattan_differential_p_mode_override = lc(trim($manhattan_differential_p_mode_override));
die "--manhattan-differential-p-mode must be raw or standardized\n"
    if length($manhattan_differential_p_mode_override)
       && $manhattan_differential_p_mode_override !~ /^(?:raw|standardized)$/;
$ld_marker_symbol = lc(trim($ld_marker_symbol || 'star'));
die "--ld-marker-symbol must be star, plus, cross, circle, square, triangle, or diamond\n"
    unless $ld_marker_symbol =~ /^(?:star|plus|cross|circle|square|triangle|diamond)$/;
die "--ld-marker-color must be a named color or #RRGGBB\n"
    unless $ld_marker_color =~ /^(?:#[0-9A-Fa-f]{6}|[A-Za-z][A-Za-z0-9_-]*)$/;
my @ld_heatmap_colors = split /,/, $ld_heatmap_colors;
die "--ld-heatmap-colors requires at least two comma-separated #RRGGBB colors\n"
    unless @ld_heatmap_colors >= 2
        && !grep { trim($_) !~ /^#[0-9A-Fa-f]{6}$/ } @ld_heatmap_colors;
$ld_heatmap_colors = join(',', map { lc(trim($_)) } @ld_heatmap_colors);

$manhattan_fig_width_override ||= $figure_width_override;
$manhattan_fig_height_override ||= $figure_height_override;
$local_manhattan_fig_width_override ||= $figure_width_override;
$local_manhattan_fig_height_override ||= $figure_height_override;
$local_gtf_fig_width_override ||= $figure_width_override;
$local_gtf_fig_height_override ||= $figure_height_override;
$forest_fig_width_override ||= $figure_width_override;
$forest_fig_height_override ||= $figure_height_override;
for my $dimension (
    $manhattan_fig_width_override, $manhattan_fig_height_override,
    $local_manhattan_fig_width_override, $local_manhattan_fig_height_override,
    $local_gtf_fig_width_override, $local_gtf_fig_height_override,
    $forest_fig_width_override, $forest_fig_height_override,
) {
    next unless $dimension;
    die "Figure dimensions must be between 200 and 10000 pixels\n"
        unless $dimension >= 200 && $dimension <= 10000;
}

$spec_file = PipelineRuntimeEnv::cygwin_drive_path($spec_file) if length $spec_file;
die "Spec file not found: $spec_file\n" unless -f $spec_file;

my %requested = normalize_requested_plots($plots, \@step_args);
die "No gnuplot plot steps were requested.\n" unless grep { $requested{$_} } qw(plot_manhattan plot_local_manhattan plot_local_gtf plot_forest);

my $spec = load_json($spec_file);
GWAS_Spec_Paths::normalize_paths($spec);
for my $key (qw(manhattan_gwas_label_size manhattan_gwas_label_halo_size)) {
    my $value = $manhattan_label_overrides{$key} // $ENV{uc $key} // $spec->{$key} // 4;
    die "$key must be a positive number (halo size may be zero)\n"
        unless "$value" =~ /^(?:\d+(?:\.\d*)?|\.\d+)$/
            && ($key =~ /halo/ ? $value >= 0 : $value > 0);
    $spec->{$key} = 0 + $value;
}
$spec->{top_hit_max_loci} = $top_hit_max_loci_override
    if defined $top_hit_max_loci_override;
$spec->{top_hit_1kg_maf_filter} = $top_hit_1kg_maf_filter_override ? 1 : 0
    if defined $top_hit_1kg_maf_filter_override;
$spec->{top_hit_1kg_maf_threshold} = $top_hit_1kg_maf_threshold_override
    if defined $top_hit_1kg_maf_threshold_override;
die "top_hit_1kg_maf_threshold must be greater than 0 and less than 0.5\n"
    unless ($spec->{top_hit_1kg_maf_threshold} // 0.01) > 0
        && ($spec->{top_hit_1kg_maf_threshold} // 0.01) < 0.5;
die "--top-hit-max-loci must be zero or a positive integer\n"
    unless defined($spec->{top_hit_max_loci} // 0)
       && ($spec->{top_hit_max_loci} // 0) =~ /^(?:0|[1-9]\d*)$/;
$spec->{top_hit_differential_p_mode} = lc(trim($top_hit_differential_p_mode_override))
    if length($top_hit_differential_p_mode_override);
die "--top-hit-differential-p-mode must be raw or standardized\n"
    unless lc($spec->{top_hit_differential_p_mode} // 'raw') =~ /^(?:raw|standardized)$/;
$spec->{compute_meta} = $compute_meta_override ? 1 : 0
    if defined $compute_meta_override;
if (!length($input_merged) && !length($gwas_dir)) {
    $spec->{exclude_strand_ambiguous} = $exclude_strand_ambiguous_override ? 1 : 0
        if defined $exclude_strand_ambiguous_override;
    $spec->{max_eaf_abs_diff} = lc($max_eaf_abs_diff_override) eq 'none' ? '' : $max_eaf_abs_diff_override
        if defined $max_eaf_abs_diff_override;
    if (my $advisory = cross_ancestry_filter_advisory($spec)) {
        print STDERR "[science] $advisory\n";
    }
}
my $explicit_target_local_only = length(trim(
    $target_snps_override || $spec->{target_snps} || ''
))
    && ($requested{plot_local_manhattan} || $requested{plot_local_gtf})
    && !$requested{plot_manhattan}
    && !$requested{plot_forest};
$remove_x_chr = defined($include_x_chr)
    ? ($include_x_chr ? 0 : 1)
    : (defined($remove_x_chr) ? ($remove_x_chr ? 1 : 0)
        : ($spec->{include_x_chr} ? 0 : 1));
$manhattan_all_snps = defined($manhattan_all_snps)
    ? ($manhattan_all_snps ? 1 : 0)
    : ($spec->{manhattan_all_snps} ? 1 : 0);
my $default_gtf_signed_ld = !defined($ld_display_mode)
    && !exists($spec->{local_ld_display_mode})
    && !$highlight_high_ld_snps
    && !length(trim($ld_snps_override));
$ld_r2_threshold_override = 0 + (
    defined($ld_r2_threshold_override)
      ? $ld_r2_threshold_override
      : ($spec->{local_ld_r2_threshold} // 0)
);
die "--ld-r2-threshold must be between 0 and 1\n"
    unless $ld_r2_threshold_override >= 0 && $ld_r2_threshold_override <= 1;
$ld_display_mode = lc(trim($ld_display_mode // $spec->{local_ld_display_mode} // 'none'));
die "--ld-display-mode must be none, markers, heatmap, or both\n"
    unless $ld_display_mode =~ /^(?:none|markers|heatmap|both)$/;
$ld_display_mode = 'markers'
    if $ld_display_mode eq 'none' && ($highlight_high_ld_snps || length(trim($ld_snps_override)));
$highlight_high_ld_snps = 1 if $ld_display_mode ne 'none';
my $gtf_ld_display_mode = $default_gtf_signed_ld ? 'heatmap' : $ld_display_mode;
$ld_population_override = uc(
    $ld_population_override || $spec->{local_ld_population} || 'EUR'
);
die "--ld-population must be AFR, AMR, ASN/EAS, EUR, MAJOR4, or a comma/plus-separated list of those populations\n"
    unless valid_local_ld_population_spec($ld_population_override);
die "--step-heartbeat-seconds must be zero or a positive integer\n"
    if $step_heartbeat_seconds < 0;
my $target_snp_gene_overrides = parse_target_snp_gene_overrides(
    spec_value => $spec->{target_snp_genes},
    cli_value  => $target_snp_genes_override,
);
my $artifact_stem = $spec->{artifact_stem} || $spec->{project_tag} || 'diff_gwas';
my $workdir_local = resolve_portable_workdir($spec->{workdir} || $Bin, $Bin);
my $configs_dir_local = localize_path($spec->{configs_dir}
    || File::Spec->catdir($workdir_local, 'configs'));
my $output_dir_local = localize_path($spec->{output_dir} || $spec->{input_dir} || $Bin);
my $shared_gtf_cache_local = localize_path(
    $spec->{gtf_cache_dir} || File::Spec->catdir($workdir_local, 'cache', 'gtf')
);

GWAS_Spec_Paths::check_paths(
    { %$spec, output_dir => $output_dir_local, configs_dir => $configs_dir_local,
      gtf_cache_dir => $shared_gtf_cache_local },
    project_dir => $Bin, workdir => $workdir_local, report => $check_paths,
);
exit 0 if $check_paths;

make_path($configs_dir_local) unless -d $configs_dir_local;
make_path($output_dir_local) unless -d $output_dir_local;
make_path($shared_gtf_cache_local) unless -d $shared_gtf_cache_local;

my $runner_config_local = File::Spec->catfile($configs_dir_local, "auto_${artifact_stem}_runner.json");
my $preset_config_local = File::Spec->catfile($configs_dir_local, "auto_${artifact_stem}_preset.json");

my $reused_existing_runner = 0;
my $has_runner_override = 0;
my ($raw_issue, $legacy_filters) = raw_pairwise_manifest_issue($spec);
my $reuse_legacy_wide = 0;
if ($raw_issue && !$force_upstream && !$explicit_target_local_only) {
    if (!$legacy_filters) {
        die "$raw_issue Use --force-upstream to rebuild the differential GWAS.\n";
    }
    die "$raw_issue Use --reuse-legacy-preprocessing to plot the existing wide table, "
      . "or --force-upstream to recompute with the requested filters.\n"
        unless $reuse_legacy_preprocessing;
    $reuse_legacy_wide = 1;
    warn "[prep] $raw_issue The existing wide table will be verified before plotting.\n";
}
for my $override_value (
    $display_gwas_override,
    $exclude_manhattan_tracks_override,
    $exclude_manhattan_track_regex_override,
    $manhattan_track_order_override,
    $exclude_local_manhattan_tracks_override,
    $local_manhattan_track_order_override,
    $exclude_local_gtf_tracks_override,
    $local_gtf_track_order_override,
    $manhattan_differential_p_mode_override,
    $top_hit_differential_p_mode_override,
    $target_snps_override,
    $target_snp_genes_override,
    $get_common_associations,
    $common_association_top_hit_threshold,
    $reference_build_override,
    $local_window_bp_override,
    $local_gtf_window_bp_override,
    $manhattan_title_override,
    $local_manhattan_title_override,
    $local_gtf_title_override,
    $forest_title_override,
) {
    if (defined $override_value && length $override_value) {
        $has_runner_override = 1;
        last;
    }
}
$has_runner_override = 1 if $local_max_hits_per_fig_override;
$has_runner_override = 1 if defined $top_hit_max_loci_override;
$has_runner_override = 1 if defined $top_hit_1kg_maf_filter_override || defined $top_hit_1kg_maf_threshold_override;
$has_runner_override = 1 if defined $compute_meta_override;
$has_runner_override = 1 if defined $standardized_p_tracks_override;
$has_runner_override = 1 if defined $manhattan_top_logp_override;
$has_runner_override = 1 if defined $exclude_local_gtf_tracks_override;
$has_runner_override = 1 if defined $exclude_strand_ambiguous_override || defined $max_eaf_abs_diff_override;
$has_runner_override = 1 if $reuse_legacy_wide;
$has_runner_override = 1 if $manhattan_all_snps && ($spec->{source_mode} || '') ne 'merged_gwas_table';
if (!$manhattan_all_snps && ($spec->{source_mode} || '') ne 'merged_gwas_table'
    && -f $runner_config_local) {
    my $cached_runner = load_json($runner_config_local);
    $has_runner_override = 1 if $cached_runner->{MANHATTAN_ALL_SNPS};
    my $want_meta = exists($spec->{compute_meta}) ? $spec->{compute_meta} : 0;
    my $has_meta = ($cached_runner->{DATA_GZ} || '') =~ /\.meta_ivw\.final\.tsv\.gz$/;
    $has_runner_override = 1 if !!$want_meta != !!$has_meta;
}
if (-f $runner_config_local) {
    my $cached_runner = load_json($runner_config_local);
    my $requested_std_tracks = defined($standardized_p_tracks_override)
        ? $standardized_p_tracks_override : ($spec->{standardized_p_tracks} || 0);
    $has_runner_override = 1
        if !!$requested_std_tracks != !!($cached_runner->{STANDARDIZED_P_TRACKS} || 0);
    my $requested_top_logp = defined($manhattan_top_logp_override)
        ? $manhattan_top_logp_override : ($spec->{manhattan_top_logp} // 8);
    $has_runner_override = 1
        if "$requested_top_logp" ne ("" . ($cached_runner->{MANHATTAN_TOP_LOGP} // 8));
    for my $key (qw(manhattan_gwas_label_size manhattan_gwas_label_halo_size)) {
        $has_runner_override = 1
            if !defined($cached_runner->{uc $key}) || $cached_runner->{uc $key} != $spec->{$key};
    }
    my $requested_hit_p_mode = lc($spec->{top_hit_differential_p_mode} // 'raw');
    $has_runner_override = 1
        if $requested_hit_p_mode ne lc($cached_runner->{TOP_HIT_DIFFERENTIAL_P_MODE} // 'raw');
    $has_runner_override = 1
        if ($spec->{top_hit_signal_thrshd} // '1e-6') ne ($cached_runner->{TOP_HIT_SIGNAL_THRSHD} // '1e-6');
    $has_runner_override = 1
        if ($spec->{top_hit_max_loci} // 0) != ($cached_runner->{TOP_HIT_MAX_LOCI} // 0);
    $has_runner_override = 1
        if !!($spec->{top_hit_1kg_maf_filter} // 0) != !!($cached_runner->{TOP_HIT_1KG_MAF_FILTER} // 0)
        || ($spec->{top_hit_1kg_maf_threshold} // 0.01) != ($cached_runner->{TOP_HIT_1KG_MAF_THRESHOLD} // 0.01);
    $has_runner_override = 1
        if !!($cached_runner->{MANHATTAN_INCLUDE_X_CHR} || 0) != !!(!$remove_x_chr);
    my $requested_exclusions = length($exclude_manhattan_tracks_override)
        ? $exclude_manhattan_tracks_override : ($spec->{exclude_manhattan_tracks} || '');
    my $requested_exclusion_regex = length($exclude_manhattan_track_regex_override)
        ? $exclude_manhattan_track_regex_override : ($spec->{exclude_manhattan_track_regex} || '');
    my $requested_order = length($manhattan_track_order_override)
        ? $manhattan_track_order_override : ($spec->{manhattan_track_order} || '');
    my @local_plot_specs = (
        [$exclude_local_manhattan_tracks_override, 'exclude_local_manhattan_tracks', 'LOCAL_MANHATTAN_EXCLUDED_TRACKS'],
        [$local_manhattan_track_order_override, 'local_manhattan_track_order', 'LOCAL_MANHATTAN_ORDER_PRIORITY'],
        [$exclude_local_gtf_tracks_override, 'exclude_local_gtf_tracks', 'GTF_EXCLUDED_TRACKS'],
        [$local_gtf_track_order_override, 'local_gtf_track_order', 'GTF_ORDER_PRIORITY'],
    );
    $has_runner_override = 1
        if $requested_exclusions || ($cached_runner->{MANHATTAN_EXCLUDED_TRACKS} || '')
        || $requested_exclusion_regex ne ($cached_runner->{MANHATTAN_EXCLUDE_TRACK_REGEX} || '')
        || $requested_order || ($cached_runner->{MANHATTAN_ORDER_PRIORITY} || '');
    for my $plot_spec (@local_plot_specs) {
        $has_runner_override = 1
            if $plot_spec->[0] || ($spec->{ $plot_spec->[1] } || '')
            || ($cached_runner->{ $plot_spec->[2] } || '');
    }
}
# A direct import creates a new spec, which may have different display tracks from
# a cached runner with the same artifact name (for example, a prior Meta-only run).
$has_runner_override = 1 if length($input_merged) || length($gwas_dir);

if (!$force_upstream && !$has_runner_override && -f $runner_config_local) {
    my $existing_runner = load_json($runner_config_local);
    my $existing_data = localize_path($existing_runner->{DATA_GZ} || '');
    if ($existing_data && -s $existing_data) {
        my ($ok, $why_not) = runner_wide_cache_is_reusable($existing_runner);
        if ($ok) {
        $reused_existing_runner = 1;
        print "[skip] reusing existing runner config and wide subset for gnuplot pipeline\n";
        }
        else {
            print "[info] refreshing upstream preprocessing because the cached wide subset is not reusable: $why_not\n";
        }
    }
}

if (!$reused_existing_runner) {
    run_upstream_preprocessing(
        spec_file                       => $spec_file,
        force                           => $force_upstream,
        step_heartbeat_seconds          => $step_heartbeat_seconds,
        manhattan_all_snps              => $manhattan_all_snps,
        include_x_chr                   => !$remove_x_chr,
        display_gwas_override           => $display_gwas_override,
        exclude_manhattan_tracks_override => $exclude_manhattan_tracks_override,
        exclude_manhattan_track_regex_override => $exclude_manhattan_track_regex_override,
        manhattan_track_order_override => $manhattan_track_order_override,
        exclude_local_manhattan_tracks_override => $exclude_local_manhattan_tracks_override,
        local_manhattan_track_order_override => $local_manhattan_track_order_override,
        exclude_local_gtf_tracks_override => $exclude_local_gtf_tracks_override,
        local_gtf_track_order_override => $local_gtf_track_order_override,
        manhattan_differential_p_mode_override => $manhattan_differential_p_mode_override,
        top_hit_differential_p_mode_override => $top_hit_differential_p_mode_override,
        top_hit_max_loci_override       => $top_hit_max_loci_override,
        top_hit_1kg_maf_filter_override => $top_hit_1kg_maf_filter_override,
        top_hit_1kg_maf_threshold_override => $top_hit_1kg_maf_threshold_override,
        standardized_p_tracks_override => $standardized_p_tracks_override,
        manhattan_top_logp_override => $manhattan_top_logp_override,
        manhattan_gwas_label_size => $spec->{manhattan_gwas_label_size},
        manhattan_gwas_label_halo_size => $spec->{manhattan_gwas_label_halo_size},
        compute_meta_override           => $compute_meta_override,
        exclude_strand_ambiguous_override => $exclude_strand_ambiguous_override,
        max_eaf_abs_diff_override => $max_eaf_abs_diff_override,
        target_snps_override            => $target_snps_override,
        target_snp_genes_override       => $target_snp_genes_override,
        get_common_associations         => $get_common_associations,
        common_association_top_hit_threshold => $common_association_top_hit_threshold,
        reference_build_override        => $reference_build_override,
        local_window_bp_override        => $local_window_bp_override,
        local_gtf_window_bp_override    => $local_gtf_window_bp_override,
        manhattan_title_override        => $manhattan_title_override,
        local_manhattan_title_override  => $local_manhattan_title_override,
        local_gtf_title_override        => $local_gtf_title_override,
        forest_title_override           => $forest_title_override,
        local_max_hits_per_fig_override => $local_max_hits_per_fig_override,
        config_only                     => $reuse_legacy_wide || ($explicit_target_local_only && !$force_upstream),
    );
}

die "Runner config was not generated: $runner_config_local\n" unless -f $runner_config_local;
my $runner = load_json($runner_config_local);
if ($reuse_legacy_wide) {
    my ($ok, $why_not) = runner_wide_cache_is_reusable($runner);
    die "Cannot reuse the prepared wide GWAS table: $why_not. Use --force-upstream to rebuild.\n" unless $ok;
    print "[skip] verified prepared wide GWAS table; upstream preprocessing skipped\n";
}
my @manhattan_source_pcols = (
    $runner->{MANHATTAN_P_VAR},
    @{ ref($runner->{MANHATTAN_OTHER_P_VARS}) eq 'ARRAY' ? $runner->{MANHATTAN_OTHER_P_VARS} : [] },
);
my $plot_runner_config_local = $runner_config_local;
if (-f $preset_config_local) {
    my $preset = load_json($preset_config_local);
    my %alias = (
        %{ $preset->{alias_map} || {} },
        %{ $preset->{post_alias_map} || {} },
    );
    if (%alias) {
        for my $key (qw(MANHATTAN_P_VAR LOCAL_MANHATTAN_P_VAR TOP_HIT_FOCUS_PVAR)) {
            my $value = $runner->{$key} || '';
            $runner->{$key} = $alias{$value} if exists $alias{$value};
        }
        if (ref($runner->{MANHATTAN_OTHER_P_VARS}) eq 'ARRAY') {
            $runner->{MANHATTAN_OTHER_P_VARS} = [
                map { $alias{$_} || $_ } @{ $runner->{MANHATTAN_OTHER_P_VARS} }
            ];
        }
        if (ref($runner->{LOCAL_MANHATTAN_OTHER_P_VARS}) eq 'ARRAY') {
            $runner->{LOCAL_MANHATTAN_OTHER_P_VARS} = [
                map { $alias{$_} || $_ } @{ $runner->{LOCAL_MANHATTAN_OTHER_P_VARS} }
            ];
        }
        for my $key (qw(GTF_ASSOC_PVARS GTF_ZSCORE_VARS COMMON_ASSOC_P_VARS COMMON_ASSOC_BETA_VARS)) {
            $runner->{$key} = join(' ', map { $alias{$_} || $_ }
                grep { length } split /\s+/, ($runner->{$key} || ''));
        }
        if (defined $runner->{TOP_HIT_FILTER_EXPR}) {
            $runner->{TOP_HIT_FILTER_EXPR} =~ s/\b([A-Za-z][A-Za-z0-9_]*)\b/
                exists $alias{$1} ? $alias{$1} : $1/ge;
        }
        $plot_runner_config_local = File::Spec->catfile(
            $configs_dir_local, "auto_${artifact_stem}_gnuplot_runner.json");
        open my $plot_fh, '>', $plot_runner_config_local
            or die "Cannot write $plot_runner_config_local: $!\n";
        print {$plot_fh} encode_json($runner), "\n";
        close $plot_fh or die "Cannot close $plot_runner_config_local: $!\n";
    }
}
$runner->{MANHATTAN_FIG_WIDTH} = $manhattan_fig_width_override if $manhattan_fig_width_override;
$runner->{MANHATTAN_FIG_HEIGHT} = $manhattan_fig_height_override if $manhattan_fig_height_override;
$runner->{LOCAL_MANHATTAN_FIG_WIDTH} = $local_manhattan_fig_width_override if $local_manhattan_fig_width_override;
$runner->{LOCAL_MANHATTAN_FIG_HEIGHT} = $local_manhattan_fig_height_override if $local_manhattan_fig_height_override;
$runner->{GTF_DESIGN_WIDTH} = $local_gtf_fig_width_override if $local_gtf_fig_width_override;
$runner->{GTF_DESIGN_HEIGHT} = $local_gtf_fig_height_override if $local_gtf_fig_height_override;
$runner->{FOREST_FIG_WIDTH} = $forest_fig_width_override if $forest_fig_width_override;
$runner->{FOREST_FIG_HEIGHT} = $forest_fig_height_override if $forest_fig_height_override;
$ld_reference_snp_override = trim(
    $ld_reference_snp_override
      || $runner->{LOCAL_LD_REFERENCE_SNP}
      || $spec->{local_ld_reference_snp}
      || ''
);

my $gnuplot = find_gnuplot_exe();
print "Using gnuplot executable: $gnuplot\n";

my $wide_data_local = localize_path($runner->{DATA_GZ});
if (!-s $wide_data_local) {
    die "Wide input file not found: $wide_data_local\n"
        unless $explicit_target_local_only
            && -s localize_path($runner->{SOURCE_LONG_GZ} || '');
    print "[skip] explicit local targets do not require the full plotting-wide table; "
        . "using the indexed long GWAS source instead\n";
}

my @manhattan_pcols = (
    $runner->{MANHATTAN_P_VAR},
    @{ ref($runner->{MANHATTAN_OTHER_P_VARS}) eq 'ARRAY' ? $runner->{MANHATTAN_OTHER_P_VARS} : [] },
);

my @manhattan_labels = split /\|/, ($runner->{MANHATTAN_GWAS_LABEL_NAMES} || join('|', @manhattan_pcols));
my @local_manhattan_pcols = (
    $runner->{LOCAL_MANHATTAN_P_VAR} || $runner->{MANHATTAN_P_VAR},
    @{ ref($runner->{LOCAL_MANHATTAN_OTHER_P_VARS}) eq 'ARRAY'
        ? $runner->{LOCAL_MANHATTAN_OTHER_P_VARS}
        : (ref($runner->{MANHATTAN_OTHER_P_VARS}) eq 'ARRAY'
            ? $runner->{MANHATTAN_OTHER_P_VARS} : []) },
);
my @local_manhattan_labels = split /\|/,
    ($runner->{LOCAL_MANHATTAN_GWAS_LABEL_NAMES}
        || $runner->{MANHATTAN_GWAS_LABEL_NAMES}
        || join('|', @local_manhattan_pcols));

my @gtf_pcols = grep { length } split /\s+/, ($runner->{GTF_ASSOC_PVARS} || '');
my @gtf_zcols = grep { length } split /\s+/, ($runner->{GTF_ZSCORE_VARS} || '');
my @gtf_labels = grep { length } split /\s+/, ($runner->{GTF_LABELS} || '');
@gtf_labels = @gtf_pcols unless @gtf_labels == @gtf_pcols;
my @local_manhattan_zcols;
if (@gtf_pcols && @gtf_pcols == @gtf_zcols) {
    my %zcol_for_pcol;
    @zcol_for_pcol{map { lc $_ } @gtf_pcols} = @gtf_zcols;
    my @candidate = map { $zcol_for_pcol{lc $_} // '' } @local_manhattan_pcols;
    @local_manhattan_zcols = @candidate unless grep { !length } @candidate;
}

my $indexed_source_long_local = '';
if ($requested{plot_local_manhattan} || $requested{plot_local_gtf}) {
    $indexed_source_long_local = ensure_tabix_ready_long_source(
        source_long => localize_path($runner->{SOURCE_LONG_GZ} || ''),
        output_dir  => $output_dir_local,
        gnuplot     => $gnuplot,
        force       => $force_upstream,
    );
}

my %outputs;
my @new_manhattan_labels=@manhattan_labels;
   @new_manhattan_labels=map{$_=~s/_/ /g;$_}@new_manhattan_labels;
if ($requested{plot_manhattan}) {
    my $step_started = time();
    %outputs = (
        %outputs,
        plot_manhattan(
            output_dir => $output_dir_local,
            runner     => $runner,
            wide_data  => $wide_data_local,
            source_wide_data => $runner->{DATA_GZ},
            schema_config => $preset_config_local,
            cache_dir  => File::Spec->catdir($workdir_local, 'cache', 'sas_manhattan'),
            gnuplot    => $gnuplot,
            pcols      => \@manhattan_source_pcols,
            labels     => \@new_manhattan_labels,
            remove_x_chr => $remove_x_chr,
            all_snps   => $manhattan_all_snps,
            top_logp   => $manhattan_top_logp_override,
            force      => $force,
        ),
    );
    print "[done] plot_manhattan finished in " . format_elapsed_seconds(time() - $step_started) . "\n";
}

my @hits;
if ($requested{plot_local_manhattan} || $requested{plot_local_gtf}) {
    my $effective_target_snps = $target_snps_override || ($runner->{TARGET_SNP_LIST} || '');
    my @effective_target_snps = grep { length } map { trim($_) } split /,/, $effective_target_snps;
    if (length(trim($ld_reference_snp_override))) {
        die "--ld-reference-snp requires --target-snps (or runner TARGET_SNP_LIST)\n"
            unless @effective_target_snps;
        die "--ld-reference-snp '$ld_reference_snp_override' is not in the target SNP list: $effective_target_snps\n"
            unless grep { lc($_) eq lc(trim($ld_reference_snp_override)) } @effective_target_snps;
    }
    @hits = collect_top_hits(
        spec_file    => $spec_file,
        runner_config_path => $plot_runner_config_local,
        output_dir   => $output_dir_local,
        runner       => $runner,
        wide_data    => $wide_data_local,
        target_snps  => $effective_target_snps,
        remove_x_chr => $remove_x_chr,
        force        => $force,
    );
    enrich_hits_from_local_top_hits_csv(
        output_dir => $output_dir_local,
        runner     => $runner,
        hits       => \@hits,
    );
    apply_target_snp_gene_overrides(
        hits      => \@hits,
        overrides => $target_snp_gene_overrides,
    );
    if ($remove_x_chr && !$effective_target_snps) {
        @hits = grep { !is_chr_x($_->{CHR}) } @hits;
    }
    die "No local top hits were selected.\n" unless @hits;
}

if ($requested{plot_local_manhattan}) {
    my $step_started = time();
    %outputs = (
        %outputs,
        plot_local_series(
            kind         => 'local_manhattan',
            output_dir   => $output_dir_local,
            runner       => $runner,
            wide_data    => $wide_data_local,
            gnuplot      => $gnuplot,
            hits         => \@hits,
            pcols        => \@local_manhattan_pcols,
            zcols        => \@local_manhattan_zcols,
            labels       => \@local_manhattan_labels,
            window_bp    => ($local_window_bp_override || $runner->{LOCAL_WINDOW_BP} || '1e7'),
            batch_size   => ($local_max_hits_per_fig_override || ($runner->{LOCAL_MAX_HITS_PER_FIG} || 15)),
            panel_columns=> ($local_manhattan_columns_override || $runner->{LOCAL_MANHATTAN_COLUMNS} || $spec->{local_manhattan_columns} || 0),
            annotation_mode => ($local_manhattan_annotation_override
                || $runner->{LOCAL_MANHATTAN_COLUMN_ANNOTATION}
                || $spec->{local_manhattan_annotation}
                || 'gtf'),
            output_base  => gnuplotize_name($runner->{LOCAL_OUTPUT_PREFIX} || 'local_top_hits_manhattan'),
            html_title   => gnuplot_title(
                $runner->{LOCAL_MANHATTAN_HTML_TITLE}
                    || $runner->{LOCAL_HTML_TITLE}
                    || 'Local top hits Manhattan Plot'
            ),
            width        => ($runner->{LOCAL_MANHATTAN_FIG_WIDTH} || 1800),
            height       => ($runner->{LOCAL_MANHATTAN_FIG_HEIGHT} || 1200),
            with_gtf     => 0,
            source_long  => ($indexed_source_long_local || localize_path($runner->{SOURCE_LONG_GZ} || '')),
            preset_config=> $preset_config_local,
            gtf_cache_dir => $shared_gtf_cache_local,
            top_csv_name => gnuplotize_name($runner->{LOCAL_TOP_HITS_CSV_BASENAME} || 'gnuplot_top_hits.csv'),
            ld_snps      => $ld_snps_override,
            ld_audit_file=> $ld_audit_file_override,
            ld_cache     => $ld_cache_override,
            ld_reference_snp => $ld_reference_snp_override,
            ld_population=> $ld_population_override,
            ld_r2_threshold => $ld_r2_threshold_override,
            ld_web_fallback => $ld_web_fallback,
            highlight_high_ld_snps => $highlight_high_ld_snps,
            ld_marker_symbol => $ld_marker_symbol,
            ld_marker_color  => $ld_marker_color,
            ld_display_mode  => $ld_display_mode,
            ld_r2_values     => $ld_r2_values_override,
            ld_heatmap_colors=> $ld_heatmap_colors,
            force       => $force,
            force_ld    => $force_upstream,
        ),
    );
    print "[done] plot_local_manhattan finished in " . format_elapsed_seconds(time() - $step_started) . "\n";
}

if ($requested{plot_local_gtf}) {
    my $gtf_window = $local_gtf_window_bp_override || ($runner->{LOCAL_GTF_WINDOW_BP} || '2.5e5');
    die "--local-gtf-window-bp must be a positive number of base pairs\n"
        unless $gtf_window =~ /^(?:\d+(?:\.\d*)?|\.\d+)(?:e[+-]?\d+)?$/i
           && (0 + $gtf_window) > 0;
    printf "[window] local GTF half-window: %.0f bp on each side (up to %.0f bp total span)\n",
        0 + $gtf_window,
        2 * (0 + $gtf_window);
    if ($gtf_window =~ /^(?:\d+(?:\.\d*)?|\.\d+)(?:e[+-]?\d+)?$/i
        && (0 + $gtf_window) > 5_000_000) {
        my $total_span = 2 * (0 + $gtf_window);
        warn sprintf(
            "[warn] Large local-GTF half-window requested: %.0f bp (approximately %.0f bp total span). " .
            "Large intervals increase association/GTF extraction and rendering time; SAS ODA runs also require larger uploads and more memory. " .
            "For faster plots, use --local-gtf-window-bp 5000000 or less, preferably the smallest window containing the requested SNPs. " .
            "For SAS ODA failures, helper exit 73 means confirmed space exhaustion; helper exit 74 means remote session termination without a confirmed cause.\n",
            0 + $gtf_window,
            $total_span,
        );
    }
    my $step_started = time();
    %outputs = (
        %outputs,
        plot_local_series(
            kind         => 'local_gtf',
            output_dir   => $output_dir_local,
            runner       => $runner,
            wide_data    => $wide_data_local,
            gnuplot      => $gnuplot,
            hits         => \@hits,
            pcols        => \@gtf_pcols,
            zcols        => \@gtf_zcols,
            labels       => \@gtf_labels,
            window_bp    => $gtf_window,
            batch_size   => ($runner->{LOCAL_GTF_MAX_HITS_PER_FIG} || 1),
            output_base  => gnuplotize_name($runner->{OUTPUT_HTML_BASENAME} || 'local_top_hits_with_gtf.html'),
            html_title   => gnuplot_title(
                $runner->{LOCAL_GTF_HTML_TITLE}
                    || $runner->{LOCAL_HTML_TITLE}
                    || 'Local top hits Manhattan and GTF Plot'
            ),
            width        => ($runner->{GTF_DESIGN_WIDTH} || 1500),
            height       => ($runner->{GTF_DESIGN_HEIGHT} || compute_gtf_height(scalar(@gtf_pcols))),
            with_gtf     => 1,
            source_long  => ($indexed_source_long_local || localize_path($runner->{SOURCE_LONG_GZ} || '')),
            preset_config=> $preset_config_local,
            gtf_cache_dir => $shared_gtf_cache_local,
            top_csv_name => gnuplotize_name($runner->{LOCAL_TOP_HITS_CSV_BASENAME} || 'gnuplot_top_hits.csv'),
            ld_snps      => $ld_snps_override,
            ld_audit_file=> $ld_audit_file_override,
            ld_cache     => $ld_cache_override,
            ld_reference_snp => $ld_reference_snp_override,
            ld_population=> $ld_population_override,
            ld_r2_threshold => $ld_r2_threshold_override,
            ld_web_fallback => $ld_web_fallback,
            highlight_high_ld_snps => ($default_gtf_signed_ld ? 1 : $highlight_high_ld_snps),
            ld_marker_symbol => $ld_marker_symbol,
            ld_marker_color  => $ld_marker_color,
            ld_display_mode  => $gtf_ld_display_mode,
            require_plink2   => $default_gtf_signed_ld,
            ld_r2_values     => $ld_r2_values_override,
            ld_heatmap_colors=> $ld_heatmap_colors,
            force       => $force,
            force_ld    => $force_upstream,
        ),
    );
    print "[done] plot_local_gtf finished in " . format_elapsed_seconds(time() - $step_started) . "\n";
}

if ($requested{plot_forest}) {
    my $step_started = time();
    %outputs = (
        %outputs,
        plot_forest(
            spec_file    => $spec_file,
            output_dir   => $output_dir_local,
            runner       => $runner,
            runner_config=> $plot_runner_config_local,
            wide_data    => $wide_data_local,
            gnuplot      => $gnuplot,
            target_snps  => ($target_snps_override || ($runner->{TARGET_SNP_LIST} || '')),
            target_snp_genes => ($target_snp_genes_override || ($runner->{TARGET_SNP_GENES} || '')),
            remove_x_chr => $remove_x_chr,
            force        => $force,
        ),
    );
    print "[done] plot_forest finished in " . format_elapsed_seconds(time() - $step_started) . "\n";
}

print "\nGenerated gnuplot outputs:\n";
for my $key (sort keys %outputs) {
    print "$key\t$outputs{$key}\n";
}

exit 0;

sub run_upstream_preprocessing {
    my (%args) = @_;
    my @cmd = (
        $^X,
        File::Spec->catfile($Bin, 'auto_prepare_and_run_diff_gwas.pl'),
        '--spec', $args{spec_file},
        '--to-step', 'extract_wide_subset',
        '--local-ld-display-mode', 'none',
    );
    push @cmd, '--force' if $args{force};
    push @cmd, '--step-heartbeat-seconds', $args{step_heartbeat_seconds}
        if defined $args{step_heartbeat_seconds};
    push @cmd, '--list-steps' if $args{config_only};
    push @cmd, '--manhattan-all-snps' if $args{manhattan_all_snps};
    push @cmd, '--include-x-chr' if $args{include_x_chr};
    if ($args{display_gwas_override}) {
        push @cmd, '--display-gwas', $args{display_gwas_override};
    }
    if ($args{exclude_manhattan_tracks_override}) {
        push @cmd, '--exclude-manhattan-tracks', $args{exclude_manhattan_tracks_override};
    }
    if ($args{exclude_manhattan_track_regex_override}) {
        push @cmd, '--exclude-manhattan-track-regex',
          $args{exclude_manhattan_track_regex_override};
    }
    if ($args{manhattan_track_order_override}) {
        push @cmd, '--manhattan-track-order', $args{manhattan_track_order_override};
    }
    for my $option (
        ['exclude-local-manhattan-tracks', 'exclude_local_manhattan_tracks_override'],
        ['local-manhattan-track-order', 'local_manhattan_track_order_override'],
        ['local-gtf-track-order', 'local_gtf_track_order_override'],
    ) {
        push @cmd, '--' . $option->[0], $args{ $option->[1] }
            if $args{ $option->[1] };
    }
    push @cmd, '--exclude-local-gtf-tracks', $args{exclude_local_gtf_tracks_override}
        if defined $args{exclude_local_gtf_tracks_override};
    if ($args{manhattan_differential_p_mode_override}) {
        push @cmd, '--manhattan-differential-p-mode',
          $args{manhattan_differential_p_mode_override};
    }
    if ($args{top_hit_differential_p_mode_override}) {
        push @cmd, '--top-hit-differential-p-mode',
          $args{top_hit_differential_p_mode_override};
    }
    push @cmd, '--top-hit-max-loci', $args{top_hit_max_loci_override}
        if defined $args{top_hit_max_loci_override};
    push @cmd, ($args{top_hit_1kg_maf_filter_override}
        ? '--top-hit-1kg-maf-filter' : '--no-top-hit-1kg-maf-filter')
        if defined $args{top_hit_1kg_maf_filter_override};
    push @cmd, '--top-hit-1kg-maf-threshold', $args{top_hit_1kg_maf_threshold_override}
        if defined $args{top_hit_1kg_maf_threshold_override};
    push @cmd, ($args{standardized_p_tracks_override}
        ? '--standardized-p-tracks' : '--no-standardized-p-tracks')
        if defined $args{standardized_p_tracks_override};
    push @cmd, '--manhattan-top-logp', $args{manhattan_top_logp_override}
        if defined $args{manhattan_top_logp_override};
    for my $key (qw(manhattan_gwas_label_size manhattan_gwas_label_halo_size)) {
        push @cmd, '--' . ($key =~ s/_/-/gr), $args{$key} if defined $args{$key};
    }
    push @cmd, ($args{compute_meta_override} ? '--compute-meta' : '--no-compute-meta')
        if defined $args{compute_meta_override};
    push @cmd, ($args{exclude_strand_ambiguous_override} ? '--exclude-strand-ambiguous' : '--no-exclude-strand-ambiguous')
        if defined $args{exclude_strand_ambiguous_override};
    push @cmd, '--max-eaf-abs-diff', $args{max_eaf_abs_diff_override}
        if defined $args{max_eaf_abs_diff_override};
    if ($args{target_snps_override}) {
        push @cmd, '--target-snps', $args{target_snps_override};
    }
    if ($args{target_snp_genes_override}) {
        push @cmd, '--target-snp-genes', $args{target_snp_genes_override};
    }
    if (defined $args{get_common_associations} && length $args{get_common_associations}) {
        if ($args{get_common_associations} =~ /^(?:1|true|yes|y)$/i) {
            push @cmd, '--get-common-associations';
        }
        else {
            push @cmd, "--get-common-associations=$args{get_common_associations}";
        }
    }
    if ($args{common_association_top_hit_threshold}) {
        push @cmd, '--common-association-top-hit-threshold', $args{common_association_top_hit_threshold};
    }
    if ($args{reference_build_override}) {
        push @cmd, '--reference-build', $args{reference_build_override};
    }
    if ($args{local_window_bp_override}) {
        push @cmd, '--local-manhattan-window-bp', $args{local_window_bp_override};
    }
    if ($args{local_gtf_window_bp_override}) {
        push @cmd, '--local-gtf-window-bp', $args{local_gtf_window_bp_override};
    }
    for my $option (
        ['manhattan-title', 'manhattan_title_override'],
        ['local-manhattan-title', 'local_manhattan_title_override'],
        ['local-gtf-title', 'local_gtf_title_override'],
        ['forest-title', 'forest_title_override'],
    ) {
        push @cmd, '--' . $option->[0], $args{ $option->[1] }
            if $args{ $option->[1] };
    }
    if ($args{local_max_hits_per_fig_override}) {
        push @cmd, '--local-max-hits-per-fig', $args{local_max_hits_per_fig_override};
    }
    run_cmd(
        \@cmd,
        $args{config_only}
            ? 'upstream configuration only'
            : 'upstream preprocessing',
    );
}

sub raw_pairwise_manifest_issue {
    my ($spec) = @_;
    return unless ($spec->{source_mode} || '') eq 'raw_pgc_vcf_sumstats';
    my $stem = $spec->{artifact_stem} || $spec->{project_tag} || '';
    return unless length $stem;
    my $outdir = localize_path($spec->{output_dir} || $spec->{input_dir} || '');
    my $manifest = File::Spec->catfile($outdir, "$stem.manifest.tsv");
    return unless -s $manifest;
    open my $in, '<', $manifest or die "Cannot read $manifest: $!\n";
    my %seen;
    while (my $line = <$in>) {
        chomp $line;
        $line =~ s/\r$//;
        my ($key, $value) = split /\t/, $line, 2;
        $seen{$key} = $value if defined $key && defined $value;
    }
    close $in;
    my $strand = ($spec->{exclude_strand_ambiguous} // 1) ? '1' : '0';
    my $eaf = $spec->{max_eaf_abs_diff} // '';
    $eaf = 'disabled' if !length($eaf) || lc($eaf) eq 'none';
    my $pairs = join(',', map {
        $_->{pair_tag} . '=' . $_->{group1} . ':' . $_->{group2}
    } sort { $a->{pair_tag} cmp $b->{pair_tag} } @{ $spec->{pairs} || [] });
    return ("Pairwise manifest $manifest does not record the requested GWAS pairs.", 0)
        unless defined($seen{pairs}) && $seen{pairs} eq $pairs;
    my $saved_eaf = $seen{max_eaf_abs_diff};
    my $different_eaf = defined($saved_eaf) && $saved_eaf ne $eaf
        && !(looks_like_number($saved_eaf) && looks_like_number($eaf) && $saved_eaf == $eaf);
    if ((defined($seen{exclude_strand_ambiguous}) && $seen{exclude_strand_ambiguous} ne $strand)
        || $different_eaf) {
        return ("Pairwise manifest $manifest records different allele filters.", 0);
    }
    if (!defined($seen{exclude_strand_ambiguous}) || !defined($saved_eaf)) {
        return ("Pairwise manifest $manifest omits allele-filter settings.", 1);
    }
    return;
}

sub plot_manhattan {
    my (%args) = @_;
    my $threshold = $ENV{MANHATTAN_SUBSET_THRESHOLD} || '0.05';
    (my $threshold_tag = $threshold) =~ s/[^A-Za-z0-9]/_/g;
    make_path($args{cache_dir}) unless -d $args{cache_dir};
    my $compact_stem = safe_name($args{runner}{OUTPUT_PREFIX} || 'gnuplot_manhattan')
        . ($args{all_snps} ? '.all_snps' : ".p_lt_${threshold_tag}");
    my $compact_data = File::Spec->catfile($args{cache_dir}, "$compact_stem.tsv.gz");
    my @compact_cmd = (
        $^X,
        File::Spec->catfile($Bin, 'DiffGWASDeps', 'prepare_sas_manhattan_plot_input.pl'),
        '--input', $args{source_wide_data},
        '--schema-config', $args{schema_config},
        '--pvars', join(' ', @{ $args{pcols} || [] }),
        '--threshold', $threshold,
        '--output', $compact_data,
        '--schema-out', File::Spec->catfile($args{cache_dir}, "$compact_stem.schema.json"),
        '--manifest', File::Spec->catfile($args{cache_dir}, "$compact_stem.manifest.json"),
    );
    push @compact_cmd, '--all-snps' if $args{all_snps};
    push @compact_cmd, '--include-x-chr' unless $args{remove_x_chr};
    run_cmd(\@compact_cmd, 'compact genomewide Manhattan input');
    my $output_prefix = gnuplotize_name($args{runner}{OUTPUT_PREFIX} || 'gnuplot_manhattan');
    my $out_prefix_path = File::Spec->catfile($args{output_dir}, $output_prefix);
    my $png_path = $out_prefix_path . '.png';
    my $html = File::Spec->catfile($args{output_dir}, $output_prefix . '.html');
    my $min_logp = defined $args{runner}{GNUPLOT_MANHATTAN_MIN_LOGP}
        ? $args{runner}{GNUPLOT_MANHATTAN_MIN_LOGP}
        : 0.5;
    my $keep_all_logp = defined $args{runner}{GNUPLOT_MANHATTAN_KEEP_ALL_LOGP}
        ? $args{runner}{GNUPLOT_MANHATTAN_KEEP_ALL_LOGP}
        : 2;
    my $thin_mod = defined $args{runner}{GNUPLOT_MANHATTAN_THIN_MOD}
        ? $args{runner}{GNUPLOT_MANHATTAN_THIN_MOD}
        : 10;
    $min_logp = 0 if $args{all_snps};
    $thin_mod = 1 if $args{all_snps};
    my $plot_manifest = $out_prefix_path . '.manifest.tsv';
    my $prior = -s $plot_manifest ? read_manifest_tsv($plot_manifest) : {};
    my $reference_p = $args{runner}{MANHATTAN_REFERENCE_P} || '5e-8';
    my $label_size = $args{runner}{MANHATTAN_GWAS_LABEL_SIZE} // 4;
    my $halo_size = $args{runner}{MANHATTAN_GWAS_LABEL_HALO_SIZE} // 4;
    my $top_logp = defined($args{top_logp})
        ? $args{top_logp}
        : ($args{runner}{MANHATTAN_TOP_LOGP} // 8);
    die "--manhattan-top-logp must be an integer of at least 8\n"
        unless defined($top_logp) && $top_logp =~ /^(?:[89]|[1-9][0-9]+)$/;
    my $plot_reusable = !$args{force}
        && ($prior->{input} || '') eq $compact_data
        && ($prior->{pcols} || '') eq join(',', @{ $args{pcols} || [] })
        && ($prior->{labels} || '') eq join('|', @{ $args{labels} || [] })
        && ($prior->{reference_p} || '') eq $reference_p
        && ($prior->{top_logp} || '') eq "$top_logp"
        && ($prior->{gwas_label_size} // '') eq "$label_size"
        && ($prior->{gwas_label_halo_size} // '') eq "$halo_size"
        && target_is_newer_than_inputs($png_path, $compact_data,
            File::Spec->catfile($Bin, 'DiffGWASDeps', 'gnuplot', 'pdl_gnuplot_manhattan.pl'));
    if (!$plot_reusable) {
        my @cmd = (
            $^X,
            File::Spec->catfile($Bin, 'DiffGWASDeps', 'gnuplot', 'pdl_gnuplot_manhattan.pl'),
            '--data', $compact_data,
            '--out-prefix', $out_prefix_path,
            '--pcols', join(',', @{ $args{pcols} || [] }),
            '--labels', join('|', @{ $args{labels} || [] }),
            '--width', ($args{runner}{MANHATTAN_FIG_WIDTH} || 1800),
            '--height', ($args{runner}{MANHATTAN_FIG_HEIGHT} || 1250),
            '--sig', $reference_p,
            '--top-logp', $top_logp,
            '--gwas-label-size', $label_size,
            '--gwas-label-halo-size', $halo_size,
            '--min-logp', $min_logp,
            '--keep-all-logp', $keep_all_logp,
            '--thin-mod', $thin_mod,
            '--gnuplot', $args{gnuplot},
        );
        push @cmd, ($args{remove_x_chr} ? '--remove-x-chr' : '--no-remove-x-chr');
        run_cmd(\@cmd, 'gnuplot genomewide Manhattan');
    }
    else {
        print "[skip] reusing existing gnuplot genomewide Manhattan PNG $png_path\n";
    }

    write_single_image_html(
        path      => $html,
        title     => gnuplot_title($args{runner}{HTML_TITLE} || 'Gnuplot Manhattan Plot'),
        image_rel => basename($png_path),
    );
    return (
        gnuplot_manhattan_png  => $png_path,
        gnuplot_manhattan_html => $html,
    );
}

sub plot_forest {
    my (%args) = @_;
    my $runner = $args{runner} || {};
    my $forest_output_prefix = gnuplotize_name($runner->{FOREST_OUTPUT_PREFIX} || 'gnuplot_top_hits_forest');
    $forest_output_prefix =~ s/\.html$//i;
    my $out_prefix_path = File::Spec->catfile($args{output_dir}, $forest_output_prefix);
    my $html_name = gnuplotize_name($runner->{FOREST_OUTPUT_HTML_BASENAME} || ($forest_output_prefix . '.html'));
    my $html_path = File::Spec->catfile($args{output_dir}, $html_name);
    my $manifest_name = gnuplotize_name($runner->{FOREST_OUTPUT_MANIFEST_BASENAME} || ($forest_output_prefix . '.manifest.tsv'));
    my $manifest_path = File::Spec->catfile($args{output_dir}, $manifest_name);
    my $top_hits_csv_name = forest_csv_basename_for_targets(
        base_name    => ($runner->{FOREST_TOP_HITS_CSV_BASENAME} || ($forest_output_prefix . '_top_hits.csv')),
        target_snps  => $args{target_snps},
    );
    $top_hits_csv_name = gnuplotize_name($top_hits_csv_name);
    my $top_hits_csv_path = File::Spec->catfile($args{output_dir}, $top_hits_csv_name);

    my $reuse_forest_csv = ($ENV{REUSE_FOREST_TOP_HITS_CSV} // '0') eq '1';
    my $regenerate_csv = $args{force} || !$reuse_forest_csv || !-s $top_hits_csv_path;
    if ($regenerate_csv) {
        my @cmd = (
            $^X,
            File::Spec->catfile($Bin, 'DiffGWASDeps', 'generate_requested_top_hits_csv.pl'),
            '--input', $args{wide_data},
            '--output', $top_hits_csv_path,
            '--runner-config', $args{runner_config},
            '--top-hit-mode', ($runner->{TOP_HIT_MODE} || 'differential'),
            '--top-hit-focus-pvar', ($runner->{TOP_HIT_FOCUS_PVAR} || $runner->{MANHATTAN_P_VAR} || 'ALL_STD_P'),
            '--top-hit-signal-thrshd', ($runner->{TOP_HIT_SIGNAL_THRSHD} || '1e-6'),
            '--top-hit-signal-thrshds', ($runner->{TOP_HIT_SIGNAL_THRSHDS} || $runner->{TOP_HIT_SIGNAL_THRSHD} || '1e-6'),
            '--top-hit-dist-bp', ($runner->{TOP_HIT_DIST_BP} || '1e6'),
            '--maf-threshold', runner_maf_threshold($runner),
            '--max-hits', (defined $runner->{TOP_HIT_MAX_LOCI} ? $runner->{TOP_HIT_MAX_LOCI} : 0),
        );
        push @cmd, ('--spec', $args{spec_file}) if defined $args{spec_file} && length $args{spec_file};
        push @cmd, ('--target-snps', $args{target_snps}) if defined $args{target_snps} && length $args{target_snps};
        push @cmd, ('--target-snp-genes', $args{target_snp_genes}) if defined $args{target_snp_genes} && length $args{target_snp_genes};
        push @cmd, ('--gnomad-freq-file', $runner->{TOP_HIT_GNOMAD_FREQ_FILE})
            if defined $runner->{TOP_HIT_GNOMAD_FREQ_FILE} && length $runner->{TOP_HIT_GNOMAD_FREQ_FILE};
        push @cmd, ('--gnomad-pop-map', $runner->{TOP_HIT_GNOMAD_POP_MAP})
            if defined $runner->{TOP_HIT_GNOMAD_POP_MAP} && length $runner->{TOP_HIT_GNOMAD_POP_MAP};
        push @cmd, gnuplot_onekg_maf_args($runner);
        push @cmd, '--remove-x-chr' if $args{remove_x_chr};
        run_cmd(\@cmd, 'gnuplot forest top-hit CSV generation');
    }
    else {
        print "[skip] reusing existing gnuplot forest top-hit CSV $top_hits_csv_path\n";
    }

    my $need_render = $regenerate_csv || !-s $manifest_path;
    if (!$need_render) {
        my @panels = read_forest_manifest_rows($manifest_path);
        my @expected_pngs = map { File::Spec->catfile($args{output_dir}, $_->{png_file}) }
            grep { defined $_->{png_file} && length $_->{png_file} } @panels;
        my $renderer = File::Spec->catfile($Bin, 'DiffGWASDeps', 'gnuplot', 'pdl_gnuplot_forest.pl');
        $need_render = !@expected_pngs || grep {
            !target_is_newer_than_inputs($_, $top_hits_csv_path, $renderer)
        } @expected_pngs;
    }

    if ($need_render) {
        my @cmd = (
            $^X,
            File::Spec->catfile($Bin, 'DiffGWASDeps', 'gnuplot', 'pdl_gnuplot_forest.pl'),
            '--csv', $top_hits_csv_path,
            '--out-prefix', $out_prefix_path,
            '--track-ids', ($runner->{FOREST_TRACK_IDS} || ''),
            '--track-labels', ($runner->{FOREST_TRACK_LABELS} || ''),
            '--track-beta-vars', ($runner->{FOREST_TRACK_BETA_VARS} || ''),
            '--track-se-vars', ($runner->{FOREST_TRACK_SE_VARS} || ''),
            '--track-p-vars', ($runner->{FOREST_TRACK_P_VARS} || ''),
            '--title', gnuplot_title($runner->{FOREST_HTML_TITLE} || 'Top-hit forest plots'),
            '--width', ($runner->{FOREST_FIG_WIDTH} || 1100),
            '--dotsize', ($runner->{FOREST_DOTSIZE} || 8),
            '--y-font-size', ($runner->{FOREST_Y_FONT_SIZE} || 12),
            '--min-axis', ($runner->{FOREST_MIN_AXIS} || 0.4),
            '--max-axis', ($runner->{FOREST_MAX_AXIS} || 1.6),
            '--xaxis-ticks', ($runner->{FOREST_XAXIS_VALUE_RANGE} || '0.4 to 1.6 by 0.2'),
            '--default-hit-class', ($runner->{FOREST_DEFAULT_HIT_CLASS} || 'DIFFERENTIAL'),
            '--gnuplot', $args{gnuplot},
        );
        push @cmd, ('--height', $runner->{FOREST_FIG_HEIGHT})
            if defined $runner->{FOREST_FIG_HEIGHT} && length $runner->{FOREST_FIG_HEIGHT};
        run_cmd(\@cmd, 'gnuplot forest plot rendering');
    }
    else {
        print "[skip] reusing existing gnuplot forest plot artifacts rooted at $out_prefix_path\n";
    }

    my @manifest_rows = read_forest_manifest_rows($manifest_path);
    die "Gnuplot forest manifest has no panel rows: $manifest_path\n" unless @manifest_rows;
    my @images = map {
        +{
            snp   => ($_->{track_label} || $_->{track_id} || 'forest'),
            image => File::Spec->catfile($args{output_dir}, $_->{png_file}),
        }
    } grep { defined $_->{png_file} && length $_->{png_file} && -s File::Spec->catfile($args{output_dir}, $_->{png_file}) } @manifest_rows;
    die "Gnuplot forest manifest did not resolve any downloaded PNG panels under $args{output_dir}\n" unless @images;

    my $combined_png = '';
    if (@images > 1) {
        $combined_png = $out_prefix_path . '_combined.png';
        if ($need_render || !target_is_newer_than_inputs($combined_png, map { $_->{image} } @images)) {
            compose_png_grid(
                output_png => $combined_png,
                images     => [ map { $_->{image} } @images ],
                columns    => scalar(@images),
            );
        }
    }

    run_cmd([
        $^X,
        File::Spec->catfile($Bin, 'DiffGWASDeps', 'build_forest_html.pl'),
        '--manifest', $manifest_path,
        '--output', $html_path,
        '--title', gnuplot_title($runner->{FOREST_HTML_TITLE} || 'Top-hit forest plots'),
        '--image-dir', $args{output_dir},
        '--top-hits-csv', $top_hits_csv_path,
    ], 'self-contained gnuplot forest HTML with scientific gene typography');

    my %out = (
        gnuplot_forest_html => $html_path,
        gnuplot_forest_manifest => $manifest_path,
        gnuplot_forest_top_hits_csv => $top_hits_csv_path,
    );
    if (@images == 1) {
        $out{gnuplot_forest_png} = $images[0]{image};
    }
    elsif ($combined_png && -s $combined_png) {
        $out{gnuplot_forest_png} = $combined_png;
        $out{gnuplot_forest_panels} = scalar(@images);
    }
    else {
        $out{gnuplot_forest_panels} = scalar(@images);
    }
    return %out;
}

sub collect_top_hits {
    my (%args) = @_;
    my $runner = $args{runner};
    my $target_snps = $args{target_snps} || '';
    my $out_tsv = File::Spec->catfile(
        $args{output_dir},
        gnuplotize_name(($runner->{PROJECT_TAG} || 'diff_gwas') . '.gnuplot_top_hits.tsv')
    );

    if ($target_snps) {
        my @hits = map { +{ SNP => $_ } } grep { length } map { trim($_) } split /,/, $target_snps;
        return @hits;
    }

    if (($runner->{TOP_HIT_MODE} || '') =~ /^common_association$/i) {
        return collect_top_hits_for_mode(
            %args,
            mode => 'common_association',
            output_tsv => $out_tsv,
        );
    }
    if (($runner->{TOP_HIT_MODE} || '') =~ /^(?:common_and_differential|union_common_and_differential)$/i) {
        my @diff = collect_top_hits_for_mode(
            mode => 'differential',
            spec_file => $args{spec_file},
            output_dir => $args{output_dir},
            runner => $runner,
            runner_config_path => $args{runner_config_path},
            wide_data => $args{wide_data},
            remove_x_chr => $args{remove_x_chr},
            force => $args{force},
        );
        my @common = collect_top_hits_for_mode(
            mode => 'common_association',
            spec_file => $args{spec_file},
            output_dir => $args{output_dir},
            runner => $runner,
            runner_config_path => $args{runner_config_path},
            wide_data => $args{wide_data},
            remove_x_chr => $args{remove_x_chr},
            force => $args{force},
        );
        return merge_hit_lists_for_gnuplot(
            max_hits => 15,
            lists => [ \@diff, \@common ],
        );
    }

    return collect_top_hits_for_mode(
        mode => 'differential',
        spec_file => $args{spec_file},
        output_dir => $args{output_dir},
        runner => $runner,
        runner_config_path => $args{runner_config_path},
        wide_data => $args{wide_data},
        remove_x_chr => $args{remove_x_chr},
        output_tsv => $out_tsv,
        force => $args{force},
    );
}

sub runner_maf_threshold {
    my ($runner) = @_;
    return 0 unless ref($runner) eq 'HASH' && exists $runner->{TOP_HIT_MAF_THRESHOLD};
    my $value = $runner->{TOP_HIT_MAF_THRESHOLD};
    return 0 if defined $value && $value =~ /^(?:0|0\.0+)?$/;
    return $value if defined $value && $value ne '';
    return 0.01;
}

sub collect_top_hits_for_mode {
    my (%args) = @_;
    my $runner = $args{runner} || {};
    my $mode = $args{mode} || 'differential';
    my $out_tsv = $args{output_tsv}
        || File::Spec->catfile($args{output_dir}, "gnuplot_top_hits_${mode}.tsv");
    my $selector = $mode =~ /^common_association$/i
        ? File::Spec->catfile($Bin, 'DiffGWASDeps', 'verify_common_association_loci.pl')
        : File::Spec->catfile($Bin, 'DiffGWASDeps', 'gnuplot', 'select_top_hits_from_wide.pl');
    my $request_key = top_hit_selection_request_key(
        %args, mode => $mode, selector => $selector,
    );
    my $request_file = "$out_tsv.request.sha1";
    my $lock_file = "$request_file.lock";
    open my $lock, '>>', $lock_file
        or die "Cannot open top-hit selection lock $lock_file: $!\n";
    unless (flock($lock, LOCK_EX | LOCK_NB)) {
        print "[cache] waiting for another $mode top-hit selection to finish\n";
        flock($lock, LOCK_EX)
            or die "Cannot lock top-hit selection $lock_file: $!\n";
    }
    if (!$args{force} && -s $out_tsv && -s $request_file) {
        open my $cached, '<', $request_file
            or die "Cannot read top-hit request cache $request_file: $!\n";
        my $previous_key = <$cached> // '';
        close $cached;
        $previous_key =~ s/\s+\z//;
        if ($previous_key eq $request_key) {
            print "[skip] reusing existing gnuplot $mode top-hit table $out_tsv\n";
            close $lock;
            return read_hits_tsv($out_tsv);
        }
        print "[cache] $mode top-hit request changed; refreshing selection\n";
    }
    if (!$args{force} && -s $out_tsv && !-s $request_file) {
        print "[cache] existing $mode top-hit table has no request signature; "
            . "selecting once to establish a verified cache\n";
    }
    if ($mode =~ /^common_association$/i) {
        my @cmd = (
            $^X,
            $selector,
            '--spec', $args{spec_file},
            '--input', $args{wide_data},
            '--output', $out_tsv,
            '--top-p-thresholds', ($runner->{TOP_HIT_SIGNAL_THRSHDS} || $runner->{TOP_HIT_SIGNAL_THRSHD} || '1e-6'),
            '--top-hit-dist-bp', ($runner->{TOP_HIT_DIST_BP} || '1e8'),
            '--max-loci', 15,
            '--maf-threshold', runner_maf_threshold($runner),
        );
        push @cmd, ('--runner-config', $args{runner_config_path})
            if defined $args{runner_config_path} && length $args{runner_config_path};
        push @cmd, ('--gnomad-freq-file', $runner->{TOP_HIT_GNOMAD_FREQ_FILE})
            if defined $runner->{TOP_HIT_GNOMAD_FREQ_FILE} && length $runner->{TOP_HIT_GNOMAD_FREQ_FILE};
        push @cmd, ('--gnomad-pop-map', $runner->{TOP_HIT_GNOMAD_POP_MAP})
            if defined $runner->{TOP_HIT_GNOMAD_POP_MAP} && length $runner->{TOP_HIT_GNOMAD_POP_MAP};
        push @cmd, '--remove-x-chr' if $args{remove_x_chr};
        run_cmd(\@cmd, 'common-association top-hit selection');
        my @hits = read_hits_tsv($out_tsv);
        write_top_hit_request_key($request_file, $request_key);
        close $lock;
        return @hits;
    }
    my $differential_thresholds = resolve_runner_differential_threshold_ladder($runner);
    my @cmd = (
        $^X,
        $selector,
        '--input', $args{wide_data},
        '--output', $out_tsv,
        '--focus-pvar', ($runner->{TOP_HIT_FOCUS_PVAR} || $runner->{MANHATTAN_P_VAR} || 'P'),
        '--focus-prefix', (($runner->{TOP_HIT_FOCUS_PVAR} || '') =~ /^(.*?)_(?:STD_DIFF_P|STD_P|DIFF_P|GROUP1_P|GROUP2_P)$/ ? $1 : ''),
        '--thresholds', $differential_thresholds,
        '--top-hit-dist-bp', ($runner->{TOP_HIT_DIST_BP} || '1e8'),
        '--max-hits', 15,
        '--maf-threshold', runner_maf_threshold($runner),
    );
    push @cmd, ('--gnomad-freq-file', $runner->{TOP_HIT_GNOMAD_FREQ_FILE})
        if defined $runner->{TOP_HIT_GNOMAD_FREQ_FILE} && length $runner->{TOP_HIT_GNOMAD_FREQ_FILE};
    push @cmd, ('--gnomad-pop-map', $runner->{TOP_HIT_GNOMAD_POP_MAP})
        if defined $runner->{TOP_HIT_GNOMAD_POP_MAP} && length $runner->{TOP_HIT_GNOMAD_POP_MAP};
    push @cmd, gnuplot_onekg_maf_args($runner);
    push @cmd, '--remove-x-chr' if $args{remove_x_chr};
    run_cmd(\@cmd, 'differential top-hit selection');
    my @hits = read_hits_tsv($out_tsv);
    write_top_hit_request_key($request_file, $request_key);
    close $lock;
    return @hits;
}

sub top_hit_selection_request_key {
    my (%args) = @_;
    my $runner = $args{runner} || {};
    my $mode = $args{mode} || 'differential';
    my $wide = localize_path($args{wide_data} || '');
    my @wide_stat = stat($wide);
    die "Cannot cache top-hit selection without wide GWAS input $wide\n"
        unless @wide_stat;
    my @selector_stat = stat($args{selector});
    die "Top-hit selector is missing: $args{selector}\n"
        unless @selector_stat;
    my $onekg_module = File::Spec->catfile($Bin, 'DiffGWASDeps', 'OneKGPhase3MAF.pm');
    my @onekg_module_stat = stat($onekg_module);
    my $gnomad_path = localize_path($runner->{TOP_HIT_GNOMAD_FREQ_FILE} || '');
    my @gnomad_stat = length($gnomad_path) ? stat($gnomad_path) : ();
    my %request = (
        schema       => 1,
        mode         => $mode,
        wide         => [$wide, @wide_stat[7, 9]],
        selector     => [$args{selector}, @selector_stat[7, 9]],
        onekg_module => [$onekg_module, (@onekg_module_stat ? @onekg_module_stat[7, 9] : ())],
        remove_x_chr => $args{remove_x_chr} ? 1 : 0,
        thresholds   => $mode eq 'differential'
            ? resolve_runner_differential_threshold_ladder($runner)
            : ($runner->{TOP_HIT_SIGNAL_THRSHDS} || $runner->{TOP_HIT_SIGNAL_THRSHD} || '1e-6'),
        focus_pvar   => $runner->{TOP_HIT_FOCUS_PVAR} || $runner->{MANHATTAN_P_VAR} || 'P',
        dist_bp      => $runner->{TOP_HIT_DIST_BP} || '1e8',
        max_hits     => 15,
        maf          => runner_maf_threshold($runner),
        onekg_maf_filter => $runner->{TOP_HIT_1KG_MAF_FILTER} ? 1 : 0,
        onekg_maf_threshold => $runner->{TOP_HIT_1KG_MAF_THRESHOLD} // 0.01,
        gnomad       => [($runner->{TOP_HIT_GNOMAD_FREQ_FILE} || ''),
            (@gnomad_stat ? @gnomad_stat[7, 9] : ())],
        gnomad_map   => $runner->{TOP_HIT_GNOMAD_POP_MAP} || '',
    );
    if ($mode =~ /^common_association$/i) {
        $request{spec} = load_json($args{spec_file});
        $request{runner} = $runner;
    }
    return sha1_hex(JSON::PP->new->canonical(1)->encode(\%request));
}

sub gnuplot_onekg_maf_args {
    my ($runner) = @_;
    return () unless $runner->{TOP_HIT_1KG_MAF_FILTER};
    my @cmd = ('--onekg-maf-filter', '--onekg-maf-threshold',
        $runner->{TOP_HIT_1KG_MAF_THRESHOLD} // 0.01,
        '--onekg-build', $runner->{REFERENCE_BUILD} || 'hg38');
    push @cmd, ('--onekg-plink2', $runner->{TOP_HIT_LD_PLINK2})
        if $runner->{TOP_HIT_LD_PLINK2};
    push @cmd, ('--onekg-pfile', $runner->{TOP_HIT_LD_PFILE})
        if $runner->{TOP_HIT_LD_PFILE};
    return @cmd;
}

sub write_top_hit_request_key {
    my ($path, $key) = @_;
    my $tmp = "$path.tmp.$$";
    open my $out, '>', $tmp or die "Cannot write top-hit request cache $tmp: $!\n";
    print {$out} "$key\n";
    close $out or die "Cannot close top-hit request cache $tmp: $!\n";
    rename $tmp, $path or die "Cannot install top-hit request cache $path: $!\n";
    print "[cache] recorded top-hit request signature $path\n";
}

sub merge_hit_lists_for_gnuplot {
    my (%args) = @_;
    my %seen;
    my @hits;
    for my $list (@{ $args{lists} || [] }) {
        for my $hit (@{ $list || [] }) {
            next unless ref($hit) eq 'HASH';
            my $snp = uc($hit->{SNP} || '');
            next unless length $snp;
            next if $seen{$snp}++;
            push @hits, { %{$hit} };
        }
    }
    if (defined($args{max_hits}) && $args{max_hits} =~ /^\d+$/ && $args{max_hits} > 0 && @hits > $args{max_hits}) {
        @hits = @hits[0 .. $args{max_hits} - 1];
    }
    for my $i (0 .. $#hits) {
        $hits[$i]{hit_order} = $i + 1;
    }
    return @hits;
}

sub valid_local_ld_population_spec {
    my ($value) = @_;
    $value = uc(trim($value // ''));
    return 1 if $value eq 'MAJOR4';
    my @parts = grep { length } split /[,+\s]+/, $value;
    return 0 unless @parts;
    return !grep { $_ !~ /^(?:AFR|AMR|ASN|EAS|EUR)$/ } @parts;
}

sub plink_local_populations {
    my ($value) = @_;
    $value = uc(trim($value // 'EUR'));
    return 'EUR,AFR,AMR,EAS' if $value eq 'MAJOR4';
    my %seen;
    return join(',', grep { length && !$seen{$_}++ } map {
        $_ eq 'ASN' ? 'EAS' : $_
    } grep { length } split /[,+\s]+/, $value);
}

sub normalized_population_label {
    my ($value) = @_;
    return join('+', split /,/, plink_local_populations($value));
}

sub haploreg_population_for_local_spec {
    my ($value) = @_;
    my @parts = grep { length } split /[,+\s]+/, uc(trim($value // 'EUR'));
    @parts = qw(EUR AFR AMR ASN) if @parts == 1 && $parts[0] eq 'MAJOR4';
    my $population = $parts[0] || 'EUR';
    $population = 'ASN' if $population eq 'EAS';
    warn "WARNING: HaploReg4 backup accepts one population; using $population for local-LD fallback.\n"
        if @parts > 1;
    return $population;
}

sub resolve_plink2_ld_cache_for_plot {
    my (%args) = @_;
    my $pfile = localize_path($args{pfile} || '');
    my $bfile = localize_path($args{bfile} || '');
    my $plink2 = localize_path($args{plink2} || 'plink2');
    my $pfile_ok = length($pfile) && -s "$pfile.pgen"
        && (-s "$pfile.pvar" || -s "$pfile.pvar.zst") && -s "$pfile.psam";
    my $bfile_ok = length($bfile) && -s "$bfile.bed" && -s "$bfile.bim" && -s "$bfile.fam";
    return ('', 0) unless $pfile_ok || $bfile_ok;
    return ('', 0) if $plink2 =~ m{[\\/]} && !-f $plink2;
    my $helper = File::Spec->catfile($Bin, 'DiffGWASDeps', 'resolve_plink2_local_ld.pl');
    return ('', 0) unless -f $helper;
    my $population_list = plink_local_populations($args{populations});
    my $tag = lc($population_list || 'all');
    $tag =~ s/[^a-z0-9]+/_/g;
    my $threshold_tag = safe_name($args{min_r2});
    my $window_tag = safe_name($args{window_kb} // 1000);
    my $build_tag = ($args{reference_build} || '') eq 'GRCh38_hg38' ? '_hg38' : '';
    my $cache = File::Spec->catfile(
        $args{output_dir},
        'local_ld_' . safe_name($args{query_snp}) . "_${tag}_r2_${threshold_tag}_w${window_tag}${build_tag}.plink2_1kg_phase3.tsv",
    );
    return ($cache, 1) if !$args{force} && -s $cache
        && plink2_ld_cache_has_proxy($cache, $args{query_snp});
    my @cmd = (
        $^X, $helper,
        '--query-snp', $args{query_snp},
        '--plink2', $plink2,
        '--populations', $population_list,
        '--min-r2', 0 + ($args{min_r2} // 0),
        '--window-kb', 0 + ($args{window_kb} // 1000),
        '--reference-build', ($args{reference_build} || 'GRCh37_hg19'),
        '--output', $cache,
        '--quiet',
    );
    push @cmd, ($pfile_ok ? ('--pfile', $pfile) : ('--bfile', $bfile));
    if (defined($args{chr}) && length($args{chr}) && defined($args{bp}) && $args{bp} =~ /^\d+$/) {
        my $half_window = int(1000 * (0 + ($args{window_kb} // 1000)));
        my $from = $args{bp} - $half_window;
        $from = 1 if $from < 1;
        push @cmd, ('--chr', $args{chr}, '--from-bp', $from, '--to-bp', $args{bp} + $half_window);
    }
    print "[prep] Calculating local LD directly with PLINK2 using 1000 Genomes populations $population_list.\n";
    my $rc = system(@cmd);
    return ('', 0) if $rc != 0 || !-s $cache
        || !plink2_ld_cache_has_proxy($cache, $args{query_snp});
    return ($cache, 1);
}

sub plink2_ld_cache_has_proxy {
    my ($path, $query_snp) = @_;
    open my $fh, '<', $path or return 0;
    my $header = <$fh> // '';
    chomp $header;
    my @cols = split /\t/, $header, -1;
    my %idx = map { $cols[$_] => $_ } 0 .. $#cols;
    return 0 unless exists($idx{query_snp}) && exists($idx{proxy_snp});
    while (my $line = <$fh>) {
        my @f = split /\t/, $line, -1;
        next unless lc($f[$idx{query_snp}] // '') eq lc($query_snp || '');
        if (lc($f[$idx{proxy_snp}] // '') ne lc($query_snp || '')) {
            close $fh;
            return 1;
        }
    }
    close $fh;
    return 0;
}

sub resolve_ld_snps_for_query {
    my (%args) = @_;
    my %query = map { lc(trim($_)) => 1 } @{ $args{query_snps} || [] };
    my $runner = $args{runner} || {};
    my $population = uc($args{ld_population} || $runner->{LOCAL_LD_POPULATION} || 'EUR');
    my $min_r2 = 0 + (defined($args{ld_r2_threshold}) ? $args{ld_r2_threshold}
      : (defined($runner->{LOCAL_LD_R2_THRESHOLD}) ? $runner->{LOCAL_LD_R2_THRESHOLD} : 0));
    my $include_all_r2 = $args{include_all_r2} ? 1 : 0;
    my (%seen_marker, %seen_r2, %r2_for, @ld, @r2_snps);
    my $add = sub {
        my ($snp, $r2, $as_marker) = @_;
        $snp = trim($snp // '');
        return unless length $snp;
        return if $query{lc $snp};
        my $key = lc $snp;
        if (defined($r2) && $r2 =~ /^(?:\d+(?:\.\d*)?|\.\d+)(?:e[+-]?\d+)?$/i) {
            $r2 = 0 + $r2;
            $r2_for{$key} = $r2 if !exists($r2_for{$key}) || $r2 > $r2_for{$key};
            push @r2_snps, $snp unless $seen_r2{$key}++;
        }
        if ($as_marker && !$seen_marker{$key}++) {
            push @ld, $snp;
        }
    };
    for my $item (split /,/, ($args{explicit} // '')) {
        my ($snp, $r2) = split /:/, $item, 2;
        $add->($snp, $r2, 1);
    }
    for my $item (split /,/, ($args{explicit_r2} // '')) {
        my ($snp, $r2) = split /:/, $item, 2;
        my $marker = defined($r2) && $r2 =~ /^(?:\d+(?:\.\d*)?|\.\d+)(?:e[+-]?\d+)?$/i
            && $r2 >= $min_r2 ? 1 : 0;
        $add->($snp, $r2, $marker);
    }
    if (length(trim($args{explicit} // ''))) {
        print "[prep] User-supplied LD SNP marker overlay: " . join(',', @ld) . "\n";
        return (\@ld, \%r2_for, \@r2_snps);
    }

    my $audit_file = $args{prefer_direct_cache} ? '' : ($args{audit_file} || '');
    $audit_file = localize_path($audit_file) if length $audit_file;
    if (!$args{prefer_direct_cache} && !length($audit_file) && length($runner->{TOP_HIT_LD_AUDIT_BASENAME} || '')) {
        $audit_file = File::Spec->catfile($args{output_dir}, $runner->{TOP_HIT_LD_AUDIT_BASENAME});
    }
    if (length($audit_file) && -s $audit_file) {
        open my $fh, '<', $audit_file or die "Cannot read LD audit $audit_file: $!\n";
        my $header = <$fh> // '';
        chomp $header;
        $header =~ s/\r$//;
        my @cols = split /\t/, $header, -1;
        my %idx = map { lc(trim($cols[$_])) => $_ } 0 .. $#cols;
        if (exists $idx{candidate_snp} && exists $idx{lead_snp}) {
            while (my $line = <$fh>) {
                chomp $line;
                $line =~ s/\r$//;
                my @f = split /\t/, $line, -1;
                my $lead = $f[$idx{lead_snp}] // '';
                next unless $query{lc trim($lead)};
                if (exists $idx{selection_action}) {
                    my $action = $f[$idx{selection_action}] // '';
                    next unless $action =~ /^(?:PRUNED_LD|LD_LINKED)$/i;
                }
                # A clumping audit without r2 cannot establish that a proxy
                # meets the separate high-LD display threshold.
                next unless exists $idx{proxy_r2};
                my $r2 = $f[$idx{proxy_r2}] // '';
                next unless $r2 =~ /^(?:\d+(?:\.\d*)?|\.\d+)(?:e[+-]?\d+)?$/i
                    && $r2 >= $min_r2;
                $add->($f[$idx{candidate_snp}], $r2, 1);
            }
        }
        close $fh;
    }

    my $cache_file = localize_path($args{ld_cache} || $runner->{LOCAL_LD_CACHE_TSV}
        || $runner->{TOP_HIT_LD_CACHE_TSV} || '');
    if (length($cache_file) && -s $cache_file) {
        open my $fh, '<', $cache_file or die "Cannot read LD cache $cache_file: $!\n";
        my $header = <$fh> // '';
        chomp $header;
        $header =~ s/\r$//;
        my @cols = split /\t/, $header, -1;
        my %idx = map { lc(trim($cols[$_])) => $_ } 0 .. $#cols;
        if (exists $idx{query_snp} && exists $idx{proxy_snp}) {
            while (my $line = <$fh>) {
                chomp $line;
                $line =~ s/\r$//;
                my @f = split /\t/, $line, -1;
                my $lead = $f[$idx{query_snp}] // '';
                next unless $query{lc trim($lead)};
                if (exists $idx{ld_population}) {
                    my $observed_population = uc(trim($f[$idx{ld_population}] // ''));
                    my $wanted_population = uc(normalized_population_label($population));
                    next unless $observed_population eq $population
                        || $observed_population eq $wanted_population;
                }
                if (exists $idx{proxy_r2}) {
                    my $r2 = $f[$idx{proxy_r2}] // '';
                    next unless $r2 =~ /^(?:\d+(?:\.\d*)?|\.\d+)(?:e[+-]?\d+)?$/i;
                    next if !$include_all_r2 && $r2 < $min_r2;
                }
                my $r2 = exists($idx{proxy_r2}) ? $f[$idx{proxy_r2}] : undef;
                my $marker = defined($r2) && $r2 =~ /^(?:\d+(?:\.\d*)?|\.\d+)(?:e[+-]?\d+)?$/i
                    && $r2 >= $min_r2 ? 1 : 0;
                $add->($f[$idx{proxy_snp}], $r2, $marker);
            }
        }
        close $fh;
    }

    my $helper = File::Spec->catfile($Bin, 'DiffGWASDeps', 'resolve_haploreg_high_ld.pl');
    if (-f $helper && $args{ld_web_fallback}) {
        my $haploreg_population = haploreg_population_for_local_spec($population);
        my $web_cache = File::Spec->catfile(
            $Bin, 'cache', 'haploreg_ld', 'high_ld_queries.tsv'
        );
        my @cmd = (
            $^X, $helper,
            '--query-snps', join(',', @{ $args{query_snps} || [] }),
            '--population', $haploreg_population,
            '--min-r2', ($include_all_r2 ? 0 : $min_r2),
            '--web-cache', $web_cache,
        );
        push @cmd, '--require-complete' if $include_all_r2;
        push @cmd, ('--local-cache', $cache_file) if length($cache_file) && -s $cache_file;
        push @cmd, '--no-web-fallback' unless $args{ld_web_fallback};
        if (open my $pipe, '-|', @cmd) {
            my (@fallback_snps, @fallback_pairs);
            while (my $line = <$pipe>) {
                chomp $line;
                if ($line =~ /^LD_SNPS\t(.*)$/) {
                    @fallback_snps = split /,/, $1;
                }
                elsif ($line =~ /^LD_R2_PAIRS\t(.*)$/) {
                    push @fallback_pairs, split /,/, $1;
                }
            }
            my $ok = close $pipe;
            warn "WARNING: High-LD resolver exited unsuccessfully; continuing without automatic stars.\n"
                unless $ok;
            if (@fallback_pairs) {
                for my $item (@fallback_pairs) {
                    my ($snp, $r2) = split /:/, $item, 2;
                    my $marker = defined($r2) && $r2 =~ /^(?:\d+(?:\.\d*)?|\.\d+)(?:e[+-]?\d+)?$/i
                        && $r2 >= $min_r2 ? 1 : 0;
                    $add->($snp, $r2, $marker);
                }
            }
            else {
                $add->($_, undef, 1) for @fallback_snps;
            }
        }
        else {
            warn "WARNING: Cannot start high-LD resolver $helper: $!\n";
        }
    }
    if (@ld) {
        my $preview_limit = 20;
        my @preview = @ld > $preview_limit ? @ld[0 .. $preview_limit - 1] : @ld;
        my $suffix = @ld > $preview_limit
            ? sprintf(' ... (%d total; first %d shown)', scalar(@ld), $preview_limit)
            : sprintf(' (%d total)', scalar(@ld));
        print "[prep] LD-linked SNP marker overlay relative to " . join(',', @{ $args{query_snps} || [] })
            . " ($population, r2 >= $min_r2): " . join(',', @preview) . $suffix . "\n";
    }
    print "[warn] No high-LD proxies resolved for " . join(',', @{ $args{query_snps} || [] })
        . " ($population, r2 >= $min_r2); no LD marker overlay will be drawn.\n" unless @ld;
    if ($include_all_r2) {
        print "[prep] Complete available LD color map contains " . scalar(@r2_snps)
            . " non-reference variants (all estimable r2 values; marker threshold remains $min_r2).\n";
    }
    return (\@ld, \%r2_for, \@r2_snps);
}

sub build_overlapping_local_loci {
    my ($hits, $window_text) = @_;
    my $window = 0 + $window_text;
    die "Local plot window must be a positive number\n" unless $window > 0;

    my @located = map {
        +{
            index => $_,
            hit   => $hits->[$_],
            chr   => $hits->[$_]{CHR},
            bp    => 0 + $hits->[$_]{BP},
        }
    } grep {
        defined($hits->[$_]{CHR}) && length($hits->[$_]{CHR})
            && defined($hits->[$_]{BP}) && $hits->[$_]{BP} =~ /^\d+$/
    } 0 .. $#$hits;
    @located = sort {
        normalize_chr_label($a->{chr}) cmp normalize_chr_label($b->{chr})
            || $a->{bp} <=> $b->{bp}
            || $a->{index} <=> $b->{index}
    } @located;

    my @groups;
    my %located_index;
    for my $row (@located) {
        $located_index{$row->{index}} = 1;
        my $start = $row->{bp} - $window;
        my $end = $row->{bp} + $window;
        if (!@groups
            || normalize_chr_label($groups[-1]{chr}) ne normalize_chr_label($row->{chr})
            || $start > $groups[-1]{window_end}) {
            push @groups, {
                chr        => $row->{chr},
                window_end => $end,
                members    => [],
            };
        }
        push @{ $groups[-1]{members} }, $row;
        $groups[-1]{window_end} = $end if $end > $groups[-1]{window_end};
    }
    for my $i (0 .. $#$hits) {
        next if $located_index{$i};
        push @groups, {
            chr     => '',
            members => [ { index => $i, hit => $hits->[$i] } ],
        };
    }

    my @loci;
    for my $group (@groups) {
        my @members = sort { $a->{index} <=> $b->{index} } @{ $group->{members} };
        my $reference = $members[0];
        my $plot_window = $window;
        if (defined $reference->{bp}) {
            for my $member (@members) {
                next unless defined $member->{bp};
                my $required = abs($member->{bp} - $reference->{bp}) + $window;
                $plot_window = $required if $required > $plot_window;
            }
        }
        push @loci, {
            anchor_index   => $reference->{index},
            member_indices => [ map { $_->{index} } @members ],
            plot_window_bp => int($plot_window + 0.5),
            first_order    => $reference->{index},
        };
    }
    return sort { $a->{first_order} <=> $b->{first_order} } @loci;
}

sub plot_local_series {
    my (%args) = @_;
    my $runner = $args{runner};
    my $base_name = $args{output_base};
    $base_name =~ s/\.html$//i;

    my @images;
    my @parts;
    my $batch_size = $args{batch_size} || scalar(@{ $args{hits} }) || 1;
    my $panel_columns = $args{panel_columns} || 0;
    my $cache_dir = $args{gtf_cache_dir}
        || File::Spec->catfile($args{output_dir}, '.gnuplot_gtf_cache');
    make_path($cache_dir) unless -d $cache_dir;
    # Resolve each target from the indexed GWAS source before grouping.  On a
    # cold run the caller normally supplies only SNP names, so grouping before
    # this step silently treated nearby targets as unrelated loci.
    my @locus_required_pcols = @{ $args{pcols} || [] };
    if ($args{preset_config} && -s $args{preset_config}) {
        my $preset = load_json($args{preset_config});
        my %aliases = (
            %{ $preset->{alias_map} || {} },
            %{ $preset->{post_alias_map} || {} },
        );
        @locus_required_pcols = map { $aliases{$_} || $_ } @locus_required_pcols;
    }
    my $locus_sources = prepare_locus_wide_sources(
        hits          => $args{hits},
        output_dir    => $args{output_dir},
        window_bp     => $args{window_bp},
        wide_data     => $args{wide_data},
        source_long   => $args{source_long},
        preset_config => $args{preset_config},
        required_cols => \@locus_required_pcols,
        force         => $args{force},
        reference_build => $runner->{REFERENCE_BUILD},
    );

    my (%label_snps_for_index, %plot_window_for_index, %skip_hit_index);
    if ($args{kind} eq 'local_gtf' || $args{kind} eq 'local_manhattan') {
        my $window = 0 + $args{window_bp};
        for my $locus (build_overlapping_local_loci($args{hits}, $window)) {
            my $i = $locus->{anchor_index};
            my @member_indices = @{ $locus->{member_indices} };
            my @members = map { $args{hits}[$_]{SNP} } @member_indices;
            $label_snps_for_index{$i} = \@members;
            $plot_window_for_index{$i} = $locus->{plot_window_bp};
            $skip_hit_index{$_} = 1 for grep { $_ != $i } @member_indices;
            if (@members > 1) {
                print "[prep] Combining overlapping $args{kind} query-SNP intervals in one shared window centered on "
                    . "$args{hits}[$i]{SNP}: " . join(', ', @members)
                    . " (requested half-window $window bp; expanded plot half-window "
                    . "$locus->{plot_window_bp} bp)\n";
            }
        }
    }
    my $n_hits = scalar grep { !$skip_hit_index{$_} }
        0 .. $#{ $args{hits} };
    write_top_hits_csv(
        path       => File::Spec->catfile($args{output_dir}, $args{top_csv_name}),
        hits       => $args{hits},
        batch_size => $batch_size,
        runner     => $runner,
        wide_data  => $args{wide_data},
        locus_sources => $locus_sources,
    );

    my $render_idx = -1;
    for my $hit_idx (0 .. $#{ $args{hits} }) {
        next if $skip_hit_index{$hit_idx};
        $render_idx++;
        my $hit = $args{hits}[$hit_idx];
        my @label_snps = @{ $label_snps_for_index{$hit_idx} || [$hit->{SNP}] };
        my $locus_window_bp = $plot_window_for_index{$hit_idx} || $args{window_bp};
        my $label_snps_csv = join(',', @label_snps);
        my $locus_title_snps = join(', ', @label_snps);
        my $ld_reference_snp = trim($args{ld_reference_snp} // '');
        $ld_reference_snp = $label_snps[0]
            unless length($ld_reference_snp)
                && grep { lc($_) eq lc($ld_reference_snp) } @label_snps;
        my $locus_ld_cache = $args{ld_cache};
        my $locus_web_fallback = $args{ld_web_fallback};
        my $complete_ld_colors = ($args{ld_display_mode} || '') =~ /^(?:heatmap|both)$/ ? 1 : 0;
        my $ld_source = uc($runner->{TOP_HIT_LD_SOURCE} || 'PLINK2_1KG');
        if ($args{highlight_high_ld_snps}
            && !length(trim($args{ld_snps} // ''))
            && !length(trim($args{ld_r2_values} // ''))
            && $ld_source eq 'PLINK2_1KG') {
            my $build = lc(trim($runner->{REFERENCE_BUILD} || 'hg19'));
            my $is_hg38 = $build =~ /^(?:hg38|grch38)$/ ? 1 : 0;
            die "1000 Genomes Phase 3 PLINK2 LD requires an hg19/GRCh37 or hg38/GRCh38 GWAS reference build; got '$runner->{REFERENCE_BUILD}'.\n"
                unless $is_hg38 || $build =~ /^(?:hg19|grch37)$/;
            my $pfile = $runner->{TOP_HIT_LD_PFILE} || '';
            my $bfile = $runner->{TOP_HIT_LD_BFILE} || '';
            my $plink2 = $runner->{TOP_HIT_LD_PLINK2} || 'plink2';
            if ($is_hg38) {
                my $chrom = normalize_chr_label($hit->{CHR});
                $chrom = 'X' if $chrom eq '23';
                die "Cannot resolve chromosome for hg38 PLINK2 LD target $ld_reference_snp\n"
                    unless $chrom =~ /^(?:[1-9]|1\d|2[0-2]|X)$/;
                my $panel_dir = File::Spec->catdir($workdir_local, 'cache', 'plink2_1kg_hg38');
                my $standard_pfile = File::Spec->catfile($panel_dir, "chr${chrom}_hg38");
                $pfile = $standard_pfile
                    unless $pfile =~ /hg38/i && -s localize_path("$pfile.pgen");
                $bfile = '';
                $plink2 = File::Spec->catfile($workdir_local, 'cache', 'plink2_bin',
                    $^O =~ /cygwin|MSWin32/i ? 'plink2.exe' : 'plink2')
                    unless $plink2 =~ m{[\\/]} && -f localize_path($plink2);
                if ($args{require_plink2}) {
                    run_cmd([
                        $^X,
                        File::Spec->catfile($Bin, 'DiffGWASDeps',
                            'prepare_plink2_1kg_hg38_chr.pl'),
                        '--chr', $chrom,
                        '--output-dir', $panel_dir,
                        '--plink2', $plink2,
                    ], "prepare official PLINK2 1000 Genomes Phase 3 hg38 chr$chrom");
                }
            }
            my ($direct_cache, $direct_ok) = resolve_plink2_ld_cache_for_plot(
                query_snp   => $ld_reference_snp,
                chr         => $hit->{CHR},
                bp          => $hit->{BP},
                populations => $args{ld_population},
                # A heatmap needs every estimable in-window R2 value.  The
                # user threshold is applied later, only to the marker layer.
                min_r2      => ($complete_ld_colors ? 0 : $args{ld_r2_threshold}),
                window_kb   => ($runner->{TOP_HIT_LD_WINDOW_KB} || int(($locus_window_bp || 1) / 1000) || 1000),
                pfile       => $pfile,
                bfile       => $bfile,
                plink2      => $plink2,
                reference_build => ($is_hg38 ? 'GRCh38_hg38' : 'GRCh37_hg19'),
                output_dir  => $args{output_dir},
                force       => $args{force_ld},
            );
            if ($direct_ok) {
                $locus_ld_cache = $direct_cache;
                $locus_web_fallback = 0;
                print "[prep] Locus-specific PLINK2/1000 Genomes Phase 3 LD cache for $ld_reference_snp: $direct_cache\n";
            }
            else {
                die "PLINK2/1000 Genomes Phase 3 LD could not be calculated for $ld_reference_snp; signed-LD GTF plot was not generated.\n"
                    if $args{require_plink2};
                warn "WARNING: PLINK2/1000 Genomes Phase 3 LD is unavailable for $ld_reference_snp.\n";
            }
        }
        my ($ld_snps_ref, $ld_r2_ref, $ld_r2_snps_ref) = $args{highlight_high_ld_snps} ? resolve_ld_snps_for_query(
            explicit   => $args{ld_snps},
            explicit_r2=> $args{ld_r2_values},
            audit_file => $args{ld_audit_file},
            ld_cache   => $locus_ld_cache,
            prefer_direct_cache => ($args{require_plink2} && length($locus_ld_cache || '')),
            ld_population => $args{ld_population},
            ld_r2_threshold => $args{ld_r2_threshold},
            include_all_r2 => $complete_ld_colors,
            ld_web_fallback => $locus_web_fallback,
            runner     => $runner,
            output_dir => $args{output_dir},
            query_snps => [$ld_reference_snp],
        ) : ([], {}, []);
        my @ld_snps = @{ $ld_snps_ref || [] };
        my @ld_r2_snps = @{ $ld_r2_snps_ref || [] };
        my %ld_marker_for = map { lc($_) => 1 } @ld_snps;
        my $ld_snps_csv = join(',', @ld_snps);
        my $ld_r2_signature = @ld_r2_snps ? sha1_hex(join("\n", sort map {
            my $key = lc $_;
            exists($ld_r2_ref->{$key}) ? $_ . ':' . sprintf('%.6g', $ld_r2_ref->{$key}) : ()
        } @ld_r2_snps)) : '';
        my $safe_snp = safe_name($hit->{SNP});
        my $safe_window = safe_name($locus_window_bp);
        my $batch_index = int($render_idx / $batch_size);
        my $batch_start = $batch_index * $batch_size;
        my $batch_end = $batch_start + $batch_size - 1;
        $batch_end = $n_hits - 1 if $batch_end > $n_hits - 1;
        my $batch_count = $batch_end - $batch_start + 1;
        my $batch_cols = compute_panel_columns($batch_count, $panel_columns);
        my $batch_annotation_mode = normalize_local_manhattan_annotation_mode($args{annotation_mode}, $batch_count);
        my $batch_pos = $render_idx - $batch_start;
        my $batch_col = $batch_pos % $batch_cols;
        my $locus_prefix = File::Spec->catfile($args{output_dir}, $base_name . '_' . $safe_snp);
        my $ld_r2_file = $locus_prefix . '.ld_r2.tsv';
        my $existing_locus_manifest = $locus_prefix . '.manifest.tsv';
        if (-s $existing_locus_manifest && (!defined $hit->{CHR} || !defined $hit->{BP})) {
            my $prior_metrics = read_manifest_tsv($existing_locus_manifest);
            my $prior_snp = $prior_metrics->{snp} // '';
            if (lc($prior_snp) eq lc($hit->{SNP})) {
                $hit->{CHR} = $prior_metrics->{chr} if !defined($hit->{CHR}) && defined($prior_metrics->{chr});
                $hit->{BP}  = $prior_metrics->{bp}  if !defined($hit->{BP})  && defined($prior_metrics->{bp});
            }
        }
        my @required_locus_outputs = (
            $locus_prefix . '.png',
            $locus_prefix . '.plot.tsv',
            $locus_prefix . '.manifest.tsv',
        );
        if ($args{with_gtf} || $batch_annotation_mode eq 'gtf') {
            push @required_locus_outputs, $locus_prefix . '.genes.tsv';
        }
        push @required_locus_outputs, $ld_r2_file if @ld_r2_snps;
        my $expected_gtf_file = infer_cached_locus_gtf_path(
            output_dir => $args{output_dir},
            snp        => $hit->{SNP},
            window_bp  => $locus_window_bp,
            runner     => $runner,
        );
        my $expected_has_gtf = ($args{with_gtf} || $batch_annotation_mode eq 'gtf') ? 1 : 0;
        my $expected_bottom_gene = '';
        if ($args{kind} eq 'local_manhattan' && !$expected_has_gtf) {
            $expected_bottom_gene = $hit->{gene} || '';
            $expected_bottom_gene = extract_gene_from_snp_gene($hit->{snp_gene}) if !length($expected_bottom_gene);
            $expected_bottom_gene = '' if $expected_bottom_gene =~ /^(?:NA|N\/A|null|\.)$/i;
        }
        my ($cache_reusable, $cache_reason) = local_locus_cache_is_reusable(
            required          => \@required_locus_outputs,
            manifest          => $existing_locus_manifest,
            png               => $locus_prefix . '.png',
            renderer          => File::Spec->catfile($Bin, 'DiffGWASDeps', 'gnuplot', 'pdl_gnuplot_local_locus.pl'),
            snp               => $hit->{SNP},
            window_bp         => $locus_window_bp,
            reference_build   => ($runner->{REFERENCE_BUILD} // ''),
            pcols             => join(',', @{ $args{pcols} }),
            zcols             => join(',', @{ $args{zcols} || [] }),
            labels            => join('|', @{ $args{labels} }),
            title             => sprintf('%s: %s (%s:%s)', $args{html_title}, $locus_title_snps, ($hit->{CHR} // ''), ($hit->{BP} // '')),
            label_snps        => $label_snps_csv,
            ld_snps           => $ld_snps_csv,
            ld_marker_symbol  => $args{ld_marker_symbol},
            ld_marker_color   => $args{ld_marker_color},
            ld_marker_threshold => $args{highlight_high_ld_snps} ? $args{ld_r2_threshold} : '',
            ld_display_mode   => $args{ld_display_mode},
            ld_r2_signature   => $ld_r2_signature,
            ld_heatmap_colors => $args{ld_heatmap_colors},
            ld_population     => $args{ld_population},
            ld_reference_snp  => $ld_reference_snp,
            width             => ($args{width} || 1500),
            height            => $args{height},
            sig               => ($runner->{TOP_HIT_SIGNAL_THRSHD} || '1e-6'),
            has_gtf           => $expected_has_gtf,
            gtf_file          => $expected_gtf_file,
            hide_y_axis       => ($args{kind} eq 'local_manhattan' && $batch_col > 0) ? 1 : 0,
            bottom_snp_label  => ($args{kind} eq 'local_manhattan' && !$expected_has_gtf) ? $hit->{SNP} : '',
            bottom_gene_label => $expected_bottom_gene,
        );
        my $need_locus_render = $args{force} || !$cache_reusable;
        if ($need_locus_render && !$args{force} && all_nonempty_files(@required_locus_outputs)) {
            print "[cache] regenerating gnuplot $args{kind} locus artifacts for $hit->{SNP}: $cache_reason\n";
        }

        if (!$need_locus_render) {
            my $manifest_metrics = read_manifest_tsv($locus_prefix . '.manifest.tsv');
            $hit->{CHR} = $manifest_metrics->{TARGET_CHR} || $manifest_metrics->{target_chr} || $manifest_metrics->{CHR} || $manifest_metrics->{chr}
                if ($manifest_metrics->{TARGET_CHR} || $manifest_metrics->{target_chr} || $manifest_metrics->{CHR} || $manifest_metrics->{chr});
            $hit->{BP}  = $manifest_metrics->{TARGET_BP} || $manifest_metrics->{target_bp} || $manifest_metrics->{BP} || $manifest_metrics->{bp}
                if ($manifest_metrics->{TARGET_BP} || $manifest_metrics->{target_bp} || $manifest_metrics->{BP} || $manifest_metrics->{bp});
            ensure_genes_tsv_from_gtf(
                gtf_file  => $expected_gtf_file,
                gene_tsv  => $locus_prefix . '.genes.tsv',
            ) if $expected_gtf_file;
            print "[skip] reusing existing gnuplot $args{kind} locus artifacts for $hit->{SNP}\n";
            push @images, {
                slot_index=> $batch_pos,
                snp      => $locus_title_snps,
                chr      => $hit->{CHR},
                bp       => $hit->{BP},
                gene     => ($hit->{gene} || ''),
                snp_gene => ($hit->{snp_gene} || ''),
                image    => $locus_prefix . '.png',
                plot_tsv => $locus_prefix . '.plot.tsv',
                gtf_file => $expected_gtf_file,
                manifest => $locus_prefix . '.manifest.tsv',
            };
            next;
        }

        if (@ld_r2_snps) {
            open my $ldfh, '>:raw', $ld_r2_file
                or die "Cannot write LD R2 sidecar $ld_r2_file: $!\n";
            print {$ldfh} "SNP\tR2\tIS_MARKER\n";
            for my $snp (@ld_r2_snps) {
                my $key = lc $snp;
                my $r2 = exists($ld_r2_ref->{$key})
                    ? sprintf('%.6g', $ld_r2_ref->{$key}) : '';
                print {$ldfh} join("\t", $snp, $r2, ($ld_marker_for{$key} ? 1 : 0)), "\n";
            }
            close $ldfh or die "Cannot close LD R2 sidecar $ld_r2_file: $!\n";
        }

        my $expanded_locus_source;
        if ((0 + $locus_window_bp) != (0 + $args{window_bp})) {
            my $expanded_sources = prepare_locus_wide_sources(
                hits          => [$hit],
                output_dir    => $args{output_dir},
                window_bp     => $locus_window_bp,
                wide_data     => $args{wide_data},
                source_long   => $args{source_long},
                preset_config => $args{preset_config},
                required_cols => \@locus_required_pcols,
                force         => $args{force},
                reference_build => $runner->{REFERENCE_BUILD},
            );
            $expanded_locus_source = $expanded_sources->{uc($hit->{SNP})};
        }

        my $locus_input = $args{wide_data};
        my $cached_locus_input = File::Spec->catfile($args{output_dir}, "gnuplot_locus_${safe_snp}_window_${safe_window}.wide.tsv.gz");
        my $cached_locus_manifest = File::Spec->catfile($args{output_dir}, "gnuplot_locus_${safe_snp}_window_${safe_window}.wide.manifest.tsv");
        if ($expanded_locus_source) {
            $cached_locus_input = $expanded_locus_source->{data};
            $cached_locus_manifest = $expanded_locus_source->{manifest};
        }
        my $legacy_locus_input = File::Spec->catfile($args{output_dir}, $base_name . '_' . $safe_snp . '.wide.tsv.gz');
        my $legacy_locus_manifest = File::Spec->catfile($args{output_dir}, $base_name . '_' . $safe_snp . '.wide.manifest.tsv');
        if (!(-s $cached_locus_input && -s $cached_locus_manifest) && -s $legacy_locus_input && -s $legacy_locus_manifest) {
            $cached_locus_input = $legacy_locus_input;
            $cached_locus_manifest = $legacy_locus_manifest;
        }
        if (!(-s $cached_locus_input && -s $cached_locus_manifest)) {
            for my $candidate (glob(File::Spec->catfile($args{output_dir}, '*' . $safe_snp . '.wide.tsv.gz'))) {
                (my $candidate_manifest = $candidate) =~ s/\.wide\.tsv\.gz$/.wide.manifest.tsv/;
                next unless -s $candidate && -s $candidate_manifest;
                $cached_locus_input = $candidate;
                $cached_locus_manifest = $candidate_manifest;
                last;
            }
        }
        if (-s $cached_locus_input && -s $cached_locus_manifest) {
            $locus_input = $cached_locus_input;
            my $manifest_metrics = read_manifest_tsv($cached_locus_manifest);
            $hit->{CHR} = $manifest_metrics->{TARGET_CHR} || $manifest_metrics->{target_chr} || $manifest_metrics->{CHR} || $manifest_metrics->{chr}
                if ($manifest_metrics->{TARGET_CHR} || $manifest_metrics->{target_chr} || $manifest_metrics->{CHR} || $manifest_metrics->{chr});
            $hit->{BP}  = $manifest_metrics->{TARGET_BP} || $manifest_metrics->{target_bp} || $manifest_metrics->{BP} || $manifest_metrics->{bp}
                if ($manifest_metrics->{TARGET_BP} || $manifest_metrics->{target_bp} || $manifest_metrics->{BP} || $manifest_metrics->{bp});
        }
        if ((!defined $hit->{CHR} || !defined $hit->{BP}) && $args{wide_data}) {
            my ($chr, $bp) = locate_snp_in_gzip($args{wide_data}, $hit->{SNP});
            if (defined $chr && defined $bp) {
                $hit->{CHR} = $chr;
                $hit->{BP} = $bp;
            }
        }
        if ($args{source_long} && -s $args{source_long} && $args{preset_config} && -f $args{preset_config} && !(-s $cached_locus_input && -s $cached_locus_manifest)) {
            $locus_input = $cached_locus_input;
            my $locus_manifest = $cached_locus_manifest;
            my @extract_cmd = (
                $^X,
                File::Spec->catfile($Bin, 'DiffGWASDeps', 'extract_single_snp_wide_diff_gwas.pl'),
                '--config', $args{preset_config},
                '--input', $args{source_long},
                '--target-snp', $hit->{SNP},
                '--window-bp', $locus_window_bp,
                '--output', $locus_input,
                '--manifest', $locus_manifest,
                '--output-dir', $args{output_dir},
            );
            push @extract_cmd, ('--target-chr', $hit->{CHR}) if defined $hit->{CHR} && $hit->{CHR} ne '';
            push @extract_cmd, ('--target-bp',  $hit->{BP})  if defined $hit->{BP}  && $hit->{BP}  ne '';
            run_cmd(\@extract_cmd, "local wide extraction for $hit->{SNP}");
            my $manifest_metrics = read_manifest_tsv($locus_manifest);
            $hit->{CHR} = $manifest_metrics->{TARGET_CHR} || $manifest_metrics->{target_chr} || $manifest_metrics->{CHR} || $manifest_metrics->{chr}
                if ($manifest_metrics->{TARGET_CHR} || $manifest_metrics->{target_chr} || $manifest_metrics->{CHR} || $manifest_metrics->{chr});
            $hit->{BP}  = $manifest_metrics->{TARGET_BP} || $manifest_metrics->{target_bp} || $manifest_metrics->{BP} || $manifest_metrics->{bp}
                if ($manifest_metrics->{TARGET_BP} || $manifest_metrics->{target_bp} || $manifest_metrics->{BP} || $manifest_metrics->{bp});
        }
        if (-s $cached_locus_input && -s $cached_locus_manifest) {
            $locus_input = $cached_locus_input;
        }
        my $gtf_file = '';
        if ($args{with_gtf} || $args{kind} eq 'local_manhattan') {
            die "CHR/BP metadata are missing for $hit->{SNP}; locus extraction did not resolve coordinates.\n"
                unless defined $hit->{CHR} && defined $hit->{BP};
            my $npc_flag = $runner->{LOCAL_GTF_INCLUDE_NON_PROTEIN_CODING_GENES} ? 1 : 0;
            $gtf_file = File::Spec->catfile(
                $args{output_dir},
                "gnuplot_locus_${safe_snp}_window_${safe_window}_npc${npc_flag}.gtf.tsv"
            );
            my ($region_start, $region_end) = locus_window(
                $runner->{REFERENCE_BUILD}, $hit->{CHR}, $hit->{BP},
                0 + $locus_window_bp);
            if (!$args{force} && -s $gtf_file) {
                print "[skip] reusing cached gnuplot GTF subset $gtf_file\n";
            }
            else {
                my @gtf_cmd = (
                    $^X,
                    File::Spec->catfile($Bin, 'DiffGWASDeps', 'extract_gencode_gtf_subset.pl'),
                    '--cache-dir', $cache_dir,
                    '--output', $gtf_file,
                    '--region', "$hit->{CHR}:$region_start:$region_end",
                );
                push @gtf_cmd, ('--reference-build', $runner->{REFERENCE_BUILD})
                    if defined $runner->{REFERENCE_BUILD} && length $runner->{REFERENCE_BUILD};
                push @gtf_cmd, ('--gtf-url', $runner->{GTF_GZ_URL})
                    if defined $runner->{GTF_GZ_URL} && length $runner->{GTF_GZ_URL};
                if (!$runner->{LOCAL_GTF_INCLUDE_NON_PROTEIN_CODING_GENES}) {
                    push @gtf_cmd, '--no-include-non-protein-coding';
                }
                run_cmd(\@gtf_cmd, "GTF subset for $hit->{SNP}");
            }
        }

        my @cmd = (
            $^X,
            File::Spec->catfile($Bin, 'DiffGWASDeps', 'gnuplot', 'pdl_gnuplot_local_locus.pl'),
            '--data', $locus_input,
            '--snp', $hit->{SNP},
            '--label-snps', $label_snps_csv,
            '--out-prefix', $locus_prefix,
            '--window-bp', $locus_window_bp,
            '--reference-build', ($runner->{REFERENCE_BUILD} // ''),
            '--pcols', join(',', @{ $args{pcols} }),
            '--labels', join('|', @{ $args{labels} }),
            '--title', sprintf('%s (%s colors): %s (%s:%s)',
                $args{html_title},
                (($args{ld_display_mode} || '') =~ /^(?:heatmap|both)$/
                    ? 'signed LD r2 x sign(Z)'
                    : (@{ $args{zcols} || [] } ? 'Z score' : 'chromosome')),
                $locus_title_snps, $hit->{CHR}, $hit->{BP}),
            '--width', ($args{width} || 1500),
            '--height', $args{height},
            '--gnuplot', $args{gnuplot},
            '--sig', ($runner->{TOP_HIT_SIGNAL_THRSHD} || '1e-6'),
        );
        push @cmd, ('--ld-reference-snp', $ld_reference_snp);
        push @cmd, ('--ld-r2-file', $ld_r2_file) if @ld_r2_snps;
        push @cmd, ('--ld-r2-signature', $ld_r2_signature) if @ld_r2_snps;
        push @cmd, ('--ld-source-file', $locus_ld_cache)
            if length(trim($locus_ld_cache // ''));
        if ($args{highlight_high_ld_snps}) {
            push @cmd, ('--ld-marker-symbol', ($args{ld_marker_symbol} || 'star'));
            push @cmd, ('--ld-marker-color', ($args{ld_marker_color} || 'black'));
            push @cmd, ('--ld-marker-threshold', $args{ld_r2_threshold});
            push @cmd, ('--ld-display-mode', ($args{ld_display_mode} || 'markers'));
            push @cmd, ('--ld-population', ($args{ld_population} || 'EUR'));
            my $panel_build = ($runner->{REFERENCE_BUILD} || '') =~ /^(?:hg38|grch38)$/i
                ? 'GRCh38' : 'GRCh37';
            push @cmd, ('--ld-reference-panel', "1000 Genomes Phase 3 / PLINK2 ($panel_build)");
            push @cmd, ('--ld-heatmap-colors', ($args{ld_heatmap_colors} || '#f7fbff,#6baed6,#54278f'));
        }
        if ($args{kind} eq 'local_manhattan') {
            my $bottom_gene = $hit->{gene} || '';
            $bottom_gene = extract_gene_from_snp_gene($hit->{snp_gene}) if !length($bottom_gene);
            $bottom_gene = '' if $bottom_gene =~ /^(?:NA|N\/A|null|\.)$/i;
            if ($batch_annotation_mode eq 'gtf') {
                push @cmd, ('--gtf', $gtf_file) if $gtf_file;
                push @cmd, '--hide-y-axis' if $batch_col > 0;
            }
            else {
                push @cmd, ('--bottom-snp-label', $hit->{SNP});
                push @cmd, ('--bottom-gene-label', $bottom_gene) if length $bottom_gene;
                push @cmd, '--hide-y-axis' if $batch_col > 0;
            }
        }
        if ($args{zcols} && ref($args{zcols}) eq 'ARRAY' && @{ $args{zcols} }) {
            push @cmd, ('--zcols', join(',', @{ $args{zcols} }));
        }
        push @cmd, ('--gtf', $gtf_file) if $args{with_gtf} && $gtf_file;
        run_cmd(\@cmd, "$args{kind} locus plot for $hit->{SNP}");
        ensure_genes_tsv_from_gtf(
            gtf_file => $gtf_file,
            gene_tsv => $locus_prefix . '.genes.tsv',
        ) if $gtf_file;

        push @images, {
            slot_index=> $batch_pos,
            snp      => $locus_title_snps,
            chr      => $hit->{CHR},
            bp       => $hit->{BP},
            gene     => ($hit->{gene} || ''),
            snp_gene => ($hit->{snp_gene} || ''),
            image    => $locus_prefix . '.png',
            plot_tsv => $locus_prefix . '.plot.tsv',
            gtf_file => $gtf_file,
            manifest => $locus_prefix . '.manifest.tsv',
        };
    }

    my @batches;
    while (@images) {
        push @batches, [ splice(@images, 0, $batch_size) ];
    }

    my $main_html = File::Spec->catfile($args{output_dir}, $base_name . '.html');
    if ($args{kind} eq 'local_manhattan') {
        my @batch_images;
        for my $i (0 .. $#batches) {
            my $batch_png = File::Spec->catfile(
                $args{output_dir},
                $i == 0 ? ($base_name . '.png') : sprintf('%s_part%d.png', $base_name, $i + 1)
            );
            my $batch_cols = compute_panel_columns(scalar(@{ $batches[$i] }), $panel_columns);
            my $batch_annotation_mode = normalize_local_manhattan_annotation_mode($args{annotation_mode}, scalar(@{ $batches[$i] }));
            # A group of adjacent query SNPs is already rendered as one
            # coordinate-aware locus by pdl_gnuplot_local_locus.pl.  Rebuilding
            # that single locus through the multi-locus compositor discarded
            # its query-SNP labels and made old two-panel output easy to reuse.
            # Publish the authoritative locus image directly under the stable
            # combined-output name instead.
            if (@{ $batches[$i] } == 1) {
                my $item = $batches[$i][0];
                my $manifest = read_manifest_tsv($item->{manifest});
                my $label_snps = $manifest->{label_snps} || '';
                if ($label_snps =~ /,/) {
                    if ($args{force}
                        || !-s $batch_png
                        || !target_is_newer_than_inputs($batch_png, $item->{image}, $item->{manifest})) {
                        copy($item->{image}, $batch_png)
                            or die "Cannot publish grouped local Manhattan image $item->{image} as $batch_png: $!\n";
                        print "[done] published one grouped local Manhattan locus with labels $label_snps: $batch_png\n";
                    }
                    else {
                        print "[skip] reusing grouped single-locus local Manhattan batch $batch_png\n";
                    }
                    push @batch_images, $batch_png;
                    next;
                }
            }
            if ($batch_annotation_mode eq 'gtf') {
                if (!$args{force} && -s $batch_png && target_is_newer_than_inputs($batch_png, batch_dependency_files($batches[$i], 1))) {
                    print "[skip] reusing existing combined gnuplot local Manhattan GTF batch $batch_png\n";
                }
                else {
                    render_combined_local_manhattan_gtf_batch(
                        output_png  => $batch_png,
                        output_dir  => $args{output_dir},
                        output_base => ($i == 0 ? $base_name : sprintf('%s_part%d', $base_name, $i + 1)),
                        title       => sprintf('%s%s', $args{html_title}, @batches > 1 ? sprintf(' (Part %d)', $i + 1) : ''),
                        images      => $batches[$i],
                        labels      => $args{labels},
                        columns     => $batch_cols,
                        top_logp    => 8,
                        sig_y       => safe_neglog10_text($runner->{TOP_HIT_SIGNAL_THRSHD} || '1e-6'),
                        gnuplot     => $args{gnuplot},
                    );
                }
            } else {
                if (!$args{force} && -s $batch_png && target_is_newer_than_inputs($batch_png, batch_dependency_files($batches[$i], 0))) {
                    print "[skip] reusing existing combined gnuplot local Manhattan batch $batch_png\n";
                }
                else {
                    render_combined_local_manhattan_batch(
                        output_png  => $batch_png,
                        output_dir  => $args{output_dir},
                        output_base => ($i == 0 ? $base_name : sprintf('%s_part%d', $base_name, $i + 1)),
                        title       => sprintf('%s%s', $args{html_title}, @batches > 1 ? sprintf(' (Part %d)', $i + 1) : ''),
                        images      => $batches[$i],
                        labels      => $args{labels},
                        columns     => $batch_cols,
                        annotation_mode => $args{annotation_mode},
                        top_logp    => 8,
                        sig_y       => safe_neglog10_text($runner->{TOP_HIT_SIGNAL_THRSHD} || '1e-6'),
                        gnuplot     => $args{gnuplot},
                    );
                }
            }
            push @batch_images, $batch_png;
        }

        if (@batch_images == 1) {
            write_single_image_html(
                path      => $main_html,
                title     => $args{html_title},
                image_rel => basename($batch_images[0]),
            );
        }
        else {
            for my $i (0 .. $#batch_images) {
                my $part_html = File::Spec->catfile($args{output_dir}, sprintf('%s_part%d.html', $base_name, $i + 1));
                write_single_image_html(
                    path      => $part_html,
                    title     => sprintf('%s (Part %d)', $args{html_title}, $i + 1),
                    image_rel => basename($batch_images[$i]),
                );
                push @parts, $part_html;
            }
            write_index_html(
                path      => $main_html,
                title     => $args{html_title},
                parts     => \@parts,
                top_csv   => gnuplotize_name($runner->{LOCAL_TOP_HITS_CSV_BASENAME} || 'gnuplot_top_hits.csv'),
                batch_msg => sprintf('Top hits were split into %d combined gnuplot batch figures.', scalar(@parts)),
            );
        }
    }
    else {
        if (@batches == 1) {
            write_gallery_html(
                path    => $main_html,
                title   => $args{html_title},
                images  => $batches[0],
                top_csv => gnuplotize_name($runner->{LOCAL_TOP_HITS_CSV_BASENAME} || 'gnuplot_top_hits.csv'),
            );
        }
        else {
            for my $i (0 .. $#batches) {
                my $part_html = File::Spec->catfile($args{output_dir}, sprintf('%s_part%d.html', $base_name, $i + 1));
                write_gallery_html(
                    path    => $part_html,
                    title   => sprintf('%s (Part %d)', $args{html_title}, $i + 1),
                    images  => $batches[$i],
                    top_csv => gnuplotize_name($runner->{LOCAL_TOP_HITS_CSV_BASENAME} || 'gnuplot_top_hits.csv'),
                );
                push @parts, $part_html;
            }
            write_index_html(
                path      => $main_html,
                title     => $args{html_title},
                parts     => \@parts,
                top_csv   => gnuplotize_name($runner->{LOCAL_TOP_HITS_CSV_BASENAME} || 'gnuplot_top_hits.csv'),
                batch_msg => sprintf('Top hits were split into %d gnuplot batch pages.', scalar(@parts)),
            );
        }
    }

    return (
        $args{kind} . '_html' => $main_html,
        ($args{kind} eq 'local_manhattan'
            ? ($args{kind} . '_png' => File::Spec->catfile($args{output_dir}, $base_name . '.png'))
            : ()),
    );
}

sub compute_panel_columns {
    my ($n_images, $requested) = @_;
    $n_images ||= 1;
    if ($requested && $requested =~ /^\d+$/ && $requested > 0) {
        return $requested > $n_images ? $n_images : $requested;
    }
    my $cols = int(sqrt($n_images));
    $cols++ if $cols * $cols < $n_images;
    $cols = 1 if $cols < 1;
    $cols = $n_images if $cols > $n_images;
    return $cols;
}

sub all_nonempty_files {
    for my $path (@_) {
        return 0 unless defined $path && -s $path;
    }
    return 1;
}

sub local_locus_cache_is_reusable {
    my (%args) = @_;
    return (0, 'one or more expected output files are absent or empty')
        unless all_nonempty_files(@{ $args{required} || [] });

    my $manifest = $args{manifest};
    return (0, 'plot manifest is absent or empty') unless defined $manifest && -s $manifest;
    my $metrics = read_manifest_tsv($manifest);
    return (0, 'legacy plot manifest has no cache schema')
        unless defined $metrics->{cache_schema} && $metrics->{cache_schema} =~ /^\d+$/ && $metrics->{cache_schema} >= 9;

    my @checks = (
        ['snp',               ($args{snp} // '')],
        ['reference_build',   ($args{reference_build} // '')],
        ['pcols',             ($args{pcols} // '')],
        ['label_snps',        ($args{label_snps} // $args{snp} // '')],
        ['ld_snps',           ($args{ld_snps} // '')],
        ['ld_marker_symbol',  ($args{ld_marker_symbol} // 'star')],
        ['ld_marker_color',   ($args{ld_marker_color} // 'black')],
        ['ld_marker_threshold', (defined($args{ld_marker_threshold}) ? $args{ld_marker_threshold} : '')],
        ['ld_display_mode',   ($args{ld_display_mode} // 'none')],
        ['ld_r2_signature',   ($args{ld_r2_signature} // '')],
        ['ld_heatmap_colors', ($args{ld_heatmap_colors} // '#f7fbff,#6baed6,#54278f')],
        ['ld_population',     ($args{ld_population} // 'EUR')],
        ['ld_reference_snp',  ($args{ld_reference_snp} // '')],
        ['zcols',             ($args{zcols} // '')],
        ['labels',            ($args{labels} // '')],
        ['title',             ($args{title} // '')],
        ['width',             ($args{width} // '')],
        ['height',            ($args{height} // '')],
        ['sig',               ($args{sig} // '')],
        ['has_gtf',           ($args{has_gtf} ? 1 : 0)],
        ['hide_y_axis',       ($args{hide_y_axis} ? 1 : 0)],
        ['bottom_snp_label',  ($args{bottom_snp_label} // '')],
        ['bottom_gene_label', ($args{bottom_gene_label} // '')],
    );
    for my $check (@checks) {
        my ($key, $expected) = @$check;
        my $actual = defined $metrics->{$key} ? $metrics->{$key} : '';
        return (0, "plot setting '$key' changed") unless $actual eq "$expected";
    }

    my $actual_window = $metrics->{window_bp};
    return (0, 'plot window is missing from manifest') unless defined $actual_window && $actual_window ne '';
    return (0, 'plot window changed') unless (0 + $actual_window) == (0 + $args{window_bp});

    if ($args{has_gtf}) {
        return (0, 'current target/window GTF subset is absent') unless $args{gtf_file} && -s $args{gtf_file};
        return (0, 'GTF subset path changed') unless cache_paths_equal($metrics->{gtf}, $args{gtf_file});
    }
    elsif (defined $metrics->{gtf} && length $metrics->{gtf}) {
        return (0, 'cached plot unexpectedly contains GTF annotation');
    }

    my @dependencies = grep { defined && length } (
        $metrics->{input},
        ($args{has_gtf} ? $args{gtf_file} : ''),
        $args{renderer},
    );
    return (0, 'a plot input is absent or newer than the cached PNG')
        unless target_is_newer_than_inputs($args{png}, @dependencies);
    return (1, 'cache provenance and dependencies match');
}

sub cache_paths_equal {
    my ($left, $right) = @_;
    return 0 unless defined $left && defined $right && length $left && length $right;
    for ($left, $right) {
        s{\\}{/}g;
        s{/+}{/}g;
        s{/$}{};
        $_ = lc($_) if $^O =~ /(?:cygwin|MSWin32)/i || /^[A-Za-z]:/;
    }
    return $left eq $right;
}

sub target_is_newer_than_inputs {
    my ($target, @inputs) = @_;
    return 0 unless defined $target && -s $target;
    my $target_mtime = (stat($target))[9];
    return 0 unless defined $target_mtime;
    for my $path (@inputs) {
        next unless defined $path && length $path;
        return 0 unless -e $path;
        my $mtime = (stat($path))[9];
        return 0 unless defined $mtime;
        return 0 if $mtime > $target_mtime;
    }
    return 1;
}

sub batch_dependency_files {
    my ($items, $with_gtf) = @_;
    my @deps;
    for my $item (@{ $items || [] }) {
        push @deps, grep { defined && length } (
            $item->{plot_tsv},
            $item->{manifest},
        );
    }
    return @deps;
}

sub compose_png_grid {
    my (%args) = @_;
    my @images = @{ $args{images} || [] };
    die "No images were supplied for compose_png_grid\n" unless @images;
    my $cols = $args{columns} || compute_panel_columns(scalar(@images), 0);
    $cols = 1 if $cols < 1;
    my $rows = int((scalar(@images) + $cols - 1) / $cols);
    my $pad = 18;

    my @gd_images;
    my ($max_w, $max_h) = (0, 0);
    for my $path (@images) {
        open my $fh, '<', $path or die "Cannot read $path: $!\n";
        binmode $fh;
        my $img = GD::Image->new($fh)
            or die "Cannot decode PNG $path\n";
        close $fh;
        push @gd_images, $img;
        $max_w = $img->width  if $img->width  > $max_w;
        $max_h = $img->height if $img->height > $max_h;
    }

    my $canvas_w = $cols * $max_w + ($cols + 1) * $pad;
    my $canvas_h = $rows * $max_h + ($rows + 1) * $pad;
    my $canvas = GD::Image->newTrueColor($canvas_w, $canvas_h);
    my $white = $canvas->colorAllocate(255, 255, 255);
    $canvas->filledRectangle(0, 0, $canvas_w - 1, $canvas_h - 1, $white);
    $canvas->alphaBlending(1);
    $canvas->saveAlpha(1);

    for my $i (0 .. $#gd_images) {
        my $row = int($i / $cols);
        my $col = $i % $cols;
        my $x = $pad + $col * ($max_w + $pad);
        $x += int(($max_w - $gd_images[$i]->width) / 2);
        my $y = $pad + $row * ($max_h + $pad);
        $y += int(($max_h - $gd_images[$i]->height) / 2);
        $canvas->copy($gd_images[$i], $x, $y, 0, 0, $gd_images[$i]->width, $gd_images[$i]->height);
    }

    open my $out, '>', $args{output_png} or die "Cannot write $args{output_png}: $!\n";
    binmode $out;
    print {$out} $canvas->png;
    close $out or die "Cannot close $args{output_png}: $!\n";
}

sub render_combined_local_manhattan_batch {
    my (%args) = @_;
    my @items = @{ $args{images} || [] };
    die "No local Manhattan loci supplied for batch render\n" unless @items;
    my $n = scalar @items;
    my $cols = $args{columns} || $n;
    $cols = $n if $cols > $n;
    $cols = 1 if $cols < 1;
    my $annotation_mode = normalize_local_manhattan_annotation_mode($args{annotation_mode}, $n);

    my $combined_tsv = File::Spec->catfile($args{output_dir}, $args{output_base} . '.combined.tsv');
    my $gp_file = File::Spec->catfile($args{output_dir}, $args{output_base} . '.combined.gp');

    open my $out, '>', $combined_tsv or die "Cannot write $combined_tsv: $!\n";
    print {$out} join("\t", qw(X Y LOCUS)), "\n";

    for my $i (0 .. $#items) {
        my $plot_tsv = $items[$i]{plot_tsv};
        my $manifest = read_manifest_tsv($items[$i]{manifest});
        my $target_bp = $manifest->{BP} || $manifest->{bp} || $manifest->{TARGET_BP} || $manifest->{target_bp} || $items[$i]{bp};
        my $window_bp = $manifest->{WINDOW_BP} || $manifest->{window_bp} || 0;
        my $start = $manifest->{WINDOW_START} || $manifest->{window_start} || ($target_bp - $window_bp);
        my $end   = $manifest->{WINDOW_END} || $manifest->{window_end} || ($target_bp + $window_bp);
        $start = 1 if !defined $start || $start < 1;
        $end = $start + 1 if !defined $end || $end <= $start;
        open my $fh, '<', $plot_tsv or die "Cannot read $plot_tsv: $!\n";
        my $header = <$fh>;
        while (my $line = <$fh>) {
            chomp $line;
            $line =~ s/\r$//;
            next unless length $line;
            my @f = split /\t/, $line, -1;
            next unless @f >= 2;
            my $bp = 0 + $f[0];
            my $y = 0 + $f[1];
            my $x = locus_bp_to_column_x($i, $start, $end, $bp);
            print {$out} join("\t", sprintf('%.6f', $x), sprintf('%.4f', $y), $i + 1), "\n";
        }
        close $fh;
    }
    close $out or die "Cannot close $combined_tsv: $!\n";

    my $top_logp = $args{top_logp} || 8;
    my $track_count = scalar @{ $args{labels} || [] };
    my $ymax = $track_count * $top_logp + 1.2;
    my $ymin = ($annotation_mode eq 'gtf') ? -8.8 : -10.5;
    my $xmax = $n;
    my $title = $args{title} || 'Local top hits Manhattan Plot';
    my $sig_y = $args{sig_y};
    $sig_y = safe_neglog10_text('1e-6') unless defined $sig_y;

    open my $gp, '>', $gp_file or die "Cannot write $gp_file: $!\n";
    print {$gp} "set terminal png noenhanced size 2200,1780\n";
    print {$gp} "set output '" . escape_gp($args{output_png}) . "'\n";
    print {$gp} "set datafile separator '\\t'\n";
    print {$gp} "set title \"" . escape_gp($title) . "\"\n";
    print {$gp} "set xrange [0:$xmax]\n";
    print {$gp} "set yrange [$ymin:$ymax]\n";
    print {$gp} "set xlabel ''\n";
    print {$gp} "set ylabel '-Log10(p)'\n";
    print {$gp} "set border 3\n";
    print {$gp} "set lmargin 8\n";
    print {$gp} "set rmargin 3\n";
    print {$gp} "set bmargin 13\n";
    print {$gp} "unset key\n";
    print {$gp} "set tics out nomirror\n";
    print {$gp} "set grid ytics lc rgb '#dddddd' dt 2\n";
    print {$gp} "unset xtics\n";
    print {$gp} "set ytics (" . join(', ', repeated_panel_ytics_wrapper($track_count, $top_logp)) . ")\n";
    print {$gp} "set mytics 2\n";

    my $arrow_id = 10;
    for my $track_i (0 .. ($track_count - 1)) {
        my $base = $track_i * $top_logp;
        print {$gp} "set arrow $arrow_id from 0," . ($base + $sig_y) . " to $xmax," . ($base + $sig_y) . " nohead dt 2 lc rgb '#777777' lw 1\n";
        $arrow_id++;
        next unless $track_i > 0;
        print {$gp} "set arrow $arrow_id from 0,$base to $xmax,$base nohead lc rgb '#bbbbbb' lw 1\n";
        $arrow_id++;
    }
    for my $i (1 .. ($n - 1)) {
        print {$gp} "set arrow $arrow_id from $i,$ymin to $i,$ymax nohead lc rgb '#c8c8c8' lw 1\n";
        $arrow_id++;
    }
    for my $track_i (0 .. ($track_count - 1)) {
        my $panel_y = $track_i * $top_logp + $top_logp - 0.95;
        print {$gp} "set label " . (100 + $track_i) . " \"" . escape_gp($args{labels}[$track_i]) . "\" at " . ($xmax / 2) . ",$panel_y center font ',18'\n";
    }

    my $label_id = 1000;
    if ($annotation_mode eq 'gtf') {
        my $obj_id = 4000;
        for my $i (0 .. $#items) {
            my $center = $i + 0.5;
            print {$gp} "set arrow $arrow_id from $center,0 to $center,$ymax nohead lc rgb '#a0a0a0' dt 2 lw 1\n";
            $arrow_id++;
            my ($genes, $lane_count) = mini_gtf_genes_for_column($items[$i]);
            next unless @{$genes};
            my $track_top = -0.95;
            my $lane_gap = 1.20;
            my $bar_h = 0.22;
            for my $g (@{$genes}) {
                my $lane = $g->{lane} || 0;
                my $bar_top = $track_top - $lane * $lane_gap;
                my $bar_bot = $bar_top - $bar_h;
                my $label_y = $bar_bot - 0.16;
                print {$gp} "set object $obj_id rect from $g->{x1},$bar_bot to $g->{x2},$bar_top fc rgb '$g->{color}' fillstyle solid 0.72 border lc rgb '$g->{color}' lw 1 front\n";
                $obj_id++;
                print {$gp} "set label $label_id \"" . escape_gp($g->{gene}) . "\" at $g->{xc},$label_y center font '" . italic_font_spec_gp(10) . "'\n";
                $label_id++;
            }
        }
    }
    elsif ($annotation_mode eq 'labels') {
        for my $i (0 .. $#items) {
            my $center = $i + 0.5;
            my $label_dx = 0.045;
            my $label_y = $ymin * 0.48;
            my $snp = $items[$i]{snp} || '';
            my $gene = nearest_gene_label_for_item($items[$i]);
            if (!length $gene) {
                my $manifest = read_manifest_tsv($items[$i]{manifest});
                my $bp = $items[$i]{bp} || $manifest->{TARGET_BP} || $manifest->{target_bp};
                my $chr = $items[$i]{chr} || $manifest->{TARGET_CHR} || $manifest->{target_chr};
                my $gtf_file = $items[$i]{gtf_file} || infer_cached_locus_gtf_path(
                    output_dir => $args{output_dir},
                    snp        => $items[$i]{snp},
                    window_bp  => ($manifest->{WINDOW_BP} || $manifest->{window_bp} || 0),
                    runner     => {},
                );
                $gene = nearest_gene_from_gtf_file(
                    gtf_file => $gtf_file,
                    chr      => $chr,
                    bp       => $bp,
                ) if $gtf_file;
                if (!length $gene && $gtf_file) {
                    $gene = nearest_gene_from_gtf_file(
                        gtf_file => $gtf_file,
                        chr      => '',
                        bp       => $bp,
                    );
                }
                if (!length $gene) {
                    $gene = nearest_gene_for_snp_from_cached_gtf(
                        output_dir => $args{output_dir},
                        snp        => $items[$i]{snp},
                        bp         => $bp,
                        window_bp  => ($manifest->{WINDOW_BP} || $manifest->{window_bp} || 0),
                    );
                }
            }
            print {$gp} "set arrow $arrow_id from $center,0 to $center,$ymax nohead lc rgb '#a0a0a0' dt 2 lw 1\n";
            $arrow_id++;
            if (length $gene) {
                print {$gp} "set label $label_id \"" . escape_gp($snp) . "\" at " . ($center - $label_dx) . ",$label_y center rotate by 90 font ',12'\n";
                $label_id++;
                print {$gp} "set label $label_id \"" . escape_gp($gene) . "\" at " . ($center + $label_dx) . ",$label_y center rotate by 90 font '" . italic_font_spec_gp(12) . "'\n";
                $label_id++;
            }
            else {
                print {$gp} "set label $label_id \"" . escape_gp($snp) . "\" at $center,$label_y center rotate by 90 font ',12'\n";
                $label_id++;
            }
        }
    }

    print {$gp} "plot ";
    my @plots;
    for my $i (0 .. $#items) {
        my $color = chromosome_color_wrapper($items[$i]{chr});
        push @plots,
            "'" . escape_gp($combined_tsv) . "' using ((\$3==" . ($i + 1) . ")?\$1:1/0):2 with points pt 7 ps 0.9 lc rgb '$color'";
    }
    print {$gp} join(", \\\n     ", @plots) . "\n";
    close $gp or die "Cannot close $gp_file: $!\n";

    system($args{gnuplot}, $gp_file) == 0
        or die "gnuplot failed for combined local Manhattan batch $gp_file\n";
}

sub render_combined_local_manhattan_gtf_batch {
    my (%args) = @_;
    my @items = @{ $args{images} || [] };
    die "No local Manhattan loci supplied for combined GTF batch render\n" unless @items;
    my $n = scalar @items;
    my $cols = $args{columns} || $n;
    $cols = $n if $cols > $n;
    $cols = 1 if $cols < 1;

    my $combined_scaled_tsv = File::Spec->catfile($args{output_dir}, $args{output_base} . '.combined_scaled.tsv');
    my $gp_file = File::Spec->catfile($args{output_dir}, $args{output_base} . '.combined_gtf.gp');

    open my $scaled_out, '>', $combined_scaled_tsv or die "Cannot write $combined_scaled_tsv: $!\n";
    print {$scaled_out} join("\t", qw(KIND KIND_CODE LOCUS X1 X2 Y TRACK COLORVAL GENE LANE BP SNP IS_TARGET)), "\n";

    my $max_lane = 0;
    my $combined_signed_r2 = 1;
    my $combined_zscore = 1;
    my ($combined_ld_population, $combined_ld_reference_panel);
    for my $i (0 .. $#items) {
        my $item = $items[$i];
        my $manifest = read_manifest_tsv($item->{manifest});
        $combined_signed_r2 = 0
            unless ($manifest->{signed_r2_coloring} || 0) == 1;
        $combined_zscore = 0 unless length($manifest->{zcols} || '');
        $combined_ld_population ||= $manifest->{ld_population} || '';
        $combined_ld_reference_panel ||= $manifest->{ld_reference_panel} || '';
        my $target_bp = $manifest->{BP} || $manifest->{bp} || $manifest->{TARGET_BP} || $manifest->{target_bp} || $item->{bp};
        my $window_bp = $manifest->{WINDOW_BP} || $manifest->{window_bp} || 0;
        my $start = $manifest->{WINDOW_START} || $manifest->{window_start} || ($target_bp - $window_bp);
        my $end   = $manifest->{WINDOW_END} || $manifest->{window_end} || ($target_bp + $window_bp);
        $start = 1 if !defined $start || $start < 1;
        $end = $start + 1 if !defined $end || $end <= $start;

        open my $pfh, '<', $item->{plot_tsv} or die "Cannot read $item->{plot_tsv}: $!\n";
        my $pheader = <$pfh>;
        while (my $line = <$pfh>) {
            chomp $line;
            $line =~ s/\r$//;
            next unless length $line;
            my @f = split /\t/, $line, -1;
            next unless @f >= 7;
            my $bp = 0 + $f[0];
            my $x = locus_bp_to_column_x($i, $start, $end, $bp);
            print {$scaled_out} join(
                "\t",
                'assoc',
                1,
                $i + 1,
                sprintf('%.6f', $x),
                sprintf('%.6f', $x),
                $f[1],
                $f[2],
                $f[6],
                '',
                '',
                $f[0],
                $f[5],
                $f[4],
            ), "\n";
        }
        close $pfh;

        next unless $item->{manifest} && -f $item->{manifest};
        my $gene_tsv = $manifest->{gene_tsv} || $manifest->{GENE_TSV} || '';
        $gene_tsv = $item->{image} if !$gene_tsv;
        $gene_tsv =~ s/\.png$/.genes.tsv/i if $gene_tsv;
        next unless $gene_tsv && -f $gene_tsv;
        open my $gfh, '<', $gene_tsv or die "Cannot read $gene_tsv: $!\n";
        my $gheader = <$gfh>;
        while (my $line = <$gfh>) {
            chomp $line;
            $line =~ s/\r$//;
            next unless length $line;
            my ($type, $gene, $gstart, $gend, $lane) = split /\t/, $line, -1;
            next unless defined $type && $type =~ /^(?:gene|exon)$/;
            next unless defined $gstart && defined $gend && $gstart =~ /^\d+$/ && $gend =~ /^\d+$/;
            my $x1 = locus_bp_to_column_x($i, $start, $end, $gstart);
            my $x2 = locus_bp_to_column_x($i, $start, $end, $gend);
            my ($col_min, $col_max) = locus_column_bounds($i);
            $x1 = $col_min if $x1 < $col_min;
            $x2 = $col_max if $x2 > $col_max;
            if ($x2 <= $x1) {
                my $min_w = 0.010;
                my $mid = ($x1 + $x2) / 2;
                $x1 = $mid - $min_w / 2;
                $x2 = $mid + $min_w / 2;
                $x1 = $col_min if $x1 < $col_min;
                $x2 = $col_max if $x2 > $col_max;
            }
            print {$scaled_out} join(
                "\t",
                $type,
                ($type eq 'gene' ? 2 : 3),
                $i + 1,
                sprintf('%.6f', $x1),
                sprintf('%.6f', $x2),
                '',
                '',
                '',
                $gene,
                $lane,
                $gstart,
                '',
                '',
            ), "\n";
            $max_lane = $lane if defined $lane && $lane =~ /^\d+$/ && $lane > $max_lane;
        }
        close $gfh;
    }
    close $scaled_out or die "Cannot close $combined_scaled_tsv: $!\n";

    my $top_logp = $args{top_logp} || 8;
    my $track_count = scalar @{ $args{labels} || [] };
    my $ymax = $track_count * $top_logp + 1.2;
    my $gene_height = 1.8 * ($max_lane + 1);
    $gene_height = 6.0 if $gene_height < 6.0;
    my $ymin = -$gene_height;
    my $xmax = $n;
    my $title = $args{title} || 'Local top hits Manhattan Plot';
    $title .= $combined_signed_r2 ? ' (signed LD r2 x sign(Z) colors)'
           : $combined_zscore ? ' (Z score colors)'
           : ' (chromosome colors)';
    my $sig_y = $args{sig_y};
    $sig_y = safe_neglog10_text('1e-6') unless defined $sig_y;

    open my $gp, '>', $gp_file or die "Cannot write $gp_file: $!\n";
    print {$gp} "set terminal png noenhanced size 2200,1500\n";
    print {$gp} "set output '" . escape_gp($args{output_png}) . "'\n";
    print {$gp} "set datafile separator '\\t'\n";
    print {$gp} "set title \"" . escape_gp($title) . "\"\n";
    print {$gp} "set xrange [0:$xmax]\n";
    print {$gp} "set yrange [$ymin:$ymax]\n";
    print {$gp} "set xlabel ''\n";
    print {$gp} "set ylabel '-Log10(p)'\n";
    print {$gp} "set border 3\n";
    print {$gp} "set lmargin 8\n";
    print {$gp} "set rmargin " . (($combined_signed_r2 || $combined_zscore) ? 15 : 3) . "\n";
    print {$gp} "set bmargin 4\n";
    print {$gp} "unset key\n";
    print {$gp} "set tics out nomirror\n";
    print {$gp} "set grid ytics lc rgb '#dddddd' dt 2\n";
    print {$gp} "unset xtics\n";
    print {$gp} "set ytics (" . join(', ', repeated_panel_ytics_wrapper($track_count, $top_logp)) . ")\n";
    print {$gp} "set mytics 2\n";

    my $arrow_id = 10;
    for my $track_i (0 .. ($track_count - 1)) {
        my $base = $track_i * $top_logp;
        print {$gp} "set arrow $arrow_id from 0," . ($base + $sig_y) . " to $xmax," . ($base + $sig_y) . " nohead dt 2 lc rgb '#777777' lw 1\n";
        $arrow_id++;
        next unless $track_i > 0;
        print {$gp} "set arrow $arrow_id from 0,$base to $xmax,$base nohead lc rgb '#bbbbbb' lw 1\n";
        $arrow_id++;
    }
    for my $i (1 .. ($n - 1)) {
        print {$gp} "set arrow $arrow_id from $i,$ymin to $i,$ymax nohead lc rgb '#c8c8c8' lw 1\n";
        $arrow_id++;
    }
    for my $track_i (0 .. ($track_count - 1)) {
        my $panel_y = $track_i * $top_logp + $top_logp - 0.95;
        print {$gp} "set label " . (100 + $track_i) . " \"" . escape_gp($args{labels}[$track_i]) . "\" at " . ($xmax / 2) . ",$panel_y center font ',18'\n";
    }

    my @gene_colors = (
        '#f4a6a6', '#f7c97f', '#d8d35f', '#9fd27a', '#71c9b8',
        '#86b6f6', '#a995e8', '#de9de6', '#f4a8c4', '#c8b08b',
        '#ef8b62', '#9ec3a5', '#7fb3d5', '#c39bd3', '#f8c471',
    );
    open my $gfh, '<', $combined_scaled_tsv or die "Cannot read $combined_scaled_tsv: $!\n";
    <$gfh>;
    my %gene_color_for;
    my %lane_label_count;
    my $obj_id = 4000;
    my $label_id = 5000;
    while (my $line = <$gfh>) {
        chomp $line;
        $line =~ s/\r$//;
        next unless length $line;
        my ($type, $kind_code, $locus, $x1, $x2, $y, $track, $colorval, $gene, $lane) = split /\t/, $line, -1;
        next unless defined $kind_code && $kind_code =~ /^(?:2|3)$/;
        next unless defined $type && defined $gene;
        my $track_top = -0.55 - (1.35 * $lane);
        my $line_top = $track_top - 0.12;
        my $line_bot = $line_top - 0.22;
        my $exon_top = $track_top + 0.02;
        my $exon_bot = $exon_top - 0.52;
        my $mid = ($x1 + $x2) / 2;
        my $gene_key = join('|', $locus, $gene);
        my $gene_color = $gene_color_for{$gene_key};
        if (!defined $gene_color) {
            my $color_idx = scalar(keys %gene_color_for) % @gene_colors;
            $gene_color = $gene_colors[$color_idx];
            $gene_color_for{$gene_key} = $gene_color;
        }
        if ($type eq 'gene') {
            my $lane_key = join('|', $locus, $lane);
            my $lane_rank = $lane_label_count{$lane_key} // 0;
            my @below_label_offsets = (0.08, 0.22, 0.36, 0.50);
            my $label_y = $line_bot - $below_label_offsets[$lane_rank % @below_label_offsets];
            $lane_label_count{$lane_key} = $lane_rank + 1;
            print {$gp} "set object $obj_id rect from $x1,$line_bot to $x2,$line_top fc rgb '$gene_color' fillstyle solid 0.72 border lc rgb '$gene_color' lw 1 behind\n";
            $obj_id++;
            print {$gp} "set label $label_id \"" . escape_gp($gene) . "\" at $mid,$label_y center front tc rgb '#111111' font '" . italic_font_spec_gp(10) . "'\n";
            $label_id++;
        } else {
            my $disp_start = $x1;
            my $disp_end = $x2;
            my $min_w = 0.010;
            if (($disp_end - $disp_start) < $min_w) {
                my $half_w = $min_w / 2;
                $disp_start = $mid - $half_w;
                $disp_end = $mid + $half_w;
            }
            print {$gp} "set object $obj_id rect from $disp_start,$exon_bot to $disp_end,$exon_top fc rgb '$gene_color' fillstyle solid 1.0 border lc rgb '$gene_color' lw 1 front\n";
            $obj_id++;
        }
    }
    close $gfh;

    my @plots = (
        "'" . escape_gp($combined_scaled_tsv) . "' using ((\$2==1)?\$4:1/0):6:8 with points pt 7 ps 0.72 lc palette"
    );
    if ($combined_signed_r2) {
        my $cblabel = 'Signed LD r^2 (r^2 x sign(Z); '
            . ($combined_ld_population || 'EUR') . '; '
            . ($combined_ld_reference_panel || '1000 Genomes Phase 3 / PLINK2') . ')';
        print {$gp} "set cbrange [-1:1]\n";
        print {$gp} "set cbtics ('-1' -1, '0' 0, '1' 1)\n";
        print {$gp} "set cblabel '" . escape_gp($cblabel) . "' font ',9'\n";
        print {$gp} "set colorbox vertical user origin 0.89,0.12 size 0.02,0.76\n";
        print {$gp} "set palette defined (-1 '#63d67f', -0.5 '#63d8d2', 0 '#ffbf00', 0.5 '#ff5b00', 1 '#df1f2d')\n";
    }
    elsif ($combined_zscore) {
        print {$gp} "set cbrange [-8:8]\n";
        print {$gp} "set cbtics ('-8' -8, '0' 0, '8' 8)\n";
        print {$gp} "set cblabel 'Z score' font ',9'\n";
        print {$gp} "set colorbox vertical user origin 0.89,0.12 size 0.02,0.76\n";
        print {$gp} "set palette defined (-8 '#63d67f', -4 '#63d8d2', 0 '#ffbf00', 4 '#ff5b00', 8 '#df1f2d')\n";
    }
    else {
        print {$gp} "set palette maxcolors 12 defined (1 '#1f77b4', 2 '#ff7f0e', 3 '#2ca02c', 4 '#d62728', 5 '#9467bd', 6 '#8c564b', 7 '#e377c2', 8 '#7f7f7f', 9 '#bcbd22', 10 '#17becf', 11 '#3366cc', 12 '#dd4477')\n";
        print {$gp} "unset colorbox\n";
    }
    print {$gp} "plot " . join(", \\\n     ", @plots) . "\n";
    close $gp or die "Cannot close $gp_file: $!\n";

    system($args{gnuplot}, $gp_file) == 0
        or die "gnuplot failed for combined local Manhattan GTF batch $gp_file\n";
}

sub prepare_locus_wide_sources {
    my (%args) = @_;
    my %sources;
    my $safe_window = safe_name($args{window_bp});

    if ((!$args{source_long} || !-s $args{source_long})
        && $args{wide_data} && -s $args{wide_data}) {
        for my $hit (@{ $args{hits} || [] }) {
            next if defined($hit->{CHR}) && defined($hit->{BP});
            my $safe_snp = safe_name($hit->{SNP} || '');
            for my $path (glob(File::Spec->catfile($args{output_dir},
                '*' . $safe_snp . '*.manifest.tsv'))) {
                my $metrics = read_manifest_tsv($path);
                my $manifest_snp = $metrics->{target_snp} // $metrics->{snp} // '';
                next unless lc($manifest_snp) eq lc($hit->{SNP} || '');
                my $chr = $metrics->{target_chr} // $metrics->{chr};
                my $bp = $metrics->{target_bp} // $metrics->{bp};
                next unless defined($chr) && length($chr)
                    && defined($bp) && $bp =~ /^\d+$/;
                $hit->{CHR} = $chr;
                $hit->{BP} = $bp;
                last;
            }
        }
        my %missing = map { uc($_->{SNP}) => $_ }
            grep { defined($_->{SNP}) && length($_->{SNP})
                && (!defined($_->{CHR}) || !defined($_->{BP})) }
            @{ $args{hits} || [] };
        if (%missing) {
            print "[prep] Locating " . scalar(keys %missing)
                . " target SNP coordinate(s) in merged-wide GWAS\n";
            my $fh = IO::Uncompress::Gunzip->new($args{wide_data})
                or die "Cannot read $args{wide_data}: $GunzipError\n";
            my $header = <$fh>;
            die "Empty merged-wide GWAS $args{wide_data}\n" unless defined $header;
            chomp $header;
            my @cols = split /\t/, $header, -1;
            my %idx = map { $cols[$_] => $_ } 0 .. $#cols;
            die "Merged-wide GWAS needs CHR, BP, and SNP columns\n"
                unless exists($idx{CHR}) && exists($idx{BP}) && exists($idx{SNP});
            while (%missing && (my $line = <$fh>)) {
                chomp $line;
                my @f = split /\t/, $line, -1;
                my $hit = delete $missing{uc($f[$idx{SNP}] // '')};
                next unless $hit;
                $hit->{CHR} = $f[$idx{CHR}];
                $hit->{BP} = $f[$idx{BP}];
            }
            close $fh;
            die "Target SNP coordinate(s) not found: " . join(', ', sort keys %missing) . "\n"
                if %missing;
        }
    }

    if ((!$args{source_long} || !-s $args{source_long})
        && $args{wide_data} && -s $args{wide_data}) {
        my @batch_targets;
        for my $hit (@{ $args{hits} || [] }) {
            next unless defined($hit->{SNP}) && length($hit->{SNP})
                && defined($hit->{CHR}) && defined($hit->{BP});
            my $safe_snp = safe_name($hit->{SNP});
            my $data = File::Spec->catfile($args{output_dir},
                "gnuplot_locus_${safe_snp}_window_${safe_window}.wide.tsv.gz");
            my $manifest = File::Spec->catfile($args{output_dir},
                "gnuplot_locus_${safe_snp}_window_${safe_window}.wide.manifest.tsv");
            my ($valid) = locus_wide_cache_matches(
                data => $data, manifest => $manifest,
                snp => $hit->{SNP}, window_bp => $args{window_bp}, exact_window => 1,
                chr => $hit->{CHR}, bp => $hit->{BP}, reference_build => $args{reference_build},
                source => $args{wide_data},
                required_cols => $args{required_cols},
            );
            push @batch_targets, $hit if $args{force} || !$valid;
        }
        if (@batch_targets) {
            my $indexed_name = safe_name(basename($args{wide_data}))
                . '.' . substr(sha1_hex($args{wide_data}), 0, 12) . '.bgz';
            my $indexed_wide = File::Spec->catfile(
                $workdir_local, 'cache', 'gnuplot_wide_index', $indexed_name);
            run_cmd([
                $^X,
                File::Spec->catfile($Bin, 'DiffGWASDeps', 'gnuplot',
                    'index_merged_wide_tabix.pl'),
                '--input', $args{wide_data},
                '--output', $indexed_wide,
            ], 'build or reuse tabix index for merged-wide GWAS');
            my @cmd = (
                $^X,
                File::Spec->catfile($Bin, 'DiffGWASDeps', 'gnuplot',
                    'extract_merged_locus_wide_batch.pl'),
                '--input', $args{wide_data},
                '--indexed-input', $indexed_wide,
                '--output-dir', $args{output_dir},
                '--window-bp', $args{window_bp},
                '--reference-build', ($args{reference_build} // ''),
            );
            for my $hit (@batch_targets) {
                push @cmd, ('--target', encode_json({
                    snp => $hit->{SNP}, chr => $hit->{CHR}, bp => $hit->{BP},
                }));
            }
            run_cmd(\@cmd, 'batch local wide extraction from merged GWAS');
        }
    }

    for my $hit (@{ $args{hits} || [] }) {
        my $snp = $hit->{SNP} || '';
        next unless length $snp;
        my $safe_snp = safe_name($snp);
        if (!defined($hit->{CHR}) || !defined($hit->{BP})) {
            for my $coordinate_manifest (glob(File::Spec->catfile($args{output_dir}, '*' . $safe_snp . '*.manifest.tsv'))) {
                next unless -s $coordinate_manifest;
                my $coordinate_metrics = read_manifest_tsv($coordinate_manifest);
                my $coordinate_snp = $coordinate_metrics->{target_snp} // $coordinate_metrics->{snp} // '';
                next unless lc($coordinate_snp) eq lc($snp);
                my $coordinate_chr = $coordinate_metrics->{target_chr} // $coordinate_metrics->{chr};
                my $coordinate_bp  = $coordinate_metrics->{target_bp}  // $coordinate_metrics->{bp};
                next unless defined $coordinate_chr && $coordinate_chr ne '' && defined $coordinate_bp && $coordinate_bp ne '';
                $hit->{CHR} = $coordinate_chr if !defined $hit->{CHR};
                $hit->{BP}  = $coordinate_bp  if !defined $hit->{BP};
                last;
            }
        }
        my $data = File::Spec->catfile(
            $args{output_dir},
            "gnuplot_locus_${safe_snp}_window_${safe_window}.wide.tsv.gz",
        );
        my $manifest = File::Spec->catfile(
            $args{output_dir},
            "gnuplot_locus_${safe_snp}_window_${safe_window}.wide.manifest.tsv",
        );
        my ($valid, $metrics) = locus_wide_cache_matches(
            data       => $data,
            manifest   => $manifest,
            snp        => $snp,
            window_bp  => $args{window_bp},
            exact_window => 1,
            chr => $hit->{CHR}, bp => $hit->{BP}, reference_build => $args{reference_build},
            required_cols => $args{required_cols},
        );

        if (($args{force} || !$valid)
            && $args{source_long} && -s $args{source_long}
            && $args{preset_config} && -f $args{preset_config}) {
            my @extract_cmd = (
                $^X,
                File::Spec->catfile($Bin, 'DiffGWASDeps', 'extract_single_snp_wide_diff_gwas.pl'),
                '--config', $args{preset_config},
                '--input', $args{source_long},
                '--target-snp', $snp,
                '--window-bp', $args{window_bp},
                '--reference-build', ($args{reference_build} || 'hg38'),
                '--output', $data,
                '--manifest', $manifest,
                '--output-dir', $args{output_dir},
            );
            push @extract_cmd, ('--target-chr', $hit->{CHR}) if defined $hit->{CHR} && $hit->{CHR} ne '';
            push @extract_cmd, ('--target-bp',  $hit->{BP})  if defined $hit->{BP}  && $hit->{BP}  ne '';
            run_cmd(\@extract_cmd, "tabix-backed metadata locus for $snp");
            ($valid, $metrics) = locus_wide_cache_matches(
                data       => $data,
                manifest   => $manifest,
                snp        => $snp,
                window_bp  => $args{window_bp},
                exact_window => 1,
                chr => $hit->{CHR}, bp => $hit->{BP}, reference_build => $args{reference_build},
                required_cols => $args{required_cols},
            );
            die "Target-locus extraction did not produce a valid cache for $snp\n" unless $valid;
        }

        if (!$valid) {
            my @compatible;
            for my $candidate (glob(File::Spec->catfile($args{output_dir}, '*' . $safe_snp . '.wide.tsv.gz'))) {
                (my $candidate_manifest = $candidate) =~ s/\.wide\.tsv\.gz$/.wide.manifest.tsv/;
                my ($candidate_valid, $candidate_metrics) = locus_wide_cache_matches(
                    data       => $candidate,
                    manifest   => $candidate_manifest,
                    snp        => $snp,
                    window_bp  => $args{window_bp},
                    exact_window => 0,
                    required_cols => $args{required_cols},
                );
                next unless $candidate_valid;
                push @compatible, [$candidate, $candidate_manifest, $candidate_metrics];
            }
            if (@compatible) {
                @compatible = sort {
                    (0 + ($a->[2]{window_bp} || 9e99)) <=> (0 + ($b->[2]{window_bp} || 9e99))
                } @compatible;
                ($data, $manifest, $metrics) = @{ $compatible[0] };
                $valid = 1;
            }
        }

        next unless $valid;
        $hit->{CHR} = $metrics->{target_chr} if !defined($hit->{CHR}) && defined($metrics->{target_chr});
        $hit->{BP}  = $metrics->{target_bp}  if !defined($hit->{BP})  && defined($metrics->{target_bp});
        $sources{uc($snp)} = {
            data     => $data,
            manifest => $manifest,
        };
        print "[prep] Using compact target-locus metadata source for $snp: $data\n";
    }
    return \%sources;
}

sub locus_wide_cache_matches {
    my (%args) = @_;
    return (0, {}) unless $args{data} && -s $args{data} && $args{manifest} && -s $args{manifest};
    my $metrics = read_manifest_tsv($args{manifest});
    if (@{ $args{required_cols} || [] }) {
        my $recorded_columns = $metrics->{columns} || '';
        if (!length $recorded_columns) {
            # Older batch manifests omitted columns even though the data header
            # contains them; inspect only the header instead of re-extracting.
            my $fh = IO::Uncompress::Gunzip->new($args{data})
                or return (0, $metrics);
            my $header = <$fh> // '';
            close $fh;
            $header =~ s/[\r\n]+\z//;
            $recorded_columns = join(',', split /\t/, $header, -1);
        }
        my %columns = map { $_ => 1 } split /,/, $recorded_columns;
        return (0, $metrics) if grep { !$columns{$_} } @{ $args{required_cols} };
    }
    if ($args{source}) {
        my @source_stat = stat($args{source});
        return (0, $metrics) unless @source_stat
            && ($metrics->{source} // '') eq $args{source}
            && defined($metrics->{source_size})
            && defined($metrics->{source_mtime})
            && $metrics->{source_size} == $source_stat[7]
            && $metrics->{source_mtime} == $source_stat[9];
    }
    my $manifest_snp = $metrics->{target_snp} // $metrics->{snp} // '';
    return (0, $metrics) unless lc($manifest_snp) eq lc($args{snp} || '');
    my $manifest_window = $metrics->{window_bp};
    return (0, $metrics) unless defined $manifest_window && $manifest_window ne '';
    my $window_ok = $args{exact_window}
        ? ((0 + $manifest_window) == (0 + $args{window_bp}))
        : ((0 + $manifest_window) >= (0 + $args{window_bp}));
    if ($window_ok && defined($args{chr}) && defined($args{bp})
        && length($args{reference_build} || '')) {
        my ($expected_start, $expected_end) = locus_window(
            $args{reference_build}, $args{chr}, $args{bp}, 0 + $args{window_bp});
        $window_ok = defined($metrics->{window_start}) && defined($metrics->{window_end})
            && $metrics->{window_start} == $expected_start
            && $metrics->{window_end} == $expected_end;
    }
    return ($window_ok ? 1 : 0, $metrics);
}

sub write_top_hits_csv {
    my (%args) = @_;
    my ($existing_header, $existing_rows) = extract_existing_sas_style_top_hits_csv_rows(
        runner => $args{runner},
        hits   => $args{hits},
    );
    my ($fallback_header, $fallback_rows) = (!$existing_header || !$existing_rows)
        ? build_sas_style_top_hits_from_wide(
            runner    => $args{runner},
            wide_data => $args{wide_data},
            hits      => $args{hits},
            locus_sources => $args{locus_sources},
          )
        : (undef, undef);
    my @header = $existing_header ? @{$existing_header} : @{$fallback_header || []};

    open my $out, '>', $args{path} or die "Cannot write $args{path}: $!\n";
    print {$out} join(',', map { csv_escape($_) } @header), "\n";
    for my $i (0 .. $#{ $args{hits} }) {
        my $hit = $args{hits}[$i];
        my $panel_index = int($i / ($args{batch_size} || 1)) + 1;
        my $row = $existing_rows ? $existing_rows->{ uc($hit->{SNP} || '') } : $fallback_rows->{ uc($hit->{SNP} || '') };
        my %values = $row ? %{$row} : ();
        $values{CHR} = $hit->{CHR} if defined $hit->{CHR} && length $hit->{CHR};
        $values{BP} = $hit->{BP} if defined $hit->{BP} && length $hit->{BP};
        $values{SNP} = $hit->{SNP} if defined $hit->{SNP} && length $hit->{SNP};
        if (defined $hit->{gene} && length $hit->{gene}) {
            $values{gene} = $hit->{gene};
            $values{snp_gene} = $hit->{snp_gene} if defined $hit->{snp_gene} && length $hit->{snp_gene};
            $values{gene_source} = defined $hit->{gene_source} && length $hit->{gene_source}
                ? $hit->{gene_source}
                : 'USER';
        }
        $values{hit_order} = $i + 1;
        $values{panel_index} = $panel_index;
        print {$out} join(',', map { csv_escape(defined $values{$_} ? $values{$_} : '') } @header), "\n";
    }
    close $out or die "Cannot close $args{path}: $!\n";
}

sub extract_existing_sas_style_top_hits_csv_rows {
    my (%args) = @_;
    my $runner = $args{runner} || {};
    my %wanted = map { uc($_->{SNP} || '') => 1 } @{ $args{hits} || [] };
    my $csv_name = $runner->{LOCAL_TOP_HITS_CSV_BASENAME} || '';
    return unless $csv_name;
    my @candidate_paths = (
        File::Spec->catfile(localize_path($runner->{OUTPUT_DIR} || ''), $csv_name),
        File::Spec->catfile($Bin, $csv_name),
        $csv_name,
    );
    my ($path) = grep { defined $_ && length $_ && -f $_ } @candidate_paths;
    return unless $path;
    open my $fh, '<', $path or return;
    my $header = <$fh>;
    return unless defined $header;
    chomp $header;
    $header =~ s/\r$//;
    my @cols = map { trim($_) } parse_csv_line($header);
    return unless @cols;
    my %idx = map { $cols[$_] => $_ } 0 .. $#cols;
    return unless exists $idx{SNP};
    my %rows_by_snp;
    while (my $line = <$fh>) {
        chomp $line;
        $line =~ s/\r$//;
        next unless length $line;
        my @f = parse_csv_line($line);
        my %row;
        @row{@cols} = @f;
        my $snp = uc($row{SNP} || '');
        next unless $wanted{$snp};
        $rows_by_snp{$snp} = \%row;
    }
    close $fh;
    return (\@cols, \%rows_by_snp);
}

sub build_sas_style_top_hits_from_wide {
    my (%args) = @_;
    my $runner = $args{runner} || {};
    my $wide_data = $args{wide_data} || '';
    return ([], {}) unless $wide_data && -s $wide_data;

    my %targets = map {
        my $snp = uc($_->{SNP} || '');
        $snp => $_
    } @{ $args{hits} || [] };
    my %rows_by_snp;
    my @wide_cols;
    my %idx;
    my $locus_sources = $args{locus_sources} || {};
    for my $snp (sort keys %targets) {
        my $source = $locus_sources->{$snp};
        next unless $source && $source->{data} && -s $source->{data};
        my ($cols, $row) = read_target_row_from_wide($source->{data}, $snp);
        next unless $cols && $row;
        @wide_cols = @$cols unless @wide_cols;
        $rows_by_snp{$snp} = $row;
    }

    my %missing = map { $_ => 1 } grep { !exists $rows_by_snp{$_} } keys %targets;
    if (%missing) {
        print "[prep] Compact locus metadata unavailable for " . scalar(keys %missing)
            . " target(s); scanning the full wide table as fallback.\n";
        my $fh = IO::Uncompress::Gunzip->new($wide_data)
            or die "Cannot read $wide_data: $GunzipError\n";
        my $header = <$fh>;
        if (defined $header) {
            chomp $header;
            $header =~ s/\r$//;
            @wide_cols = split /\t/, $header, -1;
            %idx = map { $wide_cols[$_] => $_ } 0 .. $#wide_cols;
        }
        while (my $line = <$fh>) {
            chomp $line;
            $line =~ s/\r$//;
            next unless length $line;
            my @f = split /\t/, $line, -1;
            my $snp = uc($f[$idx{SNP}] // '');
            next unless $missing{$snp};
            my %row;
            @row{@wide_cols} = @f;
            $rows_by_snp{$snp} = \%row;
            delete $missing{$snp};
            last unless %missing;
        }
        close $fh;
    }
    else {
        print "[prep] Top-hit CSV metadata loaded from compact target-locus data; full wide-table scan skipped.\n";
    }

    my @header = (
        qw(hit_order panel_index CHR BP SNP EFFECT_ALLELE OTHER_ALLELE REFERENCE_ALLELE ALTERNATIVE_ALLELE gene snp_gene focus_signal selected_maf maf_source gwas_group1_maf gwas_group2_maf gwas_pair_maf_min gnomad_maf gnomad_pops maf_filter_decision maf_filter_reason)
    );
    my %skip = map { $_ => 1 } qw(CHR BP SNP gene snp_gene A1 A2 REQUESTED_HIT_ORDER hit_order panel_index focus_signal EFFECT_ALLELE OTHER_ALLELE REFERENCE_ALLELE ALTERNATIVE_ALLELE selected_maf maf_source gwas_group1_maf gwas_group2_maf gwas_pair_maf_min gnomad_maf gnomad_pops maf_filter_decision maf_filter_reason);
    my @extra_cols = grep { !$skip{$_} } @wide_cols;
    push @header, @extra_cols;
    push @header, 'gene_source' unless grep { $_ eq 'gene_source' } @header;

    my %export_rows;
    for my $hit (@{ $args{hits} || [] }) {
        my $snp = uc($hit->{SNP} || '');
        my %wide = %{ $rows_by_snp{$snp} || {} };
        my %row = %wide;
        my $gene = $hit->{gene};
        $gene = extract_gene_from_snp_gene($hit->{snp_gene}) if !defined($gene) || !length($gene);
        $gene = '' unless defined $gene;
        my $snp_gene = $hit->{snp_gene};
        $snp_gene = ($hit->{SNP} || '') . ':' . (length($gene) ? $gene : 'NA')
            unless defined($snp_gene) && length($snp_gene);
        my $focus_pvar = $runner->{TOP_HIT_FOCUS_PVAR} || '';
        my $focus_signal = (length($focus_pvar) && exists $wide{$focus_pvar}) ? $wide{$focus_pvar} : $hit->{focus_signal};
        $row{CHR} = defined $hit->{CHR} && length($hit->{CHR}) ? $hit->{CHR} : $wide{CHR};
        $row{BP}  = defined $hit->{BP}  && length($hit->{BP})  ? $hit->{BP}  : $wide{BP};
        $row{SNP} = $hit->{SNP};
        $row{EFFECT_ALLELE} = defined $wide{A1} ? $wide{A1} : '';
        $row{OTHER_ALLELE} = defined $wide{A2} ? $wide{A2} : '';
        $row{REFERENCE_ALLELE} = defined $wide{A2} ? $wide{A2} : '';
        $row{ALTERNATIVE_ALLELE} = defined $wide{A1} ? $wide{A1} : '';
        $row{gene} = $gene;
        $row{snp_gene} = $snp_gene;
        $row{focus_signal} = defined $focus_signal ? $focus_signal : '';
        $row{selected_maf} = $hit->{selected_maf} if defined $hit->{selected_maf} && length $hit->{selected_maf};
        $row{maf_source} = $hit->{maf_source} if defined $hit->{maf_source} && length $hit->{maf_source};
        $row{gwas_group1_maf} = $hit->{gwas_group1_maf} if defined $hit->{gwas_group1_maf} && length $hit->{gwas_group1_maf};
        $row{gwas_group2_maf} = $hit->{gwas_group2_maf} if defined $hit->{gwas_group2_maf} && length $hit->{gwas_group2_maf};
        $row{gwas_pair_maf_min} = $hit->{gwas_pair_maf_min} if defined $hit->{gwas_pair_maf_min} && length $hit->{gwas_pair_maf_min};
        $row{gnomad_maf} = $hit->{gnomad_maf} if defined $hit->{gnomad_maf} && length $hit->{gnomad_maf};
        $row{gnomad_pops} = $hit->{gnomad_pops} if defined $hit->{gnomad_pops} && length $hit->{gnomad_pops};
        $row{maf_filter_decision} = $hit->{maf_filter_decision} if defined $hit->{maf_filter_decision} && length $hit->{maf_filter_decision};
        $row{maf_filter_reason} = $hit->{maf_filter_reason} if defined $hit->{maf_filter_reason} && length $hit->{maf_filter_reason};
        $row{gene_source} = defined $hit->{gene_source} && length($hit->{gene_source})
            ? $hit->{gene_source}
            : (defined $wide{gene_source} ? $wide{gene_source} : (length($gene) ? 'NA' : 'NA'));
        $export_rows{$snp} = \%row;
    }
    return (\@header, \%export_rows);
}

sub read_target_row_from_wide {
    my ($path, $target_snp) = @_;
    return unless $path && -s $path && defined $target_snp && length $target_snp;
    my $fh = IO::Uncompress::Gunzip->new($path)
        or die "Cannot read $path: $GunzipError\n";
    my $header = <$fh>;
    return unless defined $header;
    chomp $header;
    $header =~ s/\r$//;
    my @cols = split /\t/, $header, -1;
    my %idx = map { $cols[$_] => $_ } 0 .. $#cols;
    unless (exists $idx{SNP}) {
        close $fh;
        return;
    }
    my $wanted = uc($target_snp);
    while (my $line = <$fh>) {
        chomp $line;
        $line =~ s/\r$//;
        next unless length $line;
        my @f = split /\t/, $line, -1;
        next unless uc($f[$idx{SNP}] // '') eq $wanted;
        my %row;
        @row{@cols} = @f;
        close $fh;
        return (\@cols, \%row);
    }
    close $fh;
    return;
}

sub parse_csv_line {
    my ($line) = @_;
    my @fields = parse_line(',', 0, $line);
    return @fields;
}

sub read_forest_manifest_rows {
    my ($path) = @_;
    return () unless defined $path && length $path && -f $path;
    open my $fh, '<', $path or die "Cannot read $path: $!\n";
    my $header = <$fh>;
    return () unless defined $header;
    chomp $header;
    $header =~ s/\r$//;
    my @cols = split /\t/, $header, -1;
    my @rows;
    while (my $line = <$fh>) {
        chomp $line;
        $line =~ s/\r$//;
        next unless length $line;
        my @f = split /\t/, $line, -1;
        my %row;
        @row{@cols} = @f;
        push @rows, \%row;
    }
    close $fh;
    return @rows;
}

sub forest_csv_basename_for_targets {
    my (%args) = @_;
    my $name = $args{base_name} || 'gnuplot_forest_top_hits.csv';
    my $targets = $args{target_snps} || '';
    return $name unless length $targets;
    my @items = grep { length } map { trim($_) } split /,/, $targets;
    return $name unless @items;
    my $variant = @items == 1 ? safe_name($items[0]) : ('targets_' . scalar(@items));
    if ($name =~ /^(.*?)(\.[^.]+)$/) {
        return $1 . '_' . $variant . $2;
    }
    return $name . '_' . $variant;
}

sub write_single_image_html {
    my (%args) = @_;
    open my $out, '>', $args{path} or die "Cannot write $args{path}: $!\n";
    print {$out} <<"HTML";
<!doctype html>
<html><head><meta charset="utf-8">
<title>@{[ html_escape($args{title}) ]}</title>
<style>body{margin:0;padding:16px;font-family:Arial,sans-serif;background:#fff;} img{max-width:100%;height:auto;display:block;}</style>
</head><body>
<img src="@{[ html_escape($args{image_rel}) ]}" alt="@{[ html_escape($args{title}) ]}">
</body></html>
HTML
    close $out or die "Cannot close $args{path}: $!\n";
}

sub write_gallery_html {
    my (%args) = @_;
    open my $out, '>', $args{path} or die "Cannot write $args{path}: $!\n";
    print {$out} <<"HTML";
<!doctype html>
<html><head><meta charset="utf-8"><title>@{[ html_escape($args{title}) ]}</title>
<style>
body{font-family:Arial,Helvetica,sans-serif;margin:24px;background:#fff;}
img{max-width:100%;height:auto;display:block;border:1px solid #ddd;margin:8px 0 24px 0;}
h1{font-size:20px}
h2{font-size:15px;margin-top:20px}
a{color:#0b61a4}
</style></head><body>
<h1>@{[ html_escape($args{title}) ]}</h1>
HTML
    if ($args{top_csv}) {
        print {$out} '<p><a href="' . html_escape($args{top_csv}) . '">Top-hit CSV</a></p>' . "\n";
    }
    for my $img (@{ $args{images} }) {
        my $caption = $img->{snp} || 'locus';
        if (defined $img->{chr} && $img->{chr} ne '' && defined $img->{bp} && $img->{bp} ne '') {
            $caption .= " ($img->{chr}:$img->{bp})";
        }
        print {$out} '<h2>' . html_escape($caption) . "</h2>\n";
        print {$out} '<img src="' . html_escape(basename($img->{image})) . '" alt="' . html_escape($caption) . qq{">\n};
    }
    print {$out} "</body></html>\n";
    close $out or die "Cannot close $args{path}: $!\n";
}

sub write_index_html {
    my (%args) = @_;
    open my $out, '>', $args{path} or die "Cannot write $args{path}: $!\n";
    print {$out} <<"HTML";
<!doctype html>
<html><head><meta charset="utf-8"><title>@{[ html_escape($args{title}) ]}</title></head>
<body style="font-family:Arial,Helvetica,sans-serif;margin:24px">
<h1 style="font-size:20px">@{[ html_escape($args{title}) ]}</h1>
<p>@{[ html_escape($args{batch_msg}) ]}</p>
<ul>
HTML
    for my $part (@{ $args{parts} }) {
        print {$out} '<li><a href="' . html_escape(basename($part)) . '">' . html_escape(basename($part)) . "</a></li>\n";
    }
    print {$out} "</ul>\n";
    if ($args{top_csv}) {
        print {$out} '<p><a href="' . html_escape($args{top_csv}) . '">Combined top-hit CSV</a></p>' . "\n";
    }
    print {$out} "</body></html>\n";
    close $out or die "Cannot close $args{path}: $!\n";
}

sub read_hits_tsv {
    my ($path) = @_;
    open my $fh, '<', $path or die "Cannot read $path: $!\n";
    my $header = <$fh>;
    die "Top-hit table is empty: $path\n" unless defined $header;
    chomp $header;
    my @cols = split /\t/, $header, -1;
    my %idx = map { $cols[$_] => $_ } 0 .. $#cols;
    my @hits;
    while (my $line = <$fh>) {
        chomp $line;
        $line =~ s/\r$//;
        next unless length $line;
        my @f = split /\t/, $line, -1;
        push @hits, {
            hit_order    => pick_field(\%idx, \@f, qw(hit_order locus_rank candidate_rank)),
            CHR          => pick_field(\%idx, \@f, qw(CHR chr)),
            BP           => pick_field(\%idx, \@f, qw(BP bp)),
            SNP          => pick_field(\%idx, \@f, qw(SNP snp rsid)),
            gene         => pick_field(\%idx, \@f, qw(gene nearest_gene genesymbol)),
            snp_gene     => pick_field(\%idx, \@f, qw(snp_gene SNP_GENE)),
            focus_signal => pick_field(\%idx, \@f, qw(focus_signal common_assoc_p)),
            selected_maf => pick_field(\%idx, \@f, qw(selected_maf)),
            maf_source   => pick_field(\%idx, \@f, qw(maf_source)),
            gwas_group1_maf => pick_field(\%idx, \@f, qw(gwas_group1_maf)),
            gwas_group2_maf => pick_field(\%idx, \@f, qw(gwas_group2_maf)),
            gwas_pair_maf_min => pick_field(\%idx, \@f, qw(gwas_pair_maf_min)),
            gnomad_maf   => pick_field(\%idx, \@f, qw(gnomad_maf)),
            gnomad_pops  => pick_field(\%idx, \@f, qw(gnomad_pops)),
            maf_filter_decision => pick_field(\%idx, \@f, qw(maf_filter_decision)),
            maf_filter_reason => pick_field(\%idx, \@f, qw(maf_filter_reason)),
        };
    }
    close $fh;
    @hits = sort {
        (($a->{hit_order} || 9e9) <=> ($b->{hit_order} || 9e9))
            ||
        chr_order($a->{CHR}) <=> chr_order($b->{CHR})
            ||
        ($a->{BP} || 0) <=> ($b->{BP} || 0)
    } @hits;
    return @hits;
}

sub read_manifest_tsv {
    my ($path) = @_;
    open my $fh, '<', $path or die "Cannot read $path: $!\n";
    my %metrics;
    my $header = <$fh>;
    while (my $line = <$fh>) {
        chomp $line;
        $line =~ s/\r$//;
        next unless length $line;
        my ($metric, $value) = split /\t/, $line, 2;
        $metrics{$metric} = $value;
        $metrics{uc($metric)} = $value;
        $metrics{lc($metric)} = $value;
    }
    close $fh;
    return \%metrics;
}

sub locate_snp_in_gzip {
    my ($path, $target_snp) = @_;
    return unless $path && -s $path && $target_snp;
    my $fh = IO::Uncompress::Gunzip->new($path)
        or die "Cannot read $path: $GunzipError\n";
    my $header = <$fh>;
    return unless defined $header;
    chomp $header;
    my @cols = split /\t/, $header, -1;
    my %idx = map { $cols[$_] => $_ } 0 .. $#cols;
    return unless exists $idx{SNP} && exists $idx{CHR} && exists $idx{BP};
    while (my $line = <$fh>) {
        chomp $line;
        my @f = split /\t/, $line, -1;
        next unless ($f[ $idx{SNP} ] // '') eq $target_snp;
        close $fh;
        return ($f[ $idx{CHR} ], $f[ $idx{BP} ]);
    }
    close $fh;
    return;
}

sub pick_field {
    my ($idx, $fields, @names) = @_;
    for my $name (@names) {
        next unless exists $idx->{$name};
        return $fields->[ $idx->{$name} ];
    }
    return '';
}

sub enrich_hits_from_local_top_hits_csv {
    my (%args) = @_;
    my $csv_name = $args{runner}{LOCAL_TOP_HITS_CSV_BASENAME} || '';
    return unless $csv_name;
    my @candidate_paths = (
        File::Spec->catfile($args{output_dir}, $csv_name),
        File::Spec->catfile($Bin, $csv_name),
        $csv_name,
    );
    my ($path) = grep { defined $_ && -f $_ } @candidate_paths;
    return unless $path;
    open my $fh, '<', $path or return;
    my $header = <$fh>;
    return unless defined $header;
    chomp $header;
    my @cols = split /,/, $header, -1;
    my %idx = map { $cols[$_] => $_ } 0 .. $#cols;
    return unless exists $idx{SNP};
    my %by_snp;
    while (my $line = <$fh>) {
        chomp $line;
        $line =~ s/\r$//;
        next unless length $line;
        my @f = split /,/, $line, -1;
        my $snp = $f[ $idx{SNP} ] // '';
        next unless length $snp;
        $by_snp{$snp} = {
            chr       => (exists $idx{CHR} ? ($f[ $idx{CHR} ] // '') : ''),
            bp        => (exists $idx{BP} ? ($f[ $idx{BP} ] // '') : ''),
            gene     => (exists $idx{gene} ? ($f[ $idx{gene} ] // '') : ''),
            snp_gene => (exists $idx{snp_gene} ? ($f[ $idx{snp_gene} ] // '') : ''),
            gene_source => (exists $idx{gene_source} ? ($f[ $idx{gene_source} ] // '') : ''),
        };
    }
    close $fh;
    for my $hit (@{ $args{hits} || [] }) {
        next unless $hit->{SNP} && exists $by_snp{ $hit->{SNP} };
        $hit->{CHR} ||= $by_snp{ $hit->{SNP} }{chr};
        $hit->{BP} ||= $by_snp{ $hit->{SNP} }{bp};
        $hit->{gene} ||= $by_snp{ $hit->{SNP} }{gene};
        $hit->{snp_gene} ||= $by_snp{ $hit->{SNP} }{snp_gene};
        $hit->{gene_source} ||= $by_snp{ $hit->{SNP} }{gene_source};
        $hit->{gene} = '' if defined $hit->{gene} && $hit->{gene} =~ /^(?:NA|N\/A|null|\.)$/i;
    }
}

sub ensure_tabix_ready_long_source {
    my (%args) = @_;
    my $source_long = $args{source_long} || '';
    return '' unless $source_long && -s $source_long;
    return $source_long if has_tabix_index_wrapper($source_long);

    my $source_basename = basename($source_long);
    $source_basename =~ s/\.(?:gz|bgz|bgzip)$//i;
    my @indexed_candidates;
    if ($source_basename =~ /\.tsv$/i) {
        (my $legacy_basename = $source_basename) =~ s/\.tsv$//i;
        push @indexed_candidates, File::Spec->catfile(
            $args{output_dir},
            $legacy_basename . '.tabix_ready.tsv.gz',
        );
    }
    my $indexed_local = File::Spec->catfile(
        $args{output_dir},
        $source_basename . '.tabix_ready.tsv.gz',
    );
    push @indexed_candidates, $indexed_local;
    if (!$args{force}) {
        for my $candidate (@indexed_candidates) {
            next unless -s $candidate && has_tabix_index_wrapper($candidate);
            print "[skip] reusing indexed long GWAS source $candidate\n";
            return $candidate;
        }
    }

    my @cmd = (
        $^X,
        File::Spec->catfile($Bin, 'bgzip_tabix_diff_gwas.pl'),
        '--input', windows_to_mnt_path($source_long),
        '--output', windows_to_mnt_path($indexed_local),
        '--seq', 1,
        '--start', 2,
        '--end', 2,
    );
    run_cmd(\@cmd, 'build bgzip/tabix indexed long GWAS source for fast local extraction');
    die "Indexed long GWAS source was not created: $indexed_local\n"
        unless -s $indexed_local && has_tabix_index_wrapper($indexed_local);
    return $indexed_local;
}

sub has_tabix_index_wrapper {
    my ($path) = @_;
    return 0 unless $path && -s $path;
    my $data_mtime = (stat($path))[9] || 0;
    for my $index_path ("$path.tbi", "$path.csi") {
        next unless -s $index_path;
        return 1 if ((stat($index_path))[9] || 0) >= $data_mtime;
    }
    if ($path =~ /\.(?:gz|bgz|bgzip)$/i) {
        (my $stem = $path) =~ s/\.(?:gz|bgz|bgzip)$//i;
        for my $index_path ("$stem.tbi", "$stem.csi") {
            next unless -s $index_path;
            return 1 if ((stat($index_path))[9] || 0) >= $data_mtime;
        }
    }
    return 0;
}

sub extract_gene_from_snp_gene {
    my ($text) = @_;
    return '' unless defined $text && length $text;
    my ($snp, $gene) = split /:/, $text, 2;
    return '' unless defined $gene;
    return '' if $gene =~ /^(?:NA|N\/A|null|\.)$/i;
    return $gene;
}

sub parse_target_snp_gene_overrides {
    my (%args) = @_;
    my %overrides;
    my @sources = grep { defined $_ } ($args{spec_value}, $args{cli_value});
    for my $source (@sources) {
        if (ref($source) eq 'HASH') {
            for my $snp (keys %{$source}) {
                my $gene = trim($source->{$snp});
                next unless length $gene;
                $overrides{ uc(trim($snp)) } = $gene if length trim($snp);
            }
            next;
        }
        next if ref $source;
        for my $pair (split /[,\r\n]+/, $source) {
            $pair = trim($pair);
            next unless length $pair;
            my ($snp, $gene) = split /:/, $pair, 2;
            die "Invalid --target-snp-genes entry '$pair'. Expected SNP:GENE.\n"
                unless defined $snp && defined $gene;
            $snp = trim($snp);
            $gene = trim($gene);
            die "Invalid --target-snp-genes entry '$pair'. Expected SNP:GENE.\n"
                unless length($snp) && length($gene);
            $overrides{ uc($snp) } = $gene;
        }
    }
    return \%overrides;
}

sub apply_target_snp_gene_overrides {
    my (%args) = @_;
    my $overrides = $args{overrides} || {};
    return unless %{$overrides};
    for my $hit (@{ $args{hits} || [] }) {
        my $snp = uc($hit->{SNP} || '');
        next unless length $snp && exists $overrides->{$snp};
        my $gene = $overrides->{$snp};
        next unless defined $gene && length $gene;
        $hit->{gene} = $gene;
        $hit->{snp_gene} = ($hit->{SNP} || '') . ":$gene";
        $hit->{gene_source} = 'USER';
    }
}

sub normalize_requested_plots {
    my ($plots, $step_args) = @_;
    my %requested = (
        plot_manhattan       => 0,
        plot_local_manhattan => 0,
        plot_local_gtf       => 0,
        plot_forest          => 0,
    );
    my $plot_list = @{$step_args || []} ? '' : ($plots || '');
    for my $item (split /,/, $plot_list) {
        my $v = trim($item);
        $requested{plot_manhattan} = 1 if $v eq 'manhattan';
        $requested{plot_local_manhattan} = 1 if $v eq 'local_manhattan';
        $requested{plot_local_gtf} = 1 if $v eq 'local_gtf';
        $requested{plot_forest} = 1 if $v eq 'forest';
    }
    for my $step (@{ $step_args || [] }) {
        my $v = trim($step);
        $requested{$v} = 1 if exists $requested{$v};
    }
    return %requested;
}

sub run_cmd {
    my ($cmd, $label) = @_;
    print "[run] $label\n";
    print "  " . join(' ', map { quote_for_log($_) } @{$cmd}) . "\n";
    system @{$cmd};
    my $exit = $? >> 8;
    if ($exit != 0) {
        die "Command failed for $label (exit $exit). See --help under 'If automatic spec generation fails'.\n"
            if $label eq 'auto-generate GWAS comparison spec';
        die "Command failed for $label (exit $exit)\n";
    }
}

sub format_elapsed_seconds {
    my ($elapsed) = @_;
    $elapsed = 0 unless defined $elapsed;
    $elapsed = 0 if $elapsed < 0;
    my $hours = int($elapsed / 3600);
    my $minutes = int(($elapsed % 3600) / 60);
    my $seconds = $elapsed - ($hours * 3600) - ($minutes * 60);
    return sprintf('%dh %02dm %.1fs', $hours, $minutes, $seconds) if $hours > 0;
    return sprintf('%dm %.1fs', $minutes, $seconds) if $minutes > 0;
    return sprintf('%.1fs', $seconds);
}

sub quote_for_log {
    my ($text) = @_;
    return '""' unless defined $text && length $text;
    return $text if $text !~ /[\s"]/;
    $text =~ s/"/\\"/g;
    return qq{"$text"};
}

sub load_json {
    my ($path) = @_;
    open my $fh, '<', $path or die "Cannot read $path: $!\n";
    local $/;
    my $json = <$fh>;
    close $fh;
    return decode_json($json);
}

sub runner_wide_cache_is_reusable {
    my ($runner) = @_;
    return (0, 'runner config is missing') unless ref($runner) eq 'HASH';

    my $data_path = localize_path($runner->{DATA_GZ} || '');
    return (0, 'DATA_GZ is missing from runner config') unless length $data_path;
    return (0, "wide subset missing: $data_path") unless -s $data_path;

    my $extractor_cfg_path = localize_path($runner->{EXTRACTOR_CONFIG_JSON} || '');
    my $manifest_path = '';
    if ($extractor_cfg_path && -s $extractor_cfg_path) {
        my $extractor_cfg = load_json($extractor_cfg_path);
        $manifest_path = localize_path($extractor_cfg->{manifest} || '');
    }
    $manifest_path ||= derive_manifest_from_wide_output($data_path);
    return (0, "wide subset manifest is missing: $manifest_path") unless length $manifest_path && -s $manifest_path;

    return wide_output_matches_manifest(
        data_path     => $data_path,
        manifest_path => $manifest_path,
    );
}

sub derive_manifest_from_wide_output {
    my ($data_path) = @_;
    return '' unless defined $data_path && length $data_path;
    return $1 . '.manifest.tsv' if $data_path =~ /^(.*)\.tsv\.gz$/i;
    return $1 . '.manifest.tsv' if $data_path =~ /^(.*)\.tsv$/i;
    return '';
}

sub wide_output_matches_manifest {
    my (%args) = @_;
    my $data_path = $args{data_path} || '';
    my $manifest_path = $args{manifest_path} || '';
    return (0, 'wide subset path is missing') unless length $data_path;
    return (0, 'wide manifest path is missing') unless length $manifest_path;

    my %metric;
    open my $mf, '<', $manifest_path or return (0, "cannot read manifest $manifest_path: $!");
    while (my $line = <$mf>) {
        chomp $line;
        $line =~ s/\r$//;
        next unless length $line;
        my ($k, $v) = split /\t/, $line, 2;
        next unless defined $k && defined $v;
        $metric{$k} = $v;
    }
    close $mf;

    if (exists $metric{target_snp} || exists $metric{rows_in_window}) {
        my $target = $metric{target_snp} // 'unknown_target';
        return (0, "manifest records a single-SNP/local-window artifact for $target");
    }

    my $expected = $metric{rows_written};
    return (0, "manifest $manifest_path does not record rows_written")
      unless defined $expected && $expected =~ /^\d+$/;

    my $actual = count_data_rows($data_path);
    return (0, "wide subset row count mismatch (actual=$actual, manifest=$expected)")
      if $actual != $expected;

    return (1, '');
}

sub count_data_rows {
    my ($path) = @_;
    my $fh;
    if ($path =~ /\.gz$/i) {
        $fh = IO::Uncompress::Gunzip->new($path)
          or die "Cannot read $path: $GunzipError\n";
    }
    else {
        open $fh, '<', $path or die "Cannot read $path: $!\n";
    }
    my $rows = -1; # subtract the header
    while (my $line = <$fh>) {
        $rows++;
    }
    close $fh;
    $rows = 0 if $rows < 0;
    return $rows;
}

sub find_gnuplot_exe {
    my @candidates = (
        $ENV{GNUPLOT_EXE},
        'gnuplot',
        'C:/Users/cheng/Downloads/strawberry-perl-5.42.0.1-64bit-PDL/c/bin/gnuplot.exe',
        'C:/Users/cheng/Downloads/strawberry-perl-5.32.1.1-64bit-PDL/c/bin/gnuplot.exe',
        'C:/Users/cheng/Downloads/cygwin-portable-20210411/cygwin-portable/App/cygwin/bin/gnuplot-base.exe',
        'C:/Users/cheng/Downloads/cygwin-portable-20210411/cygwin-portable/App/cygwin/bin/gnuplot-X11.exe',
    );
    for my $cand (@candidates) {
        next unless defined $cand && length $cand;
        if ($cand eq 'gnuplot') {
            return $cand if command_exists($cand);
            next;
        }
        return $cand if -f $cand;
    }
    return 'gnuplot';
}

sub command_exists {
    my ($cmd) = @_;
    return 0 unless defined $cmd && length $cmd;
    if ($^O eq 'MSWin32') {
        return system("where $cmd >NUL 2>&1") == 0 ? 1 : 0;
    }
    return system('sh', '-lc', "command -v '$cmd' >/dev/null 2>&1") == 0 ? 1 : 0;
}

sub gnuplotize_name {
    my ($name) = @_;
    $name ||= 'gnuplot_output';
    $name =~ s/_SAS_/_GNUPLOT_/g;
    if ($name !~ /_GNUPLOT_/ && $name !~ /GNUPLOT/i) {
        my ($stem, $ext) = $name =~ /^(.*?)(\.[^.]+)?$/;
        $name = $stem . '_GNUPLOT' . ($ext || '');
    }
    return $name;
}

sub gnuplot_title {
    my ($title) = @_;
    $title ||= 'Plot output';
    return $title;
}

sub localize_path {
    my ($path) = @_;
    return '' unless defined $path && length $path;
    $path =~ s{\\}{/}g;
    if ($^O =~ /^(?:cygwin|MSWin32)$/i) {
        if ($path =~ m{^/mnt/([a-zA-Z])/(.*)$}) {
            return uc($1) . ':/' . $2;
        }
        if ($path =~ m{^/cygdrive/([a-zA-Z])/(.*)$}) {
            return uc($1) . ':/' . $2;
        }
        return $path;
    }
    if ($path =~ m{^([a-zA-Z]):/(.*)$}) {
        my ($drive, $rest) = (lc($1), $2);
        $rest =~ s{^/+}{};
        return "/mnt/$drive/$rest";
    }
    return $path;
}

sub resolve_portable_workdir {
    my ($configured, $fallback) = @_;
    $fallback = localize_path($fallback || $Bin);
    return localize_path($ENV{PIPELINE_WORKDIR})
        if defined($ENV{PIPELINE_WORKDIR}) && length($ENV{PIPELINE_WORKDIR});
    my $resolved = localize_path($configured || $fallback);
    return $resolved if $ENV{PIPELINE_RESPECT_SPEC_WORKDIR};
    if (length($resolved) && length($fallback) && $resolved ne $fallback) {
        warn "[info] Overriding spec workdir '$resolved' with current pipeline directory '$fallback' for portable execution.\n";
        return $fallback;
    }
    return $resolved;
}

sub windows_to_mnt_path {
    my ($path) = @_;
    return '' unless defined $path && length $path;
    $path =~ s{\\}{/}g;
    return PipelineRuntimeEnv::cygwin_drive_path($path) if $^O eq 'cygwin';
    return $path if $path =~ m{^/mnt/[A-Za-z]/};
    return $path if $path =~ m{^/cygdrive/[A-Za-z]/};
    if ($path =~ m{^([A-Za-z]):/(.*)$}) {
        my ($drive, $rest) = (lc($1), $2);
        $rest =~ s{^/+}{};
        return "/mnt/$drive/$rest";
    }
    return $path;
}

sub unix_join {
    return join('/', map { my $v = $_; $v =~ s{/$}{}; $v } @_);
}

sub safe_name {
    my ($text) = @_;
    $text //= '';
    $text =~ s/[^A-Za-z0-9._-]+/_/g;
    $text =~ s/^_+|_+$//g;
    return length($text) ? $text : 'item';
}

sub compute_gtf_height {
    my ($track_count) = @_;
    $track_count ||= 1;
    return 900 + ($track_count * 55);
}

sub repeated_panel_ytics_wrapper {
    my ($track_count, $top_logp) = @_;
    my @ticks;
    for my $i (0 .. ($track_count - 1)) {
        my $base = $i * $top_logp;
        for my $tick (0, 2, 4, 6, 8) {
            next if $tick > $top_logp;
            push @ticks, sprintf('"%d" %.3f', $tick, $base + $tick);
        }
    }
    return @ticks;
}

sub safe_neglog10_text {
    my ($p_text) = @_;
    my $p = $p_text;
    return 0 unless defined $p && $p =~ /^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?$/ && $p > 0;
    return -log($p) / log(10);
}

sub chromosome_color_wrapper {
    my ($chr) = @_;
    my @palette = sas_chr_palette_wrapper();
    my $ord = chr_palette_index_wrapper($chr);
    return $palette[($ord - 1) % @palette];
}

sub sas_chr_palette_wrapper {
    return (
        '#0072bd', '#d95319', '#edb120', '#7e2f8e',
        '#77ac30', '#4dbeee', '#a2142f',
    );
}

sub chr_palette_index_wrapper {
    my ($chr) = @_;
    return 23 if defined $chr && $chr =~ /^(?:X|23)$/i;
    return $chr if defined $chr && $chr =~ /^\d+$/ && $chr > 0;
    return 1;
}

sub nearest_gene_label_for_item {
    my ($item) = @_;
    my $gene = $item->{gene} || '';
    $gene = extract_gene_from_snp_gene($item->{snp_gene}) if !length($gene);
    return $gene if length $gene;

    my $manifest = read_manifest_tsv($item->{manifest});
    my $bp = $item->{bp} || $manifest->{TARGET_BP} || $manifest->{target_bp} || $manifest->{BP} || $manifest->{bp};
    my $chr = $item->{chr} || $manifest->{TARGET_CHR} || $manifest->{target_chr} || $manifest->{CHR} || $manifest->{chr};
    return '' unless defined $bp;

    my $genes_tsv = '';
    if ($item->{image}) {
        $genes_tsv = $item->{image};
        $genes_tsv =~ s/\.png$/.genes.tsv/i;
    }
    if ($genes_tsv && -f $genes_tsv) {
        open my $gfh, '<', $genes_tsv or return '';
        my $gheader = <$gfh>;
        if (defined $gheader) {
            my ($best_gene, $best_dist);
            while (my $line = <$gfh>) {
                chomp $line;
                $line =~ s/\r$//;
                next unless length $line;
                my ($type, $gene_name, $start, $end) = split /\t/, $line, -1;
                next unless defined $type && lc($type) eq 'gene';
                next unless defined $gene_name && length $gene_name;
                next unless defined $start && defined $end && $start =~ /^\d+$/ && $end =~ /^\d+$/;
                my $dist = ($bp >= $start && $bp <= $end) ? 0 : ($bp < $start ? $start - $bp : $bp - $end);
                if (!defined $best_dist || $dist < $best_dist || ($dist == $best_dist && $gene_name cmp ($best_gene || '') < 0)) {
                    $best_dist = $dist;
                    $best_gene = $gene_name;
                }
            }
            close $gfh;
            return $best_gene if defined $best_gene && length $best_gene;
        } else {
            close $gfh;
        }
    }

    return '' unless defined $chr;

    my $gtf_file = $item->{gtf_file};
    if (!$gtf_file || !-f $gtf_file) {
        my $guess = $item->{image};
        $guess =~ s/\.png$/.gtf.tsv/i if defined $guess;
        $gtf_file = $guess if defined $guess && -f $guess;
    }
    return nearest_gene_from_gtf_file(
        gtf_file => $gtf_file,
        chr      => $chr,
        bp       => $bp,
    );
}

sub nearest_gene_from_gtf_file {
    my (%args) = @_;
    my $gtf_file = $args{gtf_file} || '';
    my $chr = $args{chr};
    my $bp = $args{bp};
    return '' unless $gtf_file && -f $gtf_file && defined $bp;
    my $query_chr = normalize_chr_label($chr);
    my $restrict_chr = length $query_chr ? 1 : 0;

    open my $fh, '<', $gtf_file or return '';
    my $header = <$fh>;
    return '' unless defined $header;
    chomp $header;
    my @cols = split /\t/, $header, -1;
    my %idx = map { $cols[$_] => $_ } 0 .. $#cols;
    for my $need (qw(chr genesymbol gene start end type)) {
        return '' unless exists $idx{$need};
    }
    my ($best_gene, $best_dist);
    while (my $line = <$fh>) {
        chomp $line;
        $line =~ s/\r$//;
        next unless length $line;
        my @f = split /\t/, $line, -1;
        next unless lc(($f[ $idx{type} ] // '')) eq 'gene';
        next if $restrict_chr && normalize_chr_label($f[ $idx{chr} ] // '') ne $query_chr;
        my $gene_name = $f[ $idx{genesymbol} ] || $f[ $idx{gene} ] || '';
        next unless length $gene_name;
        my $start = $f[ $idx{start} ];
        my $end = $f[ $idx{end} ];
        next unless defined $start && defined $end && $start =~ /^\d+$/ && $end =~ /^\d+$/;
        my $dist = ($bp >= $start && $bp <= $end) ? 0 : ($bp < $start ? $start - $bp : $bp - $end);
        if (!defined $best_dist || $dist < $best_dist || ($dist == $best_dist && $gene_name cmp $best_gene < 0)) {
            $best_dist = $dist;
            $best_gene = $gene_name;
        }
    }
    close $fh;
    return $best_gene || '';
}

sub normalize_chr_label {
    my ($chr) = @_;
    $chr = '' unless defined $chr;
    $chr = trim($chr);
    $chr =~ s/^chr//i;
    return uc($chr);
}

sub infer_cached_locus_gtf_path {
    my (%args) = @_;
    my $snp = $args{snp} || '';
    return '' unless length $snp;
    my $safe_snp = safe_name($snp);
    my $safe_window = safe_name($args{window_bp});
    my $npc_flag = ($args{runner} && $args{runner}{LOCAL_GTF_INCLUDE_NON_PROTEIN_CODING_GENES}) ? 1 : 0;
    my $gtf_path = File::Spec->catfile(
        $args{output_dir},
        "gnuplot_locus_${safe_snp}_window_${safe_window}_npc${npc_flag}.gtf.tsv",
    );
    return $gtf_path if -f $gtf_path;
    my ($fallback) = glob(File::Spec->catfile($args{output_dir}, "gnuplot_locus_${safe_snp}_window_*_npc${npc_flag}.gtf.tsv"));
    return ($fallback && -f $fallback) ? $fallback : '';
}

sub nearest_gene_for_snp_from_cached_gtf {
    my (%args) = @_;
    my $gtf_file = infer_cached_locus_gtf_path(
        output_dir => $args{output_dir},
        snp        => $args{snp},
        window_bp  => $args{window_bp},
        runner     => {},
    );
    return '' unless $gtf_file;
    return nearest_gene_from_gtf_file(
        gtf_file => $gtf_file,
        chr      => '',
        bp       => $args{bp},
    );
}

sub ensure_genes_tsv_from_gtf {
    my (%args) = @_;
    my $gtf_file = $args{gtf_file} || '';
    my $gene_tsv = $args{gene_tsv} || '';
    return unless $gtf_file && -f $gtf_file && $gene_tsv;
    return if -s $gene_tsv;

    open my $in, '<', $gtf_file or return;
    my $header = <$in>;
    return unless defined $header;
    chomp $header;
    my @cols = split /\t/, $header, -1;
    my %idx = map { $cols[$_] => $_ } 0 .. $#cols;
    for my $need (qw(type start end genesymbol gene)) {
        return unless exists $idx{$need};
    }

    open my $out, '>', $gene_tsv or return;
    print {$out} join("\t", qw(TYPE GENE START END LANE)), "\n";
    my %seen;
    while (my $line = <$in>) {
        chomp $line;
        $line =~ s/\r$//;
        next unless length $line;
        my @f = split /\t/, $line, -1;
        next unless lc(($f[$idx{type}] // '')) eq 'gene';
        my $gene = $f[$idx{genesymbol}] || $f[$idx{gene}] || '';
        next unless length $gene;
        my $start = $f[$idx{start}] // '';
        my $end = $f[$idx{end}] // '';
        next unless $start =~ /^\d+$/ && $end =~ /^\d+$/;
        my $key = join("\t", $gene, $start, $end);
        next if $seen{$key}++;
        print {$out} join("\t", 'gene', $gene, $start, $end, 0), "\n";
    }
    close $out;
    close $in;
}

sub mini_gtf_genes_for_column {
    my ($item) = @_;
    return ([], 0) unless $item && $item->{gtf_file} && -f $item->{gtf_file};
    my $manifest = read_manifest_tsv($item->{manifest});
    my $bp = $item->{bp} || $manifest->{TARGET_BP} || $manifest->{target_bp} || $manifest->{BP} || $manifest->{bp};
    my $chr = $item->{chr} || $manifest->{TARGET_CHR} || $manifest->{target_chr} || $manifest->{CHR} || $manifest->{chr};
    my $window_bp = $manifest->{WINDOW_BP} || $manifest->{window_bp} || 0;
    my $start = $manifest->{WINDOW_START} || $manifest->{window_start} || ($bp - $window_bp);
    my $end   = $manifest->{WINDOW_END} || $manifest->{window_end} || ($bp + $window_bp);
    return ([], 0) unless defined $start && defined $end && $end > $start;

    open my $fh, '<', $item->{gtf_file} or return ([], 0);
    my $header = <$fh>;
    return ([], 0) unless defined $header;
    chomp $header;
    my @cols = split /\t/, $header, -1;
    my %idx = map { $cols[$_] => $_ } 0 .. $#cols;
    for my $need (qw(chr genesymbol gene start end type)) {
        return ([], 0) unless exists $idx{$need};
    }

    my @genes;
    while (my $line = <$fh>) {
        chomp $line;
        $line =~ s/\r$//;
        next unless length $line;
        my @f = split /\t/, $line, -1;
        next unless lc(($f[ $idx{type} ] // '')) eq 'gene';
        next unless ($f[ $idx{chr} ] // '') eq $chr;
        my $gene_name = $f[ $idx{genesymbol} ] || $f[ $idx{gene} ] || '';
        next unless length $gene_name;
        my $gs = $f[ $idx{start} ];
        my $ge = $f[ $idx{end} ];
        next unless defined $gs && defined $ge && $gs =~ /^\d+$/ && $ge =~ /^\d+$/;
        next if $ge < $start || $gs > $end;
        my $mid = ($gs + $ge) / 2;
        my $dist = defined $bp ? abs($mid - $bp) : 0;
        push @genes, {
            gene => $gene_name,
            start => $gs,
            end => $ge,
            dist => $dist,
        };
    }
    close $fh;

    @genes = sort {
        $a->{dist} <=> $b->{dist}
            ||
        (($b->{end} - $b->{start}) <=> ($a->{end} - $a->{start}))
            ||
        ($a->{gene} cmp $b->{gene})
    } @genes;

    my %seen;
    @genes = grep { !$seen{ $_->{gene} }++ } @genes;
    splice(@genes, 40) if @genes > 40;
    @genes = sort { $a->{start} <=> $b->{start} || $a->{end} <=> $b->{end} } @genes;

    my @palette = (
        '#f4a6a6', '#f7c97f', '#d8d35f', '#9fd27a', '#71c9b8',
        '#86b6f6', '#a995e8', '#de9de6', '#f4a8c4', '#c8b08b',
        '#ef8b62', '#9ec3a5',
    );
    my @lane_ends;
    my $lane_count = 0;
    for my $i (0 .. $#genes) {
        my $g = $genes[$i];
        my $slot = $item->{slot_index} // 0;
        my ($col_min, $col_max) = locus_column_bounds($slot);
        my $x1 = locus_bp_to_column_x($slot, $start, $end, $g->{start});
        my $x2 = locus_bp_to_column_x($slot, $start, $end, $g->{end});
        my $min_w = 0.028;
        if (($x2 - $x1) < $min_w) {
            my $mid = ($x1 + $x2) / 2;
            $x1 = $mid - $min_w / 2;
            $x2 = $mid + $min_w / 2;
        }
        $x1 = $col_min if $x1 < $col_min;
        $x2 = $col_max if $x2 > $col_max;
        if (($x2 - $x1) < $min_w) {
            my $mid = ($x1 + $x2) / 2;
            $x1 = $mid - $min_w / 2;
            $x2 = $mid + $min_w / 2;
            $x1 = $col_min if $x1 < $col_min;
            $x2 = $col_max if $x2 > $col_max;
        }
        my $lane = allocate_compact_lane(\@lane_ends, $x1, $x2, 0.018);
        $lane_count = $lane + 1 if ($lane + 1) > $lane_count;
        $g->{lane} = $lane;
        $g->{x1} = $x1;
        $g->{x2} = $x2;
        $g->{xc} = ($x1 + $x2) / 2;
        $g->{color} = $palette[$i % @palette];
    }
    return (\@genes, $lane_count);
}

sub allocate_compact_lane {
    my ($lane_ends, $start, $end, $pad) = @_;
    $pad ||= 0;
    for my $i (0 .. $#{$lane_ends}) {
        next if $start <= ($lane_ends->[$i] + $pad);
        $lane_ends->[$i] = $end;
        return $i;
    }
    push @{$lane_ends}, $end;
    return $#{$lane_ends};
}

sub locus_column_bounds {
    my ($slot_index) = @_;
    $slot_index ||= 0;
    return ($slot_index + 0.08, $slot_index + 0.92);
}

sub locus_bp_to_column_x {
    my ($slot_index, $window_start, $window_end, $bp) = @_;
    my ($col_min, $col_max) = locus_column_bounds($slot_index);
    return ($col_min + $col_max) / 2
        unless defined $window_start && defined $window_end && $window_end > $window_start;
    my $frac = ($bp - $window_start) / ($window_end - $window_start);
    $frac = 0 if $frac < 0;
    $frac = 1 if $frac > 1;
    return $col_min + ($col_max - $col_min) * $frac;
}

sub normalize_local_manhattan_annotation_mode {
    my ($mode, $n_cols) = @_;
    $mode = lc(trim($mode || 'gtf'));
    $mode = 'labels' unless $mode =~ /^(?:labels|gtf|auto|none)$/;
    return 'none' if $mode eq 'none';
    if ($mode eq 'auto') {
        return ($n_cols && $n_cols < 5) ? 'gtf' : 'labels';
    }
    return $mode;
}

sub html_escape {
    my ($text) = @_;
    $text //= '';
    $text =~ s/&/&amp;/g;
    $text =~ s/</&lt;/g;
    $text =~ s/>/&gt;/g;
    $text =~ s/"/&quot;/g;
    return $text;
}

sub resolve_runner_differential_threshold_ladder {
    my ($runner) = @_;
    $runner ||= {};
    my $primary = trim($runner->{TOP_HIT_SIGNAL_THRSHD} || '1e-6');
    my $runner_ladder = trim($runner->{TOP_HIT_SIGNAL_THRSHDS} || '');
    my $fallback = trim($runner->{TOP_HIT_SIGNAL_THRSHD_FALLBACK} || '');
    my @vals = grep { length } split /[,\s]+/, $runner_ladder;
    @vals = ($primary) unless @vals;
    if (@vals <= 1) {
        $fallback = '1e-5'
            if !length($fallback)
            && normalized_numeric_text($primary) eq normalized_numeric_text('1e-6');
        push @vals, $fallback if length($fallback) && !grep { $_ eq $fallback } @vals;
    }
    return join(' ', unique_threshold_values(@vals));
}

sub unique_threshold_values {
    my @values = @_;
    my @uniq;
    for my $value (@values) {
        next unless defined $value;
        $value = trim($value);
        next unless length $value;
        push @uniq, $value unless grep { $_ eq $value } @uniq;
    }
    return @uniq;
}

sub normalized_numeric_text {
    my ($value) = @_;
    return '' unless defined $value;
    $value = trim($value);
    return '' unless length $value;
    my $num = eval { 0 + $value };
    return $value if $@;
    return sprintf('%.12g', $num);
}

sub escape_gp {
    my ($text) = @_;
    $text //= '';
    $text =~ s/\\/\\\\/g;
    $text =~ s/'/\\'/g;
    $text =~ s/"/\\"/g;
    return $text;
}

sub italic_font_spec_gp {
    my ($size) = @_;
    $size ||= 11;
    my @candidates = (
        'C:/Windows/Fonts/timesi.ttf',
        'C:/Windows/Fonts/ariali.ttf',
    );
    for my $cand (@candidates) {
        return $cand . "," . $size if -f $cand;
    }
    return "," . $size;
}

sub csv_escape {
    my ($text) = @_;
    $text //= '';
    if ($text =~ /[",\n]/) {
        $text =~ s/"/""/g;
        return qq{"$text"};
    }
    return $text;
}

sub trim {
    my ($x) = @_;
    $x //= '';
    $x =~ s/^\s+//;
    $x =~ s/\s+$//;
    return $x;
}

sub chr_order {
    my ($chr) = @_;
    return 23 if defined $chr && uc($chr) eq 'X';
    return $chr if defined $chr && $chr =~ /^\d+$/;
    return 10_000;
}

sub is_chr_x {
    my ($chr) = @_;
    return 0 unless defined $chr;
    $chr =~ s/^\s+|\s+$//g;
    $chr =~ s/^chr//i;
    return $chr =~ /^(?:X|23)$/i ? 1 : 0;
}
