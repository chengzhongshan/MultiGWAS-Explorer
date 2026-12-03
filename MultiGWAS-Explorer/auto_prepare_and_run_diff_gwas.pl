#!/usr/bin/env perl
BEGIN {
    require Cwd;
    require File::Basename;
    require File::Spec;
    my $script_dir = Cwd::abs_path(File::Basename::dirname(__FILE__)) || File::Basename::dirname(__FILE__);
    my $bootstrap = File::Spec->catfile($script_dir, 'DiffGWASDeps', 'PipelineRuntimeEnv.pm');
    require $bootstrap;
    PipelineRuntimeEnv::bootstrap_local_perl(
        script_dir       => $script_dir,
        required_modules => [qw(
            Compress::Raw::Zlib
            IO::Compress::Gzip
            IO::Uncompress::Gunzip
        )],
    );
}
use strict;
use warnings;
use FindBin qw($Bin);
BEGIN {
    my $self_dir = $FindBin::RealBin || $FindBin::Bin || '.';
    $self_dir =~ s{\\}{/}g;
    require lib;
    lib->import("$self_dir/DiffGWASDeps");
}
use Getopt::Long qw(GetOptions);
use SAS_Runtime_Selection;
use JSON::PP qw(decode_json encode_json);
use IO::Uncompress::Gunzip qw($GunzipError);
use Digest::MD5 qw(md5_hex);
use Cwd qw(abs_path);
use File::Spec;
use File::Basename qw(basename dirname);
use File::Path qw(make_path);
use File::Temp qw(tempfile);
use POSIX qw(strftime WNOHANG);
use Time::HiRes qw(time);
use DiffGWASRawSchema qw(
  normalize_header_name
  resolve_raw_header_aliases
);
use GenomeBuildProfile qw(
  canonicalize_reference_build
  detect_reference_build_profile
);
use StudyDesignFilters qw(cross_ancestry_filter_advisory);
use GWAS_Spec_Paths;

BEGIN {
    my $old = select STDERR;
    $| = 1;
    select $old;
}

my $spec_file = '';
my $gwas_dir = '';
my $input_merged = '';
my $spec_out = '';
my $raw_column_alias_config = '';
my @group_label_args;
my $mode = 'full';
my $skip_plots = 0;
my $plots = 'manhattan,local_manhattan,local_gtf';
my $force = 0;
my $force_requested = 0;
my $step_heartbeat_seconds = 60;
my @step_args;
my $from_step = '';
my $to_step = '';
my $list_steps = 0;
my $check_paths = 0;
my $print_spec_example = 0;
my $print_columns_help = 0;
my $help = 0;
my $generate_spec_only = 0;
my $preview_spec = 0;
my $project_tag_override = '';
my $artifact_stem_override = '';
my $reference_build_override = '';
my $standardize_method_override = '';
my $clip_lower_quantile_override = '';
my $clip_upper_quantile_override = '';
my $top_hit_dist_bp_override = '';
my $top_hit_differential_p_mode_override = '';
my $top_hit_selection_method_override = '';
my $top_hit_ld_r2_threshold_override = '';
my $top_hit_ld_populations_override = '';
my $top_hit_ld_population_rule_override = '';
my $top_hit_ld_cache_tsv_override = '';
my $top_hit_ld_cache_min_r2_override = '';
my $top_hit_ld_cache_miss_action_override = '';
my $top_hit_ld_source_override = '';
my $top_hit_ld_pfile_override = '';
my $top_hit_ld_bfile_override = '';
my $top_hit_ld_plink2_override = '';
my $top_hit_max_loci_override;
my $top_hit_1kg_maf_filter_override;
my $top_hit_1kg_maf_threshold_override;
my $local_max_hits_per_fig_override = 0;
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
my $local_manhattan_angle4xaxis_label_override = '';
my $local_manhattan_xgrp_y_pos_override = '';
my $local_manhattan_yoffset_top_override = '';
my $local_manhattan_yoffset_bottom_override = '';
my $local_manhattan_fontsize_override = '';
my $local_manhattan_y_axis_label_size_override = '';
my $local_manhattan_y_axis_value_size_override = '';
my $target_snps_override = '';
my $target_snp_genes_override = '';
my $display_gwas_override = '';
my $exclude_manhattan_tracks_override = '';
my $exclude_manhattan_track_regex_override = '';
my $manhattan_track_order_override = '';
my $exclude_local_manhattan_tracks_override = '';
my $local_manhattan_track_order_override = '';
my $exclude_local_gtf_tracks_override;
my $local_gtf_track_order_override = '';
my $manhattan_differential_p_mode_override = '';
my $manhattan_top_logp_override;
my %manhattan_label_overrides;
my $standardized_p_tracks_override;
my $compute_meta_override;
my $exclude_strand_ambiguous_override;
my $max_eaf_abs_diff_override;
my $manhattan_all_snps;
my $include_x_chr;
my $sas_oda_account_override = '';
my $sas_oda_password_override = '';
my $prompt_sas_oda_auth_override = 0;
my ($saspy_cfgname_override, $saspy_cfgfile_override, $local_sas_home_override);
my $local_sas_macro_dir_override;
my $emit_local_sas_scripts = 0;
my $local_sas_only = 0;
my $local_gtf_label_snps_override = '';
my $local_gtf_label_layout_override = '';
my $local_gtf_label_font_size_override;
my $local_gtf_yaxis_offset4max_override = '';
my $local_gtf_yoffset4textlabels_override = '';
my $local_ld_snps_override = '';
my $local_ld_audit_file_override = '';
my $local_ld_cache_override = '';
my $local_ld_reference_snp_override = '';
my $local_ld_population_override = '';
my $local_ld_r2_threshold_override;
my $local_ld_web_fallback = 1;
my $highlight_high_ld_snps = 0;
my $local_ld_marker_symbol = 'star';
my $local_ld_marker_color = 'black';
my $local_ld_display_mode;
my $local_ld_r2_values_override = '';
my $local_ld_heatmap_colors = 'CXF7FBFF CX6BAED6 CX54278F';
my $exclude_non_protein_coding_genes_in_local_gtf = 0;
my $gnuplot_fallback_on_sas_space = 1;
my $gnuplot_fallback_on_sas_failure = 1;
my $get_common_associations;
my $common_assoc_top_hit_threshold_override = '';
my $EXTERNAL_GZIP = '';
my %step_flag = (
    merge_raw                 => 0,
    sort_long                 => 0,
    diff_pairs                => 0,
    standardize_diff          => 0,
    extract_wide_subset       => 0,
    plot_manhattan            => 0,
    plot_local_manhattan      => 0,
    plot_local_gtf            => 0,
    plot_forest               => 0,
    cleanup_shared_plot_data  => 0,
);

if (!@ARGV) {
    print full_help();
    exit 0;
}

for my $arg (@ARGV) {
    next unless defined $arg;
    next if $arg eq '--target-snp-genes';
    next if $arg !~ /^--/;
    if ($arg =~ /target-snp-genes/i || $arg =~ /snp-genes/i) {
        die "Error: Unrecognized option '$arg'. Did you mean '--target-snp-genes'?\n";
    }
}

GetOptions(
    'spec=s'              => \$spec_file,
    'gwas-dir=s'          => \$gwas_dir,
    'input-merged=s'      => \$input_merged,
    'spec-out=s'          => \$spec_out,
    'raw-column-alias-config=s' => \$raw_column_alias_config,
    'group-label=s@' => \@group_label_args,
    'mode=s'              => \$mode,
    'skip-plots!'         => \$skip_plots,
    'plots=s'             => \$plots,
    'manhattan-all-snps!' => \$manhattan_all_snps,
    'include-x-chr!' => \$include_x_chr,
    'force!'              => \$force,
    'step-heartbeat-seconds=i' => \$step_heartbeat_seconds,
    'step=s@'             => \@step_args,
    'from-step=s'         => \$from_step,
    'to-step=s'           => \$to_step,
    'list-steps!'         => \$list_steps,
    'check-paths'         => \$check_paths,
    'print-spec-example!' => \$print_spec_example,
    'print-columns-help!' => \$print_columns_help,
    'help!' => \$help,
    'generate-spec-only!' => \$generate_spec_only,
    'preview-spec!'       => \$preview_spec,
    'project-tag=s'       => \$project_tag_override,
    'artifact-stem=s'     => \$artifact_stem_override,
    'reference-build=s'   => \$reference_build_override,
    'standardize-method=s' => \$standardize_method_override,
    'clip-lower-quantile=s' => \$clip_lower_quantile_override,
    'clip-upper-quantile=s' => \$clip_upper_quantile_override,
    'top-hit-dist-bp=s'   => \$top_hit_dist_bp_override,
    'top-hit-differential-p-mode=s' => \$top_hit_differential_p_mode_override,
    'top-hit-selection-method=s' => \$top_hit_selection_method_override,
    'top-hit-ld-r2-threshold=s' => \$top_hit_ld_r2_threshold_override,
    'top-hit-ld-populations=s' => \$top_hit_ld_populations_override,
    'top-hit-ld-population-rule=s' => \$top_hit_ld_population_rule_override,
    'top-hit-ld-cache-tsv=s' => \$top_hit_ld_cache_tsv_override,
    'top-hit-ld-cache-min-r2=s' => \$top_hit_ld_cache_min_r2_override,
    'top-hit-ld-cache-miss-action=s' => \$top_hit_ld_cache_miss_action_override,
    'top-hit-ld-source=s' => \$top_hit_ld_source_override,
    'top-hit-ld-pfile=s' => \$top_hit_ld_pfile_override,
    'top-hit-ld-bfile=s' => \$top_hit_ld_bfile_override,
    'top-hit-ld-plink2=s' => \$top_hit_ld_plink2_override,
    'top-hit-max-loci=i'  => \$top_hit_max_loci_override,
    'top-hit-1kg-maf-filter!' => \$top_hit_1kg_maf_filter_override,
    'top-hit-1kg-maf-threshold=f' => \$top_hit_1kg_maf_threshold_override,
    'local-max-hits-per-fig=i' => \$local_max_hits_per_fig_override,
    'local-manhattan-window-bp|local-window-bp=s' => \$local_window_bp_override,
    'local-gtf-window-bp=s' => \$local_gtf_window_bp_override,
    'manhattan-title=s' => \$manhattan_title_override,
    'local-manhattan-title=s' => \$local_manhattan_title_override,
    'local-gtf-title=s' => \$local_gtf_title_override,
    'forest-title=s' => \$forest_title_override,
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
    'local-manhattan-angle4xaxis-label=s' => \$local_manhattan_angle4xaxis_label_override,
    'local-manhattan-xgrp-y-pos=s' => \$local_manhattan_xgrp_y_pos_override,
    'local-manhattan-yoffset-top=s' => \$local_manhattan_yoffset_top_override,
    'local-manhattan-yoffset-bottom=s' => \$local_manhattan_yoffset_bottom_override,
    'local-manhattan-fontsize=s' => \$local_manhattan_fontsize_override,
    'local-manhattan-y-axis-label-size=s' => \$local_manhattan_y_axis_label_size_override,
    'local-manhattan-y-axis-value-size=s' => \$local_manhattan_y_axis_value_size_override,
    'target-snps=s' => \$target_snps_override,
    'target-snp-genes=s' => \$target_snp_genes_override,
    'display-gwas|display-tracks=s' => \$display_gwas_override,
    'exclude-manhattan-tracks|manhattan-exclude-tracks=s' => \$exclude_manhattan_tracks_override,
    'exclude-manhattan-track-regex|manhattan-exclude-track-regex=s' => \$exclude_manhattan_track_regex_override,
    'manhattan-track-order=s' => \$manhattan_track_order_override,
    'exclude-local-manhattan-tracks=s' => \$exclude_local_manhattan_tracks_override,
    'local-manhattan-track-order=s' => \$local_manhattan_track_order_override,
    'exclude-local-gtf-tracks|exclude-gtf-tracks=s' => \$exclude_local_gtf_tracks_override,
    'local-gtf-track-order|gtf-track-order=s' => \$local_gtf_track_order_override,
    'manhattan-differential-p-mode=s' => \$manhattan_differential_p_mode_override,
    'manhattan-top-logp|genomewide-logp-cap=i' => \$manhattan_top_logp_override,
    'manhattan-gwas-label-size=f' => \$manhattan_label_overrides{manhattan_gwas_label_size},
    'manhattan-gwas-label-halo-size=f' => \$manhattan_label_overrides{manhattan_gwas_label_halo_size},
    'standardized-p-tracks!' => \$standardized_p_tracks_override,
    'compute-meta!' => \$compute_meta_override,
    'exclude-strand-ambiguous!' => \$exclude_strand_ambiguous_override,
    'max-eaf-abs-diff=s' => \$max_eaf_abs_diff_override,
    'sas-oda-account=s' => \$sas_oda_account_override,
    'sas-oda-password=s' => \$sas_oda_password_override,
    'prompt-sas-oda-auth!' => \$prompt_sas_oda_auth_override,
    'saspy-cfgname=s' => \$saspy_cfgname_override,
    'saspy-cfgfile=s' => \$saspy_cfgfile_override,
    'dir4local_sas_home|local-sas-home=s' => \$local_sas_home_override,
    'local-sas-macro-dir=s' => \$local_sas_macro_dir_override,
    'emit-local-sas-scripts!' => \$emit_local_sas_scripts,
    'local-sas-only!' => \$local_sas_only,
    'local-gtf-label-snps=s' => \$local_gtf_label_snps_override,
    'local-gtf-label-layout=s' => \$local_gtf_label_layout_override,
    'local-gtf-label-font-size=f' => \$local_gtf_label_font_size_override,
    'local-gtf-yaxis-offset4max=s' => \$local_gtf_yaxis_offset4max_override,
    'local-gtf-yoffset4textlabels=s' => \$local_gtf_yoffset4textlabels_override,
    'local-ld-snps=s' => \$local_ld_snps_override,
    'local-ld-audit-file=s' => \$local_ld_audit_file_override,
    'local-ld-cache|ld-cache=s' => \$local_ld_cache_override,
    'local-ld-reference-snp|ld-reference-snp=s' => \$local_ld_reference_snp_override,
    'local-ld-population|ld-population=s' => \$local_ld_population_override,
    'local-ld-r2-threshold|ld-r2-threshold=f' => \$local_ld_r2_threshold_override,
    'local-ld-web-fallback!' => \$local_ld_web_fallback,
    'local-highlight-high-ld-snps|highlight-high-ld-snps!' => \$highlight_high_ld_snps,
    'local-ld-marker-symbol|ld-marker-symbol=s' => \$local_ld_marker_symbol,
    'local-ld-marker-color|ld-marker-color=s' => \$local_ld_marker_color,
    'local-ld-display-mode|ld-display-mode=s' => \$local_ld_display_mode,
    'local-ld-r2-values|ld-r2-values=s' => \$local_ld_r2_values_override,
    'local-ld-heatmap-colors|ld-heatmap-colors=s' => \$local_ld_heatmap_colors,
    'exclude-non-protein-coding-genes-in-local-gtf!' => \$exclude_non_protein_coding_genes_in_local_gtf,
    'gnuplot-fallback-on-sas-space!' => \$gnuplot_fallback_on_sas_space,
    'gnuplot-fallback-on-sas-failure!' => \$gnuplot_fallback_on_sas_failure,
    'get-common-associations:s' => \$get_common_associations,
    'common-association-top-hit-threshold=s' => \$common_assoc_top_hit_threshold_override,
    'merge-raw!'                => \$step_flag{merge_raw},
    'sort-long!'                => \$step_flag{sort_long},
    'diff-pairs!'               => \$step_flag{diff_pairs},
    'standardize-diff!'         => \$step_flag{standardize_diff},
    'extract-wide-subset!'      => \$step_flag{extract_wide_subset},
    'plot-manhattan!'           => \$step_flag{plot_manhattan},
    'plot-local-manhattan!'     => \$step_flag{plot_local_manhattan},
    'plot-local-gtf!'           => \$step_flag{plot_local_gtf},
    'plot-forest!'              => \$step_flag{plot_forest},
    'cleanup-shared-plot-data!' => \$step_flag{cleanup_shared_plot_data},
) or die usage();

if ($help) {
    print usage();
    exit 0;
}

$force_requested = $force;
die "--step-heartbeat-seconds must be zero or a positive integer\n"
    if $step_heartbeat_seconds < 0;
die "--manhattan-top-logp must be an integer of at least 8\n"
    if defined($manhattan_top_logp_override) && $manhattan_top_logp_override < 8;

if ($print_spec_example || $print_columns_help) {
    print full_help(
        show_example => $print_spec_example,
        show_columns => $print_columns_help,
    );
    exit 0;
}

$ENV{PIPELINE_SAS_ODA_ACCOUNT} = $sas_oda_account_override
  if defined $sas_oda_account_override && length $sas_oda_account_override;
$ENV{PIPELINE_SAS_ODA_PASSWORD} = $sas_oda_password_override
  if defined $sas_oda_password_override && length $sas_oda_password_override;
$ENV{PIPELINE_FORCE_SAS_ODA_AUTH_PROMPT} = 1 if $prompt_sas_oda_auth_override;

my $common_association_cli_threshold = '';
if (defined $get_common_associations) {
    my $raw = $get_common_associations;
    $raw =~ s/^\s+|\s+$//g;
    if ($raw eq '' || $raw =~ /^(?:1|true|yes|on)$/i) {
        $get_common_associations = 1;
    }
    elsif ($raw =~ /^(?:0|false|no|off)$/i) {
        $get_common_associations = 0;
    }
    elsif ($raw =~ /^(?:\d+(?:\.\d*)?|\.\d+)(?:e[+-]?\d+)?$/i
           && $raw > 0 && $raw <= 1) {
        # Backward compatible shorthand: a probability other than the boolean
        # values 0/1 enables the mode and becomes the first p-value threshold.
        $common_association_cli_threshold = $raw;
        $get_common_associations = 1;
    }
    else {
        die "Invalid --get-common-associations value '$raw'. Use 0/1, true/false, or a p-value in (0,1).\n";
    }
}
$local_ld_population_override = uc($local_ld_population_override || '');
die "--local-ld-population must be AFR, AMR, ASN/EAS, EUR, MAJOR4, or a comma/plus-separated list of those populations\n"
    if length($local_ld_population_override)
       && !valid_local_ld_population_spec($local_ld_population_override);

my $cli_raw_column_aliases = load_alias_override_file($raw_column_alias_config);
my %group_label_overrides;
for my $item (@group_label_args) {
    my ($file, $label) = split /=/, $item, 2;
    die "--group-label requires FILE_OR_ACCESSION=LABEL\n"
        unless defined($file) && length($file) && defined($label) && length($label);
    $label =~ s/^\s+|\s+$//g;
    die "--group-label needs a nonempty label\n" unless length $label;
    $group_label_overrides{lc basename($file)} = $label;
}
die "--group-label applies only to --gwas-dir input\n"
    if @group_label_args && !length($gwas_dir);
die "--max-eaf-abs-diff must be a number between 0 and 1, or none\n"
    if defined($max_eaf_abs_diff_override)
       && lc($max_eaf_abs_diff_override) ne 'none'
       && ($max_eaf_abs_diff_override !~ /^(?:\d+(?:\.\d*)?|\.\d+)$/
           || $max_eaf_abs_diff_override < 0 || $max_eaf_abs_diff_override > 1);

die "--input-merged cannot be combined with --spec or --gwas-dir\n"
    if length($input_merged) && (length($spec_file) || length($gwas_dir));
die "--top-hit-differential-p-mode must be raw or standardized\n"
    if length($top_hit_differential_p_mode_override)
       && lc($top_hit_differential_p_mode_override) !~ /^(?:raw|standardized)$/;
die "--top-hit-max-loci must be zero or a positive integer\n"
    if defined($top_hit_max_loci_override) && $top_hit_max_loci_override < 0;

die "--check-paths requires an existing --spec\n" if $check_paths && !length $spec_file;
my $generated_spec_input = !length($spec_file) && (length($gwas_dir) || length($input_merged));
if ($generated_spec_input) {
    my $draft_spec;my $draft_path;
    if (length $input_merged) {
        my $local_input = cygpath_to_win($input_merged);
        die "Merged GWAS input does not exist: $input_merged. Check the path; see --help under 'If automatic spec generation fails'.\n" unless -f $local_input;
        my $input_path = normalize_unix_path($local_input);
        $input_path = PipelineRuntimeEnv::cygwin_drive_path($input_path);
        $input_path = normalize_unix_path(abs_path($input_path));
        my $input_dir = dirname($input_path);
        ($draft_spec, $draft_path) = infer_merged_spec_from_dir(
            gwas_dir => $input_dir,
            workdir => script_root_dir(),
            configs_dir => script_root_dir() . '/configs',
            study_prefix => infer_study_prefix_from_dir($input_dir),
            project_tag_override => $project_tag_override,
            artifact_stem_override => $artifact_stem_override,
            spec_out => $spec_out,
            files => [$input_path],
        );
        die "Cannot import merged GWAS input $input_merged: expected CHR/BP/SNP and at least two cohort BETA/SE/P blocks; supplied meta-analysis tracks are optional. See --help under 'If automatic spec generation fails'.\n"
            unless $draft_spec;
    }
    else {
        ($draft_spec, $draft_path) = infer_spec_from_gwas_dir(
            gwas_dir              => $gwas_dir,
            spec_out              => $spec_out,
            workdir               => script_root_dir(),
            project_tag_override  => $project_tag_override,
            artifact_stem_override => $artifact_stem_override,
            raw_column_aliases    => $cli_raw_column_aliases,
            group_label_overrides => \%group_label_overrides,
        );
    }
    print STDERR "WARNING: The draft_path is undefined but the inferred draft spec is available in memory.\n"
      unless defined($draft_path) && length($draft_path) > 0;
    $draft_spec->{compute_meta} = $compute_meta_override ? 1 : 0
        if defined $compute_meta_override;
    $draft_spec->{exclude_strand_ambiguous} = $exclude_strand_ambiguous_override ? 1 : 0
        if defined $exclude_strand_ambiguous_override;
    $draft_spec->{max_eaf_abs_diff} = lc($max_eaf_abs_diff_override) eq 'none' ? '' : $max_eaf_abs_diff_override
        if defined $max_eaf_abs_diff_override;
    if (my $advisory = cross_ancestry_filter_advisory($draft_spec)) {
        $draft_spec->{auto_detect_summary}{warnings} ||= [];
        push @{ $draft_spec->{auto_detect_summary}{warnings} }, $advisory;
        print STDERR "[science] $advisory\n";
    }
    $draft_spec->{local_gtf_window_bp} = $local_gtf_window_bp_override
        if length $local_gtf_window_bp_override;
    $draft_spec->{exclude_local_gtf_tracks} = $exclude_local_gtf_tracks_override
        if defined $exclude_local_gtf_tracks_override;
    $draft_spec->{standardized_p_tracks} = $standardized_p_tracks_override ? 1 : 0
        if defined $standardized_p_tracks_override;
    $draft_spec->{manhattan_top_logp} = $manhattan_top_logp_override
        if defined $manhattan_top_logp_override;
    $draft_spec->{top_hit_differential_p_mode} = lc($top_hit_differential_p_mode_override)
        if length $top_hit_differential_p_mode_override;
    $draft_spec->{top_hit_max_loci} = $top_hit_max_loci_override
        if defined $top_hit_max_loci_override;
    $draft_spec->{top_hit_1kg_maf_filter} = $top_hit_1kg_maf_filter_override ? 1 : 0
        if defined $top_hit_1kg_maf_filter_override;
    $draft_spec->{top_hit_1kg_maf_threshold} = $top_hit_1kg_maf_threshold_override
        if defined $top_hit_1kg_maf_threshold_override;
    if ($preview_spec) {
        apply_manhattan_label_options($draft_spec);
        print pretty_json($draft_spec), "\n";
        exit 0 if $generate_spec_only || !length $spec_out;
    }
    apply_manhattan_label_options($draft_spec);
    write_json_if_defined($draft_path, $draft_spec);
    if (defined $draft_path){
        print "Generated comparison spec: $draft_path\n";
    }
    print "Detected groups: " . join(', ', map { $_->{tag} } @{ $draft_spec->{groups} || [] }) . "\n";
    print "Detected pairs: " . join(', ', map { $_->{prefix} } @{ $draft_spec->{pairs} || [] }) . "\n" if ref($draft_spec->{pairs}) eq 'ARRAY';
    if ($generate_spec_only) {
        exit 0;
    }
    $spec_file = $draft_path;
}

die "--spec is required (or provide --gwas-dir or --input-merged to generate one)\n" unless length $spec_file;
$spec_file = normalize_unix_path($spec_file);
my $spec = load_json($spec_file);
GWAS_Spec_Paths::normalize_paths($spec);
apply_manhattan_label_options($spec);
$spec->{top_hit_1kg_maf_filter} = $top_hit_1kg_maf_filter_override ? 1 : 0
    if defined $top_hit_1kg_maf_filter_override;
$spec->{top_hit_1kg_maf_threshold} = $top_hit_1kg_maf_threshold_override
    if defined $top_hit_1kg_maf_threshold_override;
$spec->{compute_meta} = $compute_meta_override ? 1 : 0
    if defined $compute_meta_override;
$spec->{exclude_strand_ambiguous} = $exclude_strand_ambiguous_override ? 1 : 0
    if defined $exclude_strand_ambiguous_override;
$spec->{max_eaf_abs_diff} = lc($max_eaf_abs_diff_override) eq 'none' ? '' : $max_eaf_abs_diff_override
    if defined $max_eaf_abs_diff_override;
if (!$generated_spec_input && (my $advisory = cross_ancestry_filter_advisory($spec))) {
    print STDERR "[science] $advisory\n";
}
$manhattan_all_snps = defined($manhattan_all_snps)
    ? ($manhattan_all_snps ? 1 : 0)
    : (cfg_or($spec, 'manhattan_all_snps', 0) ? 1 : 0);
$include_x_chr = defined($include_x_chr)
    ? ($include_x_chr ? 1 : 0)
    : (cfg_or($spec, 'include_x_chr', 0) ? 1 : 0);
$local_ld_r2_threshold_override = 0 + (
    defined($local_ld_r2_threshold_override)
      ? $local_ld_r2_threshold_override
      : ($spec->{local_ld_r2_threshold} // 0)
);
die "--local-ld-r2-threshold must be between 0 and 1\n"
    unless $local_ld_r2_threshold_override >= 0 && $local_ld_r2_threshold_override <= 1;
$manhattan_fig_width_override ||= $figure_width_override;
$manhattan_fig_height_override ||= $figure_height_override;
$local_manhattan_fig_width_override ||= $figure_width_override;
$local_manhattan_fig_height_override ||= $figure_height_override;
$local_gtf_fig_width_override ||= $figure_width_override;
$local_gtf_fig_height_override ||= $figure_height_override;
$forest_fig_width_override ||= $figure_width_override;
$forest_fig_height_override ||= $figure_height_override;
for my $dimension (
    [manhattan_fig_width => $manhattan_fig_width_override],
    [manhattan_fig_height => $manhattan_fig_height_override],
    [local_manhattan_fig_width => $local_manhattan_fig_width_override],
    [local_manhattan_fig_height => $local_manhattan_fig_height_override],
    [gtf_design_width => $local_gtf_fig_width_override],
    [gtf_design_height => $local_gtf_fig_height_override],
    [forest_fig_width => $forest_fig_width_override],
    [forest_fig_height => $forest_fig_height_override],
) {
    next unless $dimension->[1];
    my $dimension_option = $dimension->[0];
    $dimension_option =~ s/_/-/g;
    die "--$dimension_option must be between 200 and 10000 pixels\n"
        unless $dimension->[1] >= 200 && $dimension->[1] <= 10000;
    $spec->{ $dimension->[0] } = int($dimension->[1]);
}
$local_ld_population_override = uc(
    $local_ld_population_override || cfg_or($spec, 'local_ld_population', 'EUR')
);
die "--local-ld-population must be AFR, AMR, ASN/EAS, EUR, MAJOR4, or a comma/plus-separated list of those populations\n"
    unless valid_local_ld_population_spec($local_ld_population_override);
$spec->{raw_column_aliases} = merge_alias_override_specs($spec->{raw_column_aliases}, $cli_raw_column_aliases)
  if ref($cli_raw_column_aliases) eq 'HASH' && keys %{$cli_raw_column_aliases};
$spec->{reference_build} = $reference_build_override
  if defined $reference_build_override && length $reference_build_override;
$spec->{standardize_method} = $standardize_method_override
  if defined $standardize_method_override && length $standardize_method_override;
$spec->{manhattan_differential_p_mode} = lc($manhattan_differential_p_mode_override)
  if defined $manhattan_differential_p_mode_override
     && length $manhattan_differential_p_mode_override;
my $manhattan_differential_p_mode = lc(
    cfg_or($spec, 'manhattan_differential_p_mode', 'raw')
);
die "--manhattan-differential-p-mode must be raw or standardized\n"
    unless $manhattan_differential_p_mode =~ /^(?:raw|standardized)$/;
$spec->{manhattan_differential_p_mode} = $manhattan_differential_p_mode;
$spec->{top_hit_differential_p_mode} = lc($top_hit_differential_p_mode_override)
    if length $top_hit_differential_p_mode_override;
my $top_hit_differential_p_mode = lc(cfg_or($spec, 'top_hit_differential_p_mode', 'raw'));
die "--top-hit-differential-p-mode must be raw or standardized\n"
    unless $top_hit_differential_p_mode =~ /^(?:raw|standardized)$/;
$spec->{top_hit_differential_p_mode} = $top_hit_differential_p_mode;
print STDERR "[science] Standardized differential P is a visualization-derived score; top-hit thresholds using it are exploratory, not calibrated association significance.\n"
    if $top_hit_differential_p_mode eq 'standardized';
$spec->{manhattan_top_logp} = $manhattan_top_logp_override
    if defined $manhattan_top_logp_override;
my $manhattan_top_logp = cfg_or($spec, 'manhattan_top_logp', 8);
die "--manhattan-top-logp must be an integer of at least 8 to keep the 5e-8 reference line visible\n"
    unless defined($manhattan_top_logp)
       && $manhattan_top_logp =~ /^(?:[89]|[1-9][0-9]+)$/;
$spec->{standardized_p_tracks} = $standardized_p_tracks_override ? 1 : 0
    if defined $standardized_p_tracks_override;
if ((defined($standardized_p_tracks_override) || $spec->{standardized_p_tracks})
    && $manhattan_differential_p_mode eq 'standardized') {
    die "--[no-]standardized-p-tracks conflicts with explicit --manhattan-differential-p-mode standardized\n"
        if length($manhattan_differential_p_mode_override);
    $manhattan_differential_p_mode = 'raw';
    $spec->{manhattan_differential_p_mode} = 'raw';
    print "[tracks] Standardized P switch uses separate tracks; restored raw differential P as the primary track.\n";
}
$spec->{clip_lower_quantile} = $clip_lower_quantile_override
  if defined $clip_lower_quantile_override && length $clip_lower_quantile_override;
$spec->{clip_upper_quantile} = $clip_upper_quantile_override
  if defined $clip_upper_quantile_override && length $clip_upper_quantile_override;
$spec->{local_gtf_window_bp} = $local_gtf_window_bp_override
  if defined $local_gtf_window_bp_override && length $local_gtf_window_bp_override;
$spec->{local_window_bp} = $local_window_bp_override
  if defined $local_window_bp_override && length $local_window_bp_override;
$spec->{html_title} = $manhattan_title_override
  if defined $manhattan_title_override && length $manhattan_title_override;
$spec->{local_manhattan_title} = $local_manhattan_title_override
  if defined $local_manhattan_title_override && length $local_manhattan_title_override;
$spec->{local_gtf_title} = $local_gtf_title_override
  if defined $local_gtf_title_override && length $local_gtf_title_override;
$spec->{forest_html_title} = $forest_title_override
  if defined $forest_title_override && length $forest_title_override;
$spec->{gtf_yaxis_offset4max} = $local_gtf_yaxis_offset4max_override
  if defined $local_gtf_yaxis_offset4max_override && length $local_gtf_yaxis_offset4max_override;
$spec->{gtf_yoffset4textlabels} = $local_gtf_yoffset4textlabels_override
  if defined $local_gtf_yoffset4textlabels_override && length $local_gtf_yoffset4textlabels_override;
$spec->{include_non_protein_coding_genes_in_local_gtf} = 0
  if $exclude_non_protein_coding_genes_in_local_gtf;
my $workdir = resolve_pipeline_workdir(
    spec     => $spec,
    fallback => script_root_dir(),
);
my $configs_dir = normalize_unix_path(cfg_or($spec, 'configs_dir', "$workdir/configs"));
my $runner_session = cfg_or($spec, 'session_id', 'mysession');
my $bash_path = normalize_unix_path(cfg_or(
    $spec,
    'cygwin_bash',
    '/bin/bash'
));

validate_spec($spec);

# Explicit target SNPs and common-association discovery are alternative locus
# selection modes.  A target list is more specific, so make that precedence
# effective before runner filters or verifier work are configured.
my $configured_target_snps = length($target_snps_override)
    ? $target_snps_override
    : cfg_or($spec, 'target_snps', '');
my @configured_target_snps = grep { length }
    map { trim($_) } split /,/, $configured_target_snps;
my $local_ld_reference_snp = length(trim($local_ld_reference_snp_override))
    ? trim($local_ld_reference_snp_override)
    : trim(cfg_or($spec, 'local_ld_reference_snp', ''));
$local_ld_reference_snp = $configured_target_snps[0]
    if !length($local_ld_reference_snp) && @configured_target_snps;
if (length($local_ld_reference_snp)) {
    die "--local-ld-reference-snp requires --target-snps (or spec target_snps)\n"
        unless @configured_target_snps;
    die "--local-ld-reference-snp '$local_ld_reference_snp' is not in the target SNP list: $configured_target_snps\n"
        unless grep { lc($_) eq lc($local_ld_reference_snp) } @configured_target_snps;
}
my $effective_get_common_associations = defined($get_common_associations)
    ? ($get_common_associations ? 1 : 0)
    : (cfg_or($spec, 'get_common_associations', 0) ? 1 : 0);
if ($effective_get_common_associations && length($configured_target_snps)) {
    print "[info] Explicit target SNPs take precedence over common-association discovery; "
        . "ignoring --get-common-associations for this run: $configured_target_snps\n";
    $effective_get_common_associations = 0;
}

my $artifact_stem = cfg_or($spec, 'artifact_stem', cfg_or($spec, 'project_tag', 'diff_gwas'));
my $project_tag = cfg_or($spec, 'project_tag', $artifact_stem);
my $input_dir = normalize_unix_path(cfg_or($spec, 'input_dir', ''));
my $output_dir = normalize_unix_path(cfg_or($spec, 'output_dir', $input_dir || $workdir));
my $sas_runtime = SAS_Runtime_Selection::resolve(
    cli => { cfgname => $saspy_cfgname_override, cfgfile => $saspy_cfgfile_override,
             home => $local_sas_home_override, macro_dir => $local_sas_macro_dir_override },
    spec => $spec, env => \%ENV, output_dir => $output_dir, artifact_stem => $artifact_stem,
);
if ($check_paths || (!$list_steps && $mode ne 'configs')) {
    my %paths = (%$spec, output_dir => $output_dir, configs_dir => $configs_dir,
        saspy_cfgfile => $sas_runtime->{SASPY_CFGFILE},
        dir4local_sas_home => $sas_runtime->{SAS_LOCAL_HOME_DIR},
        local_sas_macro_dir => $sas_runtime->{SAS_LOCAL_MACRO_DIR});
    GWAS_Spec_Paths::normalize_paths(\%paths);
    $sas_runtime->{SASPY_CFGFILE} = $paths{saspy_cfgfile};
    $sas_runtime->{SAS_LOCAL_HOME_DIR} = $paths{dir4local_sas_home};
    $sas_runtime->{SAS_LOCAL_MACRO_DIR} = $paths{local_sas_macro_dir};
    GWAS_Spec_Paths::check_paths(\%paths,
        project_dir => $Bin, workdir => $workdir, report => $check_paths,
        local_sas => !$skip_plots);
    exit 0 if $check_paths;
}
@ENV{keys %$sas_runtime} = values %$sas_runtime;
print "[sas] Requested SASPy profile: $sas_runtime->{SASPY_CFGNAME} (no cross-profile fallback)\n";
print "[sas] Shared local staging home: $sas_runtime->{SAS_LOCAL_HOME_DIR}\n"
    if length $sas_runtime->{SAS_LOCAL_HOME_DIR};
print "[sas] Windows SAS autocall library: $sas_runtime->{SAS_LOCAL_MACRO_DIR}\n"
    if length $sas_runtime->{SAS_LOCAL_MACRO_DIR};
my $source_mode = cfg_or($spec, 'source_mode', 'raw_pgc_vcf_sumstats');
# EAS versus EAS+EUR illustrates why calculated meta-analysis must be opt-in:
# one input can already contain participants from the other input.
my $compute_meta = $source_mode ne 'merged_gwas_table'
    && cfg_or($spec, 'compute_meta', 0) ? 1 : 0;
my $reference_build_profile = resolve_reference_build_profile_for_spec(
    spec               => $spec,
    reference_override => $reference_build_override,
    source_mode        => $source_mode,
);
my $standardize_method = cfg_or($spec, 'standardize_method', 'mean_sd');
my $clip_lower_quantile = cfg_or($spec, 'clip_lower_quantile', '0.001');
my $clip_upper_quantile = cfg_or($spec, 'clip_upper_quantile', '0.999');
my $standardize_cli_args = build_standardize_cli_args(
    method => $standardize_method,
    clip_lower_quantile => $clip_lower_quantile,
    clip_upper_quantile => $clip_upper_quantile,
);
my $threshold = cfg_or($spec, 'threshold', 0.05);
my $window_bp = cfg_or($spec, 'window_bp', 10_000_000);
my $top_hit_threshold = cfg_or($spec, 'top_hit_signal_thrshd', '1e-6');
my $top_hit_threshold_fallback = cfg_or($spec, 'top_hit_signal_thrshd_fallback', '');
my $top_hit_dist_bp = length($top_hit_dist_bp_override)
    ? $top_hit_dist_bp_override
    : cfg_or($spec, 'top_hit_dist_bp', '1e6');
my $top_hit_selection_method = length($top_hit_selection_method_override)
    ? lc($top_hit_selection_method_override)
    : lc(cfg_or($spec, 'top_hit_selection_method', 'ld'));
die "top_hit_selection_method must be 'ld' or 'distance'\n"
    unless $top_hit_selection_method =~ /^(?:ld|distance)$/;
my $top_hit_ld_r2_threshold = length($top_hit_ld_r2_threshold_override)
    ? $top_hit_ld_r2_threshold_override
    : cfg_or($spec, 'top_hit_ld_r2_threshold', '0.1');
die "top_hit_ld_r2_threshold must be between 0 and 1\n"
    unless $top_hit_ld_r2_threshold =~ /^(?:0(?:\.\d+)?|1(?:\.0+)?)$/
       && $top_hit_ld_r2_threshold > 0
       && $top_hit_ld_r2_threshold <= 1;
my $top_hit_ld_populations = length($top_hit_ld_populations_override)
    ? $top_hit_ld_populations_override
    : cfg_or($spec, 'top_hit_ld_populations', '');
my $top_hit_ld_population_rule = length($top_hit_ld_population_rule_override)
    ? uc($top_hit_ld_population_rule_override)
    : uc(cfg_or($spec, 'top_hit_ld_population_rule', 'ANY'));
die "top_hit_ld_population_rule must be ANY or ALL\n"
    unless $top_hit_ld_population_rule =~ /^(?:ANY|ALL)$/;
my $top_hit_ld_cache_tsv = length($top_hit_ld_cache_tsv_override)
    ? $top_hit_ld_cache_tsv_override
    : cfg_or($spec, 'top_hit_ld_cache_tsv', '');
my $top_hit_haploreg_fallback_cache = $top_hit_ld_cache_tsv;
my $top_hit_ld_source = length($top_hit_ld_source_override)
    ? uc($top_hit_ld_source_override)
    : uc(cfg_or($spec, 'top_hit_ld_source', 'PLINK2_1KG'));
die "top_hit_ld_source must be PLINK2_1KG or HAPLOREG4\n"
    unless $top_hit_ld_source =~ /^(?:PLINK2_1KG|HAPLOREG4)$/;
my $top_hit_ld_pfile = resolve_project_relative_path(length($top_hit_ld_pfile_override)
    ? $top_hit_ld_pfile_override : cfg_or($spec, 'top_hit_ld_pfile', 'cache/plink2_1kg_phase3/all_phase3'));
my $top_hit_ld_bfile = resolve_project_relative_path(length($top_hit_ld_bfile_override)
    ? $top_hit_ld_bfile_override : cfg_or($spec, 'top_hit_ld_bfile', ''));
my $top_hit_ld_plink2 = resolve_project_relative_path(length($top_hit_ld_plink2_override)
    ? $top_hit_ld_plink2_override : cfg_or($spec, 'top_hit_ld_plink2', 'cache/plink2_bin/plink2.exe'));
my $top_hit_ld_cache_min_r2 = length($top_hit_ld_cache_min_r2_override)
    ? $top_hit_ld_cache_min_r2_override
    : cfg_or($spec, 'top_hit_ld_cache_min_r2', ($top_hit_ld_source eq 'PLINK2_1KG' ? $top_hit_ld_r2_threshold : '0.2'));
die "top_hit_ld_cache_min_r2 must be between 0 and 1\n"
    unless $top_hit_ld_cache_min_r2 =~ /^(?:0(?:\.\d+)?|1(?:\.0+)?)$/
       && $top_hit_ld_cache_min_r2 >= 0
       && $top_hit_ld_cache_min_r2 <= 1;
my $top_hit_haploreg_fallback_cache_min_r2 = $top_hit_ld_cache_min_r2;
my $top_hit_ld_cache_miss_action = length($top_hit_ld_cache_miss_action_override)
    ? uc($top_hit_ld_cache_miss_action_override)
    : uc(cfg_or($spec, 'top_hit_ld_cache_miss_action', 'WEB'));
die "top_hit_ld_cache_miss_action must be WEB or FAIL\n"
    unless $top_hit_ld_cache_miss_action =~ /^(?:WEB|FAIL)$/;
if (length($top_hit_ld_cache_tsv) && $top_hit_ld_r2_threshold < $top_hit_ld_cache_min_r2) {
    die "top_hit_ld_r2_threshold cannot be below top_hit_ld_cache_min_r2 when a local cache is configured\n";
}
my $top_hit_max_loci = defined($top_hit_max_loci_override)
    ? $top_hit_max_loci_override
    : cfg_or($spec, 'top_hit_max_loci', 0);
die "top_hit_max_loci must be zero or a positive integer\n"
    unless defined($top_hit_max_loci)
       && $top_hit_max_loci =~ /^(?:0|[1-9]\d*)$/;
my $top_hit_1kg_maf_filter = defined($top_hit_1kg_maf_filter_override)
    ? $top_hit_1kg_maf_filter_override : cfg_or($spec, 'top_hit_1kg_maf_filter', 0);
my $top_hit_1kg_maf_threshold = defined($top_hit_1kg_maf_threshold_override)
    ? $top_hit_1kg_maf_threshold_override : cfg_or($spec, 'top_hit_1kg_maf_threshold', 0.01);
die "top_hit_1kg_maf_threshold must be greater than 0 and less than 0.5\n"
    unless $top_hit_1kg_maf_threshold > 0 && $top_hit_1kg_maf_threshold < 0.5;
my $local_window_bp = cfg_or($spec, 'local_window_bp', '1e7');
my $local_gtf_window_bp = cfg_or($spec, 'local_gtf_window_bp', '2.5e5');
die "--local-manhattan-window-bp must be a positive number of base pairs\n"
    unless $local_window_bp =~ /^(?:\d+(?:\.\d*)?|\.\d+)(?:e[+-]?\d+)?$/i
       && (0 + $local_window_bp) > 0;
die "--local-gtf-window-bp must be a positive number of base pairs\n"
    unless $local_gtf_window_bp =~ /^(?:\d+(?:\.\d*)?|\.\d+)(?:e[+-]?\d+)?$/i
       && (0 + $local_gtf_window_bp) > 0;
if ($local_gtf_window_bp =~ /^(?:\d+(?:\.\d*)?|\.\d+)(?:e[+-]?\d+)?$/i
    && (0 + $local_gtf_window_bp) > 5_000_000) {
    my $total_span = 2 * (0 + $local_gtf_window_bp);
    warn sprintf(
        "[warn] Large local-GTF half-window requested: %.0f bp (approximately %.0f bp total span). " .
        "Large intervals increase GWAS/GTF extraction, SAS ODA upload size, memory use, and rendering time. " .
        "For faster plots, use --local-gtf-window-bp 5000000 or less, preferably the smallest window containing the requested SNPs. " .
        "If SAS ODA fails, helper exit 73 means confirmed space exhaustion; helper exit 74 means remote session termination without a confirmed cause.\n",
        0 + $local_gtf_window_bp,
        $total_span,
    );
}
my $open_result = cfg_or($spec, 'open_result', 0) ? 1 : 0;
my $clean_oda_input = cfg_or($spec, 'clean_oda_input', 1) ? 1 : 0;
my $keep_remote_plot_data = cfg_or($spec, 'keep_remote_plot_data', 0) ? 1 : 0;
my $env_open_result = exists $ENV{OPEN_RESULT} ? ($ENV{OPEN_RESULT} ? 1 : 0) : undef;
my $env_clean_oda_input = exists $ENV{CLEAN_ODA_INPUT} ? ($ENV{CLEAN_ODA_INPUT} ? 1 : 0) : undef;
my $env_keep_remote_plot_data = exists $ENV{KEEP_REMOTE_PLOT_DATA} ? ($ENV{KEEP_REMOTE_PLOT_DATA} ? 1 : 0) : undef;
my $env_skip_data_upload = exists $ENV{SKIP_DATA_UPLOAD} ? ($ENV{SKIP_DATA_UPLOAD} ? 1 : 0) : undef;
$open_result = $env_open_result if defined $env_open_result;
$clean_oda_input = $env_clean_oda_input if defined $env_clean_oda_input;
$keep_remote_plot_data = $env_keep_remote_plot_data if defined $env_keep_remote_plot_data;
if ($local_sas_only) {
    $emit_local_sas_scripts = 1;
}

my $generated = build_generated_paths(
    configs_dir   => $configs_dir,
    output_dir    => $output_dir,
    artifact_stem => $artifact_stem,
);
if ($manhattan_all_snps && $source_mode ne 'merged_gwas_table') {
    $generated->{wide_output} =~ s/p_lt_0p05\.final\.tsv\.gz$/all_snps.final.tsv.gz/;
    $generated->{wide_manifest} =~ s/p_lt_0p05\.final\.manifest\.tsv$/all_snps.final.manifest.tsv/;
}
if ($compute_meta) {
    $generated->{wide_output} =~ s/\.final\.tsv\.gz$/.meta_ivw.final.tsv.gz/;
    $generated->{wide_manifest} =~ s/\.final\.manifest\.tsv$/.meta_ivw.final.manifest.tsv/;
}
if ($source_mode eq 'precomputed_diff_stdized') {
    die "input_stdized is required for source_mode=precomputed_diff_stdized\n"
      unless length cfg_or($spec, 'input_stdized', '');
    $generated->{stdized_output} = normalize_unix_path($spec->{input_stdized});
}
elsif ($source_mode eq 'precomputed_diff') {
    $generated->{stdized_output} = normalize_unix_path(cfg_or($spec, 'stdized_output', $generated->{stdized_output}));
    $generated->{stdized_manifest} = normalize_unix_path(cfg_or($spec, 'stdized_manifest', $generated->{stdized_manifest}));
}
if ($source_mode eq 'merged_gwas_table') {
    $generated->{wide_output} = "$output_dir/" . safe_name($artifact_stem) . ".merged_plotwide.tsv.gz";
    $generated->{wide_manifest} = "$output_dir/" . safe_name($artifact_stem) . ".merged_plotwide.manifest.tsv";
    $generated->{stdized_output} = '';
    $generated->{stdized_manifest} = '';
}
my $deps_dir = normalize_unix_path(File::Spec->catdir($Bin, 'DiffGWASDeps'));
verify_diff_gwas_deps($deps_dir);
my $oda_helper_unix = resolve_oda_helper_unix($Bin);

my $has_explicit_step_flag = scalar grep { $step_flag{$_} } keys %step_flag;
my $local_plot_requested =
       $step_flag{plot_local_manhattan}
    || $step_flag{plot_local_gtf}
    || scalar(grep { /^(?:plot_)?local_(?:manhattan|gtf)$/ } @step_args)
    || (!@step_args && !$has_explicit_step_flag && !$skip_plots
        && ($plots || '') =~ /(?:^|,)local_(?:manhattan|gtf)(?:,|$)/);
my $local_gtf_requested = $step_flag{plot_local_gtf}
    || scalar(grep { /^(?:plot_)?local_gtf$/ } @step_args)
    || (!@step_args && !$has_explicit_step_flag && !$skip_plots
        && ($plots || '') =~ /(?:^|,)local_gtf(?:,|$)/);
if ($local_gtf_requested) {
    printf "[window] local GTF half-window: %.0f bp on each side (up to %.0f bp total span)\n",
        0 + $local_gtf_window_bp,
        2 * (0 + $local_gtf_window_bp);
}
my $target_gtf_requested = @configured_target_snps > 0 && $local_gtf_requested;
my $default_gtf_signed_ld = $local_gtf_requested
    && !defined($local_ld_display_mode)
    && !exists($spec->{local_ld_display_mode})
    && !$highlight_high_ld_snps
    && !length($local_ld_snps_override)
    && !length(cfg_or($spec, 'local_ld_snps', ''));
$highlight_high_ld_snps = 1
    if length($local_ld_snps_override) || length(cfg_or($spec, 'local_ld_snps', ''));
$local_ld_display_mode = lc(trim($local_ld_display_mode // $spec->{local_ld_display_mode}
    // ($default_gtf_signed_ld ? 'heatmap' : 'none')));
die "--local-ld-display-mode must be none, markers, heatmap, or both\n"
    unless $local_ld_display_mode =~ /^(?:none|markers|heatmap|both)$/;
$local_ld_display_mode = 'markers'
    if $local_ld_display_mode eq 'none' && $highlight_high_ld_snps;
$highlight_high_ld_snps = 1 if $local_ld_display_mode ne 'none';
my $local_ld_cache_min_r2 = $local_ld_display_mode =~ /^(?:heatmap|both)$/
    ? 0 : $local_ld_r2_threshold_override;
$local_ld_marker_symbol = lc(trim($local_ld_marker_symbol || 'star'));
die "--local-ld-marker-symbol must be star, plus, cross, circle, square, triangle, or diamond\n"
    unless $local_ld_marker_symbol =~ /^(?:star|plus|cross|circle|square|triangle|diamond)$/;
die "--local-ld-marker-color must be a named color or #RRGGBB\n"
    unless $local_ld_marker_color =~ /^(?:#[0-9A-Fa-f]{6}|[A-Za-z][A-Za-z0-9_-]*)$/;
my %local_ld_cache_by_snp;
if ($highlight_high_ld_snps
    && $local_plot_requested
    && !$generate_spec_only
    && length($configured_target_snps)) {
    my $local_ld_cache = length($local_ld_cache_override)
        ? $local_ld_cache_override
        : cfg_or($spec, 'local_ld_cache_tsv', $top_hit_ld_cache_tsv);
    if (!length($local_ld_cache)
        && !length($local_ld_r2_values_override)
        && $top_hit_ld_source eq 'PLINK2_1KG') {
        my $ld_build = lc(trim($reference_build_profile->{build} || ''));
        if ($ld_build =~ /^(?:hg38|grch38)$/
            && $target_gtf_requested
            && $local_ld_display_mode eq 'heatmap') {
            print "[prep] GRCh38 PLINK2 LD will be calculated after each SAS single-SNP runner resolves its target locus.\n";
        }
        else {
            die "1000 Genomes Phase 3 PLINK2 LD requires a GRCh37/hg19 GWAS reference build, or a GRCh38/hg38 GTF heatmap with explicit targets; got '$reference_build_profile->{build}'.\n"
                unless $ld_build =~ /^(?:hg19|grch37)$/;
            my ($direct_cache, $direct_ok) = resolve_plink2_ld_cache_for_plot(
                query_snp   => $local_ld_reference_snp,
                populations => $local_ld_population_override,
                min_r2     => $local_ld_cache_min_r2,
                window_kb  => cfg_or($spec, 'local_ld_window_kb', cfg_or($spec, 'top_hit_ld_window_kb', 1000)),
                pfile      => $top_hit_ld_pfile,
                bfile      => $top_hit_ld_bfile,
                plink2     => $top_hit_ld_plink2,
                output_dir => $output_dir,
                force      => $force,
            );
            if ($direct_ok) {
                $local_ld_cache = $direct_cache;
                $local_ld_cache_override = $direct_cache;
                $local_ld_web_fallback = 0;
                print "[prep] Direct PLINK2/1000 Genomes local-LD cache: $direct_cache\n";
            }
            else {
                warn "[warn] Direct 1000 Genomes local LD is unavailable; HaploReg4 will be used only as a backup when web fallback is enabled.\n";
            }
        }
    }
    $local_ld_cache_by_snp{lc $local_ld_reference_snp} = $local_ld_cache
        if length($local_ld_reference_snp) && length($local_ld_cache);
    if ($local_ld_display_mode =~ /^(?:heatmap|both)$/
        && $top_hit_ld_source eq 'PLINK2_1KG'
        && lc(trim($reference_build_profile->{build} || '')) !~ /^(?:hg38|grch38)$/
        && @configured_target_snps > 1) {
        for my $query_snp (@configured_target_snps) {
            next if length($local_ld_cache_by_snp{lc $query_snp} // '');
            my ($target_cache, $target_ok) = resolve_plink2_ld_cache_for_plot(
                query_snp   => $query_snp,
                populations => $local_ld_population_override,
                min_r2      => $local_ld_cache_min_r2,
                window_kb   => cfg_or($spec, 'local_ld_window_kb', cfg_or($spec, 'top_hit_ld_window_kb', 1000)),
                pfile       => $top_hit_ld_pfile,
                bfile       => $top_hit_ld_bfile,
                plink2      => $top_hit_ld_plink2,
                output_dir  => $output_dir,
                force       => $force,
            );
            die "Could not build the direct PLINK2 LD cache for $query_snp.\n"
                unless $target_ok && length($target_cache);
            $local_ld_cache_by_snp{lc $query_snp} = $target_cache;
            print "[prep] Direct PLINK2/1000 Genomes local-LD cache for $query_snp: $target_cache\n";
        }
    }
    if ($local_ld_display_mode ne 'heatmap' && !length($local_ld_snps_override)) {
        my $haploreg_population = haploreg_population_for_local_spec($local_ld_population_override);
        ($local_ld_snps_override, $local_ld_r2_values_override) = resolve_high_ld_snps_for_plot(
            query_snps  => $local_ld_reference_snp,
            population => $haploreg_population,
            min_r2      => $local_ld_r2_threshold_override,
            local_cache => $local_ld_cache,
            web_fallback => $local_ld_web_fallback,
            workdir     => $workdir,
        );
    }
    print "[prep] LD reference SNP for the plotted locus: $local_ld_reference_snp\n"
        if length $local_ld_reference_snp;
}

my $pair_info = build_pair_info($spec->{pairs});
my @prefixes = @{ $pair_info->{prefix_order} };
my @labels = @{ $pair_info->{labels} };
my $focus_prefix = cfg_or($spec, 'top_hit_focus_prefix', $prefixes[0]);
die "top_hit_focus_prefix $focus_prefix is not one of: " . join(', ', @prefixes) . "\n"
  unless grep { $_ eq $focus_prefix } @prefixes;

my $merge_cfg = build_merge_config($spec, $generated) if $source_mode eq 'raw_pgc_vcf_sumstats';
my $diff_cfg = build_diff_config($spec, $generated) if $source_mode eq 'raw_pgc_vcf_sumstats';
my $wide_threshold = $manhattan_all_snps && $source_mode ne 'merged_gwas_table'
    ? 2 : $threshold;
my $preset_cfg = build_preset_config($spec, $generated, $pair_info, $wide_threshold, $window_bp);
my %common_ld_artifacts;
if ($effective_get_common_associations
    && !length($configured_target_snps)
    && $top_hit_selection_method eq 'ld'
    && $top_hit_ld_source eq 'PLINK2_1KG') {
    my $ld_base = File::Spec->catfile(
        $output_dir,
        safe_name($artifact_stem) . '.common_assoc_verify.plink2_1kg',
    );
    %common_ld_artifacts = (
        verify     => File::Spec->catfile($output_dir, safe_name($artifact_stem) . '.common_assoc_verify.tsv'),
        candidates => File::Spec->catfile($output_dir, safe_name($artifact_stem) . '.common_assoc_verify.candidates.tsv'),
        leads      => $ld_base . '.leads.tsv',
        audit      => $ld_base . '.audit.tsv',
        cache      => $ld_base . '.cache.tsv',
        status     => $ld_base . '.reference_status.tsv',
    );
    $top_hit_ld_cache_tsv = $common_ld_artifacts{cache};
    $top_hit_ld_cache_min_r2 = $top_hit_ld_r2_threshold;
    $top_hit_ld_cache_miss_action = 'FAIL';
}
my $runner_cfg = build_runner_config(
    spec               => $spec,
    generated          => $generated,
    pair_info          => $pair_info,
    project_tag        => $project_tag,
    reference_build_profile => $reference_build_profile,
    focus_prefix       => $focus_prefix,
    top_hit_threshold  => $top_hit_threshold,
    top_hit_dist_bp    => $top_hit_dist_bp,
    top_hit_selection_method => $top_hit_selection_method,
    top_hit_ld_r2_threshold => $top_hit_ld_r2_threshold,
    top_hit_ld_populations => $top_hit_ld_populations,
    top_hit_ld_population_rule => $top_hit_ld_population_rule,
    top_hit_ld_source => $top_hit_ld_source,
    top_hit_ld_pfile => $top_hit_ld_pfile,
    top_hit_ld_bfile => $top_hit_ld_bfile,
    top_hit_ld_plink2 => $top_hit_ld_plink2,
    top_hit_ld_cache_tsv => $top_hit_ld_cache_tsv,
    top_hit_ld_cache_min_r2 => $top_hit_ld_cache_min_r2,
    top_hit_ld_cache_miss_action => $top_hit_ld_cache_miss_action,
    top_hit_max_loci   => $top_hit_max_loci,
    local_window_bp    => $local_window_bp,
    local_gtf_window_bp => $local_gtf_window_bp,
    local_max_hits_per_fig_override => $local_max_hits_per_fig_override,
    local_manhattan_angle4xaxis_label_override => $local_manhattan_angle4xaxis_label_override,
    local_manhattan_xgrp_y_pos_override => $local_manhattan_xgrp_y_pos_override,
    local_manhattan_yoffset_top_override => $local_manhattan_yoffset_top_override,
    local_manhattan_yoffset_bottom_override => $local_manhattan_yoffset_bottom_override,
    local_manhattan_fontsize_override => $local_manhattan_fontsize_override,
    local_manhattan_y_axis_label_size_override => $local_manhattan_y_axis_label_size_override,
    local_manhattan_y_axis_value_size_override => $local_manhattan_y_axis_value_size_override,
    target_snps_override => $target_snps_override,
    target_snp_genes_override => $target_snp_genes_override,
    display_gwas_override => $display_gwas_override,
    exclude_manhattan_tracks_override => $exclude_manhattan_tracks_override,
    exclude_manhattan_track_regex_override => $exclude_manhattan_track_regex_override,
    manhattan_track_order_override => $manhattan_track_order_override,
    exclude_local_manhattan_tracks_override => $exclude_local_manhattan_tracks_override,
    local_manhattan_track_order_override => $local_manhattan_track_order_override,
    exclude_local_gtf_tracks_override => $exclude_local_gtf_tracks_override,
    local_gtf_track_order_override => $local_gtf_track_order_override,
    manhattan_all_snps => $manhattan_all_snps,
    include_x_chr => $include_x_chr,
    local_gtf_label_snps_override => $local_gtf_label_snps_override,
    local_ld_snps_override => $local_ld_snps_override,
    local_ld_reference_snp => $local_ld_reference_snp,
    local_ld_cache_override => $local_ld_cache_override,
    local_ld_population_override => $local_ld_population_override,
    local_ld_r2_threshold_override => $local_ld_r2_threshold_override,
    local_ld_web_fallback => $local_ld_web_fallback,
    highlight_high_ld_snps => $highlight_high_ld_snps,
    local_ld_marker_symbol => $local_ld_marker_symbol,
    local_ld_marker_color => $local_ld_marker_color,
    local_ld_display_mode => $local_ld_display_mode,
    local_ld_r2_values_override => $local_ld_r2_values_override,
    local_ld_heatmap_colors => $local_ld_heatmap_colors,
    local_gtf_label_layout_override => $local_gtf_label_layout_override,
    local_gtf_label_font_size_override => $local_gtf_label_font_size_override,
    local_gtf_yaxis_offset4max_override => $local_gtf_yaxis_offset4max_override,
    local_gtf_yoffset4textlabels_override => $local_gtf_yoffset4textlabels_override,
    get_common_associations => $effective_get_common_associations,
    common_assoc_top_hit_threshold_override => (
        length($common_assoc_top_hit_threshold_override)
        ? $common_assoc_top_hit_threshold_override
        : $common_association_cli_threshold
    ),
);

$runner_cfg->{GTF_LD_R2_CACHE_BY_SNP} = { %local_ld_cache_by_snp }
    if %local_ld_cache_by_snp;
@{$runner_cfg}{keys %$sas_runtime} = values %$sas_runtime;
if (%common_ld_artifacts) {
    $runner_cfg->{TOP_HIT_LD_LEADS_TSV} = $common_ld_artifacts{leads};
    $runner_cfg->{TOP_HIT_LD_AUDIT_LOCAL_TSV} = $common_ld_artifacts{audit};
    $runner_cfg->{TOP_HIT_LD_REFERENCE_STATUS_TSV} = $common_ld_artifacts{status};
}
write_json_if_defined($generated->{merge_config}, $merge_cfg) if $merge_cfg;
write_json_if_defined($generated->{diff_config}, $diff_cfg) if $diff_cfg;
write_json_if_defined($generated->{preset_config}, $preset_cfg);
write_json_if_defined($generated->{runner_config}, $runner_cfg);

# The local-GTF output names are intentionally stable, so output existence by
# itself cannot prove that the files belong to the current target SNP request.
# Record a canonical digest of the complete rendered runner configuration and
# only reuse those outputs when the digest matches.
my $local_gtf_request_key = md5_hex(
    'plot_local_gtf\0' . JSON::PP->new->canonical(1)->encode($runner_cfg)
);
my $local_gtf_request_cache_file = "$Bin/"
  . ($runner_cfg->{OUTPUT_HTML_BASENAME} || "${project_tag}_SAS_local_top_hits_with_gtf.html")
  . '.request.md5';
my $local_gtf_expected_csv_basename = $runner_cfg->{LOCAL_TOP_HITS_CSV_BASENAME}
  || (($runner_cfg->{LOCAL_OUTPUT_PREFIX} || "${project_tag}_SAS_local_top_hits_manhattan") . "_top_hits.csv");
my $single_target_gtf_snp = '';
my $target_gtf_snp_count = 0;
my @target_gtf_snps;
if (defined($runner_cfg->{TARGET_SNP_LIST}) && length($runner_cfg->{TARGET_SNP_LIST})) {
    my @target_snps = grep { length($_) } map {
        my $snp = $_;
        $snp =~ s/^\s+|\s+$//g;
        $snp;
    } split /,/, $runner_cfg->{TARGET_SNP_LIST};
    @target_gtf_snps = @target_snps;
    $target_gtf_snp_count = scalar @target_snps;
    my $target_tag;
    if (@target_snps == 1) {
        $single_target_gtf_snp = $target_snps[0]
          if $target_snps[0] =~ /^[A-Za-z0-9_.:-]+$/;
        $target_tag = $target_snps[0];
        $target_tag =~ s/[^A-Za-z0-9._-]/_/g;
    }
    else {
        $target_tag = 'targets_' . substr(md5_hex($runner_cfg->{TARGET_SNP_LIST}), 0, 12);
    }
    $local_gtf_expected_csv_basename =~ s/\.csv$//i;
    $local_gtf_expected_csv_basename .= "_${target_tag}.csv";
}

my %summary = (
    spec_file => $spec_file,
    mode => $mode,
    source_mode => $source_mode,
    reference_build => $reference_build_profile->{build},
    reference_build_source => $reference_build_profile->{source},
    remote_plot_data_policy => $keep_remote_plot_data ? 'keep_and_reuse_when_present' : 'delete_after_run_when_cleanup_enabled',
    generated_configs => [
        grep { defined $_ && length $_ } (
            $generated->{merge_config},
            $generated->{diff_config},
            $generated->{preset_config},
            $generated->{runner_config},
        )
    ],
);

if ($mode eq 'configs') {
    print_summary(\%summary);
    exit 0;
}

my %wanted = map { $_ => 1 } grep { length } split /\s*,\s*/, $plots;
my @plot_sequence = grep { $wanted{$_} } qw(manhattan local_manhattan local_gtf forest);
my @explicit_step_names = grep { length } map { canonical_step_name($_) }
    map { split /\s*,\s*/, ($_ // '') } @step_args;
push @explicit_step_names, grep { $step_flag{$_} } sort keys %step_flag;
my $has_step_range = length(canonical_step_name($from_step // ''))
    || length(canonical_step_name($to_step // ''));
my $explicit_local_plot_only = @explicit_step_names
    && !grep { $_ !~ /^plot_local_(?:manhattan|gtf)$/ } @explicit_step_names;
my $plot_option_local_only = !@explicit_step_names && !$has_step_range
    && @plot_sequence
    && !grep { $_ !~ /^local_(?:manhattan|gtf)$/ } @plot_sequence;
my $explicit_target_local_plot_fast_path = !$skip_plots
    && @configured_target_snps
    && $source_mode ne 'merged_gwas_table'
    && ($explicit_local_plot_only || $plot_option_local_only);
my $share_remote_data = (!$explicit_target_local_plot_fast_path
    && !$skip_plots && @plot_sequence > 1) ? 1 : 0;
my $shared_remote_basename = basename($runner_cfg->{DATA_GZ} // $generated->{wide_output});
my $plot_clean_oda_input = $share_remote_data ? 0 : $clean_oda_input;
my $plot_skip_upload = 0;
if (defined $env_clean_oda_input) {
    $plot_clean_oda_input = $env_clean_oda_input;
}
if (defined $env_skip_data_upload) {
    $plot_skip_upload = $env_skip_data_upload;
}
my @step_defs;
my $local_gtf_command = qq{"$bash_path" -lc 'cd "$workdir" && RUNNER_CONFIG_JSON="$generated->{runner_config}" SESSION_ID="$runner_session" OPEN_RESULT="$open_result" CLEAN_ODA_INPUT="$plot_clean_oda_input" SKIP_DATA_UPLOAD="$plot_skip_upload" KEEP_REMOTE_PLOT_DATA="$keep_remote_plot_data" EMIT_LOCAL_SAS_DEBUG="$emit_local_sas_scripts" LOCAL_SAS_DEBUG_ONLY="$local_sas_only" "$deps_dir/run_sas_oda_local_top_hits_with_gtf_download_html.sh"'};
my $local_gtf_description = 'Run the local GTF-backed SAS ODA plot';
my @local_gtf_outputs = (
    "$Bin/" . ($runner_cfg->{OUTPUT_HTML_BASENAME} || "${project_tag}_SAS_local_top_hits_with_gtf.html"),
    "$Bin/$local_gtf_expected_csv_basename",
);
my $signed_ld_dispatch = !$local_sas_only
    && $local_ld_display_mode =~ /^(?:heatmap|both)$/
    && !@target_gtf_snps
    && $source_mode eq 'merged_gwas_table'
    && ($runner_cfg->{TOP_HIT_MODE} // '') =~ /^(?:common_association|common_and_differential)$/;
if ($signed_ld_dispatch && %common_ld_artifacts) {
    my $output_html = $runner_cfg->{OUTPUT_HTML_BASENAME}
      || "${project_tag}_SAS_local_top_hits_with_gtf.html";
    my $single_window = $runner_cfg->{LOCAL_GTF_WINDOW_BP} || '2.5e5';
    my $legend_population = uc(trim($local_ld_population_override || 'EUR'));
    $local_gtf_command = qq{"$bash_path" -lc 'cd "$workdir" && RUNNER_CONFIG_JSON="$generated->{runner_config}" SESSION_ID="$runner_session" OPEN_RESULT="$open_result" perl "$deps_dir/run_selected_signed_ld_gtf.pl" --targets-csv "$common_ld_artifacts{leads}" --runner-config "$generated->{runner_config}" --output-html "$workdir/$output_html" --single-runner "$deps_dir/run_sas_oda_single_snp_with_gtf_download_html.sh" --window-bp "$single_window" --population "$legend_population" --mode "$local_ld_display_mode"'};
    @local_gtf_outputs = ("$Bin/$output_html");
    $local_gtf_description = 'Run signed-LD GTF plots for PLINK2 LD-pruned lead loci';
    print "[info] Automatic local-GTF plotting will use the PLINK2/1000 Genomes LD-pruned lead table: $common_ld_artifacts{leads}\n";
}
if (length($single_target_gtf_snp) && !$local_sas_only) {
    my $single_window = $runner_cfg->{LOCAL_GTF_WINDOW_BP} || '2.5e5';
    my $single_html = $runner_cfg->{OUTPUT_HTML_BASENAME} || "${project_tag}_SAS_local_top_hits_with_gtf.html";
    $local_gtf_command = qq{"$bash_path" -lc 'cd "$workdir" && RUNNER_CONFIG_JSON="$generated->{runner_config}" SESSION_ID="$runner_session" TARGET_SNP="$single_target_gtf_snp" LOCAL_WINDOW_BP="$single_window" OUTPUT_HTML_BASENAME="$single_html" SINGLE_SNP_ALLOW_GENERIC_OUTPUT_BASENAME=1 SINGLE_SNP_TOP_HITS_CSV_BASENAME="$local_gtf_expected_csv_basename" OPEN_RESULT="$open_result" CLEAN_ODA_INPUT="$clean_oda_input" CLEAN_ODA_MACROS=0 "$deps_dir/run_sas_oda_single_snp_with_gtf_download_html.sh"'};
    $local_gtf_description = 'Run the fast single-target GTF-backed SAS ODA plot';
    print "[info] Using fast single-SNP SAS ODA local-GTF runner for $single_target_gtf_snp.\n";
}
elsif ($target_gtf_snp_count > 1
    && $local_ld_display_mode eq 'heatmap'
    && !$local_sas_only
    && (lc(trim($reference_build_profile->{build} || '')) =~ /^(?:hg38|grch38)$/
        || !grep { !length($local_ld_cache_by_snp{lc $_} // '') } @target_gtf_snps)) {
    my $output_html = $runner_cfg->{OUTPUT_HTML_BASENAME}
      || "${project_tag}_SAS_local_top_hits_with_gtf.html";
    my $single_window = $runner_cfg->{LOCAL_GTF_WINDOW_BP} || '2.5e5';
    for my $target_snp (@target_gtf_snps) {
        die "Unsafe target SNP for SAS command: $target_snp\n"
          unless $target_snp =~ /^[A-Za-z0-9_.:-]+$/;
    }
    my $target_list = join(',', @target_gtf_snps);
    my $legend_population = uc(trim($local_ld_population_override || 'EUR'));
    $local_gtf_command = qq{"$bash_path" -lc 'cd "$workdir" && RUNNER_CONFIG_JSON="$generated->{runner_config}" SESSION_ID="$runner_session" OPEN_RESULT="$open_result" perl "$deps_dir/run_selected_signed_ld_gtf.pl" --target-snps "$target_list" --runner-config "$generated->{runner_config}" --output-html "$workdir/$output_html" --single-runner "$deps_dir/run_sas_oda_single_snp_with_gtf_download_html.sh" --window-bp "$single_window" --population "$legend_population" --mode heatmap'};
    @local_gtf_outputs = ("$Bin/$output_html");
    $signed_ld_dispatch = 1;
    $local_gtf_description = 'Group overlapping targets and run one signed-LD SAS ODA local-GTF plot per locus';
    print "[info] Grouping $target_gtf_snp_count target SNPs by overlapping windows before SAS ODA local-GTF rendering; each locus has one LD reference and colorbar.\n";
}
elsif ($target_gtf_snp_count > 1) {
    print "[info] Using multi-target SAS ODA local-GTF runner for $target_gtf_snp_count target SNPs; overlapping SNP-centered windows will share one locus plot.\n";
}

if ($source_mode eq 'raw_pgc_vcf_sumstats') {

    push @step_defs,
      {
        name        => 'merge_raw',
        description => 'Merge raw GWAS files into one long normalized table',
        command     => qq{perl "$deps_dir/merge_pgc_vcf_sumstats_long.pl" --config "$generated->{merge_config}"},
        outputs     => [ $generated->{merge_output}, $generated->{merge_manifest} ],
      },
      {
        name        => 'sort_long',
        description => 'Sort merged long GWAS by coordinate and create bgzip/tabix outputs',
        command     => qq{"$bash_path" -lc 'cd "$workdir" && HTSBIN="$workdir/local/bin" PATH="$workdir/local/bin:\$PATH" INPUT_GZ="$generated->{merge_output}" OUTPUT_GZ="$generated->{sorted_output}" EXCLUDED_GZ="$generated->{excluded_output}" TMPDIR_SORT="$generated->{sort_tmpdir}" "$deps_dir/sort_long_gwas_by_coord.sh"'},
        outputs     => [ $generated->{sorted_output}, "$generated->{sorted_output}.tbi", $generated->{excluded_output} ],
      },
      {
        name        => 'diff_pairs',
        description => 'Compute pairwise differential GWAS effects',
        command     => qq{perl "$deps_dir/diff_pairwise_gwas.pl" --config "$generated->{diff_config}"},
        outputs     => [ $generated->{diff_output}, $generated->{diff_manifest} ],
      },
      {
        name        => 'standardize_diff',
        description => 'Standardize differential Z-scores and P-values',
        command     => qq{perl "$deps_dir/standardize_diff_gwas_zscore.pl" --input "$generated->{diff_output}" --output "$generated->{stdized_output}" --manifest "$generated->{stdized_manifest}" --z-col DIFF_Z$standardize_cli_args},
        outputs     => [ $generated->{stdized_output}, $generated->{stdized_manifest} ],
      };
}
elsif ($source_mode eq 'precomputed_diff') {
    die "input_diff is required for source_mode=precomputed_diff\n" unless length cfg_or($spec, 'input_diff', '');
    $generated->{stdized_output} = normalize_unix_path(cfg_or($spec, 'stdized_output', $generated->{stdized_output}));
    $generated->{stdized_manifest} = normalize_unix_path(cfg_or($spec, 'stdized_manifest', $generated->{stdized_manifest}));
    push @step_defs,
      {
        name        => 'standardize_diff',
        description => 'Standardize precomputed differential GWAS results',
        command     => qq{perl "$deps_dir/standardize_diff_gwas_zscore.pl" --input "} . normalize_unix_path($spec->{input_diff}) . qq{" --output "$generated->{stdized_output}" --manifest "$generated->{stdized_manifest}" --z-col DIFF_Z$standardize_cli_args},
        outputs     => [ $generated->{stdized_output}, $generated->{stdized_manifest} ],
      };
}
elsif ($source_mode eq 'precomputed_diff_stdized') {
    $generated->{stdized_output} = normalize_unix_path($spec->{input_stdized});
    die "input_stdized is required for source_mode=precomputed_diff_stdized\n"
      unless length $generated->{stdized_output};
}
elsif ($source_mode eq 'merged_gwas_table') {
    die "input_merged is required for source_mode=merged_gwas_table\n"
      unless length cfg_or($spec, 'input_merged', '');
}

if ($source_mode eq 'merged_gwas_table') {
    push @step_defs,
      {
        name        => 'extract_wide_subset',
        description => 'Normalize merged-wide GWAS results into the plotting-wide schema',
        command     => qq{perl "$deps_dir/convert_merged_gwas_to_plotwide.pl" --config "$generated->{preset_config}"},
        outputs     => [ $generated->{wide_output}, $generated->{wide_manifest} ],
      };
}
else {
    push @step_defs,
      {
        name        => 'extract_wide_subset',
        description => 'Extract the plotting-ready wide differential GWAS subset',
        command     => qq{perl "$deps_dir/extract_significant_diff_gwas.pl" --config "$generated->{preset_config}"},
        outputs     => [ $generated->{wide_output}, $generated->{wide_manifest} ],
      };
}

if (%common_ld_artifacts) {
    my $prepare = File::Spec->catfile($deps_dir, 'prepare_common_association_plink2_ld.pl');
    my $thresholds = defined($runner_cfg->{TOP_HIT_SIGNAL_THRSHDS})
        ? $runner_cfg->{TOP_HIT_SIGNAL_THRSHDS} : '5e-8';
    my $prepare_cmd = qq{perl "$prepare" --spec "$spec_file" --runner-config "$generated->{runner_config}" --verify-output "$common_ld_artifacts{verify}" --candidates "$common_ld_artifacts{candidates}" --leads "$common_ld_artifacts{leads}" --audit "$common_ld_artifacts{audit}" --cache "$common_ld_artifacts{cache}" --status "$common_ld_artifacts{status}" --plink2 "$top_hit_ld_plink2" --populations "$top_hit_ld_populations" --population-rule "$top_hit_ld_population_rule" --r2-threshold "$top_hit_ld_r2_threshold" --window-kb "} . cfg_or($spec, 'top_hit_ld_window_kb', 1000) . qq{" --signal-threshold "5e-8" --top-p-thresholds "$thresholds"};
    $prepare_cmd .= qq{ --pfile "$top_hit_ld_pfile"} if length $top_hit_ld_pfile;
    $prepare_cmd .= qq{ --bfile "$top_hit_ld_bfile"}
        if !length($top_hit_ld_pfile) && length($top_hit_ld_bfile);
    if (length $top_hit_haploreg_fallback_cache) {
        $prepare_cmd .= qq{ --haploreg-cache "$top_hit_haploreg_fallback_cache" --haploreg-cache-min-r2 "$top_hit_haploreg_fallback_cache_min_r2"};
    }
    push @step_defs, {
        name        => 'prepare_top_hit_ld',
        description => 'Verify common candidates and compute PLINK2/1000 Genomes LD before plotting',
        command     => $prepare_cmd,
        outputs     => [ @common_ld_artifacts{qw(verify candidates leads audit cache status)} ],
    };
}

if (!$skip_plots) {
    if ($share_remote_data) {
        $summary{shared_remote_plot_data} = 'yes';
        $summary{shared_remote_plot_basename} = $shared_remote_basename;
        print "[info] upload_shared_plot_data deferred to plot runners for reliability.\n";
        $summary{shared_remote_plot_data_reused} = 'runner_managed_upload_or_reuse';
    } else {
        $summary{shared_remote_plot_data} = 'no';
        $summary{shared_remote_plot_data_reused} = 'not_applicable_single_plot_stage';
    }

    push @step_defs,
      {
        name        => 'plot_manhattan',
        description => 'Run the genome-wide Manhattan SAS ODA plot',
        command     => qq{"$bash_path" -lc 'cd "$workdir" && RUNNER_CONFIG_JSON="$generated->{runner_config}" SESSION_ID="$runner_session" OPEN_RESULT="$open_result" CLEAN_ODA_INPUT="$plot_clean_oda_input" SKIP_DATA_UPLOAD="$plot_skip_upload" KEEP_REMOTE_PLOT_DATA="$keep_remote_plot_data" EMIT_LOCAL_SAS_DEBUG="$emit_local_sas_scripts" LOCAL_SAS_DEBUG_ONLY="$local_sas_only" "$deps_dir/run_sas_oda_manhattan4diffgwas_download_png.sh"'},
        outputs     => $local_sas_only ? [] : [
            "$Bin/" . ($runner_cfg->{OUTPUT_PREFIX} || "${project_tag}_SAS_manhattan") . ".png",
            "$Bin/" . ($runner_cfg->{OUTPUT_PREFIX} || "${project_tag}_SAS_manhattan") . "_png.html",
        ],
        enabled     => $wanted{manhattan} ? 1 : 0,
      },
      {
        name        => 'plot_local_manhattan',
        description => 'Run the local top-hit Manhattan SAS ODA plot',
        command     => qq{"$bash_path" -lc 'cd "$workdir" && RUNNER_CONFIG_JSON="$generated->{runner_config}" SESSION_ID="$runner_session" OPEN_RESULT="$open_result" CLEAN_ODA_INPUT="$plot_clean_oda_input" SKIP_DATA_UPLOAD="$plot_skip_upload" KEEP_REMOTE_PLOT_DATA="$keep_remote_plot_data" EMIT_LOCAL_SAS_DEBUG="$emit_local_sas_scripts" LOCAL_SAS_DEBUG_ONLY="$local_sas_only" "$deps_dir/run_sas_oda_local_top_hits_manhattan_download_png.sh"'},
        outputs     => $local_sas_only ? [] : [
            "$Bin/" . ($runner_cfg->{LOCAL_OUTPUT_PREFIX} || "${project_tag}_SAS_local_top_hits_manhattan") . ".png",
            "$Bin/" . ($runner_cfg->{LOCAL_OUTPUT_PREFIX} || "${project_tag}_SAS_local_top_hits_manhattan") . ".html",
            "$Bin/" . ($runner_cfg->{LOCAL_TOP_HITS_CSV_BASENAME} || (($runner_cfg->{LOCAL_OUTPUT_PREFIX} || "${project_tag}_SAS_local_top_hits_manhattan") . "_top_hits.csv")),
        ],
        enabled     => $wanted{local_manhattan} ? 1 : 0,
      },
      {
        name        => 'plot_local_gtf',
        description => $local_gtf_description,
        command     => $local_gtf_command,
        outputs     => ($local_sas_only || $signed_ld_dispatch) ? [] : \@local_gtf_outputs,
        # The signed-LD dispatcher owns per-locus request markers. Its output
        # list is intentionally empty so it can resume unfinished loci; a
        # parent marker would overwrite the single-locus marker when their
        # HTML basenames coincide.
        cache_key   => ($local_sas_only || $signed_ld_dispatch) ? '' : $local_gtf_request_key,
        cache_file  => ($local_sas_only || $signed_ld_dispatch) ? '' : $local_gtf_request_cache_file,
        enabled     => $wanted{local_gtf} ? 1 : 0,
      },
      {
        name        => 'plot_forest',
        description => 'Run the top-hit forest SAS ODA plot',
        command     => qq{"$bash_path" -lc 'cd "$workdir" && RUNNER_CONFIG_JSON="$generated->{runner_config}" SESSION_ID="$runner_session" OPEN_RESULT="$open_result" CLEAN_ODA_INPUT="$plot_clean_oda_input" SKIP_DATA_UPLOAD="$plot_skip_upload" KEEP_REMOTE_PLOT_DATA="$keep_remote_plot_data" EMIT_LOCAL_SAS_DEBUG="$emit_local_sas_scripts" LOCAL_SAS_DEBUG_ONLY="$local_sas_only" "$deps_dir/run_sas_oda_top_hits_forest_plot_download_html.sh"'},
        outputs     => $local_sas_only ? [] : [
            "$Bin/" . ($runner_cfg->{FOREST_OUTPUT_HTML_BASENAME} || (($runner_cfg->{FOREST_OUTPUT_PREFIX} || "${project_tag}_SAS_top_hits_forest") . ".html")),
            "$Bin/" . forest_csv_basename_for_targets(
                base_name => ($runner_cfg->{FOREST_TOP_HITS_CSV_BASENAME} || (($runner_cfg->{FOREST_OUTPUT_PREFIX} || "${project_tag}_SAS_top_hits_forest") . "_top_hits.csv")),
                target_snps => ($runner_cfg->{TARGET_SNP_LIST} || ''),
            ),
            "$Bin/" . ($runner_cfg->{FOREST_OUTPUT_MANIFEST_BASENAME} || (($runner_cfg->{FOREST_OUTPUT_PREFIX} || "${project_tag}_SAS_top_hits_forest") . ".manifest.tsv")),
        ],
        enabled     => $wanted{forest} ? 1 : 0,
      },
      {
        name        => 'cleanup_shared_plot_data',
        description => 'Delete the shared wide plot subset from SAS ODA after multi-plot runs',
        command     => qq{"$bash_path" -lc 'cd "$workdir" && perl "$oda_helper_unix" --delete-file "$shared_remote_basename" --persistent --session-id "$runner_session" --output-prefix "cleanup_shared_plot_data_} . strftime('%Y%m%d_%H%M%S', localtime) . qq{"'},
        force       => 1,
        enabled     => ($share_remote_data && $clean_oda_input && !$keep_remote_plot_data) ? 1 : 0,
      };
}

my $step_selection = resolve_step_selection(
    step_args     => \@step_args,
    step_flag     => \%step_flag,
    from_step     => $from_step,
    to_step       => $to_step,
    step_defs     => \@step_defs,
);

if ($explicit_target_local_plot_fast_path) {
    delete $step_selection->{selected}{extract_wide_subset};
    $step_selection->{selected_order} = [
        grep { $_ ne 'extract_wide_subset' } @{ $step_selection->{selected_order} }
    ];

    my $source_long = $runner_cfg->{SOURCE_LONG_GZ} || $generated->{stdized_output} || '';
    my $source_long_ready = length($source_long) && -s cygpath_to_win($source_long);
    if ($source_long_ready && $step_selection->{selection_mode} eq 'full_pipeline') {
        my %not_needed = map { $_ => 1 } qw(merge_raw sort_long diff_pairs standardize_diff);
        delete @{$step_selection->{selected}}{keys %not_needed};
        $step_selection->{selected_order} = [
            grep { !$not_needed{$_} } @{ $step_selection->{selected_order} }
        ];
    }

    print "[skip] Explicit local SAS ODA targets do not require the full plotting-wide table; "
        . ($source_long_ready
            ? "using the long GWAS source and its Tabix cache instead.\n"
            : "retaining prerequisite long-GWAS stages and skipping only extract_wide_subset.\n");
    $summary{explicit_local_target_data_path} = 'compact_tabix_locus';
}

if ($list_steps) {
    print_step_catalog(\@step_defs, $step_selection);
    exit 0;
}

$summary{steps_selected} = [ @{ $step_selection->{selected_order} } ];
$summary{step_selection_mode} = $step_selection->{selection_mode};

for my $step (@step_defs) {
    next unless $step_selection->{selected}{$step->{name}};
    if (exists $step->{enabled} && !$step->{enabled}
        && !($step_selection->{explicit_requested}{$step->{name}})) {
        print "[skip] $step->{name} is not active for the current plots/source_mode selection\n";
        next;
    }
    if ($step->{name} =~ /^plot_/) {
        print STDERR "[info] Validating generated files for plotting step '$step->{name}'...\n";
        if ($explicit_target_local_plot_fast_path
            && $step->{name} =~ /^plot_local_(?:manhattan|gtf)$/) {
            validate_local_target_plot_files($generated, $pair_info, $step->{name});
        }
        else {
            validate_generated_files($generated, $pair_info);
        }
    }
    if (!$local_sas_only
        && !($signed_ld_dispatch && $step->{name} eq 'plot_local_gtf')
        && $step->{name} =~ /^plot_(?:manhattan|local_manhattan|local_gtf|forest)$/) {
        my $cache_input = ($explicit_target_local_plot_fast_path
                && $step->{name} =~ /^plot_local_(?:manhattan|gtf)$/)
            ? ($runner_cfg->{SOURCE_LONG_GZ} || $generated->{stdized_output} || '')
            : ($runner_cfg->{DATA_GZ} || '');
        my @input_stat = stat(cygpath_to_win($cache_input));
        my $plot_prefix = $step->{name} eq 'plot_manhattan'
            ? ($runner_cfg->{OUTPUT_PREFIX} || "${project_tag}_SAS_manhattan")
            : ($step->{name} eq 'plot_local_manhattan'
                ? ($runner_cfg->{LOCAL_OUTPUT_PREFIX} || "${project_tag}_SAS_local_top_hits_manhattan")
                : ($step->{name} eq 'plot_forest'
                    ? ($runner_cfg->{FOREST_OUTPUT_PREFIX} || "${project_tag}_SAS_top_hits_forest")
                    : ($runner_cfg->{OUTPUT_HTML_BASENAME} || "${project_tag}_SAS_local_top_hits_with_gtf.html")));
        my @input_identity = @input_stat ? ($input_stat[7], $input_stat[9]) : (0, 0);
        my @local_manhattan_code_identity;
        if ($step->{name} eq 'plot_local_manhattan') {
            for my $name (qw(Manhattan4DiffGWASs_png.sas
                             run_sas_oda_local_top_hits_manhattan.sas
                             run_sas_oda_local_top_hits_manhattan_download_png.sh
                             clump_top_hits_by_build.pl
                             clump_top_hits_with_plink2_1kg.pl)) {
                my @code_stat = stat("$Bin/DiffGWASDeps/$name");
                push @local_manhattan_code_identity, $name,
                    (@code_stat ? @code_stat[7, 9] : (0, 0));
            }
        }
        $step->{legacy_cache_key} = md5_hex(join("\0",
            $step->{name}, JSON::PP->new->canonical(1)->encode($runner_cfg),
            @input_identity));
        $step->{cache_key} = md5_hex(join("\0",
            'plot_cache_v2', $step->{name},
            JSON::PP->new->canonical(1)->encode(plot_cache_config($step->{name}, $runner_cfg)),
            @input_identity, @local_manhattan_code_identity));
        $step->{cache_file} = $step->{name} eq 'plot_local_gtf'
            ? $local_gtf_request_cache_file
            : "$Bin/$plot_prefix.request.md5";
    }
    # A missing output forces only this step; do not carry that flag into
    # later plots that already have valid outputs.
    my $step_force = $force;
    foreach my $of (@{$step->{outputs}}) {
        $step_force = 1 unless -f cygpath_to_win($of);
    }
    run_step(
        name    => $step->{name},
        command => $step->{command},
        outputs => $step->{outputs} || [],
        force   => exists $step->{force} ? $step->{force} : $step_force,
        cache_key  => $step->{cache_key} || '',
        legacy_cache_key => $step->{legacy_cache_key} || '',
        cache_file => $step->{cache_file} || '',
        spec    => $spec,
    );
}

$summary{wide_output} = $generated->{wide_output};
$summary{runner_config} = $generated->{runner_config};
$summary{plots_requested} = $skip_plots ? 'none' : $plots;

# If common-association mode requested, run an independent verifier to
# enumerate all candidate common-association loci and write an easy-to-read
# TSV for inspection and downstream use. This helps catch cases where the
# SAS top-hit selection may have been overly restrictive.
if ($runner_cfg->{TOP_HIT_MODE}
    && lc($runner_cfg->{TOP_HIT_MODE}) eq 'common_association'
    && defined($runner_cfg->{TARGET_SNP_LIST})
    && length($runner_cfg->{TARGET_SNP_LIST})) {
    print "[skip] Common-association verifier is not needed because explicit target SNPs control this run: $runner_cfg->{TARGET_SNP_LIST}\n";
}
elsif ($runner_cfg->{TOP_HIT_MODE} && lc($runner_cfg->{TOP_HIT_MODE}) eq 'common_association') {
    if (%common_ld_artifacts
        && !grep { !-s cygpath_to_win($_) }
            @common_ld_artifacts{qw(verify leads audit cache status)}) {
        $summary{common_association_verify} = $common_ld_artifacts{verify};
        $summary{common_association_ld_leads} = $common_ld_artifacts{leads};
        $summary{common_association_ld_audit} = $common_ld_artifacts{audit};
        $summary{common_association_ld_reference_status} = $common_ld_artifacts{status};
        print "[skip] Reusing PLINK2/1000 Genomes common-association LD outputs prepared before plotting.\n";
    }
    else {
    my $verify = File::Spec->catfile($deps_dir, 'verify_common_association_loci.pl');
    if (-e cygpath_to_win($verify)) {
        my $out_base = safe_name($artifact_stem) . '.common_assoc_verify';
        my $out_tsv = File::Spec->catfile($output_dir, $out_base . '.tsv');
        my $cand_tsv = File::Spec->catfile($output_dir, $out_base . '.candidates.tsv');
        my @verify_cmd = ($^X, $verify, '--spec', $spec_file,
            '--input', $generated->{wide_output}, '--output', $out_tsv,
            '--candidates-out', $cand_tsv);
        push @verify_cmd, ('--top-p-thresholds', $runner_cfg->{TOP_HIT_SIGNAL_THRSHDS})
            if defined $runner_cfg->{TOP_HIT_SIGNAL_THRSHDS};
        push @verify_cmd, ('--maf-threshold', $runner_cfg->{TOP_HIT_MAF_THRESHOLD})
            if defined $runner_cfg->{TOP_HIT_MAF_THRESHOLD};
        print "[info] Running common-association verifier on $generated->{wide_output}\n";
        system(@verify_cmd) == 0 or die "verify_common_association_loci.pl failed: $?\n";
        $summary{common_association_verify} = $out_tsv if -s cygpath_to_win($out_tsv);
        if ($top_hit_selection_method eq 'ld' && $top_hit_ld_source eq 'PLINK2_1KG'
            && -s cygpath_to_win($cand_tsv)) {
            my $selector = File::Spec->catfile($deps_dir, 'select_ld_pruned_top_hits.pl');
            my $ld_base = File::Spec->catfile($output_dir, $out_base . '.plink2_1kg');
            my $ld_leads = $ld_base . '.leads.tsv';
            my $ld_audit = $ld_base . '.audit.tsv';
            my $ld_cache = $ld_base . '.cache.tsv';
            my $ld_status = $ld_base . '.reference_status.tsv';
            my @ld_cmd = (
                $^X, cygpath_to_win($selector),
                '--candidates', cygpath_to_win($cand_tsv),
                '--output-leads', cygpath_to_win($ld_leads),
                '--output-audit', cygpath_to_win($ld_audit),
                '--output-cache', cygpath_to_win($ld_cache),
                '--output-status', cygpath_to_win($ld_status),
                '--plink2', cygpath_to_win($top_hit_ld_plink2),
                '--signal-column', 'common_assoc_p',
                '--signal-threshold', '5e-8',
                '--populations', $top_hit_ld_populations,
                '--population-rule', $top_hit_ld_population_rule,
                '--r2-threshold', $top_hit_ld_r2_threshold,
                '--window-kb', cfg_or($spec, 'top_hit_ld_window_kb', 1000),
            );
            push @ld_cmd, '--pfile', cygpath_to_win($top_hit_ld_pfile)
                if length $top_hit_ld_pfile;
            push @ld_cmd, '--bfile', cygpath_to_win($top_hit_ld_bfile)
                if !length($top_hit_ld_pfile) && length($top_hit_ld_bfile);
            if (length $top_hit_haploreg_fallback_cache) {
                push @ld_cmd, '--haploreg-cache', cygpath_to_win($top_hit_haploreg_fallback_cache),
                    '--haploreg-cache-min-r2', $top_hit_haploreg_fallback_cache_min_r2;
            }
            print "[info] Selecting top hits with direct PLINK2/1000 Genomes LD; HaploReg is fallback-only.\n";
            system(@ld_cmd) == 0
                or die "Direct PLINK2 top-hit selection failed (exit $?). See the reference-status output; unavailable LD must be reported as not estimable.\n";
            $summary{common_association_ld_leads} = $ld_leads;
            $summary{common_association_ld_audit} = $ld_audit;
            $summary{common_association_ld_reference_status} = $ld_status;
        }
    }
    else {
        warn "Verifier not found: $verify\n";
    }
    }
}

print_summary(\%summary);

sub build_generated_paths {
    my (%args) = @_;
    my $configs_dir = $args{configs_dir};
    my $output_dir = $args{output_dir};
    my $stem = safe_name($args{artifact_stem});
    return {
        merge_config     => "$configs_dir/auto_${stem}_merge.json",
        diff_config      => "$configs_dir/auto_${stem}_diff.json",
        preset_config    => "$configs_dir/auto_${stem}_preset.json",
        runner_config    => "$configs_dir/auto_${stem}_runner.json",
        merge_output     => "$output_dir/${stem}_merged_long.tsv.gz",
        merge_manifest   => "$output_dir/${stem}_merged_long.manifest.tsv",
        sorted_output    => "$output_dir/${stem}_merged_long.sorted.coord.tsv.gz",
        excluded_output  => "$output_dir/${stem}_merged_long.sorted.excluded_noncoord.tsv.gz",
        sort_tmpdir      => "$output_dir/sort_tmp_${stem}",
        diff_output      => "$output_dir/${stem}.tsv.gz",
        diff_manifest    => "$output_dir/${stem}.manifest.tsv",
        stdized_output   => "$output_dir/${stem}.stdized.tsv.gz",
        stdized_manifest => "$output_dir/${stem}.stdized.manifest.tsv",
        wide_output      => "$output_dir/${stem}.stdized.wide_beta_se_p_p_lt_0p05.final.tsv.gz",
        wide_manifest    => "$output_dir/${stem}.stdized.wide_beta_se_p_p_lt_0p05.final.manifest.tsv",
    };
}

sub resolve_reference_build_profile_for_spec {
    my (%args) = @_;
    my $spec = $args{spec} || {};
    my $explicit = $args{reference_override};
    $explicit = cfg_or($spec, 'reference_build',
        cfg_or($spec, 'genome_build',
            cfg_or($spec, 'gtf_reference_build', '')))
      unless defined $explicit && length $explicit;

    my @paths = collect_reference_build_candidate_files(
        spec        => $spec,
        source_mode => $args{source_mode},
    );
    my @headers;
    for my $path (@paths) {
        my $header = read_first_line_maybe_gzip($path);
        push @headers, $header if defined $header && length $header;
        last if @headers >= 3;
    }

    my $profile = detect_reference_build_profile(
        explicit_build => $explicit,
        file_paths     => \@paths,
        header_lines   => \@headers,
        default_build  => 'hg38',
    );

    if (($profile->{source} || '') eq 'fallback_default') {
        print STDERR "WARNING: Reference build could not be confidently inferred from the spec inputs; defaulting to hg38/GRCh38. "
          . "Set reference_build in the spec or pass --reference-build hg19|hg38|t2t to override.\n";
    }
    else {
        print "[info] Resolved reference build: $profile->{build} ($profile->{source}";
        print ", $profile->{evidence}" if defined $profile->{evidence} && length $profile->{evidence};
        print ")\n";
    }

    return $profile;
}

sub collect_reference_build_candidate_files {
    my (%args) = @_;
    my $spec = $args{spec} || {};
    my $input_dir = normalize_unix_path(cfg_or($spec, 'input_dir', ''));
    my @paths;
    my %seen;

    my $push_path = sub {
        my ($path) = @_;
        return unless defined $path && length $path;
        $path = normalize_unix_path($path);
        if ($path !~ m{^(?:[A-Za-z]:)?[\\/]} && $input_dir) {
            $path = normalize_unix_path(File::Spec->catfile($input_dir, $path));
        }
        return if $seen{$path}++;
        push @paths, $path;
    };

    for my $key (qw(
        source_long_gz source_long long_gz long_tsv input_gz input_tsv
        precomputed_long_gz precomputed_long_tsv precomputed_wide_gz precomputed_wide_tsv
        wide_gz wide_tsv data_gz input_merged
    )) {
        next unless exists $spec->{$key};
        if (ref($spec->{$key}) eq 'ARRAY') {
            $push_path->($_) for @{ $spec->{$key} || [] };
        }
        else {
            $push_path->($spec->{$key});
        }
    }

    for my $group (@{ $spec->{groups} || [] }) {
        for my $file (@{ $group->{files} || [] }) {
            $push_path->($file);
        }
    }

    return grep { defined $_ && length $_ } @paths;
}

sub read_first_line_maybe_gzip {
    my ($path) = @_;
    return '' unless defined $path && length $path && -f $path;

    if ($path =~ /\.gz$/i) {
        my $fh = IO::Uncompress::Gunzip->new($path);
        return '' unless $fh;
        my $line = <$fh>;
        close $fh;
        return sanitize_header_line($line);
    }

    open my $fh, '<', $path or return '';
    my $line = <$fh>;
    close $fh;
    return sanitize_header_line($line);
}

sub sanitize_header_line {
    my ($line) = @_;
    return '' unless defined $line;
    chomp $line;
    $line =~ s/\r$//;
    return $line;
}

sub infer_spec_from_gwas_dir {
    my (%args) = @_;
    my $gwas_dir = normalize_unix_path($args{gwas_dir} // '');
    die "--gwas-dir is required for auto spec generation\n" unless length $gwas_dir;
    $gwas_dir = PipelineRuntimeEnv::cygwin_drive_path($gwas_dir);
    die "GWAS directory does not exist: $gwas_dir. Check the path; see --help under 'If automatic spec generation fails'.\n" unless -d $gwas_dir;
    $gwas_dir = normalize_unix_path(abs_path($gwas_dir));
    my $workdir = normalize_unix_path($args{workdir} // script_root_dir());
    my $configs_dir = "$workdir/configs";

    progress_note("Scanning GWAS directory: $gwas_dir");
    my $study_prefix = infer_study_prefix_from_dir($gwas_dir);
    my @raw_files = discover_raw_gwas_candidate_files($gwas_dir);
    my @precomputed_files = discover_precomputed_candidate_files($gwas_dir);
    my @merged_files = discover_merged_candidate_files($gwas_dir);
    progress_note(
        "Found candidate files: raw=" . scalar(@raw_files)
        . ", precomputed=" . scalar(@precomputed_files)
        . ", merged=" . scalar(@merged_files)
    );
    die "No candidate GWAS summary-statistics files found in $gwas_dir. Check the directory and file extensions; see --help under 'If automatic spec generation fails'.\n"
      unless @raw_files || @precomputed_files || @merged_files;

    # A rerun of --gwas-dir commonly contains both original cohort files and
    # our generated differential files. Keep the original cohorts as the source
    # when at least two distinct raw groups are still present; an explicit
    # --spec or --input-merged selects another source intentionally.
    my %raw_group_tags = map { infer_group_tag_from_file($_, $study_prefix) => 1 } @raw_files;
    my $prefer_raw = keys(%raw_group_tags) >= 2 ? 1 : 0;
    progress_note('Original cohort inputs take precedence over generated differential/merged files on this rerun')
        if $prefer_raw && (@precomputed_files || @merged_files);

    if (@precomputed_files && !$prefer_raw) {
        progress_note("Checking precomputed differential GWAS candidates...");
        my ($pre_spec, $pre_path) = infer_precomputed_spec_from_dir(
            gwas_dir                => $gwas_dir,
            workdir                 => $workdir,
            configs_dir             => $configs_dir,
            study_prefix            => $study_prefix,
            project_tag_override    => $args{project_tag_override},
            artifact_stem_override  => $args{artifact_stem_override},
            spec_out                => $args{spec_out},
            files                   => \@precomputed_files,
        );
        return ($pre_spec, $pre_path) if $pre_spec;
    }

    if (@merged_files && !$prefer_raw) {
        progress_note("Checking merged wide GWAS candidates...");
        my ($merged_spec, $merged_path) = infer_merged_spec_from_dir(
            gwas_dir                => $gwas_dir,
            workdir                 => $workdir,
            configs_dir             => $configs_dir,
            study_prefix            => $study_prefix,
            project_tag_override    => $args{project_tag_override},
            artifact_stem_override  => $args{artifact_stem_override},
            spec_out                => $args{spec_out},
            files                   => \@merged_files,
        );
        return ($merged_spec, $merged_path) if $merged_spec;
    }

    my (%groups_by_tag, @detected_files, @skipped_files);
    my (%effect_metric_seen, %format_class_seen);
    my $raw_total = scalar @raw_files;
    my $raw_idx = 0;
    for my $path (@raw_files) {
        $raw_idx++;
        progress_note("Inspecting raw GWAS [$raw_idx/$raw_total]: " . basename($path));
        my $info = eval { inspect_raw_gwas_file($path, $args{raw_column_aliases}) };
        if ($@) {
            chomp(my $err = $@);
            push @skipped_files, { file => basename($path), reason => $err };
            progress_note("Skipped " . basename($path) . ": $err");
            next;
        }

        my $base = lc basename($path);
        my ($accession) = $base =~ /(gcst\d+)/;
        my $label_map = $args{group_label_overrides} || {};
        my $label_override = $label_map->{$base}
            // ($accession ? $label_map->{$accession} : undef);
        my ($tag, $label);
        if (defined $label_override) {
            $label = $label_override;
            my $code = uc($label);
            $code =~ s/\+/_PLUS_/g;
            $code =~ s/[^A-Z0-9_]+/_/g;
            $code =~ s/_+/_/g;
            $code =~ s/^_+|_+$//g;
            $tag = compose_group_tag($study_prefix, $code);
        } else {
            $tag = infer_group_tag_from_file($path, $study_prefix);
            $label = infer_group_label_from_file($path, $tag);
        }
        $groups_by_tag{$tag} ||= {
            tag   => $tag,
            label => $label,
            files => [],
            format_class  => $info->{format_class},
            effect_metric => $info->{effect_metric},
        };
        push @{ $groups_by_tag{$tag}{files} }, basename($path);
        push @detected_files, {
            file             => basename($path),
            inferred_group   => $tag,
            inferred_label   => $label,
            effect_metric    => $info->{effect_metric},
            format_class     => $info->{format_class},
            resolved_columns => $info->{resolved_columns},
        };
        $effect_metric_seen{ $info->{effect_metric} || 'UNKNOWN' }++;
        $format_class_seen{ $info->{format_class} || 'UNKNOWN' }++;
        progress_note(
            "Accepted " . basename($path)
            . " as $tag"
            . " [" . ($info->{format_class} || 'UNKNOWN')
            . "; " . ($info->{effect_metric} || 'UNKNOWN') . "]"
        );
    }

    my @all_groups = sort { $a->{tag} cmp $b->{tag} } values %groups_by_tag;
    my @selection_warnings;
    my @groups = select_compatible_groups(\@all_groups, \@selection_warnings);
    progress_note(
        "Raw GWAS grouping complete: accepted_groups=" . scalar(@all_groups)
        . ", selected_groups=" . scalar(@groups)
        . ", skipped_files=" . scalar(@skipped_files)
    );
    if (@groups < 2) {
        progress_note("Not enough compatible raw groups; retrying precomputed diff detection...");
        my ($pre_spec, $pre_path) = infer_precomputed_spec_from_dir(
            gwas_dir                => $gwas_dir,
            workdir                 => $workdir,
            configs_dir             => $configs_dir,
            study_prefix            => $study_prefix,
            project_tag_override    => $args{project_tag_override},
            artifact_stem_override  => $args{artifact_stem_override},
            spec_out                => $args{spec_out},
            files                   => \@precomputed_files,
        );
        return ($pre_spec, $pre_path) if $pre_spec;
        die "Need at least two valid raw GWAS groups or one valid precomputed diff/stdized table in $gwas_dir. Review the preceding 'Skipped' reasons; see --help under 'If automatic spec generation fails'.\n";
    }

    my $project_tag = safe_name($args{project_tag_override} || infer_project_tag_from_dir($gwas_dir, \@groups));
    my $artifact_stem = safe_name($args{artifact_stem_override} || ($project_tag . '_effects'));

    my @pairs;
    my %prefix_seen;
    for my $i (0 .. $#groups - 1) {
        for my $j ($i + 1 .. $#groups) {
            my $g1 = $groups[$i];
            my $g2 = $groups[$j];
            my $prefix = uc($g1->{label} . '_' . $g2->{label});
            $prefix =~ s/\+/_PLUS_/g;
            $prefix =~ s/[^A-Z0-9_]+/_/g;
            $prefix =~ s/_+/_/g;
            my $base_prefix = $prefix;
            my $suffix = 2;
            while ($prefix_seen{$prefix}) {
                $prefix = $base_prefix . '_' . $suffix++;
            }
            $prefix_seen{$prefix} = 1;
            push @pairs, {
                pair_tag      => $g1->{tag} . '_vs_' . $g2->{tag},
                group1        => $g1->{tag},
                group2        => $g2->{tag},
                group1_label  => $g1->{label},
                group2_label  => $g2->{label},
                prefix        => $prefix,
                label         => $g1->{label} . ' vs ' . $g2->{label},
            };
        }
    }

    my $focus_prefix = $pairs[0]{prefix};
    my @warnings;
    if (keys(%effect_metric_seen) > 1) {
        push @warnings, 'Mixed effect metrics detected across raw GWAS files: '
          . join(', ', sort keys %effect_metric_seen)
          . '. The merge step currently converts OR/odds-ratio inputs to log(OR), but comparisons across mixed source formats should be reviewed carefully.';
    }
    if (keys(%format_class_seen) > 1) {
        push @warnings, 'Mixed raw GWAS schema families detected: '
          . join(', ', sort keys %format_class_seen)
          . '. Auto-generated comparisons may be technically runnable but should be checked for scientific comparability.';
    }
    if (grep { ($_->{label} // '') =~ /^GCST\d+$/i } @groups) {
        push @warnings, 'GCST accession filenames do not identify ancestry or sample overlap. Use --group-label GCST_ID=LABEL (for example EAS or EUR+EAS) when generating the spec, or edit the spec labels after checking study metadata.';
    }
    for my $g1 (@groups) {
        for my $g2 (@groups) {
            next if $g1->{tag} eq $g2->{tag};
            my @members = split /\+/, $g2->{label};
            next unless @members > 1;
            if (grep { uc($_) eq uc($g1->{label}) } @members) {
                push @warnings, "$g1->{label} appears within combined group $g2->{label}; differential tests need a justified correlation (rho), and meta-analysis of overlapping samples would double count participants.";
            }
        }
    }
    push @warnings, @selection_warnings if @selection_warnings;
    progress_note("Warning: $_") for @warnings;
    my $detected_build = detect_reference_build_profile(
        file_paths    => \@raw_files,
        default_build => 'hg38',
    );
    my $spec = {
        source_mode            => 'raw_pgc_vcf_sumstats',
        project_tag            => $project_tag,
        artifact_stem          => $artifact_stem,
        reference_build        => ($detected_build->{build} || 'hg38'),
        input_dir              => $gwas_dir,
        output_dir             => $gwas_dir,
        workdir                => $workdir,
        cygwin_bash            => '/bin/bash',
        threshold              => 0.05,
        keep_remote_plot_data  => 1,
        top_hit_focus_prefix   => $focus_prefix,
        top_hit_signal_thrshd  => '1e-6',
        top_hit_max_loci       => 0,
        top_hit_1kg_maf_filter => 0,
        top_hit_1kg_maf_threshold => 0.01,
        top_hit_dist_bp        => '1e6',
        top_hit_selection_method => 'ld',
        top_hit_ld_r2_threshold => '0.1',
        top_hit_ld_population_rule => 'ANY',
        local_window_bp        => '1e7',
        local_gtf_window_bp    => '2.5e5',
        exclude_local_gtf_tracks => 'META',
        compute_meta           => 0,
        max_eaf_abs_diff       => '',
        include_non_protein_coding_genes_in_local_gtf => 0,
        open_result            => 0,
        clean_oda_input        => 1,
        (ref($args{raw_column_aliases}) eq 'HASH' && keys %{ $args{raw_column_aliases} || {} }
            ? (raw_column_aliases => $args{raw_column_aliases})
            : ()),
        groups                 => [ map { { tag => $_->{tag}, files => $_->{files} } } @groups ],
        pairs                  => \@pairs,
        auto_detect_summary    => {
            generated_from_dir => $gwas_dir,
            detected_files     => \@detected_files,
            skipped_files      => \@skipped_files,
            warnings           => \@warnings,
        },
    };

    my $spec_path = normalize_unix_path($args{spec_out} || "$configs_dir/auto_${artifact_stem}_from_dir.spec.json");
    progress_note(
        "Draft spec ready: groups=" . scalar(@groups)
        . ", pairs=" . scalar(@pairs)
        . ", output=$spec_path"
    );
    return ($spec, $spec_path);
}

sub discover_raw_gwas_candidate_files {
    my ($dir) = @_;
    my $win_dir = cygpath_to_win($dir);
    die "GWAS directory does not exist: $dir\n" unless -d $win_dir;

    opendir(my $dh, $win_dir) or die "Cannot open GWAS directory $win_dir: $!\n";
    my @files;
    while (my $entry = readdir($dh)) {
        next if $entry eq '.' || $entry eq '..';
        my $full = "$win_dir\\$entry";
        next unless -f $full;
        next if $entry =~ /(?:merged_long|diff_effects|\.stdized\b|wide_beta_se_p|excluded_noncoord|sorted\.coord|manifest|merged_plotwide|gnuplot|SAS_top_hits_forest|single_snp\.data|\.gp$|\.html$|\.png$)/i;
        next unless $entry =~ /\.(?:tsv|txt|sumstats|assoc|vcf)(?:\.(?:gz|bgz|bgzip))?$/i
                 || $entry =~ /\.gz$/i
                 || $entry =~ /\.vcf\.tsv\.gz$/i;
        push @files, win_to_cygpath($full);
    }
    closedir $dh;
    return sort @files;
}

sub discover_precomputed_candidate_files {
    my ($dir) = @_;
    my $win_dir = cygpath_to_win($dir);
    die "GWAS directory does not exist: $dir\n" unless -d $win_dir;

    opendir(my $dh, $win_dir) or die "Cannot open GWAS directory $win_dir: $!\n";
    my @files;
    while (my $entry = readdir($dh)) {
        next if $entry eq '.' || $entry eq '..';
        my $full = "$win_dir\\$entry";
        next unless -f $full;
        next if $entry =~ /\.vcf\.tsv\.gz$/i;
        next unless $entry =~ /\.(?:tsv|txt)(?:\.(?:gz|bgz|bgzip))?$/i;
        next if $entry =~ /(?:manifest|excluded_noncoord|sorted\.coord\.tsv\.gz\.tbi|merged_plotwide|gnuplot|SAS_top_hits_forest|single_snp\.data|\.gp$|\.html$|\.png$)/i;
        push @files, win_to_cygpath($full);
    }
    closedir $dh;
    return sort {
        precomputed_priority($a) <=> precomputed_priority($b)
          || $a cmp $b
    } @files;
}

sub discover_merged_candidate_files {
    my ($dir) = @_;
    my $win_dir = cygpath_to_win($dir);
    die "GWAS directory does not exist: $dir\n" unless -d $win_dir;

    opendir(my $dh, $win_dir) or die "Cannot open GWAS directory $win_dir: $!\n";
    my @files;
    while (my $entry = readdir($dh)) {
        next if $entry eq '.' || $entry eq '..';
        my $full = "$win_dir\\$entry";
        next unless -f $full;
        next unless $entry =~ /(?:merged|plus_meta|meta|combined|wide)/i;
        next unless $entry =~ /\.(?:tsv|txt)(?:\.(?:gz|bgz|bgzip))?$/i
                 || $entry =~ /\.gz$/i;
        next if $entry =~ /(?:manifest|merged_plotwide|gnuplot|SAS_top_hits_forest|single_snp\.data|\.gp$|\.html$|\.png$)/i;
        push @files, win_to_cygpath($full);
    }
    closedir $dh;
    return sort @files;
}

sub precomputed_priority {
    my ($path) = @_;
    my $base = lc basename($path);
    return 0 if $base =~ /\.stdized\.tsv\.gz$/;
    return 1 if $base =~ /diff_effects.*\.tsv\.gz$/;
    return 2 if $base =~ /\.tsv\.gz$/;
    return 3;
}

sub inspect_merged_wide_gwas_file {
    my ($path) = @_;
    my $fh = open_text_reader($path);

    my ($header, @cols);
    while (my $line = <$fh>) {
        chomp $line;
        $line =~ s/\r$//;
        next if $line =~ /^##/;
        next if $line =~ /^\s*$/;
        $header = $line;
        @cols = split /\t/, $header, -1;
        last;
    }
    close $fh;
    die "No readable header found in $path\n" unless defined $header;

    my %colset = map { $_ => 1 } @cols;
    for my $required (qw(CHR BP SNP)) {
        my $actual = find_header_actual(\@cols, [$required]);
        die "Required merged-wide column $required not found in $path\n" unless defined $actual;
    }
    my $a1_col = find_header_actual(\@cols, [qw(A1 EA EFFECT_ALLELE ALT)]);
    my $a2_col = find_header_actual(\@cols, [qw(A2 NEA OTHER_ALLELE REF)]);

    my @ordered_group_stems;
    my %group_track;
    for my $col (@cols) {
        next unless $col =~ /^BETA_(.+)$/i;
        my $stem = $1;
        my $se_col = find_header_actual(\@cols, ["SE_$stem"]);
        my $p_col = find_header_actual(\@cols, ["P_$stem"]);
        next unless defined $se_col && defined $p_col;
        my $norm_stem = normalize_merged_track_id($stem);
        next unless length $norm_stem;
        next if exists $group_track{$norm_stem};
        $group_track{$norm_stem} = {
            id       => $norm_stem,
            label    => $stem,
            beta_col => find_header_actual(\@cols, ["BETA_$stem"]),
            se_col   => $se_col,
            p_col    => $p_col,
        };
        push @ordered_group_stems, $norm_stem;
    }
    for my $col (@cols) {
        next unless $col =~ /^(.+)_BETA$/i;
        my $stem = $1;
        my $se_col = find_header_actual(\@cols, ["${stem}_SE"]);
        my $p_col = find_header_actual(\@cols, ["${stem}_P"]);
        next unless defined $se_col && defined $p_col;
        my $norm_stem = normalize_merged_track_id($stem);
        next unless length $norm_stem;
        next if exists $group_track{$norm_stem};
        $group_track{$norm_stem} = {
            id       => $norm_stem,
            label    => $stem,
            beta_col => find_header_actual(\@cols, ["${stem}_BETA"]),
            se_col   => $se_col,
            p_col    => $p_col,
        };
        push @ordered_group_stems, $norm_stem;
    }

    my @group_tracks = map { $group_track{$_} } @ordered_group_stems;
    die "Could not identify at least two cohort-level BETA/SE/P track blocks in $path\n"
      unless @group_tracks >= 2;

    my %group_source_cols = map {
        $_->{beta_col} => 1,
        $_->{se_col}   => 1,
        $_->{p_col}    => 1,
    } @group_tracks;
    my @extra_tracks;
    my %seen_extra;
    for my $col (@cols) {
        next if $group_source_cols{$col};
        my ($stem, $z_col, $p_col);
        if ($col =~ /^WEIGHTED_Z_(.+)$/i) {
            $stem = $1;
            $z_col = find_header_actual(\@cols, ["WEIGHTED_Z_$stem"]);
            $p_col = find_header_actual(\@cols, ["PR_$stem", "PWZ_$stem", "P_$stem", "${stem}_P"]);
        }
        elsif ($col =~ /^(.+)_Z$/i) {
            $stem = $1;
            $z_col = find_header_actual(\@cols, ["${stem}_Z"]);
            $p_col = find_header_actual(\@cols, ["${stem}_P", "P_$stem"]);
        }
        next unless defined $stem && defined $z_col && defined $p_col;
        my $norm_id = normalize_merged_track_id($stem);
        next unless length $norm_id;
        next if $group_track{$norm_id};
        next if $seen_extra{$norm_id}++;
        push @extra_tracks, {
            id       => $norm_id,
            label    => $stem,
            p_col    => $p_col,
            z_col    => $z_col,
            beta_col => find_header_actual(\@cols, ["BETA_$stem", "${stem}_BETA", "BETAR_$stem", "${stem}_BETA"]),
            se_col   => find_header_actual(\@cols, ["SE_$stem", "${stem}_SE"]),
        };
    }

    return {
        header       => $header,
        cols         => \@cols,
        chr_col      => find_header_actual(\@cols, [qw(CHR chromosome chrom)]),
        bp_col       => find_header_actual(\@cols, [qw(BP POS position)]),
        snp_col      => find_header_actual(\@cols, [qw(SNP rsid marker id)]),
        a1_col       => $a1_col,
        a2_col       => $a2_col,
        group_tracks => \@group_tracks,
        extra_tracks => \@extra_tracks,
    };
}

sub infer_merged_spec_from_dir {
    my (%args) = @_;
    my @files = @{ $args{files} || [] };
    my @candidates;
    my $total = scalar @files;
    my $idx = 0;
    for my $path (@files) {
        $idx++;
        progress_note("Inspecting merged-wide GWAS [$idx/$total]: " . basename($path));
        my $info = eval { inspect_merged_wide_gwas_file($path) };
        if ($@) {
            chomp(my $err = $@);
            progress_note("Skipped merged-wide candidate " . basename($path) . ": $err");
            next;
        }
        push @candidates, { path => $path, %{$info} };
        progress_note(
            "Accepted merged-wide candidate " . basename($path)
            . " with cohort_tracks=" . scalar(@{ $info->{group_tracks} || [] })
            . " and extra_tracks=" . scalar(@{ $info->{extra_tracks} || [] })
        );
    }
    return undef unless @candidates;

    @candidates = sort {
        scalar(@{ $b->{group_tracks} || [] }) <=> scalar(@{ $a->{group_tracks} || [] })
        || scalar(@{ $b->{extra_tracks} || [] }) <=> scalar(@{ $a->{extra_tracks} || [] })
        || length($b->{path}) <=> length($a->{path})
    } @candidates;
    my $best = $candidates[0];

    my @pairs = build_pairs_from_group_track_labels(
        $best->{group_tracks},
        $args{study_prefix},
    );
    die "Could not infer at least one cohort comparison from merged wide file $best->{path}\n"
      unless @pairs;

    my $project_tag = safe_name($args{project_tag_override} || infer_project_tag_from_dir($args{gwas_dir}, []));
    my $artifact_stem = safe_name($args{artifact_stem_override} || ($project_tag . '_merged'));
    my $detected_build = detect_reference_build_profile(
        file_paths    => [ $best->{path} ],
        header_lines  => [ $best->{header} ],
        default_build => 'hg38',
    );
    my $spec = {
        source_mode           => 'merged_gwas_table',
        project_tag           => $project_tag,
        artifact_stem         => $artifact_stem,
        reference_build       => ($detected_build->{build} || 'hg38'),
        input_dir             => $args{gwas_dir},
        output_dir            => $args{gwas_dir},
        workdir               => $args{workdir},
        cygwin_bash           => '/bin/bash',
        threshold             => 0.05,
        keep_remote_plot_data => 1,
        top_hit_focus_prefix  => $pairs[0]{prefix},
        top_hit_signal_thrshd => '1e-6',
        top_hit_max_loci      => 0,
        top_hit_1kg_maf_filter => 0,
        top_hit_1kg_maf_threshold => 0.01,
        top_hit_dist_bp       => '1e6',
        top_hit_selection_method => 'ld',
        top_hit_ld_r2_threshold => '0.1',
        top_hit_ld_population_rule => 'ANY',
        local_window_bp       => '1e7',
        local_gtf_window_bp   => '2.5e5',
        exclude_local_gtf_tracks => 'META',
        include_non_protein_coding_genes_in_local_gtf => 0,
        open_result           => 0,
        clean_oda_input       => 1,
        input_merged          => $best->{path},
        merged_base_cols      => {
            chr => $best->{chr_col},
            bp  => $best->{bp_col},
            snp => $best->{snp_col},
            a1  => $best->{a1_col},
            a2  => $best->{a2_col},
        },
        merged_group_tracks   => $best->{group_tracks},
        merged_extra_tracks   => $best->{extra_tracks},
        extra_tracks          => [
            map {
                +{
                    id      => $_->{id},
                    label   => normalize_merged_track_label($_->{label}),
                    kind    => 'extra',
                    pvar    => $_->{id} . '_P',
                    zvar    => $_->{id} . '_Z',
                    betavar => (defined($_->{beta_col}) && length($_->{beta_col}) ? $_->{id} . '_BETA' : ''),
                    sevar   => (defined($_->{se_col}) && length($_->{se_col}) ? $_->{id} . '_SE' : ''),
                }
            } @{ $best->{extra_tracks} || [] }
        ],
        pairs                 => \@pairs,
        auto_detect_summary   => {
            generated_from_dir => $args{gwas_dir},
            selected_file      => basename($best->{path}),
            selected_mode      => 'merged_gwas_table',
            cohort_tracks      => [ map { $_->{label} } @{ $best->{group_tracks} || [] } ],
            extra_tracks       => [ map { $_->{label} } @{ $best->{extra_tracks} || [] } ],
        },
    };
    my $spec_path = normalize_unix_path($args{spec_out} || "$args{configs_dir}/auto_${artifact_stem}_from_dir.spec.json");
    progress_note(
        "Selected merged-wide GWAS source: " . basename($best->{path})
        . "; pairs=" . scalar(@pairs)
        . ", output=$spec_path"
    );
    return ($spec, $spec_path);
}

sub build_pairs_from_group_track_labels {
    my ($tracks, $study_prefix) = @_;
    my @tracks = @{ $tracks || [] };
    my @pairs;
    my %prefix_seen;
    for my $i (0 .. $#tracks - 1) {
        for my $j ($i + 1 .. $#tracks) {
            my $g1 = $tracks[$i];
            my $g2 = $tracks[$j];
            next unless ref($g1) eq 'HASH' && ref($g2) eq 'HASH';
            my $group1_code = normalize_merged_track_id($g1->{label});
            my $group2_code = normalize_merged_track_id($g2->{label});
            next unless length($group1_code) && length($group2_code);
            my $group1_tag = compose_group_tag($study_prefix, $group1_code);
            my $group2_tag = compose_group_tag($study_prefix, $group2_code);
            my $group1_label = normalize_merged_track_label($g1->{label});
            my $group2_label = normalize_merged_track_label($g2->{label});
            my $prefix = uc(safe_name($group1_label) . '_' . safe_name($group2_label));
            my $base = $prefix;
            my $suffix = 2;
            while ($prefix_seen{$prefix}) {
                $prefix = $base . '_' . $suffix++;
            }
            $prefix_seen{$prefix} = 1;
            push @pairs, {
                pair_tag      => $group1_tag . '_vs_' . $group2_tag,
                group1        => $group1_tag,
                group2        => $group2_tag,
                group1_label  => $group1_label,
                group2_label  => $group2_label,
                prefix        => $prefix,
                label         => $group1_label . ' vs ' . $group2_label,
                source_group1 => $g1->{id},
                source_group2 => $g2->{id},
            };
        }
    }
    return @pairs;
}

sub normalize_merged_track_id {
    my ($value) = @_;
    $value = '' unless defined $value;
    $value =~ s/^\s+|\s+$//g;
    $value =~ s/[^A-Za-z0-9]+/_/g;
    $value =~ s/^_+|_+$//g;
    return uc($value);
}

sub normalize_merged_track_label {
    my ($value) = @_;
    $value = '' unless defined $value;
    $value =~ s/^\s+|\s+$//g;
    $value =~ s/\s+/ /g;
    $value =~ s/^meta$/Meta/i;
    return $value;
}

sub inspect_raw_gwas_file {
    my ($path, $alias_overrides) = @_;
    my $fh = open_text_reader($path);

    my ($header, @cols);
    while (my $line = <$fh>) {
        chomp $line;
        $line =~ s/\r$//;
        next if $line =~ /^##/;
        next if $line =~ /^\s*$/;
        $header = $line;
        @cols = split /\t/, $header, -1;
        last;
    }
    close $fh;

    die "No readable header found in $path\n" unless defined $header;
    my $data_rows = count_data_rows($path, 1);
    die "No data rows found after header in $path\n" unless $data_rows > 0;
    my %idx = map { $cols[$_] => $_ } 0 .. $#cols;
    my %resolved = resolve_header_aliases_local(\@cols, \%idx, $path, $header, $alias_overrides);
    my @notes = map {
        my $actual = exists $resolved{$_} ? $cols[ $resolved{$_} ] : 'NA';
        $_ . '=' . $actual;
    } qw(CHROM ID POS A1 A2 BETA SE PVAL FCAS FCON IMPINFO NCAS NCON NEFF);
    my $beta_actual = $cols[ $resolved{BETA} ] // '';
    my $beta_norm = normalize_header_local($beta_actual);
    my $effect_metric = ($beta_norm eq 'OR' || $beta_norm eq 'ODDSRATIO') ? 'LOG_OR_FROM_OR' : 'BETA_LIKE';
    my $format_class = infer_raw_format_class(\@cols, $path);

    return {
        header           => $header,
        effect_metric    => $effect_metric,
        format_class     => $format_class,
        data_rows        => $data_rows,
        resolved_columns => \@notes,
    };
}

sub count_data_rows {
    my ($path, $limit) = @_;
    $limit ||= 1;
    my $fh = open_text_reader($path);
    my $header_seen = 0;
    my $rows = 0;
    while (my $line = <$fh>) {
        chomp $line;
        $line =~ s/\r$//;
        next if $line =~ /^##/;
        next if $line =~ /^\s*$/;
        if (!$header_seen) {
            $header_seen = 1;
            next;
        }
        $rows++;
        last if $rows >= $limit;
    }
    close $fh;
    return $rows;
}

sub infer_raw_format_class {
    return DiffGWASRawSchema::infer_raw_format_class(@_);
}

sub inspect_precomputed_diff_file {
    my ($path) = @_;
    my $fh = open_text_reader($path);

    my ($header, @cols);
    while (my $line = <$fh>) {
        chomp $line;
        $line =~ s/\r$//;
        next if $line =~ /^##/;
        next if $line =~ /^\s*$/;
        if (!defined $header) {
            $header = $line;
            @cols = split /\t/, $header, -1;
            last;
        }
    }
    close $fh;
    die "No readable header found in $path\n" unless defined $header;
    my $pair_col = find_header_actual(\@cols, [qw(PAIR_TAG PAIRTAG COMPARISON COMPARE_TAG)]);
    die "PAIR_TAG column not found in $path\n" unless defined $pair_col;

    my @sample_pair_tags;
    my %seen_pair;
    $fh = open_text_reader($path);
    my $header_seen = 0;
    while (my $line = <$fh>) {
        chomp $line;
        $line =~ s/\r$//;
        next if $line =~ /^##/;
        next if $line =~ /^\s*$/;
        if (!$header_seen) {
            $header_seen = 1;
            next;
        }
        my @v = split /\t/, $line, -1;
        my %idx = map { $cols[$_] => $_ } 0 .. $#cols;
        my $tag = $v[$idx{$pair_col}] // '';
        if (length $tag && !$seen_pair{$tag}++) {
            push @sample_pair_tags, $tag;
            last if @sample_pair_tags >= 50;
        }
    }
    close $fh;
    my @required = qw(CHR BP A1 A2 SNP PAIR_TAG DIFF_BETA DIFF_SE DIFF_P);
    my @std_extra = qw(STD_DIFF_Z STD_DIFF_P);

    for my $need (@required) {
        my $actual = find_header_actual(\@cols, [$need]);
        die "Required column $need not found in $path\n" unless defined $actual;
    }
    my @side_stems = detect_precomputed_side_stems(\@cols);
    die "Could not identify the two compared GWAS stems in $path\n" unless @side_stems == 2;
    for my $stem (@side_stems) {
        for my $suffix (qw(BETA SE P)) {
            my $actual = find_header_actual(\@cols, [$stem . '_' . $suffix]);
            die "Required column ${stem}_${suffix} not found in $path\n" unless defined $actual;
        }
    }
    my $has_std = 1;
    for my $need (@std_extra) {
        my $actual = find_header_actual(\@cols, [$need]);
        $has_std = 0 unless defined $actual;
    }
    my $has_diff_z = find_header_actual(\@cols, [qw(DIFF_Z DIFFZ)]) ? 1 : 0;
    my $mode = $has_std ? 'precomputed_diff_stdized' : ($has_diff_z ? 'precomputed_diff' : '');
    die "Could not classify precomputed diff file $path as diff or stdized\n" unless $mode;

    return {
        mode           => $mode,
        header         => $header,
        sample_pairs   => \@sample_pair_tags,
        side_stems     => \@side_stems,
    };
}

sub detect_precomputed_side_stems {
    my ($cols) = @_;
    my %stem_ok;
    for my $col (@{$cols}) {
        next unless $col =~ /^(.+)_BETA$/;
        my $stem = $1;
        next if $stem =~ /^(?:DIFF|STD_DIFF|ORIG_DIFF)$/;
        $stem_ok{$stem}{BETA} = 1;
    }
    for my $col (@{$cols}) {
        for my $suffix (qw(SE P)) {
            if ($col =~ /^(.+)_\Q$suffix\E$/) {
                my $stem = $1;
                $stem_ok{$stem}{$suffix} = 1 if exists $stem_ok{$stem};
            }
        }
    }
    my @stems = grep { $stem_ok{$_}{BETA} && $stem_ok{$_}{SE} && $stem_ok{$_}{P} } sort keys %stem_ok;
    return @stems[0,1] if @stems >= 2;
    return;
}

sub open_text_reader {
    my ($path) = @_;
    my $win = cygpath_to_win($path);
    if ($win =~ /\.gz$/i || $win =~ /\.bgz$/i || $win =~ /\.bgzip$/i) {
        my $src = $win;
        my $fh;
        my $gzip = external_gzip_path();
        if ($gzip && open($fh, '-|', $gzip, '-dc', $src)) {
            return $fh;
        }
        $fh = IO::Uncompress::Gunzip->new($win)
          or die "Cannot open gzip input $win: $GunzipError\n";
        return $fh;
    }
    open my $fh, '<', $win or die "Cannot read $win: $!\n";
    return $fh;
}

sub external_gzip_path {
    return $EXTERNAL_GZIP if length $EXTERNAL_GZIP;
    my @candidates = grep { length } map {
        my $x = $_;
        $x =~ s/[\r\n]+$//;
        $x;
    } qx(which gzip 2>/dev/null);
    for my $cand (@candidates) {
        next unless -x $cand;
        $EXTERNAL_GZIP = $cand;
        last;
    }
    return $EXTERNAL_GZIP;
}

sub resolve_header_aliases_local {
    my ($cols, $idx, $source_file, $header, $alias_overrides) = @_;
    return resolve_raw_header_aliases(
        cols            => $cols,
        idx             => $idx,
        source_file     => $source_file,
        header          => $header,
        alias_overrides => $alias_overrides,
    );
}

sub normalize_header_local {
    return normalize_header_name(@_);
}

sub find_header_actual {
    my ($cols, $aliases) = @_;
    my %norm_to_actual;
    for my $col (@{$cols}) {
        $norm_to_actual{ normalize_header_local($col) } ||= $col;
    }
    for my $alias (@{$aliases || []}) {
        my $norm = normalize_header_local($alias);
        return $norm_to_actual{$norm} if exists $norm_to_actual{$norm};
    }
    return undef;
}

sub infer_precomputed_spec_from_dir {
    my (%args) = @_;
    my @files = @{ $args{files} || [] };
    my @candidates;
    my $total = scalar @files;
    my $idx = 0;
    for my $path (@files) {
        $idx++;
        progress_note("Inspecting precomputed GWAS [$idx/$total]: " . basename($path));
        my $info = eval { inspect_precomputed_diff_file($path) };
        if ($@) {
            chomp(my $err = $@);
            progress_note("Skipped precomputed candidate " . basename($path) . ": $err");
            next;
        }
        push @candidates, { path => $path, %{$info} };
        progress_note(
            "Accepted precomputed candidate " . basename($path)
            . " as " . $info->{mode}
        );
    }
    return undef unless @candidates;

    @candidates = sort {
        ($b->{mode} eq 'precomputed_diff_stdized' ? 1 : 0) <=> ($a->{mode} eq 'precomputed_diff_stdized' ? 1 : 0)
        || length($b->{path}) <=> length($a->{path})
    } @candidates;
    my $best = $candidates[0];

    my @pairs = build_pairs_from_pair_tags($best->{sample_pairs}, $args{study_prefix});
    die "Could not infer pair definitions from precomputed file $best->{path}\n" unless @pairs;
    my @prefixes = map { $_->{prefix} } @pairs;

    my $project_tag = safe_name($args{project_tag_override} || infer_project_tag_from_dir($args{gwas_dir}, []));
    my $artifact_stem = safe_name($args{artifact_stem_override} || ($project_tag . '_effects'));
    my $detected_build = detect_reference_build_profile(
        file_paths    => [ map { $_->{path} } @candidates ],
        header_lines  => [ map { $_->{header} } @candidates ],
        default_build => 'hg38',
    );
    my $spec = {
        source_mode           => $best->{mode},
        project_tag           => $project_tag,
        artifact_stem         => $artifact_stem,
        reference_build       => ($detected_build->{build} || 'hg38'),
        input_dir             => $args{gwas_dir},
        output_dir            => $args{gwas_dir},
        workdir               => $args{workdir},
        cygwin_bash           => '/bin/bash',
        threshold             => 0.05,
        keep_remote_plot_data => 1,
        top_hit_focus_prefix  => $prefixes[0],
        top_hit_signal_thrshd => '1e-6',
        top_hit_max_loci      => 0,
        top_hit_1kg_maf_filter => 0,
        top_hit_1kg_maf_threshold => 0.01,
        top_hit_dist_bp       => '1e6',
        top_hit_selection_method => 'ld',
        top_hit_ld_r2_threshold => '0.1',
        top_hit_ld_population_rule => 'ANY',
        local_window_bp       => '1e7',
        local_gtf_window_bp   => '2.5e5',
        exclude_local_gtf_tracks => 'META',
        include_non_protein_coding_genes_in_local_gtf => 0,
        open_result           => 0,
        clean_oda_input       => 1,
        pair_col              => 'PAIR_TAG',
        base_cols             => [ qw(CHR BP A1 A2 SNP) ],
        value_fields          => [
            map(($_ . '_BETA'), @{ $best->{side_stems} }),
            'DIFF_BETA',
            map(($_ . '_SE'), @{ $best->{side_stems} }),
            'DIFF_SE',
            map(($_ . '_P'), @{ $best->{side_stems} }),
            'DIFF_P',
            ($best->{mode} eq 'precomputed_diff_stdized' ? ('STD_DIFF_Z', 'STD_DIFF_P') : ()),
        ],
        filter_fields         => [
            map(($_ . '_P'), @{ $best->{side_stems} }),
            'DIFF_P',
            ($best->{mode} eq 'precomputed_diff_stdized' ? ('STD_DIFF_P') : ()),
        ],
        pairs                 => \@pairs,
        ($best->{mode} eq 'precomputed_diff_stdized'
            ? (input_stdized => $best->{path})
            : (input_diff => $best->{path})),
        auto_detect_summary   => {
            generated_from_dir => $args{gwas_dir},
            selected_file      => basename($best->{path}),
            selected_mode      => $best->{mode},
            sample_pair_tags   => $best->{sample_pairs},
            side_stems         => $best->{side_stems},
        },
    };
    my $spec_path = normalize_unix_path($args{spec_out} || "$args{configs_dir}/auto_${artifact_stem}_from_dir.spec.json");
    progress_note(
        "Selected precomputed diff source: " . basename($best->{path})
        . " (" . $best->{mode} . "); pairs=" . scalar(@pairs)
        . ", output=$spec_path"
    );
    return ($spec, $spec_path);
}

sub progress_note {
    my ($msg) = @_;
    my $stamp = strftime('%Y-%m-%d %H:%M:%S', localtime);
    print STDERR "[auto_prepare_and_run_diff_gwas $stamp] $msg\n";
}

sub verify_diff_gwas_deps {
    my ($deps_dir) = @_;
    my @required = (
        'DiffGWASConfig.pm',
        'merge_pgc_vcf_sumstats_long.pl',
        'convert_merged_gwas_to_plotwide.pl',
        'diff_pairwise_gwas.pl',
        'standardize_diff_gwas_zscore.pl',
        'extract_significant_diff_gwas.pl',
        'extract_single_snp_wide_diff_gwas.pl',
        'emit_diff_gwas_runner_env.pl',
        'generate_sas_wide_import_include.pl',
        'render_sas_template.pl',
        'sort_long_gwas_by_coord.sh',
        'run_sas_oda_manhattan4diffgwas_download_png.sh',
        'run_sas_oda_manhattan4diffgwas_uncompressed_download_png.sh',
        'run_sas_oda_local_top_hits_manhattan_download_png.sh',
        'run_sas_oda_local_top_hits_with_gtf_download_html.sh',
        'run_sas_oda_single_snp_with_gtf_download_html.sh',
        'SAS_ODA_Runner.pm',
        'run_sas_oda_manhattan4diffgwas.sas',
        'run_sas_oda_manhattan4diffgwas_uncompressed.sas',
        'run_sas_oda_local_top_hits_manhattan.sas',
        'run_sas_oda_local_top_hits_with_gtf.sas',
        'get_top_signal_with_ld.sas',
        'QueryLD_SNPs_at_Haploreg4.sas',
        'run_sas_oda_single_snp_with_gtf.sas',
        'Manhattan4DiffGWASs_png.sas',
        'Lattice_gscatter_over_bed_track.sas',
    );
    die "Required dependency directory not found: $deps_dir\n"
      unless -d cygpath_to_win($deps_dir);
    my @missing;
    for my $rel (@required) {
        next unless defined $rel && length $rel;
        my $path = normalize_unix_path(File::Spec->catfile($deps_dir, $rel));
        push @missing, $rel unless -e cygpath_to_win($path);
    }
    my $oda_helper = resolve_oda_helper_unix(script_root_dir());
    push @missing, 'run_sas_codes_or_script_in_ODA.pl'
      unless defined $oda_helper && length $oda_helper && -e cygpath_to_win($oda_helper);
    return if @missing == 0;
    die "Missing required DiffGWASDeps files under $deps_dir:\n  - "
      . join("\n  - ", @missing)
      . "\nPlease restore the missing files before running auto_prepare_and_run_diff_gwas.pl\n";
}

sub build_pairs_from_pair_tags {
    my ($pair_tags, $study_prefix) = @_;
    my @pairs;
    my %prefix_seen;
    for my $pair_tag (@{ $pair_tags || [] }) {
        my ($g1, $g2) = parse_pair_tag($pair_tag);
        next unless length $g1 && length $g2;
        my $code1 = infer_group_code_from_text($g1);
        my $code2 = infer_group_code_from_text($g2);
        my $tag1 = compose_group_tag($study_prefix, $code1);
        my $tag2 = compose_group_tag($study_prefix, $code2);
        my $label1 = expand_group_code($code1);
        my $label2 = expand_group_code($code2);
        my $prefix = uc(safe_name($label1) . '_' . safe_name($label2));
        my $base = $prefix;
        my $suffix = 2;
        while ($prefix_seen{$prefix}) {
            $prefix = $base . '_' . $suffix++;
        }
        $prefix_seen{$prefix} = 1;
        push @pairs, {
            pair_tag     => $pair_tag,
            group1       => $tag1,
            group2       => $tag2,
            group1_label => $label1,
            group2_label => $label2,
            prefix       => $prefix,
            label        => $label1 . ' vs ' . $label2,
        };
    }
    return @pairs;
}

sub parse_pair_tag {
    my ($tag) = @_;
    return ('','') unless defined $tag && length $tag;
    if ($tag =~ /(.+?)_vs_(.+)/i) {
        return ($1, $2);
    }
    my @parts = split /[|:\/-]+/, $tag;
    return @parts >= 2 ? ($parts[0], $parts[1]) : ('','');
}

sub infer_group_tag_from_file {
    my ($path, $study_prefix) = @_;
    my $base = lc basename($path);
    my $code = infer_group_code_from_text($base);
    return compose_group_tag($study_prefix, $code);
}

sub infer_group_label_from_file {
    my ($path, $tag) = @_;
    my $base = lc basename($path);
    my $code = infer_group_code_from_text($base);
    return expand_group_code($code) || ($tag =~ s/^GWAS_//r);
}

sub infer_group_code_from_text {
    my ($text) = @_;
    # Preserve combined ancestry labels before the single-ancestry rules below.
    return 'EUR_PLUS_EAS' if $text =~ /(?:^|[^a-z0-9])eur(?:[_+.-]*plus|\+)[_+.-]*eas(?:[^a-z0-9]|$)/i;
    my @rules = (
        [ qr/female/, 'FEMALE' ],
        [ qr/\bfem\b|_fem_|female/, 'FEMALE' ],
        [ qr/\bmal\b|_mal_|male/, 'MALE' ],
        [ qr/afram|african|afr\b/, 'AFR' ],
        [ qr/(?:^|[^a-z0-9])eas(?:[^a-z0-9]|$)|eastasian/, 'EAS' ],
        [ qr/asian|eastasian|asn\b/, 'ASN' ],
        [ qr/european|eur\b/, 'EUR' ],
        [ qr/latino|latam|lat\b|amr\b/, 'LAT' ],
        [ qr/primary/, 'PRIMARY' ],
        [ qr/core/, 'CORE' ],
        [ qr/allsex|all_sex|bothsex|combined/, 'ALL' ],
        [ qr/ukbb/, 'UKBB' ],
    );
    for my $rule (@rules) {
        return $rule->[1] if $text =~ $rule->[0];
    }
    my $stem = $text;
    $stem =~ s/\.(?:tsv|txt|sumstats|assoc|vcf)(?:\.(?:gz|bgz|bgzip))?$//i;
    $stem =~ s/\.vcf$//i;
    my @tokens = grep { length && $_ !~ /^(?:pgc\d*|scz|wave\d+|public|autosome|chr\d+|v\d+|tsv|txt|gz|vcf)$/i }
      split /[^A-Za-z0-9]+/, $stem;
    my $token = @tokens ? uc($tokens[0]) : 'GROUP';
    $token =~ s/[^A-Z0-9]+/_/g;
    return $token;
}

sub expand_group_code {
    my ($code) = @_;
    my %map = (
        AFR     => 'AFR',
        ASN     => 'ASN',
        EAS     => 'EAS',
        EUR     => 'EUR',
        EUR_PLUS_EAS => 'EUR+EAS',
        LAT     => 'LAT',
        FEMALE  => 'Female',
        MALE    => 'Male',
        ALL     => 'All',
        PRIMARY => 'Primary',
        CORE    => 'Core',
    );
    return $map{$code} || $code;
}

sub infer_project_tag_from_dir {
    my ($dir, $groups) = @_;
    my $base = basename($dir);
    return safe_name($base . '_diff');
}

sub select_compatible_groups {
    my ($groups, $warnings) = @_;
    my @groups = @{ $groups || [] };
    return @groups unless @groups >= 2;

    my %by_signature;
    for my $g (@groups) {
        my $sig = join('|', ($g->{format_class} // 'UNKNOWN'), ($g->{effect_metric} // 'UNKNOWN'));
        push @{ $by_signature{$sig} }, $g;
    }
    my @sigs = sort {
        scalar(@{ $by_signature{$b} }) <=> scalar(@{ $by_signature{$a} })
          || $a cmp $b
    } keys %by_signature;
    return @groups if @sigs <= 1;

    my $best_sig = $sigs[0];
    my @best = @{ $by_signature{$best_sig} };
    if (@best >= 2 && @best < @groups) {
        push @{ $warnings || [] },
          'Auto-selection restricted the raw GWAS set to the compatible subgroup '
          . join(', ', map { $_->{tag} } @best)
          . " because the directory mixed multiple schema/effect families. Selected signature: $best_sig.";
        return @best;
    }
    return @groups;
}

sub infer_study_prefix_from_dir {
    my ($dir) = @_;
    my $base = lc basename($dir);
    return 'SCZ_W3' if $base =~ /scz/ && $base =~ /ancestry|sex/;
    return 'GWAS';
}

sub compose_group_tag {
    my ($study_prefix, $code) = @_;
    $study_prefix ||= 'GWAS';
    $code ||= 'GROUP';
    return $study_prefix . '_' . $code;
}

sub win_to_cygpath {
    my ($path) = @_;
    return '' unless defined $path;
    return normalize_unix_path($path) if $path =~ m{^/mnt/};
    if ($path =~ /^([A-Za-z]):[\\\/]?(.*)$/) {
        my ($drive, $rest) = (lc($1), $2 // '');
        $rest =~ s{\\}{/}g;
        return "/mnt/$drive/$rest";
    }
    return normalize_unix_path($path);
}

sub build_pair_info {
    my ($pairs) = @_;
    die "pairs must be a non-empty array\n" unless ref($pairs) eq 'ARRAY' && @{$pairs};
    my (%prefix_seen, %pair_map, %group_rep);
    my (@prefix_order, @labels, @gtf_labels, @pair_defs);
    for my $pair (@{$pairs}) {
        die "Each pair must be an object\n" unless ref($pair) eq 'HASH';
        my $pair_tag = $pair->{pair_tag} // '';
        my $group1 = $pair->{group1} // '';
        my $group2 = $pair->{group2} // '';
        my $prefix = $pair->{prefix} // '';
        my $label = $pair->{label} // $prefix;
        my $group1_label = $pair->{group1_label};
        my $group2_label = $pair->{group2_label};
        $group1_label = infer_group_label($group1) unless defined $group1_label && length $group1_label;
        $group2_label = infer_group_label($group2) unless defined $group2_label && length $group2_label;
        die "pair_tag/group1/group2/prefix are required for each pair\n"
          unless length $pair_tag && length $group1 && length $group2 && length $prefix;
        die "Duplicate prefix in pairs: $prefix\n" if $prefix_seen{$prefix}++;
        $pair_map{$pair_tag} = $prefix;
        push @prefix_order, $prefix;
        push @labels, $label;
        my $gtf = $pair->{gtf_label};
        $gtf = $label unless defined $gtf && length $gtf;
        $gtf =~ s/\s+/_/g;
        push @gtf_labels, $gtf;
        push @pair_defs, {
            %{$pair},
            group1_label => $group1_label,
            group2_label => $group2_label,
        };
        $group_rep{$group1} ||= {
            pvar  => "${prefix}_GROUP1_P",
            betavar => "${prefix}_GROUP1_BETA",
            zvar  => "${prefix}_GROUP1_Z",
            frq_a_var => "${prefix}_GROUP1_FRQ_A",
            frq_u_var => "${prefix}_GROUP1_FRQ_U",
            label => $group1_label,
        };
        $group_rep{$group2} ||= {
            pvar  => "${prefix}_GROUP2_P",
            betavar => "${prefix}_GROUP2_BETA",
            zvar  => "${prefix}_GROUP2_Z",
            frq_a_var => "${prefix}_GROUP2_FRQ_A",
            frq_u_var => "${prefix}_GROUP2_FRQ_U",
            label => $group2_label,
        };
    }
    return {
        pair_map     => \%pair_map,
        prefix_order => \@prefix_order,
        labels       => \@labels,
        gtf_labels   => \@gtf_labels,
        pair_defs    => \@pair_defs,
        group_rep    => \%group_rep,
    };
}

sub parse_display_gwas_list {
    my ($raw) = @_;
    return () unless defined $raw && length $raw;
    my @tokens;
    my $buffer = '';
    my ($in_regex, $escaped) = (0, 0);
    for my $char (split //, $raw) {
        if ($in_regex) {
            $buffer .= $char;
            if ($escaped) {
                $escaped = 0;
            }
            elsif ($char eq '\\') {
                $escaped = 1;
            }
            elsif ($char eq '/') {
                $in_regex = 0;
            }
            next;
        }
        if ($char eq '/' && $buffer !~ /\S/) {
            $buffer .= $char;
            $in_regex = 1;
            next;
        }
        if ($char =~ /[,;|]/) {
            $buffer =~ s/^\s+|\s+$//g;
            push @tokens, $buffer if length $buffer;
            $buffer = '';
            next;
        }
        $buffer .= $char;
    }
    die "Unterminated track-list regular expression in '$raw'\n" if $in_regex;
    $buffer =~ s/^\s+|\s+$//g;
    push @tokens, $buffer if length $buffer;
    return @tokens;
}

sub normalize_display_gwas_token {
    my ($token) = @_;
    $token = '' unless defined $token;
    $token =~ s/^\s+|\s+$//g;
    $token =~ s/[[:space:]]+/_/g;
    $token = safe_name($token);
    return uc($token);
}

sub add_display_track_aliases {
    my ($lookup, $entry, @aliases) = @_;
    for my $alias (@aliases) {
        next unless defined $alias && length $alias;
        my $norm = normalize_display_gwas_token($alias);
        next unless length $norm;
        $lookup->{$norm} ||= $entry;
    }
}

sub build_display_track_catalog {
    my ($pair_info, $spec) = @_;
    my @catalog;
    my %lookup;
    my @prefixes = @{ $pair_info->{prefix_order} || [] };
    my @labels = @{ $pair_info->{labels} || [] };
    my @gtf_labels = @{ $pair_info->{gtf_labels} || [] };
    my $differential_p_mode = lc(
        cfg_or($spec || {}, 'manhattan_differential_p_mode', 'raw')
    );
    my $differential_p_suffix = $differential_p_mode eq 'standardized'
        ? '_STD_P'
        : '_DIFF_P';
    my $differential_p_label = $differential_p_mode eq 'standardized'
        ? ' standardized differential P'
        : ' raw differential P';
    my $show_standardized_p = cfg_or($spec || {}, 'standardized_p_tracks', 0) ? 1 : 0;

    for my $i (0 .. $#prefixes) {
        my $prefix = $prefixes[$i];
        my $label = $labels[$i] // $prefix;
        my $gtf_label = $gtf_labels[$i] // safe_name($label);
        my $entry = {
            id => $prefix,
            kind => 'std', # Internal differential-track tag.
            prefix => $prefix,
            pvar => $prefix . '_DIFF_P',
            manhattan_pvar => $prefix . $differential_p_suffix,
            zvar => $prefix . '_STD_Z',
            betavar => '',
            manhattan_label => $label . $differential_p_label,
            gtf_label => $gtf_label,
        };
        push @catalog, $entry;
        add_display_track_aliases(
            \%lookup,
            $entry,
            $entry->{id},
            $prefix . '_DIFF',
            $prefix . '_DIFF_P',
            $prefix . '_STD',
            ($show_standardized_p && $differential_p_mode eq 'raw' ? () : ($prefix . '_STD_P')),
            $prefix . '_STD_Z',
            $label,
            $label . ' diff',
            $label . ' standardized diff',
            $gtf_label,
        );
        if ($show_standardized_p && $differential_p_mode eq 'raw') {
            my $standardized_entry = {
                id => $prefix . '_STD_P',
                kind => 'standardized_p',
                prefix => $prefix,
                pvar => $prefix . '_STD_P',
                manhattan_pvar => $prefix . '_STD_P',
                zvar => $prefix . '_STD_Z',
                betavar => '',
                manhattan_label => $label . ' standardized differential P',
                gtf_label => safe_name($gtf_label . '_standardized_P'),
            };
            push @catalog, $standardized_entry;
            add_display_track_aliases(\%lookup, $standardized_entry,
                $standardized_entry->{id}, $label . ' standardized P');
        }
    }

    for my $group (sort keys %{ $pair_info->{group_rep} || {} }) {
        my $rep = $pair_info->{group_rep}{$group};
        my $safe_label = safe_track_column_name($rep->{label});
        my $entry = {
            id => $safe_label,
            kind => 'group',
            group_key => $group,
            prefix => '',
            pvar => $safe_label . '_P',
            manhattan_pvar => $safe_label . '_P',
            zvar => $safe_label . '_Z',
            betavar => $safe_label . '_BETA',
            manhattan_label => $rep->{label} . ' association P',
            gtf_label => $safe_label,
        };
        push @catalog, $entry;
        add_display_track_aliases(
            \%lookup,
            $entry,
            $entry->{id},
            $group,
            $safe_label . '_P',
            $safe_label . '_Z',
            $rep->{label},
            $rep->{label} . ' association',
        );
    }

    if (cfg_or($spec || {}, 'source_mode', 'raw_pgc_vcf_sumstats') ne 'merged_gwas_table'
        && cfg_or($spec || {}, 'compute_meta', 0)) {
        for my $prefix (@prefixes) {
            my $id = @prefixes == 1 ? 'META' : "${prefix}_META";
            my $label = @prefixes == 1 ? 'Meta' : "$prefix meta";
            my $entry = {
                id => $id,
                kind => 'meta',
                prefix => $prefix,
                pvar => "${id}_P",
                manhattan_pvar => "${id}_P",
                zvar => "${id}_Z",
                betavar => "${id}_BETA",
                sevar => "${id}_SE",
                manhattan_label => "$label fixed-effect association P",
                gtf_label => safe_name("$label fixed-effect association P"),
            };
            push @catalog, $entry;
            add_display_track_aliases(\%lookup, $entry,
                $id, "${id}_P", $label, "$label association");
        }
    }

    for my $track (@{ cfg_or($spec || {}, 'extra_tracks', []) || [] }) {
        next unless ref($track) eq 'HASH';
        my $id = $track->{id} || next;
        my $label = $track->{label} || $id;
        my $entry = {
            id => $id,
            kind => ($track->{kind} || 'extra'),
            group_key => '',
            prefix => '',
            pvar => $track->{pvar},
            manhattan_pvar => ($track->{manhattan_pvar} || $track->{pvar}),
            zvar => $track->{zvar},
            betavar => ($track->{betavar} || ''),
            sevar => ($track->{sevar} || ''),
            manhattan_label => ($track->{manhattan_label} || ($label . ' association P')),
            gtf_label => ($track->{gtf_label} || safe_name($label)),
            label => $label,
        };
        push @catalog, $entry;
        add_display_track_aliases(
            \%lookup,
            $entry,
            $entry->{id},
            $entry->{pvar},
            $entry->{zvar},
            $label,
            $entry->{gtf_label},
        );
    }

    return (\@catalog, \%lookup);
}

sub resolve_display_track_selection {
    my (%args) = @_;
    my $spec = $args{spec};
    my $pair_info = $args{pair_info};
    my $override = $args{display_gwas_override} // '';
    my $raw = length($override) ? $override : cfg_or($spec, 'display_gwas', '');
    my ($catalog, $lookup) = build_display_track_catalog($pair_info, $spec);
    my @tokens = parse_display_gwas_list($raw);

    return {
        explicit => 0,
        raw => '',
        tracks => [ @{$catalog} ],
        ids => [ map { $_->{id} } @{$catalog} ],
        canonical => join(',', map { $_->{id} } @{$catalog}),
        available => [ map { $_->{id} } @{$catalog} ],
    } unless @tokens;

    my @selected;
    my %seen;
    for my $token (@tokens) {
        if ($token =~ m{^/}) {
            my $regex = compile_track_name_regex($token, '--display-gwas regex');
            my @matches = grep { track_matches_name_regex($_, $regex) } @{$catalog};
            die "--display-gwas regex '$token' did not match any available track\n"
                unless @matches;
            for my $entry (@matches) {
                next if $seen{ $entry->{id} }++;
                push @selected, { %{$entry} };
            }
            next;
        }
        my $norm = normalize_display_gwas_token($token);
        my $entry = $lookup->{$norm};
        die "Unknown --display-gwas value '$token'. Available values: "
          . join(', ', map { $_->{id} } @{$catalog}) . "\n"
          unless $entry;
        next if $seen{ $entry->{id} }++;
        push @selected, { %{$entry} };
    }

    die "No valid display tracks remained after applying --display-gwas\n" unless @selected;

    my $display_condition = $raw;
    $display_condition =~ s/[\r\n]+/ /g;
    print "[tracks] display inclusion condition '$display_condition' selected: "
        . join(', ', map { $_->{id} } @selected) . "\n";

    return {
        explicit => 1,
        raw => $raw,
        tracks => \@selected,
        ids => [ map { $_->{id} } @selected ],
        canonical => join(',', map { $_->{id} } @selected),
        available => [ map { $_->{id} } @{$catalog} ],
    };
}

sub compile_track_name_regex {
    my ($raw, $option_name) = @_;
    $raw = '' unless defined $raw;
    $raw =~ s/^\s+|\s+$//g;
    return undef unless length $raw;

    my ($pattern, $flags) = ($raw, '');
    if ($raw =~ m{^/(.*)/([A-Za-z]*)$}s) {
        ($pattern, $flags) = ($1, lc($2));
    }
    elsif ($raw =~ m{^/}) {
        die "Malformed $option_name '$raw'. Use PATTERN or /PATTERN/[imsx]\n";
    }
    die "Unsupported flags in $option_name '$raw'; allowed flags are i, m, s, and x\n"
        if $flags =~ /[^imsx]/;

    my $source = length($flags) ? "(?$flags:$pattern)" : $pattern;
    my $regex = eval { qr/$source/ };
    if (!$regex) {
        my $error = $@ || 'unknown regular-expression error';
        $error =~ s/\s+$//;
        die "Invalid $option_name '$raw': $error\n";
    }
    return $regex;
}

sub track_matches_name_regex {
    my ($track, $regex) = @_;
    return 0 unless ref($track) eq 'HASH' && $regex;
    for my $key (qw(id pvar manhattan_pvar zvar betavar sevar label manhattan_label gtf_label)) {
        my $value = $track->{$key};
        return 1 if defined($value) && length($value) && $value =~ $regex;
    }
    return 0;
}

sub is_meta_plot_track {
    my ($track) = @_;
    return 1 if ($track->{kind} // '') eq 'meta';
    return normalize_display_gwas_token($track->{id} // '') =~ /(?:^|_)META(?:_|$)/;
}

sub resolve_plot_track_subset {
    my ($selected, $catalog, $lookup, $exclude_raw, $exclude_regex_raw,
        $order_raw, $plot_name) = @_;
    my %excluded;
    for my $token (parse_display_gwas_list($exclude_raw)) {
        if ($token =~ m{^/}) {
            my $regex = compile_track_name_regex($token, "$plot_name exclusion regex");
            my @matches = grep { track_matches_name_regex($_, $regex) } @{$selected};
            die "$plot_name exclusion regex '$token' did not match any selected track\n"
                unless @matches;
            $excluded{$_->{id}} = 1 for @matches;
            next;
        }
        my $normalized = normalize_display_gwas_token($token);
        if ($normalized =~ /^(?:DIFF|DIFFERENTIAL|DIFFERENTIAL_P)$/) {
            $excluded{$_->{id}} = 1 for grep { $_->{kind} eq 'std' } @{$selected};
            next;
        }
        if ($normalized =~ /^(?:META|META_ANALYSIS|META_ANALYSIS_P)$/) {
            $excluded{$_->{id}} = 1 for grep { is_meta_plot_track($_) } @{$selected};
            next;
        }
        my $entry = $lookup->{$normalized}
            or die "Unknown $plot_name track '$token'. Available values: "
                . join(', ', map { $_->{id} } @{$catalog}) . ", DIFFERENTIAL, META\n";
        $excluded{$entry->{id}} = 1;
    }
    my $exclude_regex = compile_track_name_regex(
        $exclude_regex_raw,
        '--exclude-manhattan-track-regex',
    );
    if ($exclude_regex) {
        my @matches = grep { track_matches_name_regex($_, $exclude_regex) } @{$selected};
        die "--exclude-manhattan-track-regex '$exclude_regex_raw' did not match any selected $plot_name track\n"
            unless @matches;
        $excluded{$_->{id}} = 1 for @matches;
    }
    my @tracks = grep { !$excluded{$_->{id}} } @{$selected};
    die "Track exclusions removed every $plot_name track\n" unless @tracks;
    my @excluded_ids = map { $_->{id} } grep { $excluded{$_->{id}} } @{$selected};
    my @priority;
    if (length($order_raw // '')) {
        my %available = map { $_->{id} => $_ } @tracks;
        my %ordered;
        for my $token (parse_display_gwas_list($order_raw)) {
            my @candidates;
            if ($token =~ m{^/}) {
                my $regex = compile_track_name_regex($token, "$plot_name order regex");
                @candidates = grep { track_matches_name_regex($_, $regex) } @tracks;
                die "$plot_name order regex '$token' did not match any remaining track\n"
                    unless @candidates;
            }
            else {
                my $normalized = normalize_display_gwas_token($token);
                if ($normalized =~ /^(?:DIFF|DIFFERENTIAL|DIFFERENTIAL_P)$/) {
                    @candidates = grep { $_->{kind} eq 'std' } @tracks;
                }
                elsif ($normalized =~ /^(?:META|META_ANALYSIS|META_ANALYSIS_P)$/) {
                    @candidates = grep { is_meta_plot_track($_) } @tracks;
                }
                else {
                    my $entry = $lookup->{$normalized}
                        or die "Unknown $plot_name order track '$token'. Available values: "
                            . join(', ', map { $_->{id} } @tracks) . "\n";
                    @candidates = ($entry);
                }
            }
            for my $entry (@candidates) {
                die "$plot_name track '$token' is excluded or not displayed\n"
                    unless $available{$entry->{id}};
                next if $ordered{$entry->{id}}++;
                push @priority, $entry->{id};
            }
        }
        @tracks = (
            (map { $available{$_} } @priority),
            (grep { !$ordered{$_->{id}} } @tracks),
        );
    }
    my @exclusion_conditions;
    if (length($exclude_raw // '')) {
        my $condition = $exclude_raw;
        $condition =~ s/[\r\n]+/ /g;
        push @exclusion_conditions, "list='$condition'";
    }
    if (length($exclude_regex_raw // '')) {
        my $condition = $exclude_regex_raw;
        $condition =~ s/[\r\n]+/ /g;
        push @exclusion_conditions, "regex='$condition'";
    }
    if (@exclusion_conditions) {
        print "[tracks] $plot_name exclusion input condition(s): "
            . join('; ', @exclusion_conditions) . "\n";
        print "[tracks] $plot_name excluded tracks: "
            . (@excluded_ids ? join(', ', @excluded_ids) : '<none>') . "\n";
        print "[tracks] $plot_name retained tracks: "
            . join(', ', map { $_->{id} } @tracks) . "\n";
    }
    if (length($order_raw // '')) {
        my $condition = $order_raw;
        $condition =~ s/[\r\n]+/ /g;
        print "[tracks] $plot_name ordering input condition '$condition' prioritized: "
            . (@priority ? join(', ', @priority) : '<none>') . "\n";
        print "[tracks] $plot_name final track order: "
            . join(', ', map { $_->{id} } @tracks) . "\n";
    }
    return (\@tracks, \@excluded_ids, \@priority);
}

sub display_selection_variant_tag {
    my ($selection) = @_;
    return '' unless ref($selection) eq 'HASH' && $selection->{explicit};
    my @ids = @{ $selection->{ids} || [] };
    return '' unless @ids;
    my $slug = safe_name(join('_', @ids));
    $slug = substr($slug, 0, 48) if length($slug) > 48;
    my $hash = substr(md5_hex(join(',', @ids)), 0, 10);
    return join('_', grep { length } ('display', $slug, $hash));
}

sub build_forest_group_tracks {
    my (%args) = @_;
    my $selection = $args{selection} || {};
    my $pair_info = $args{pair_info} || {};
    my %group_rep = %{ $pair_info->{group_rep} || {} };
    my @pair_defs = @{ $pair_info->{pair_defs} || [] };
    my @tracks = @{ $selection->{tracks} || [] };

    my %pair_by_prefix = map { normalize_display_gwas_token($_->{prefix}) => $_ } @pair_defs;
    my @group_order;
    my %seen;

    if ($selection->{explicit}) {
        for my $track (@tracks) {
            next unless ref($track) eq 'HASH';
            if (($track->{kind} || '') eq 'group') {
                my $group_key = $track->{group_key} || '';
                next unless length($group_key) && exists $group_rep{$group_key};
                next if $seen{$group_key}++;
                push @group_order, $group_key;
                next;
            }
            if (($track->{kind} || '') eq 'std') {
                my $pair = $pair_by_prefix{ normalize_display_gwas_token($track->{prefix} || $track->{id} || '') };
                next unless $pair;
                for my $group_key ($pair->{group1}, $pair->{group2}) {
                    next unless defined $group_key && length($group_key) && exists $group_rep{$group_key};
                    next if $seen{$group_key}++;
                    push @group_order, $group_key;
                }
            }
        }
    }

    if (!@group_order) {
        for my $pair (@pair_defs) {
            for my $group_key ($pair->{group1}, $pair->{group2}) {
                next unless defined $group_key && length($group_key) && exists $group_rep{$group_key};
                next if $seen{$group_key}++;
                push @group_order, $group_key;
            }
        }
    }

    my @forest_tracks;
    for my $group_key (@group_order) {
        my $rep = $group_rep{$group_key} || next;
        my $betavar = $rep->{betavar} || '';
        my $sevar = $betavar;
        $sevar =~ s/_BETA$/_SE/ if length $sevar;
        push @forest_tracks, {
            id        => safe_track_column_name($rep->{label}),
            group_key => $group_key,
            label     => $rep->{label},
            pvar      => $rep->{pvar},
            betavar   => $betavar,
            sevar     => $sevar,
            zvar      => $rep->{zvar},
        };
    }
    return \@forest_tracks;
}

sub append_variant_to_filename {
    my ($name, $variant) = @_;
    return $name unless defined $variant && length $variant;
    return '' unless defined $name;
    if ($name =~ /^(.*?)(\.[^.]+)$/) {
        return $1 . '_' . $variant . $2;
    }
    return $name . '_' . $variant;
}

sub infer_effect_metric_label_from_vars {
    my (@vars) = @_;
    @vars = grep { defined $_ && length $_ } @vars;
    return 'Effect metric' unless @vars;
    my $all_z = 1;
    my $all_beta = 1;
    my $all_or = 1;
    for my $var (@vars) {
        my $u = uc($var);
        $all_z = 0 unless $u =~ /(?:^|_)(?:Z|ZSCORE)(?:$|_)/;
        $all_beta = 0 unless $u =~ /(?:^|_)(?:BETA|EFFECT)(?:$|_)/;
        $all_or = 0 unless $u =~ /(?:^|_)(?:OR|ODDSRATIO)(?:$|_)/;
    }
    return 'Z score' if $all_z;
    return 'Beta' if $all_beta;
    return 'Odds ratio' if $all_or;
    return 'Effect metric';
}

sub build_merge_config {
    my ($spec, $generated) = @_;
    return {
        input_dir => normalize_unix_path($spec->{input_dir}),
        output    => $generated->{merge_output},
        manifest  => $generated->{merge_manifest},
        (ref($spec->{raw_column_aliases}) eq 'HASH' && keys %{ $spec->{raw_column_aliases} || {} }
            ? (raw_column_aliases => $spec->{raw_column_aliases})
            : ()),
        groups    => $spec->{groups},
    };
}

sub build_diff_config {
    my ($spec, $generated) = @_;
    my %pairs = map {
        $_->{pair_tag} => [ $_->{group1}, $_->{group2} ]
    } @{ $spec->{pairs} };
    return {
        input         => $generated->{sorted_output},
        output        => $generated->{diff_output},
        manifest      => $generated->{diff_manifest},
        base_cols     => [ qw(CHR BP A1 A2 SNP) ],
        group_tag_col => 'GWAS_TAG',
        beta_col      => 'BETA',
        se_col        => 'SE',
        p_col         => 'P',
        rho           => cfg_or($spec, 'rho', 0),
        exclude_strand_ambiguous => cfg_or($spec, 'exclude_strand_ambiguous', 1),
        # Ancestry-specific frequency shifts are biological, not evidence of
        # bad allele alignment. Filter them only when the user sets a limit.
        max_eaf_abs_diff => cfg_or($spec, 'max_eaf_abs_diff', ''),
        pairs         => \%pairs,
    };
}

sub build_preset_config {
    my ($spec, $generated, $pair_info, $threshold, $window_bp) = @_;
    my $source_mode = cfg_or($spec, 'source_mode', 'raw_pgc_vcf_sumstats');
    if ($source_mode eq 'merged_gwas_table') {
        my @wide_columns = build_merged_wide_columns($spec, $pair_info);
        return {
            project_tag   => cfg_or($spec, 'artifact_stem', cfg_or($spec, 'project_tag', 'diff_gwas')),
            input         => normalize_unix_path(cfg_or($spec, 'input_merged', '')),
            output        => $generated->{wide_output},
            manifest      => $generated->{wide_manifest},
            output_dir    => normalize_unix_path(cfg_or($spec, 'workdir', script_root_dir())),
            threshold     => $threshold + 0,
            window_bp     => $window_bp + 0,
            base_cols     => [ qw(CHR BP A1 A2 SNP) ],
            wide_columns  => \@wide_columns,
            char_lengths  => {
                A1  => 8,
                A2  => 8,
                SNP => 128,
            },
            alias_map      => build_alias_map($pair_info),
            post_alias_map => build_post_alias_map($pair_info),
            pair_map       => $pair_info->{pair_map},
            prefix_order   => $pair_info->{prefix_order},
            merged_base_cols   => cfg_or($spec, 'merged_base_cols', {}),
            merged_group_tracks => cfg_or($spec, 'merged_group_tracks', []),
            merged_extra_tracks => cfg_or($spec, 'merged_extra_tracks', []),
            pairs          => cfg_or($spec, 'pairs', []),
            extra_tracks   => cfg_or($spec, 'extra_tracks', []),
        };
    }
    my ($value_fields, $filter_fields) = detect_stdized_value_and_filter_fields($generated->{stdized_output});
    return {
        project_tag   => cfg_or($spec, 'artifact_stem', cfg_or($spec, 'project_tag', 'diff_gwas')),
        input         => $generated->{stdized_output},
        output        => $generated->{wide_output},
        manifest      => $generated->{wide_manifest},
        output_dir    => normalize_unix_path(cfg_or($spec, 'workdir', '/mnt/g/NGS_lib/Linux_codes_SAM/Conda_and_Docker_Related_Scripts/perlMCP4Gemini_Paper')),
        threshold     => $threshold + 0,
        window_bp     => $window_bp + 0,
        pair_col      => cfg_or($spec, 'pair_col', 'PAIR_TAG'),
        base_cols     => cfg_or($spec, 'base_cols', [ qw(CHR BP A1 A2 SNP) ]),
        value_fields  => cfg_or($spec, 'value_fields', $value_fields),
        filter_fields => cfg_or($spec, 'filter_fields', $filter_fields),
        char_lengths  => {
            A1  => 8,
            A2  => 8,
            SNP => 40,
        },
        alias_map      => build_alias_map($pair_info),
        post_alias_map => build_post_alias_map($pair_info),
        pair_map       => $pair_info->{pair_map},
        prefix_order   => $pair_info->{prefix_order},
        compute_meta   => cfg_or($spec, 'compute_meta', 0) ? 1 : 0,
        meta_rho       => cfg_or($spec, 'rho', 0),
    };
}

sub build_merged_wide_columns {
    my ($spec, $pair_info) = @_;
    my @cols = qw(CHR BP A1 A2 SNP);
    for my $prefix (@{ $pair_info->{prefix_order} || [] }) {
        push @cols,
          "${prefix}_GROUP1_BETA",
          "${prefix}_GROUP1_SE",
          "${prefix}_GROUP1_P",
          "${prefix}_GROUP1_Z",
          "${prefix}_GROUP2_BETA",
          "${prefix}_GROUP2_SE",
          "${prefix}_GROUP2_P",
          "${prefix}_GROUP2_Z",
          "${prefix}_DIFF_BETA",
          "${prefix}_DIFF_SE",
          "${prefix}_DIFF_P",
          "${prefix}_STD_DIFF_Z",
          "${prefix}_STD_DIFF_P";
    }
    for my $track (@{ cfg_or($spec, 'extra_tracks', []) || [] }) {
        next unless ref($track) eq 'HASH';
        my $id = $track->{id} || next;
        push @cols, "${id}_BETA" if defined $track->{betavar} && length($track->{betavar});
        push @cols, "${id}_SE"   if defined $track->{sevar}   && length($track->{sevar});
        push @cols, "${id}_P"    if defined $track->{pvar}    && length($track->{pvar});
        push @cols, "${id}_Z"    if defined $track->{zvar}    && length($track->{zvar});
    }
    my %seen;
    return grep { !$seen{$_}++ } @cols;
}

sub detect_stdized_value_and_filter_fields {
    my ($stdized_output) = @_;
    my @default_value_fields = qw(
      GROUP1_BETA GROUP2_BETA DIFF_BETA
      GROUP1_SE GROUP2_SE DIFF_SE
      GROUP1_P GROUP2_P DIFF_P STD_DIFF_Z STD_DIFF_P
      GROUP1_FRQ_A GROUP1_FRQ_U GROUP2_FRQ_A GROUP2_FRQ_U
      GROUP1_INFO GROUP2_INFO
    );
    my @default_filter_fields = qw(GROUP1_P GROUP2_P DIFF_P STD_DIFF_P);
    return (\@default_value_fields, \@default_filter_fields)
      unless defined $stdized_output && length $stdized_output
        && -s cygpath_to_win($stdized_output);

    my %idx;
    eval {
        my $fh = open_text_reader($stdized_output);
        my $header = <$fh>;
        die "Empty standardized diff file: $stdized_output\n" unless defined $header;
        chomp $header;
        $header =~ s/\r$//;
        my @cols = split /\t/, $header, -1;
        %idx = map { $cols[$_] => 1 } 0 .. $#cols;
        close $fh;
        1;
    } or do {
        warn "Unable to inspect standardized header for $stdized_output: $@";
        return (\@default_value_fields, \@default_filter_fields);
    };

    my @families = (
        {
            required_value_fields => [ qw(GROUP1_BETA GROUP2_BETA DIFF_BETA GROUP1_SE GROUP2_SE DIFF_SE GROUP1_P GROUP2_P DIFF_P STD_DIFF_Z STD_DIFF_P) ],
            optional_value_fields => [ qw(GROUP1_FRQ_A GROUP1_FRQ_U GROUP2_FRQ_A GROUP2_FRQ_U GROUP1_INFO GROUP2_INFO) ],
            filter_fields => [ qw(GROUP1_P GROUP2_P DIFF_P STD_DIFF_P) ],
        },
        {
            required_value_fields => [ qw(FEMALE_BETA MALE_BETA DIFF_BETA FEMALE_SE MALE_SE DIFF_SE FEMALE_P MALE_P DIFF_P STD_DIFF_Z STD_DIFF_P) ],
            optional_value_fields => [ qw(FEMALE_FRQ_A FEMALE_FRQ_U MALE_FRQ_A MALE_FRQ_U FEMALE_INFO MALE_INFO) ],
            filter_fields => [ qw(FEMALE_P MALE_P DIFF_P STD_DIFF_P) ],
        },
    );
    for my $family (@families) {
        my $ok = 1;
        for my $col (@{ $family->{required_value_fields} }) {
            if (!exists $idx{$col}) {
                $ok = 0;
                last;
            }
        }
        if ($ok) {
            my @value_fields = (
                @{ $family->{required_value_fields} },
                grep { exists $idx{$_} } @{ $family->{optional_value_fields} || [] },
            );
            return (\@value_fields, $family->{filter_fields});
        }
    }
    return (\@default_value_fields, \@default_filter_fields);
}

sub top_hit_selection_pvar {
    my ($track, $mode) = @_;
    # Use the physical wide-table column. The SAS import also creates _STD_P,
    # but the locally selected top-hit CSV only carries _STD_DIFF_P.
    return ($track->{prefix} // '') . '_STD_DIFF_P'
        if $mode eq 'standardized' && ($track->{kind} // '') eq 'std';
    return $track->{pvar};
}

sub build_runner_config {
    my (%args) = @_;
    my $spec = $args{spec};
    my $source_mode = cfg_or($spec, 'source_mode', 'raw_pgc_vcf_sumstats');
    my $generated = $args{generated};
    my $pair_info = $args{pair_info};
    my $project_tag = $args{project_tag};
    my $reference_build_profile = $args{reference_build_profile} || {};
    my $focus_prefix = $args{focus_prefix};
    my $top_hit_threshold = $args{top_hit_threshold};
    my $top_hit_dist_bp = $args{top_hit_dist_bp};
    my $top_hit_selection_method = $args{top_hit_selection_method} || 'ld';
    my $top_hit_ld_source = uc($args{top_hit_ld_source} || 'PLINK2_1KG');
    my $top_hit_ld_r2_threshold = $args{top_hit_ld_r2_threshold} || '0.1';
    my $top_hit_ld_populations = $args{top_hit_ld_populations} || '';
    my $top_hit_ld_population_rule = $args{top_hit_ld_population_rule} || 'ANY';
    my $top_hit_max_loci = $args{top_hit_max_loci};
    my $local_window_bp = $args{local_window_bp};
    my $local_gtf_window_bp = $args{local_gtf_window_bp};
    my $local_manhattan_angle4xaxis_label_override = $args{local_manhattan_angle4xaxis_label_override};
    my $local_manhattan_xgrp_y_pos_override = $args{local_manhattan_xgrp_y_pos_override};
    my $local_manhattan_yoffset_top_override = $args{local_manhattan_yoffset_top_override};
    my $local_manhattan_yoffset_bottom_override = $args{local_manhattan_yoffset_bottom_override};
    my $local_manhattan_fontsize_override = $args{local_manhattan_fontsize_override};
    my $local_manhattan_y_axis_label_size_override = $args{local_manhattan_y_axis_label_size_override};
    my $local_manhattan_y_axis_value_size_override = $args{local_manhattan_y_axis_value_size_override};
    my $target_snps_override = $args{target_snps_override} // '';
    my $target_snp_genes_override = $args{target_snp_genes_override} // '';
    my $display_gwas_override = $args{display_gwas_override} // '';
    my $exclude_manhattan_tracks = length($args{exclude_manhattan_tracks_override} // '')
        ? $args{exclude_manhattan_tracks_override}
        : cfg_or($spec, 'exclude_manhattan_tracks', '');
    my $exclude_manhattan_track_regex = length($args{exclude_manhattan_track_regex_override} // '')
        ? $args{exclude_manhattan_track_regex_override}
        : cfg_or($spec, 'exclude_manhattan_track_regex', '');
    my $manhattan_track_order = length($args{manhattan_track_order_override} // '')
        ? $args{manhattan_track_order_override}
        : cfg_or($spec, 'manhattan_track_order', '');
    my $exclude_local_manhattan_tracks = length($args{exclude_local_manhattan_tracks_override} // '')
        ? $args{exclude_local_manhattan_tracks_override}
        : cfg_or($spec, 'exclude_local_manhattan_tracks', '');
    my $local_manhattan_track_order = length($args{local_manhattan_track_order_override} // '')
        ? $args{local_manhattan_track_order_override}
        : cfg_or($spec, 'local_manhattan_track_order', '');
    my $exclude_local_gtf_tracks = defined($args{exclude_local_gtf_tracks_override})
        ? $args{exclude_local_gtf_tracks_override}
        : cfg_or($spec, 'exclude_local_gtf_tracks', 'META');
    my $local_gtf_track_order = length($args{local_gtf_track_order_override} // '')
        ? $args{local_gtf_track_order_override}
        : cfg_or($spec, 'local_gtf_track_order', '');
    my $local_gtf_label_snps_override = $args{local_gtf_label_snps_override} // '';
    my $local_ld_snps_override = $args{local_ld_snps_override} // '';
    my $local_ld_reference_snp = $args{local_ld_reference_snp} // '';
    my $local_ld_cache_override = $args{local_ld_cache_override} // '';
    my $local_ld_population_override = $args{local_ld_population_override} // 'EUR';
    my $local_ld_population_label = uc($local_ld_population_override) eq 'MAJOR4'
      || $local_ld_cache_override =~ /(?:^|[_.-])(?:major4|eur_afr_amr_eas)(?:[_.-]|$)/i
      ? 'EUR+AFR+AMR+EAS'
      : $local_ld_population_override;
    my $local_ld_r2_threshold_override = $args{local_ld_r2_threshold_override} // 0;
    my $local_ld_web_fallback = $args{local_ld_web_fallback} ? 1 : 0;
    my $highlight_high_ld_snps = $args{highlight_high_ld_snps} ? 1 : 0;
    my $local_ld_marker_symbol = $args{local_ld_marker_symbol} // 'star';
    my $local_ld_marker_color = $args{local_ld_marker_color} // 'black';
    my $local_ld_display_mode = $args{local_ld_display_mode} // 'none';
    my $local_ld_r2_values_override = $args{local_ld_r2_values_override} // '';
    my $local_ld_heatmap_colors = $args{local_ld_heatmap_colors} // 'CXF7FBFF CX6BAED6 CX54278F';
    my $local_gtf_label_layout_override = $args{local_gtf_label_layout_override} // '';
    my $local_gtf_label_font_size_override = $args{local_gtf_label_font_size_override};
    my $local_gtf_yaxis_offset4max_override = $args{local_gtf_yaxis_offset4max_override} // '';
    my $local_gtf_yoffset4textlabels_override = $args{local_gtf_yoffset4textlabels_override} // '';
    my $get_common_associations = $args{get_common_associations} ? 1 : 0;
    my $common_assoc_top_hit_threshold_override = $args{common_assoc_top_hit_threshold_override} // '';
    my $selection = resolve_display_track_selection(
        spec => $spec,
        pair_info => $pair_info,
        display_gwas_override => $display_gwas_override,
    );
    my @selected_tracks = @{ $selection->{tracks} || [] };
    if ($selection->{explicit}
        && !defined($args{exclude_local_gtf_tracks_override})
        && uc($exclude_local_gtf_tracks) eq 'META'
        && @selected_tracks
        && !grep { !is_meta_plot_track($_) } @selected_tracks) {
        print "[tracks] Explicit Meta-only display selection keeps the Meta local GTF track.\n";
        $exclude_local_gtf_tracks = '';
    }
    my ($catalog, $track_lookup) = build_display_track_catalog($pair_info, $spec);
    my ($manhattan_tracks, $excluded_manhattan_ids, $priority_order) =
        resolve_plot_track_subset(\@selected_tracks, $catalog, $track_lookup,
            $exclude_manhattan_tracks, $exclude_manhattan_track_regex,
            $manhattan_track_order, 'genomewide Manhattan');
    my @manhattan_tracks = @{$manhattan_tracks};
    my @excluded_manhattan_ids = @{$excluded_manhattan_ids};
    my @priority_order = @{$priority_order};
    my ($local_manhattan_tracks, $excluded_local_manhattan_ids, $local_manhattan_priority) =
        resolve_plot_track_subset(\@selected_tracks, $catalog, $track_lookup,
            $exclude_local_manhattan_tracks, '',
            $local_manhattan_track_order, 'local Manhattan');
    my ($local_gtf_tracks, $excluded_local_gtf_ids, $local_gtf_priority) =
        resolve_plot_track_subset(\@selected_tracks, $catalog, $track_lookup,
            $exclude_local_gtf_tracks, '',
            $local_gtf_track_order, 'local GTF');
    my @selected_std_tracks = grep { $_->{kind} eq 'std' } @selected_tracks;
    my @selected_group_tracks = grep { $_->{kind} eq 'group' } @selected_tracks;
    my @forest_tracks = @{ build_forest_group_tracks(
        selection => $selection,
        pair_info => $pair_info,
    ) || [] };

    my @prefixes = map { $_->{prefix} } @selected_std_tracks;
    my @labels = map { $_->{manhattan_label} } @selected_tracks;
    my @gtf_labels = map { $_->{gtf_label} } @{$local_gtf_tracks};
    my @std_pvars = map { $_->{pvar} } @selected_std_tracks;
    my @std_zvars = map { $_->{zvar} } @selected_std_tracks;
    my @group_pvars = map { $_->{pvar} } @selected_group_tracks;
    my @group_betavars = map { $_->{betavar} } @selected_group_tracks;
    my @group_zvars = map { $_->{zvar} } @selected_group_tracks;
    my $track_count = scalar(@selected_tracks) || 1;
    my $local_max_hits_per_fig = $args{local_max_hits_per_fig_override}
      ? $args{local_max_hits_per_fig_override}
      : cfg_or($spec, 'local_max_hits_per_fig', 15);
    $local_max_hits_per_fig = 15 unless defined $local_max_hits_per_fig && $local_max_hits_per_fig =~ /^\d+$/ && $local_max_hits_per_fig > 0;
    $local_max_hits_per_fig = 15 if $local_max_hits_per_fig > 15;
    # Local GTF plotting is much more sensitive to SAS ODA WORK-space pressure
    # than local Manhattan. Enforce one locus per batch/figure so each top hit
    # runs in isolation.
    my $local_gtf_max_hits_per_fig = 1;
    my $manhattan_fig_height = cfg_or($spec, 'manhattan_fig_height',
        suggest_genomewide_fig_height(scalar @manhattan_tracks));
    my $manhattan_fig_width = cfg_or($spec, 'manhattan_fig_width',
        suggest_genomewide_fig_width($manhattan_fig_height));
    my $local_manhattan_fig_height = cfg_or($spec, 'local_manhattan_fig_height', suggest_local_manhattan_fig_height(scalar @{$local_manhattan_tracks}, $local_max_hits_per_fig));
    my $local_manhattan_fig_width = cfg_or($spec, 'local_manhattan_fig_width', 1800);
    my $common_assoc_nominal_thrshd = cfg_or($spec, 'common_assoc_nominal_thrshd', '0.05');
    my $common_assoc_thrshds = cfg_or($spec, 'common_assoc_signal_thrshds', [ '5e-8', '1e-6', '1e-5' ]);
    $common_assoc_thrshds = [ split(/[,\s]+/, $common_assoc_thrshds) ] unless ref($common_assoc_thrshds) eq 'ARRAY';
    my @common_assoc_thrshds = grep { defined $_ && length $_ } @{ $common_assoc_thrshds };
    @common_assoc_thrshds = ('5e-8', '1e-6', '1e-5') unless @common_assoc_thrshds;
    if (defined $common_assoc_top_hit_threshold_override && length $common_assoc_top_hit_threshold_override) {
        my %seen;
        @common_assoc_thrshds = grep { !$seen{$_}++ } ($common_assoc_top_hit_threshold_override, @common_assoc_thrshds);
    }

    my @mh_labels = map { $_->{manhattan_label} } @manhattan_tracks;
    my $default_gtf_colorbar_label = (
        $highlight_high_ld_snps
          && $local_ld_display_mode =~ /^(?:heatmap|both)$/i
    ) ? 'Signed LD r2 (r2 x sign(Z), 1000 Genomes Phase 3 / PLINK2)'
      : infer_effect_metric_label_from_vars(map { $_->{zvar} } @{$local_gtf_tracks});

    my @focus_tracks = @selected_std_tracks ? @selected_std_tracks
        : @selected_group_tracks ? @selected_group_tracks : @selected_tracks;
    die "No selectable Manhattan/GTF tracks were resolved for plotting.\n" unless @focus_tracks;

    my $primary_focus_track;
    if ($selection->{explicit}) {
        $primary_focus_track = $focus_tracks[0];
    }
    elsif (@selected_std_tracks) {
        ($primary_focus_track) = grep { $_->{prefix} eq $focus_prefix } @selected_std_tracks;
        $primary_focus_track ||= $selected_std_tracks[0];
    }
    else {
        $primary_focus_track = $focus_tracks[0];
    }

    my $top_hit_mode = $get_common_associations
        ? 'common_association'
        : ($source_mode eq 'merged_gwas_table' && @selected_std_tracks && @selected_group_tracks >= 2
            ? 'common_and_differential'
            : (@selected_std_tracks ? 'differential' : 'single_gwas'));
    my $top_hit_p_mode = lc(cfg_or($spec, 'top_hit_differential_p_mode', 'raw'));
    die "Standardized top-hit differential P requires a displayed differential comparison track\n"
        if $top_hit_p_mode eq 'standardized' && !@selected_std_tracks;
    die "Standardized top-hit differential P is not used by --get-common-associations; select differential top hits instead\n"
        if $top_hit_p_mode eq 'standardized' && $get_common_associations;
    my $top_hit_focus_pvar = $get_common_associations ? 'COMMON_ASSOC_P'
        : top_hit_selection_pvar($primary_focus_track, $top_hit_p_mode);
    if (!length $top_hit_ld_populations) {
        my $ld_focus = uc($focus_prefix || '');
        $top_hit_ld_populations = $ld_focus eq 'EUR' ? 'EUR'
            : $ld_focus =~ /^(?:ASN|EAS)$/ ? ($top_hit_ld_source eq 'PLINK2_1KG' ? 'EAS' : 'ASN')
            : ($top_hit_ld_source eq 'PLINK2_1KG' ? 'EUR EAS' : 'EUR ASN');
    }
    my $top_hit_filter_expr;
    my $top_hit_signal_thrshds;
    if ($get_common_associations) {
                die "Common-association mode requires at least two displayed single-GWAS tracks. "
                  . "Use --display-gwas with at least two GWAS association tracks, or omit it.\n"
                  if @selected_group_tracks < 2;
                my @common_repl_exprs;
                for my $driver_track (@selected_group_tracks) {
                        my $driver_p = $driver_track->{pvar};
                        my $driver_z = $driver_track->{zvar};
                        for my $partner_track (@selected_group_tracks) {
                                next if $partner_track->{id} eq $driver_track->{id};
                                my $partner_p = $partner_track->{pvar};
                                my $partner_z = $partner_track->{zvar};
                                my $same_dir = "((($driver_z>0) and ($partner_z>0)) or (($driver_z<0) and ($partner_z<0)))";
                                push @common_repl_exprs,
                                    "((($driver_p>0) and ($driver_p=$top_hit_focus_pvar)) and (($partner_p>0) and ($partner_p<=$common_assoc_nominal_thrshd)) and $same_dir)";
                        }
                }
                $top_hit_filter_expr = join(' or ', @common_repl_exprs);
                $top_hit_signal_thrshds = join(' ', @common_assoc_thrshds);

                # Historically the runner filter expression sometimes carried a
                # redundant standardized-differential non-significance clause such as
                # "(PREFIX_STD_P>=0.5)" which can suppress valid common-association
                # candidates. Remove any accidental "_STD_P>=0.5" clauses when in
                # common-association mode unless explicitly requested in the spec.
                $top_hit_filter_expr =~ s/\s+and\s+\([A-Za-z0-9_]+_STD_P\s*>=\s*0(?:\.0+)?\)//gi;
                $top_hit_filter_expr =~ s/\s+and\s+\([A-Za-z0-9_]+_STD_P\s*>\s*=\s*0(?:\.0+)?\)//gi; # tolerance for weird spacing
                $top_hit_filter_expr =~ s/\s+and\s+\([A-Za-z0-9_]+_STD_P\s*>\s*0(?:\.0+)?\)//gi; # defensive

                # Clean up accidental duplicated whitespace or leading/trailing connectors
                $top_hit_filter_expr =~ s/^\s+|\s+$//g;
                $top_hit_filter_expr =~ s/\s+or\s+\s+or\s+/ or /gi;
    } else {
        $top_hit_filter_expr = join(' or ', map {
            "(($_>0) and ($_<$top_hit_threshold))"
        } map { top_hit_selection_pvar($_, $top_hit_p_mode) } @focus_tracks);
        if ($top_hit_mode eq 'differential') {
            $top_hit_signal_thrshds = build_differential_threshold_ladder(
                $top_hit_threshold,
                $top_hit_threshold_fallback,
            );
        } else {
            $top_hit_signal_thrshds = $top_hit_threshold;
        }
    }

    my $display_variant = display_selection_variant_tag($selection);
    my $output_prefix = cfg_or($spec, 'output_prefix', $project_tag . '_SAS_manhattan');
    my $local_output_prefix = cfg_or($spec, 'local_output_prefix', $project_tag . '_SAS_local_top_hits_manhattan');
    my $local_top_hits_csv_basename = cfg_or($spec, 'local_top_hits_csv_basename', $project_tag . '_SAS_local_top_hits_manhattan_top_hits.csv');
    my $output_html_basename = cfg_or($spec, 'output_html_basename', $project_tag . '_SAS_local_top_hits_with_gtf.html');
    my $forest_output_prefix = cfg_or($spec, 'forest_output_prefix', $project_tag . '_SAS_top_hits_forest');
    my $forest_top_hits_csv_basename = cfg_or($spec, 'forest_top_hits_csv_basename', $forest_output_prefix . '_top_hits.csv');
    my $forest_output_html_basename = cfg_or($spec, 'forest_output_html_basename', $forest_output_prefix . '.html');
    my $forest_output_manifest_basename = cfg_or($spec, 'forest_output_manifest_basename', $forest_output_prefix . '.manifest.tsv');
    if (length $display_variant) {
        $output_prefix = append_variant_to_filename($output_prefix, $display_variant);
        $local_output_prefix = append_variant_to_filename($local_output_prefix, $display_variant);
        $local_top_hits_csv_basename = append_variant_to_filename($local_top_hits_csv_basename, $display_variant);
        $output_html_basename = append_variant_to_filename($output_html_basename, $display_variant);
        $forest_output_prefix = append_variant_to_filename($forest_output_prefix, $display_variant);
        $forest_top_hits_csv_basename = append_variant_to_filename($forest_top_hits_csv_basename, $display_variant);
        $forest_output_html_basename = append_variant_to_filename($forest_output_html_basename, $display_variant);
        $forest_output_manifest_basename = append_variant_to_filename($forest_output_manifest_basename, $display_variant);
    }
    if (@excluded_manhattan_ids) {
        $output_prefix = append_variant_to_filename($output_prefix,
            'without_' . join('_', @excluded_manhattan_ids));
    }
    if (@priority_order) {
        $output_prefix = append_variant_to_filename($output_prefix,
            'order_' . join('_', @priority_order));
    }
    if (@{$excluded_local_manhattan_ids}) {
        $local_output_prefix = append_variant_to_filename($local_output_prefix,
            'without_' . join('_', @{$excluded_local_manhattan_ids}));
    }
    if (@{$local_manhattan_priority}) {
        $local_output_prefix = append_variant_to_filename($local_output_prefix,
            'order_' . join('_', @{$local_manhattan_priority}));
    }
    if (@{$excluded_local_gtf_ids}) {
        $output_html_basename = append_variant_to_filename($output_html_basename,
            'without_' . join('_', @{$excluded_local_gtf_ids}));
    }
    if (@{$local_gtf_priority}) {
        $output_html_basename = append_variant_to_filename($output_html_basename,
            'order_' . join('_', @{$local_gtf_priority}));
    }
    # Explicit target plots must never replace the completed top-hit index.
    # Give a single target a readable name and a target set a stable digest.
    my $requested_target_list = length($target_snps_override)
        ? $target_snps_override : cfg_or($spec, 'target_snps', '');
    my @requested_targets = grep { length } map { trim($_) }
        split /,/, $requested_target_list;
    if (@requested_targets) {
        my $target_variant;
        if (@requested_targets == 1) {
            (my $safe_target = $requested_targets[0]) =~ s/[^A-Za-z0-9._-]/_/g;
            $target_variant = 'target_' . $safe_target;
        } else {
            $target_variant = 'targets_' . substr(md5_hex(join("\0", @requested_targets)), 0, 12);
        }
        $output_html_basename = append_variant_to_filename($output_html_basename, $target_variant);
    }

    my $forest_default_hit_class = $top_hit_mode eq 'common_association'
        ? 'COMMON'
        : ($top_hit_mode eq 'differential' || $top_hit_mode eq 'common_and_differential'
            ? 'DIFFERENTIAL'
            : ($top_hit_mode eq 'single_gwas' ? 'SINGLE_GWAS' : 'CUSTOM_TARGET'));

    return {
        PROJECT_TAG => $project_tag,
        REFERENCE_BUILD => ($reference_build_profile->{build} || 'hg38'),
        REFERENCE_BUILD_SOURCE => ($reference_build_profile->{source} || 'fallback_default'),
        REFERENCE_BUILD_EVIDENCE => ($reference_build_profile->{evidence} || ''),
        GTF_CACHE_DIR => normalize_unix_path(cfg_or($spec, 'gtf_cache_dir', "$workdir/cache/gtf")),
        DATA_GZ => $generated->{wide_output},
        SOURCE_MODE => $source_mode,
        SOURCE_LONG_GZ => ($source_mode eq 'merged_gwas_table' ? '' : $generated->{stdized_output}),
        EXTRACTOR_CONFIG_JSON => $generated->{preset_config},
        DISPLAY_GWAS => $selection->{canonical},
        DISPLAY_GWAS_MODE => (scalar(@selected_tracks) == 1 ? 'single' : 'multi'),
        DISPLAY_GWAS_AVAILABLE => join('|', @{ $selection->{available} || [] }),
        MANHATTAN_GWAS_MODE => (scalar(@manhattan_tracks) == 1 ? 'single' : 'multi'),
        MANHATTAN_EXCLUDED_TRACKS => join(',', @excluded_manhattan_ids),
        MANHATTAN_EXCLUDE_TRACK_REGEX => $exclude_manhattan_track_regex,
        MANHATTAN_TRACK_ORDER => join(',', map { $_->{id} } @manhattan_tracks),
        MANHATTAN_ORDER_PRIORITY => join(',', @priority_order),
        MANHATTAN_ALL_SNPS => ($args{manhattan_all_snps} ? 1 : 0),
        MANHATTAN_INCLUDE_X_CHR => ($args{include_x_chr} ? 1 : 0),
        MANHATTAN_DIFFERENTIAL_P_MODE => uc(cfg_or(
            $spec, 'manhattan_differential_p_mode', 'raw'
        )),
        MANHATTAN_TOP_LOGP => cfg_or($spec, 'manhattan_top_logp', 8),
        MANHATTAN_GWAS_LABEL_SIZE => $spec->{manhattan_gwas_label_size},
        MANHATTAN_GWAS_LABEL_HALO_SIZE => $spec->{manhattan_gwas_label_halo_size},
        STANDARDIZED_P_TRACKS => (cfg_or($spec, 'standardized_p_tracks', 0) ? 1 : 0),
        MANHATTAN_P_VAR => ($manhattan_tracks[0]{manhattan_pvar} || $manhattan_tracks[0]{pvar}),
        MANHATTAN_OTHER_P_VARS => [
            map { $_->{manhattan_pvar} || $_->{pvar} } @manhattan_tracks[1 .. $#manhattan_tracks],
        ],
        MANHATTAN_FIG_HEIGHT => $manhattan_fig_height,
        MANHATTAN_FIG_WIDTH => $manhattan_fig_width,
        MANHATTAN_GWAS_LABEL_NAMES => join('|', @mh_labels),
        TOP_HIT_MODE => $top_hit_mode,
        TOP_HIT_DIFFERENTIAL_P_MODE => $top_hit_p_mode,
        TOP_HIT_FOCUS_PVAR => $top_hit_focus_pvar,
        TOP_HIT_FILTER_EXPR => $top_hit_filter_expr,
        TOP_HIT_SIGNAL_THRSHD => $top_hit_threshold,
        TOP_HIT_SIGNAL_THRSHDS => $top_hit_signal_thrshds,
        TOP_HIT_SIGNAL_THRSHD_FALLBACK => (
            $top_hit_mode eq 'differential'
              ? differential_threshold_fallback_value($top_hit_threshold, $top_hit_threshold_fallback)
              : ''
        ),
        TOP_HIT_DIST_BP => $top_hit_dist_bp,
        TOP_HIT_SELECTION_METHOD => uc($top_hit_selection_method),
        TOP_HIT_LD_R2_THRESHOLD => $top_hit_ld_r2_threshold,
        TOP_HIT_LD_POPULATIONS => $top_hit_ld_populations,
        TOP_HIT_LD_POPULATION_RULE => uc($top_hit_ld_population_rule),
        TOP_HIT_LD_SOURCE => uc($args{top_hit_ld_source} // 'PLINK2_1KG'),
        TOP_HIT_LD_PFILE => $args{top_hit_ld_pfile} // '',
        TOP_HIT_LD_BFILE => $args{top_hit_ld_bfile} // '',
        TOP_HIT_LD_PLINK2 => $args{top_hit_ld_plink2} // 'plink2',
        TOP_HIT_LD_WINDOW_KB => cfg_or($spec, 'top_hit_ld_window_kb', 1000),
        TOP_HIT_LD_QUERY_FAILURE_ACTION => uc(cfg_or(
            $spec, 'top_hit_ld_query_failure_action',
            ($top_hit_ld_source eq 'PLINK2_1KG' ? 'KEEP' : 'DISTANCE')
        )),
        TOP_HIT_LD_CACHE_TSV => $args{top_hit_ld_cache_tsv} // '',
        TOP_HIT_LD_CACHE_MIN_R2 => $args{top_hit_ld_cache_min_r2} // '0.2',
        TOP_HIT_LD_CACHE_MISS_ACTION => uc($args{top_hit_ld_cache_miss_action} // 'WEB'),
        TOP_HIT_LD_AUDIT_BASENAME => cfg_or(
            $spec,
            'top_hit_ld_audit_basename',
            ($local_top_hits_csv_basename =~ s/\.csv\z/_ld_audit.tsv/ir)
        ),
        TOP_HIT_MAX_LOCI => (
            defined($top_hit_max_loci) && $top_hit_max_loci =~ /^\d+$/
              ? $top_hit_max_loci
              : 0
        ),
        TOP_HIT_1KG_MAF_FILTER => cfg_or($spec, 'top_hit_1kg_maf_filter', 0) ? 1 : 0,
        TOP_HIT_1KG_MAF_THRESHOLD => cfg_or($spec, 'top_hit_1kg_maf_threshold', 0.01),
        # Many harmonised studies provide no usable MAF in the plotting table.
        # An implicit positive cutoff would silently discard every top hit.
        TOP_HIT_MAF_THRESHOLD => cfg_or($spec, 'top_hit_maf_threshold', 0),
        TOP_HIT_GNOMAD_FREQ_FILE => cfg_or($spec, 'gnomad_freq_file', ''),
        TOP_HIT_GNOMAD_POP_MAP => population_map_to_string(cfg_or($spec, 'gnomad_population_map', '')),
        TARGET_SNP_LIST => (
            length($target_snps_override)
              ? $target_snps_override
              : cfg_or($spec, 'target_snps', '')
        ),
        TARGET_SNP_GENES => normalize_target_snp_gene_overrides(
            length($target_snp_genes_override)
              ? $target_snp_genes_override
              : cfg_or($spec, 'target_snp_genes', '')
        ),
        COMMON_ASSOC_P_VARS => join(' ', @group_pvars),
        COMMON_ASSOC_BETA_VARS => join(' ', @group_betavars),
        LOCAL_WINDOW_BP => $local_window_bp,
        LOCAL_GTF_WINDOW_BP => $local_gtf_window_bp,
        GTF_DSD => cfg_or($spec, 'gtf_dsd', ($reference_build_profile->{shared_dsd} || 'FM.GTF_HG38')),
        GTF_LOCAL_DSD => cfg_or($spec, 'gtf_local_dsd', ($reference_build_profile->{local_dsd} || 'gtf_hg38')),
        GTF_GZ_URL => cfg_or($spec, 'gtf_gz_url', ($reference_build_profile->{gtf_url} || 'https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/gencode.v49.annotation.gtf.gz')),
        LOCAL_GTF_INCLUDE_NON_PROTEIN_CODING_GENES => (
            cfg_or($spec, 'include_non_protein_coding_genes_in_local_gtf', 0) ? 1 : 0
        ),
        LOCAL_MANHATTAN_FIG_HEIGHT => $local_manhattan_fig_height,
        LOCAL_MANHATTAN_FIG_WIDTH => $local_manhattan_fig_width,
        LOCAL_MANHATTAN_GWAS_MODE => (@{$local_manhattan_tracks} == 1 ? 'single' : 'multi'),
        LOCAL_MANHATTAN_EXCLUDED_TRACKS => join(',', @{$excluded_local_manhattan_ids}),
        LOCAL_MANHATTAN_ORDER_PRIORITY => join(',', @{$local_manhattan_priority}),
        LOCAL_MANHATTAN_TRACK_ORDER => join(',', map { $_->{id} } @{$local_manhattan_tracks}),
        LOCAL_MANHATTAN_P_VAR => ($local_manhattan_tracks->[0]{manhattan_pvar} || $local_manhattan_tracks->[0]{pvar}),
        LOCAL_MANHATTAN_OTHER_P_VARS => [
            map { $_->{manhattan_pvar} || $_->{pvar} } @{$local_manhattan_tracks}[1 .. $#{$local_manhattan_tracks}],
        ],
        LOCAL_MANHATTAN_GWAS_LABEL_NAMES => join('|', map { $_->{manhattan_label} } @{$local_manhattan_tracks}),
        LOCAL_MAX_HITS_PER_FIG => $local_max_hits_per_fig,
        LOCAL_GTF_MAX_HITS_PER_FIG => $local_gtf_max_hits_per_fig,
        LOCAL_MANHATTAN_ANGLE4XAXIS_LABEL => (
            length($local_manhattan_angle4xaxis_label_override // '')
              ? $local_manhattan_angle4xaxis_label_override
              : cfg_or($spec, 'local_manhattan_angle4xaxis_label', '')
        ),
        LOCAL_MANHATTAN_XGRP_Y_POS => (
            length($local_manhattan_xgrp_y_pos_override // '')
              ? $local_manhattan_xgrp_y_pos_override
              : cfg_or($spec, 'local_manhattan_xgrp_y_pos', '')
        ),
        LOCAL_MANHATTAN_YOFFSET_TOP => (
            length($local_manhattan_yoffset_top_override // '')
              ? $local_manhattan_yoffset_top_override
              : cfg_or($spec, 'local_manhattan_yoffset_top', '')
        ),
        LOCAL_MANHATTAN_YOFFSET_BOTTOM => (
            length($local_manhattan_yoffset_bottom_override // '')
              ? $local_manhattan_yoffset_bottom_override
              : cfg_or($spec, 'local_manhattan_yoffset_bottom', '')
        ),
        LOCAL_MANHATTAN_FONTSIZE => (
            length($local_manhattan_fontsize_override // '')
              ? $local_manhattan_fontsize_override
              : cfg_or($spec, 'local_manhattan_fontsize', '')
        ),
        LOCAL_MANHATTAN_Y_AXIS_LABEL_SIZE => (
            length($local_manhattan_y_axis_label_size_override // '')
              ? $local_manhattan_y_axis_label_size_override
              : cfg_or($spec, 'local_manhattan_y_axis_label_size', '')
        ),
        LOCAL_MANHATTAN_Y_AXIS_VALUE_SIZE => (
            length($local_manhattan_y_axis_value_size_override // '')
              ? $local_manhattan_y_axis_value_size_override
              : cfg_or($spec, 'local_manhattan_y_axis_value_size', '')
        ),
        GTF_EXCLUDED_TRACKS => join(',', @{$excluded_local_gtf_ids}),
        GTF_ORDER_PRIORITY => join(',', @{$local_gtf_priority}),
        GTF_TRACK_ORDER => join(',', map { $_->{id} } @{$local_gtf_tracks}),
        GTF_ASSOC_PVARS => join(' ', map { $_->{pvar} } @{$local_gtf_tracks}),
        GTF_ZSCORE_VARS => join(' ', map { $_->{zvar} } @{$local_gtf_tracks}),
        GTF_LABELS => join(' ', @gtf_labels),
        GTF_DIST2SNP => cfg_or($spec, 'gtf_dist2snp', 100000),
        GTF_YAXIS_LABEL => cfg_or($spec, 'gtf_yaxis_label', '-log10(P)'),
        GTF_COLORBAR_LABEL => cfg_or(
            $spec,
            'gtf_colorbar_label',
            $default_gtf_colorbar_label
        ),
        GTF_YAXIS_OFFSET4MAX => (
            length($local_gtf_yaxis_offset4max_override)
              ? $local_gtf_yaxis_offset4max_override
              : cfg_or($spec, 'gtf_yaxis_offset4max', '')
        ),
        GTF_YOFFSET4TEXTLABELS => (
            length($local_gtf_yoffset4textlabels_override)
              ? $local_gtf_yoffset4textlabels_override
              : cfg_or($spec, 'gtf_yoffset4textlabels', '')
        ),
        GTF_YOFFSET4MAX_DRAWMARKERSONTOP => cfg_or($spec, 'gtf_yoffset4max_drawmarkersontop', ''),
        GTF_LABEL_SNPS => (
            length($local_gtf_label_snps_override)
              ? $local_gtf_label_snps_override
              : cfg_or($spec, 'local_gtf_label_snps', '')
        ),
        GTF_LD_SNPS => (
            !$highlight_high_ld_snps || $local_ld_display_mode eq 'heatmap' ? ''
            : length($local_ld_snps_override)
              ? $local_ld_snps_override
              : cfg_or($spec, 'local_ld_snps', '')
        ),
        GTF_LD_MARKER_SYMBOL => $local_ld_marker_symbol,
        GTF_LD_MARKER_COLOR => $local_ld_marker_color,
        GTF_LD_DISPLAY_MODE => $local_ld_display_mode,
        GTF_LD_R2_VALUES => ($local_ld_display_mode eq 'heatmap' ? '' : $local_ld_r2_values_override),
        GTF_LD_R2_CACHE => $local_ld_cache_override,
        GTF_LD_REFERENCE_SNP => $local_ld_reference_snp,
        GTF_IMAGE_DPI => cfg_or($spec, 'gtf_image_dpi', 150),
        GTF_DESIGN_WIDTH => cfg_or($spec, 'gtf_design_width', ''),
        GTF_DESIGN_HEIGHT => cfg_or($spec, 'gtf_design_height', ''),
        GTF_LD_HEATMAP_COLORS => $local_ld_heatmap_colors,
        GTF_LD_HEATMAP_LEGEND_TITLE => (
            length($local_ld_reference_snp)
              ? "Signed LD r2 x sign(Z) to $local_ld_reference_snp ($local_ld_population_label, 1000G Phase 3 / PLINK2)"
              : "Signed LD r2 x sign(Z) ($local_ld_population_label, 1000G Phase 3 / PLINK2)"
        ),
        HIGHLIGHT_HIGH_LD_SNPS => $highlight_high_ld_snps,
        LOCAL_LD_CACHE_TSV => (
            length($local_ld_cache_override)
              ? $local_ld_cache_override
              : cfg_or($spec, 'local_ld_cache_tsv', '')
        ),
        LOCAL_LD_POPULATION => $local_ld_population_override,
        LOCAL_LD_REFERENCE_SNP => $local_ld_reference_snp,
        LOCAL_LD_R2_THRESHOLD => 0 + $local_ld_r2_threshold_override,
        LOCAL_LD_WEB_FALLBACK => $local_ld_web_fallback,
        GTF_LABEL_LAYOUT => (
            length($local_gtf_label_layout_override)
              ? $local_gtf_label_layout_override
              : cfg_or($spec, 'local_gtf_label_layout', 'auto')
        ),
        GTF_LABEL_FONT_SIZE => (
            defined($local_gtf_label_font_size_override)
              ? $local_gtf_label_font_size_override
              : cfg_or($spec, 'local_gtf_label_font_size', 10)
        ),
        FOREST_TRACK_IDS => join('|', map { $_->{id} } @forest_tracks),
        FOREST_TRACK_LABELS => join('|', map { $_->{label} } @forest_tracks),
        FOREST_TRACK_BETA_VARS => join('|', map { $_->{betavar} } @forest_tracks),
        FOREST_TRACK_SE_VARS => join('|', map { $_->{sevar} } @forest_tracks),
        FOREST_TRACK_P_VARS => join('|', map { $_->{pvar} } @forest_tracks),
        FOREST_TRACK_Z_VARS => join('|', map { $_->{zvar} } @forest_tracks),
        FOREST_TRACK_COUNT => scalar(@forest_tracks),
        FOREST_DEFAULT_HIT_CLASS => $forest_default_hit_class,
        FOREST_FIG_WIDTH => cfg_or($spec, 'forest_fig_width', 900),
        FOREST_FIG_HEIGHT => cfg_or($spec, 'forest_fig_height', ''),
        FOREST_DOTSIZE => cfg_or($spec, 'forest_dotsize', 8),
        FOREST_Y_FONT_SIZE => cfg_or($spec, 'forest_y_font_size', 12),
        FOREST_MIN_AXIS => cfg_or($spec, 'forest_min_axis', 0.4),
        FOREST_MAX_AXIS => cfg_or($spec, 'forest_max_axis', 1.6),
        FOREST_XAXIS_VALUE_RANGE => cfg_or($spec, 'forest_xaxis_value_range', '0.4 to 1.6 by 0.2'),
        OUTPUT_PREFIX => $output_prefix,
        HTML_TITLE => cfg_or($spec, 'html_title', $project_tag . ' differential GWAS Manhattan Plot'),
        LOCAL_OUTPUT_PREFIX => $local_output_prefix,
        LOCAL_HTML_TITLE => cfg_or($spec, 'local_html_title', $project_tag . ' Local Top Hits Manhattan Plot'),
        LOCAL_MANHATTAN_HTML_TITLE => cfg_or(
            $spec, 'local_manhattan_title',
            cfg_or($spec, 'local_html_title', $project_tag . ' Local Top Hits Manhattan Plot')
        ),
        LOCAL_GTF_HTML_TITLE => cfg_or(
            $spec, 'local_gtf_title',
            cfg_or($spec, 'local_html_title', $project_tag . ' Local Top Hits Manhattan and GTF Plot')
        ),
        LOCAL_TOP_HITS_CSV_BASENAME => $local_top_hits_csv_basename,
        OUTPUT_HTML_BASENAME => $output_html_basename,
        FOREST_OUTPUT_PREFIX => $forest_output_prefix,
        FOREST_HTML_TITLE => cfg_or($spec, 'forest_html_title', $project_tag . ' top-hit forest plots'),
        FOREST_TOP_HITS_CSV_BASENAME => $forest_top_hits_csv_basename,
        FOREST_OUTPUT_HTML_BASENAME => $forest_output_html_basename,
        FOREST_OUTPUT_MANIFEST_BASENAME => $forest_output_manifest_basename,
        PAIR_DEFS => $pair_info->{pair_defs},
        GROUP_TRACKS => $pair_info->{group_rep},
    };
}

sub suggest_genomewide_fig_height {
    my ($track_count) = @_;
    $track_count ||= 1;
    my $height = 260 + (110 * $track_count);
    $height = 420 if $height < 420;
    return int($height);
}

sub suggest_genomewide_fig_width {
    my ($height) = @_;
    my $width = int(($height || 0) * 2.4 + 0.5);
    return $width > 1800 ? $width : 1800;
}

sub suggest_local_manhattan_fig_height {
    my ($track_count, $hits_per_fig) = @_;
    $track_count ||= 1;
    $hits_per_fig ||= 6;
    my $height = 260 + (115 * $track_count) + (55 * ($hits_per_fig > 6 ? 6 : $hits_per_fig));
    $height = 760 if $height < 760;
    return int($height);
}

sub build_alias_map {
    my ($pair_info) = @_;
    my %map = map { $_ . '_STD_P' => $_ . '_STD_DIFF_P' } @{ $pair_info->{prefix_order} };
    for my $group (sort keys %{ $pair_info->{group_rep} }) {
        my $label = safe_track_column_name($pair_info->{group_rep}{$group}{label});
        $map{$label . '_P'} = $pair_info->{group_rep}{$group}{pvar};
    }
    return \%map;
}

sub build_post_alias_map {
    my ($pair_info) = @_;
    my %map = map { $_ . '_STD_Z' => $_ . '_STD_DIFF_Z' } @{ $pair_info->{prefix_order} };
    for my $group (sort keys %{ $pair_info->{group_rep} }) {
        my $label = safe_track_column_name($pair_info->{group_rep}{$group}{label});
        $map{$label . '_Z'} = $pair_info->{group_rep}{$group}{zvar};
    }
    return \%map;
}

sub validate_spec {
    my ($spec) = @_;
    die "Spec root must be a JSON object\n" unless ref($spec) eq 'HASH';
    validate_alias_override_spec($spec->{raw_column_aliases}) if exists $spec->{raw_column_aliases};
    my $mode = cfg_or($spec, 'source_mode', 'raw_pgc_vcf_sumstats');
    die "Unsupported source_mode: $mode\n"
      unless $mode =~ /^(?:raw_pgc_vcf_sumstats|precomputed_diff|precomputed_diff_stdized|merged_gwas_table)$/;

    if ($mode eq 'raw_pgc_vcf_sumstats') {
        die "input_dir is required for raw_pgc_vcf_sumstats\n" unless length cfg_or($spec, 'input_dir', '');
        die "groups must be a non-empty array for raw_pgc_vcf_sumstats\n"
          unless ref($spec->{groups}) eq 'ARRAY' && @{ $spec->{groups} };
        my %group_tags;
        for my $g (@{ $spec->{groups} }) {
            die "Each group must be an object\n" unless ref($g) eq 'HASH';
            my $tag = $g->{tag} // '';
            die "Each group needs a tag\n" unless length $tag;
            die "Duplicate group tag: $tag\n" if $group_tags{$tag}++;
            die "Group $tag needs a non-empty files array\n"
              unless ref($g->{files}) eq 'ARRAY' && @{ $g->{files} };
        }
        for my $pair (@{ $spec->{pairs} || [] }) {
            die "Pair references unknown group1 $pair->{group1}\n" unless $group_tags{ $pair->{group1} // '' };
            die "Pair references unknown group2 $pair->{group2}\n" unless $group_tags{ $pair->{group2} // '' };
        }
    }

    if ($mode eq 'precomputed_diff') {
        die "input_diff is required for precomputed_diff\n" unless length cfg_or($spec, 'input_diff', '');
    }
    if ($mode eq 'precomputed_diff_stdized') {
        die "input_stdized is required for precomputed_diff_stdized\n" unless length cfg_or($spec, 'input_stdized', '');
    }
    if ($mode eq 'merged_gwas_table') {
        die "input_merged is required for merged_gwas_table\n" unless length cfg_or($spec, 'input_merged', '');
        die "merged_group_tracks must be a non-empty array for merged_gwas_table\n"
          unless ref($spec->{merged_group_tracks}) eq 'ARRAY' && @{ $spec->{merged_group_tracks} } >= 2;
    }
    die "pairs must be a non-empty array\n"
      unless ref($spec->{pairs}) eq 'ARRAY' && @{ $spec->{pairs} };
}

sub validate_alias_override_spec {
    my ($aliases) = @_;
    die "raw_column_aliases must be a JSON object\n" unless ref($aliases) eq 'HASH';
    for my $key (sort keys %{$aliases}) {
        my $val = $aliases->{$key};
        die "raw_column_aliases.$key must be a string or array of strings\n"
          if ref($val) && ref($val) ne 'ARRAY';
        my @vals = ref($val) eq 'ARRAY' ? @{$val} : ($val);
        die "raw_column_aliases.$key must not be empty\n" unless @vals;
        for my $alias (@vals) {
            die "raw_column_aliases.$key contains an empty alias\n"
              unless defined $alias && length $alias;
        }
    }
}

sub resolve_oda_helper_unix {
    my ($bin_dir) = @_;
    my @candidates = (
        File::Spec->catfile($bin_dir, 'DiffGWASDeps', 'run_sas_codes_or_script_in_ODA.pl'),
        File::Spec->catfile($bin_dir, 'run_sas_codes_or_script_in_ODA.pl'),
    );
    for my $candidate (@candidates) {
        next unless defined $candidate && -f $candidate;
        return normalize_unix_path($candidate);
    }
    return 'run_sas_codes_or_script_in_ODA.pl';
}

sub validate_generated_files {
    my ($generated, $pair_info) = @_;
    for my $path ($generated->{wide_output}, $generated->{runner_config}, $generated->{preset_config}) {
        die "Expected generated file missing or empty: $path\n" unless defined $path && -s cygpath_to_win($path);
    }
    assert_wide_output_matches_pairs($generated->{wide_output}, $pair_info);
    my $manifest = $generated->{wide_manifest} || '';
    if (length($manifest) && -s cygpath_to_win($manifest)) {
        assert_not_single_snp_manifest($manifest);
        assert_wide_manifest_matches_pairs($manifest, $pair_info);
    } else {
        print STDERR "[warn] Wide subset manifest $manifest is missing or empty; "
          . "using the verified wide-output header for this plotting step. "
          . "If the wide table itself needs rebuilding, --step extract_wide_subset recreates both files.\n";
    }
}

sub validate_local_target_plot_files {
    my ($generated, $pair_info, $step_name) = @_;
    for my $path ($generated->{runner_config}, $generated->{preset_config}) {
        die "Expected generated configuration missing or empty: $path\n"
            unless defined $path && -s cygpath_to_win($path);
    }

    my $source_long = $generated->{stdized_output} || '';
    if (length($source_long) && -s cygpath_to_win($source_long)) {
        print STDERR "[info] $step_name will build and upload a compact target-locus table from SOURCE_LONG_GZ; full wide-table validation skipped.\n";
        return;
    }

    my $wide = $generated->{wide_output} || '';
    if (length($wide) && -s cygpath_to_win($wide)) {
        validate_generated_files($generated, $pair_info);
        return;
    }

    die "Cannot run $step_name for explicit target SNPs: neither SOURCE_LONG_GZ "
      . "($source_long) nor the full plotting-wide table is available. Run the prerequisite "
      . "long-GWAS stages first, or invoke the local-only plot selection so they can be prepared.\n";
}

sub assert_not_single_snp_manifest {
    my ($manifest_path) = @_;
    #print STDERR "Manifest path is not defined\n" and;
    return unless defined $manifest_path && length $manifest_path;
    my $win = cygpath_to_win($manifest_path);
    #print STDERR "Manifest file does not exist or is empty: $win\n" and;
    return unless -e $win && -s $win;

    open my $fh, '<', $win or die "Cannot read manifest $manifest_path: $!\n";
    my %metric;
    while (my $line = <$fh>) {
        chomp $line;
        $line =~ s/\r$//;
        next unless length $line;
        my ($k, $v) = split /\t/, $line, 2;
        next unless defined $k && defined $v;
        $metric{$k} = $v;
    }
    close $fh;

    if (exists $metric{target_snp} || exists $metric{rows_in_window}) {
        my $target = $metric{target_snp} // 'unknown_target';
        die "Wide subset manifest $manifest_path is a single-SNP/local-window artifact (target_snp=$target). Rebuild the full extract_wide_subset output before plotting or common-hit verification.\n";
    }
}

sub assert_wide_manifest_matches_pairs {
    my ($manifest_path, $pair_info) = @_;
    return unless defined $manifest_path && length $manifest_path;
    return unless ref($pair_info) eq 'HASH';
    my $win = cygpath_to_win($manifest_path);
    return unless -e $win && -s $win;

    open my $fh, '<', $win or die "Cannot read manifest $manifest_path: $!\n";
    my %metric;
    while (my $line = <$fh>) {
        chomp $line;
        $line =~ s/\r$//;
        next unless length $line;
        my ($k, $v) = split /\t/, $line, 2;
        next unless defined $k && defined $v;
        $metric{$k} = $v;
    }
    close $fh;

    my @expected_prefixes = @{ $pair_info->{prefix_order} || [] };
    return unless @expected_prefixes;
    my %expected = map { $_ => 1 } @expected_prefixes;
    my %seen = map { $_ => 1 } grep { length } split /\s*,\s*/, ($metric{pair_prefixes} // '');
    my %columns = map { $_ => 1 } grep { length } split /\s*,\s*/, ($metric{columns} // '');
    # Merged-wide extraction manifests list columns but may omit pair_prefixes.
    # The required pair columns identify those pairs without a false warning.
    for my $prefix (@expected_prefixes) {
        $seen{$prefix} = 1 if $columns{"${prefix}_GROUP1_P"}
            && $columns{"${prefix}_GROUP2_P"} && $columns{"${prefix}_DIFF_P"};
    }

    my @missing_prefixes = grep { !$seen{$_} } @expected_prefixes;
    if (@missing_prefixes) {
        my $found = $metric{pair_prefixes} // '(none)';
        print STDERR "[warn] Wide subset manifest $manifest_path is stale or incomplete for the current spec. Missing pair prefix(es): "
          . join(', ', @missing_prefixes)
          . ". Found pair_prefixes=$found. The pipeline will trust the actual wide-output header for plotting.\n";
        return;
    }

    my @required_columns;
    for my $prefix (@expected_prefixes) {
        push @required_columns,
          "${prefix}_GROUP1_BETA",
          "${prefix}_GROUP2_BETA",
          "${prefix}_DIFF_BETA",
          "${prefix}_GROUP1_SE",
          "${prefix}_GROUP2_SE",
          "${prefix}_DIFF_SE",
          "${prefix}_GROUP1_P",
          "${prefix}_GROUP2_P",
          "${prefix}_DIFF_P",
          "${prefix}_STD_DIFF_Z",
          "${prefix}_STD_DIFF_P";
    }
    my @missing_columns = grep { !$columns{$_} } @required_columns;
    if (@missing_columns) {
        my $show = @missing_columns > 8 ? 8 : scalar @missing_columns;
        print STDERR "[warn] Wide subset manifest $manifest_path is missing required multi-pair columns for the current spec, for example: "
          . join(', ', @missing_columns[0 .. $show - 1])
          . ". The pipeline will trust the actual wide-output header for plotting.\n";
    }
}

sub assert_wide_output_matches_pairs {
    my ($wide_output, $pair_info) = @_;
    return unless defined $wide_output && length $wide_output;
    return unless ref($pair_info) eq 'HASH';

    my $win = cygpath_to_win($wide_output);
    die "Wide subset file missing or empty: $wide_output\n" unless -e $win && -s $win;

    my $wide_output_for_shell = $wide_output;
    if ($wide_output_for_shell !~ m{^(?:[A-Za-z]:)?[\\/]} && defined $workdir && length $workdir) {
        $wide_output_for_shell = normalize_unix_path(File::Spec->catfile($workdir, $wide_output_for_shell));
    }

    my @expected_prefixes = @{ $pair_info->{prefix_order} || [] };
    return unless @expected_prefixes;

    my @required_columns = qw(CHR BP A1 A2 SNP);
    for my $prefix (@expected_prefixes) {
        push @required_columns,
          "${prefix}_GROUP1_BETA",
          "${prefix}_GROUP2_BETA",
          "${prefix}_DIFF_BETA",
          "${prefix}_GROUP1_SE",
          "${prefix}_GROUP2_SE",
          "${prefix}_DIFF_SE",
          "${prefix}_GROUP1_P",
          "${prefix}_GROUP2_P",
          "${prefix}_DIFF_P",
          "${prefix}_STD_DIFF_Z",
          "${prefix}_STD_DIFF_P";
    }

    my $cmd = qq{"$bash_path" -lc 'gzip -cd "$wide_output_for_shell" | head -n 1'};
    my $header = qx{$cmd};
    die "Failed to read header from wide subset $wide_output\n" unless defined $header && length $header;
    chomp $header;
    $header =~ s/\r$//;
    my %columns = map { $_ => 1 } split /\t/, $header;
    my @missing = grep { !$columns{$_} } @required_columns;
    if (@missing) {
        my $show = @missing > 8 ? 8 : scalar @missing;
        die "Wide subset file $wide_output is missing required columns for the current spec, for example: "
          . join(', ', @missing[0 .. $show - 1])
          . ". Rerun extract_wide_subset with --force before plotting.\n";
    }
}

sub oda_remote_file_exists {
    my ($bash_path, $workdir, $session_id, $basename) = @_;
    return 0 unless defined $basename && length $basename;
    my $cmd = qq{"$bash_path" -lc 'cd "$workdir" && perl "$oda_helper_unix" --dir4listing "~" --output-prefix "check_remote_plot_data" 2>&1'};
    my $output = qx{$cmd};
    return ($output =~ /^\Q$basename\E$/m) ? 1 : 0;
}

sub write_json_if_defined {
    my ($path, $data) = @_;
    #print STDERR "Path is not defined\n" and ;
    return unless defined $path && defined $data;
    my $win = cygpath_to_win($path);
    ensure_parent_dir($win);
    open my $fh, '>', $win or die "Cannot write $win: $!\n";
    print {$fh} pretty_json($data), "\n";
    close $fh;
    #print STDERR "Wrote JSON to $path\n";
}

sub pretty_json {
    my ($data) = @_;
    my $json = JSON::PP->new->ascii->pretty->canonical->encode($data);
    return $json;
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

sub stream_step_stderr {
    my ($path, $offset_ref) = @_;
    return unless defined($path) && length($path) && -f $path;
    return unless ref($offset_ref) eq 'SCALAR';
    open my $fh, '<', $path or return;
    binmode $fh;
    seek($fh, $$offset_ref, 0) or do {
        close $fh;
        return;
    };
    while (1) {
        my $chunk = '';
        my $read = read($fh, $chunk, 16 * 1024);
        last unless defined($read) && $read > 0;
        print STDERR $chunk;
        $$offset_ref += $read;
    }
    close $fh;
}

sub run_command_with_heartbeat {
    my (%args) = @_;
    my $command = $args{command};
    my $name = $args{name} || 'step';
    my $interval = $args{interval} // 0;
    my $stderr_path = $args{stderr_path} // '';

    my $pid = fork();
    if (!defined $pid) {
        warn "[warn] Could not start the $name heartbeat process: $!. Running without periodic updates.\n";
        return system($command);
    }
    if ($pid == 0) {
        exec($command);
        warn "Could not execute $name command: $!\n";
        exit 127;
    }

    local $| = 1;
    my $started = time();
    my $next_heartbeat = $started + $interval;
    my $stderr_offset = 0;
    print "[progress] $name is running (child PID $pid); status will be printed every ${interval}s.\n"
        if $interval > 0;
    while (1) {
        my $waited = waitpid($pid, WNOHANG);
        my $child_status = $waited == $pid ? $? : undef;
        stream_step_stderr($stderr_path, \$stderr_offset);
        if ($waited == $pid) {
            stream_step_stderr($stderr_path, \$stderr_offset);
            return $child_status;
        }
        return -1 if $waited == -1;

        my $now = time();
        if ($interval > 0 && $now >= $next_heartbeat) {
            print "[progress] $name is still running; elapsed "
                . format_elapsed_seconds($now - $started) . ".\n";
            $next_heartbeat += $interval while $next_heartbeat <= $now;
        }
        my $pause = $interval > 0 ? $next_heartbeat - $now : 0.25;
        $pause = 0.25 if $pause > 0.25;
        $pause = 0.05 if $pause < 0.05;
        select undef, undef, undef, $pause;
    }
}

sub apply_manhattan_label_options {
    my ($config) = @_;
    for my $key (qw(manhattan_gwas_label_size manhattan_gwas_label_halo_size)) {
        my $value = $manhattan_label_overrides{$key} // $ENV{uc $key} // $config->{$key} // 4;
        die "$key must be a positive number (halo size may be zero)\n"
            unless "$value" =~ /^(?:\d+(?:\.\d*)?|\.\d+)$/
                && ($key =~ /halo/ ? $value >= 0 : $value > 0);
        $config->{$key} = 0 + $value;
    }
}

sub plot_cache_config {
    my ($step_name, $runner) = @_;
    return $runner unless $step_name eq 'plot_manhattan'
        || $step_name eq 'plot_local_manhattan'
        || $step_name eq 'plot_local_gtf'
        || $step_name eq 'plot_forest';
    my %shared = map { $_ => 1 } qw(
        DATA_GZ SOURCE_LONG_GZ SOURCE_MODE PROJECT_TAG REFERENCE_BUILD
        EXTRACTOR_CONFIG_JSON DISPLAY_GWAS DISPLAY_GWAS_AVAILABLE
        DISPLAY_GWAS_MODE GROUP_TRACKS PAIR_DEFS
    );
    $shared{SAS_LOCAL_MACRO_DIR} = 1 if length($runner->{SAS_LOCAL_MACRO_DIR} // '');
    my %scoped;
    for my $key (keys %$runner) {
        my $used = $shared{$key};
        if ($step_name eq 'plot_manhattan') {
            $used ||= $key =~ /^(?:MANHATTAN_|OUTPUT_PREFIX$|HTML_TITLE$)/;
        } elsif ($step_name eq 'plot_local_manhattan' || $step_name eq 'plot_local_gtf') {
            $used ||= $key =~ /^(?:LOCAL_|TOP_HIT_|COMMON_ASSOC_|GTF_|MANHATTAN_)/;
        } else {
            $used ||= $key =~ /^(?:FOREST_|TOP_HIT_|COMMON_ASSOC_|TARGET_SNP_)/;
        }
        $scoped{$key} = $runner->{$key} if $used;
    }
    return \%scoped;
}

sub forest_csv_basename_for_targets {
    my (%args) = @_;
    my $name = $args{base_name} || 'forest_top_hits.csv';
    my $targets = $args{target_snps} || '';
    return $name unless length $targets;
    my @items = grep { length } map { trim($_) } split /,/, $targets;
    return $name unless @items;
    my $variant = @items == 1
        ? safe_name($items[0])
        : ('targets_' . substr(md5_hex($targets), 0, 12));
    if ($name =~ /\.csv$/) {
        $name =~ s/\.csv$/_${variant}.csv/;
        return $name;
    }
    return $name . '_' . $variant . '.csv';
}

sub run_step {
    my (%args) = @_;
    my $name = $args{name};
    my $command = $args{command};
    my $outputs = $args{outputs} || [];
    my $force = $args{force} || 0;
    my $cache_key = $args{cache_key} || '';
    my $legacy_cache_key = $args{legacy_cache_key} || '';
    my $cache_file = $args{cache_file} || '';
    my $step_started = time();
    unless ($force) {
        # Steps with no declared outputs (for example --local-sas-only debug
        # renders) must run; an empty list is not evidence of cached success.
        my $all_exist = @{$outputs} ? 1 : 0;
        for my $out (@{$outputs}) {
            my $win = cygpath_to_win($out);
            if (!defined $out || !length $out || !-s $win) {
                $all_exist = 0;
                last;
            }
        }
        if ($all_exist && length($cache_key)) {
            my $cached_key = '';
            my $cache_file_win = cygpath_to_win($cache_file);
            if (defined($cache_file_win) && length($cache_file_win)
                && open my $cache_fh, '<', $cache_file_win) {
                $cached_key = <$cache_fh> // '';
                close $cache_fh;
                $cached_key =~ s/\s+\z//;
            }
            if ($cached_key ne $cache_key && length($legacy_cache_key)
                && $cached_key eq $legacy_cache_key) {
                open my $cache_out, '>', $cache_file_win
                    or die "Cannot update plot request cache $cache_file_win: $!\n";
                print {$cache_out} "$cache_key\n";
                close $cache_out or die "Cannot close plot request cache $cache_file_win: $!\n";
                $cached_key = $cache_key;
                print "[cache] Migrated matching $name request key without rerunning the plot\n";
            }
            if ($cached_key ne $cache_key) {
                $all_exist = 0;
                print "[info] $name outputs belong to a different or unrecorded request; rerunning without requiring --force\n";
            }
        }
        if ($all_exist) {
            print "[skip] $name already has expected outputs\n";
            print_step_output_paths(
                name    => $name,
                outputs => $outputs,
                status  => 'reused',
            );
            print "[done] $name finished in " . format_elapsed_seconds(time() - $step_started) . " (reused existing outputs)\n";
            return;
        }
    }
    if (my $spec = $args{spec}) {
        if ($name eq 'merge_raw') {
            GWAS_Spec_Paths::assert_group_sources($spec);
        }
        elsif ($name eq 'standardize_diff' && ($spec->{source_mode} // '') eq 'precomputed_diff') {
            GWAS_Spec_Paths::assert_source($spec, 'input_diff', $name);
        }
        elsif ($name eq 'extract_wide_subset') {
            my $source = $spec->{source_mode} // '';
            GWAS_Spec_Paths::assert_source($spec, 'input_merged', $name) if $source eq 'merged_gwas_table';
            GWAS_Spec_Paths::assert_source($spec, 'input_stdized', $name) if $source eq 'precomputed_diff_stdized';
        }
    }
    print "[run] $name\n";
    my ($stderr_fh, $stderr_path) = tempfile('auto_prepare_step_stderr_XXXX', SUFFIX => '.log', TMPDIR => 1);
    close $stderr_fh;
    my $wrapped_command = qq{$command 2>"$stderr_path"};
    my $rc = run_command_with_heartbeat(
        command  => $wrapped_command,
        name     => $name,
        interval => $step_heartbeat_seconds,
        stderr_path => $stderr_path,
    );
    if ($rc != 0) {
        my $exit_code = $rc == -1 ? -1 : ($rc >> 8);
        my $stderr_text = '';
        if (open my $err_fh, '<', $stderr_path) {
            local $/;
            $stderr_text = <$err_fh> // '';
            close $err_fh;
        }
        unlink $stderr_path if defined $stderr_path && -f $stderr_path;
        my $hint = latest_step_log_hint($name);
        my $msg = "Step $name failed: $command\n";
        if (defined $stderr_text && $stderr_text =~ /\S/) {
            $stderr_text =~ s/\s+\z//;
            $msg .= "Captured stderr:\n$stderr_text\n";
        }
        if (defined $hint && length $hint) {
            $msg .= "Latest step log hint: $hint\n";
        }
        my $sas_space_failure = $exit_code == 73
          || $stderr_text =~ /(?:failure_class=sas_oda_space_exhaustion|SAS ODA exhausted its WORK\/storage space)/i;
        my $sas_infrastructure_abort = $exit_code == 134
          || $stderr_text =~ /(?:SIGABRT|native (?:process )?abort|SASPy.*abort|SAS process has terminated unexpectedly)/i;
        my $sas_remote_termination = $exit_code == 74
          || $stderr_text =~ /(?:failure_class=sas_oda_remote_session_termination|SAS_ODA_REMOTE_SESSION_TERMINATED|remote SAS ODA session terminated)/i;
        my $fallback_failure_class = $sas_space_failure
          ? 'sas_oda_space_exhaustion'
          : ($sas_infrastructure_abort ? 'sas_oda_infrastructure_abort'
            : ($sas_remote_termination ? 'sas_oda_remote_session_termination' : ''));
        my $fallback_enabled = ($sas_space_failure && $gnuplot_fallback_on_sas_space)
          || (($sas_infrastructure_abort || $sas_remote_termination) && $gnuplot_fallback_on_sas_failure);
        if ($fallback_enabled
            && $name =~ /^plot_(?:manhattan|local_manhattan|local_gtf|forest)$/) {
            if ($sas_space_failure) {
                print STDERR "[fallback] SAS ODA space exhaustion was classified as non-retryable for $name.\n";
            } elsif ($sas_remote_termination) {
                print STDERR "[fallback] Remote SAS ODA session termination was classified as non-retryable for $name (possible WORK/quota or memory pressure; unconfirmed).\n";
            } else {
                print STDERR "[fallback] SAS ODA/SASPy aborted with exit 134 (SIGABRT) for $name; the incomplete remote submission will not be repeated.\n";
            }
            print STDERR "[fallback] Running the equivalent local gnuplot stage instead of resubmitting the SAS job.\n";
            my ($fallback_ok, $fallback_note) = run_gnuplot_space_fallback(
                step          => $name,
                sas_exit_code => $exit_code,
                sas_log_hint  => $hint,
                failure_class => $fallback_failure_class,
            );
            if ($fallback_ok) {
                print "[done] $name completed via local gnuplot fallback in "
                    . format_elapsed_seconds(time() - $step_started) . "\n";
                return;
            }
            $msg .= "Gnuplot fallback also failed:\n$fallback_note\n";
        }
        die $msg;
    }
    unlink $stderr_path if defined $stderr_path && -f $stderr_path;
    if (length($cache_key) && length($cache_file)) {
        my $cache_file_win = cygpath_to_win($cache_file);
        open my $cache_fh, '>', $cache_file_win
          or die "Cannot write request cache marker $cache_file: $!\n";
        print {$cache_fh} "$cache_key\n";
        close $cache_fh
          or die "Cannot close request cache marker $cache_file: $!\n";
    }
    print_step_output_paths(
        name    => $name,
        outputs => $outputs,
        status  => 'generated',
    );
    print "[done] $name finished in " . format_elapsed_seconds(time() - $step_started) . "\n";
}

sub print_step_output_paths {
    my (%args) = @_;
    my $name = $args{name} || '';
    return unless $name =~ /^plot_/;
    my $outputs = $args{outputs} || [];
    my $status = $args{status} || 'available';
    for my $out (@{$outputs}) {
        next unless defined $out && length $out;
        my $local_path = cygpath_to_win($out);
        next unless defined $local_path && length $local_path && -s $local_path;
        print "[output] $name artifact ($status): $out\n";
    }
}

sub run_gnuplot_space_fallback {
    my (%args) = @_;
    my $wrapper = File::Spec->catfile($Bin, 'auto_prepare_and_run_diff_gwas_with_gnuplot.pl');
    return (0, "Gnuplot wrapper is missing: $wrapper") unless -f $wrapper;

    my @cmd = ($^X, $wrapper, '--spec', $spec_file, '--step', $args{step});
    push @cmd, ('--display-gwas', $display_gwas_override)
      if defined $display_gwas_override && length $display_gwas_override;
    my $fallback_target_snps = $target_snps_override || '';
    if ($args{step} eq 'plot_local_gtf' && length($local_gtf_label_snps_override || '')) {
        my %seen;
        my @combined = grep { length && !$seen{lc $_}++ }
          map { my $x = $_; $x =~ s/^\s+|\s+$//g; $x }
          split /,/, join(',', $fallback_target_snps, $local_gtf_label_snps_override);
        $fallback_target_snps = join(',', @combined);
    }
    push @cmd, ('--target-snps', $fallback_target_snps) if length $fallback_target_snps;
    push @cmd, ('--target-snp-genes', $target_snp_genes_override)
      if defined $target_snp_genes_override && length $target_snp_genes_override;
    push @cmd, ('--ld-snps', $local_ld_snps_override)
      if defined $local_ld_snps_override && length $local_ld_snps_override;
    if ($highlight_high_ld_snps) {
        push @cmd, '--highlight-high-ld-snps';
        push @cmd, ('--ld-marker-symbol', $local_ld_marker_symbol);
        push @cmd, ('--ld-marker-color', $local_ld_marker_color);
        push @cmd, ('--ld-display-mode', $local_ld_display_mode);
        push @cmd, ('--ld-population', $local_ld_population_override);
        push @cmd, ('--ld-reference-snp', $local_ld_reference_snp)
          if length $local_ld_reference_snp;
        push @cmd, ('--ld-cache', $local_ld_cache_override)
          if length $local_ld_cache_override;
        push @cmd, ('--ld-r2-threshold', 0 + $local_ld_r2_threshold_override);
        push @cmd, '--no-ld-web-fallback' unless $local_ld_web_fallback;
        my $gnuplot_colors = join(',', map {
            my $c = $_; $c =~ s/^CX/#/i; lc($c)
        } grep { length } split /[\s,]+/, $local_ld_heatmap_colors);
        push @cmd, ('--ld-heatmap-colors', $gnuplot_colors);
        push @cmd, ('--ld-r2-values', $local_ld_r2_values_override)
          if length $local_ld_r2_values_override;
    }
    push @cmd, ('--ld-audit-file', $local_ld_audit_file_override)
      if defined $local_ld_audit_file_override && length $local_ld_audit_file_override;
    push @cmd, ('--reference-build', $reference_build_override)
      if defined $reference_build_override && length $reference_build_override;
    push @cmd, ('--local-gtf-window-bp', $local_gtf_window_bp_override)
      if defined $local_gtf_window_bp_override && length $local_gtf_window_bp_override;
    push @cmd, ('--local-max-hits-per-fig', $local_max_hits_per_fig_override)
      if defined $local_max_hits_per_fig_override && $local_max_hits_per_fig_override > 0;
    if (defined $get_common_associations && $get_common_associations) {
        my $threshold = length($common_assoc_top_hit_threshold_override || '')
          ? $common_assoc_top_hit_threshold_override
          : (length($common_association_cli_threshold || '') ? $common_association_cli_threshold : 1);
        push @cmd, "--get-common-associations=$threshold";
    }
    push @cmd, '--force' if $force_requested;

    print "[fallback command] " . join(' ', map { shell_quote_for_display($_) } @cmd) . "\n";
    my $fallback_rc = system(@cmd);
    my $fallback_exit = $fallback_rc == -1 ? -1 : ($fallback_rc >> 8);
    my $status_path = File::Spec->catfile(
        $Bin,
        'gnuplot_fallback_' . strftime('%Y%m%d_%H%M%S', localtime()) . '.status.json',
    );
    if (open my $status_fh, '>', $status_path) {
        print {$status_fh} JSON::PP->new->canonical(1)->pretty(1)->encode({
            failure_class       => ($args{failure_class} || 'sas_oda_space_exhaustion'),
            sas_retryable       => JSON::PP::false,
            sas_exit_code       => $args{sas_exit_code},
            sas_log_hint        => ($args{sas_log_hint} || ''),
            fallback_backend    => 'gnuplot',
            fallback_step       => $args{step},
            fallback_command    => \@cmd,
            fallback_exit_code  => $fallback_exit,
            fallback_success    => $fallback_exit == 0 ? JSON::PP::true : JSON::PP::false,
            created_at          => strftime('%Y-%m-%dT%H:%M:%S%z', localtime()),
        });
        close $status_fh;
        print "[fallback status] $status_path\n";
    }
    return $fallback_exit == 0
      ? (1, "local gnuplot fallback succeeded")
      : (0, "command exited with status $fallback_exit; status file: $status_path");
}

sub shell_quote_for_display {
    my ($text) = @_;
    $text //= '';
    return $text if $text =~ m{^[A-Za-z0-9_./:=,+-]+$};
    $text =~ s/'/'"'"'/g;
    return "'$text'";
}

sub latest_step_log_hint {
    my ($step_name) = @_;
    my %patterns = (
        plot_local_manhattan => 'run_local_hits_manhattan_png_*',
        plot_local_gtf => 'run_local_hits_with_gtf_*',
        plot_manhattan => 'run_manhattan4diffgwas_png_*',
        plot_forest => 'run_top_hits_forest_plot_*',
    );
    my $pattern = $patterns{$step_name} || return '';
    my @dirs = grep { -d $_ } glob(File::Spec->catfile($Bin, $pattern));
    return '' unless @dirs;
    @dirs = sort { (stat($b))[9] <=> (stat($a))[9] } @dirs;
    my $log = File::Spec->catfile($dirs[0], 'output.html.info.txt');
    return -f $log ? $log : $dirs[0];
}

sub resolve_step_selection {
    my (%args) = @_;
    my @step_args = @{ $args{step_args} || [] };
    my %step_flag = %{ $args{step_flag} || {} };
    my $from_step = canonical_step_name($args{from_step} // '');
    my $to_step = canonical_step_name($args{to_step} // '');
    my @step_defs = @{ $args{step_defs} || [] };
    my @available = map { $_->{name} } @step_defs;
    my %available = map { $_ => 1 } @available;

    my @explicit_steps;
    for my $raw (@step_args) {
        push @explicit_steps, grep { length } map { canonical_step_name($_) } split /\s*,\s*/, ($raw // '');
    }
    for my $name (sort keys %step_flag) {
        push @explicit_steps, $name if $step_flag{$name};
    }
    my %explicit_requested = map { $_ => 1 } @explicit_steps;

    my %selected;
    my $selection_mode = 'full_pipeline';

    if (@explicit_steps) {
        $selection_mode = 'explicit_steps';
        for my $name (@explicit_steps) {
            die "Unknown step: $name\n" unless $available{$name};
            $selected{$name} = 1;
        }
    }
    elsif (length $from_step || length $to_step) {
        $selection_mode = 'step_range';
        die "Unknown from-step: $from_step\n" if length $from_step && !$available{$from_step};
        die "Unknown to-step: $to_step\n" if length $to_step && !$available{$to_step};
        my $seen_start = !length $from_step;
        for my $name (@available) {
            $seen_start = 1 if length $from_step && $name eq $from_step;
            next unless $seen_start;
            $selected{$name} = 1;
            last if length $to_step && $name eq $to_step;
        }
        if (length $from_step && !$selected{$from_step}) {
            die "from-step $from_step is not active for this source_mode/plot selection\n";
        }
        if (length $to_step && !$selected{$to_step}) {
            die "to-step $to_step is not active for this source_mode/plot selection\n";
        }
    }
    else {
        %selected = %available;
    }

    # Common-association SAS macros must consume the direct PLINK2 cache rather
    # than launching HaploReg queries during the remote plot.  Treat this
    # preparation step as a dependency even when the caller requests only a
    # plot rerun explicitly.
    if ($available{prepare_top_hit_ld}
        && grep { $selected{$_} } qw(plot_manhattan plot_local_manhattan plot_local_gtf plot_forest)) {
        $selected{prepare_top_hit_ld} = 1;
    }

    my @selected_order = grep { $selected{$_} } @available;
    return {
        selected       => \%selected,
        selected_order => \@selected_order,
        available      => \@available,
        selection_mode => $selection_mode,
        explicit_requested => \%explicit_requested,
    };
}

sub print_step_catalog {
    my ($step_defs, $step_selection) = @_;
    print "Available pipeline steps for the current spec:\n";
    for my $step (@{$step_defs}) {
        my $status = (exists $step->{enabled} && !$step->{enabled}) ? 'inactive' : 'active';
        print "  $step->{name} [$status]\n";
        print "    $step->{description}\n" if defined $step->{description} && length $step->{description};
    }
    print "\nCurrent selection mode: $step_selection->{selection_mode}\n";
    print "Selected steps in execution order:\n";
    print "  $_\n" for @{ $step_selection->{selected_order} };
}

sub canonical_step_name {
    my ($name) = @_;
    return '' unless defined $name;
    $name =~ s/^\s+|\s+$//g;
    $name =~ tr/A-Z/a-z/;
    $name =~ s/-/_/g;
    return $name;
}

sub print_summary {
    my ($summary) = @_;
    print "Automation complete.\n";
    for my $key (sort keys %{$summary}) {
        my $value = $summary->{$key};
        if (ref($value) eq 'ARRAY') {
            print "$key:\n";
            print "  $_\n" for @{$value};
        }
        else {
            print "$key: $value\n";
        }
    }
}

sub ensure_parent_dir {
    my ($path) = @_;
    # Cygwin's File::Spec treats backslashes as filename characters, although
    # its filesystem calls accept drive-letter paths. Normalize before splitting.
    $path =~ s{\\}{/}g if $^O =~ /^(?:cygwin|MSWin32)$/i;
    my ($vol, $dir) = File::Spec->splitpath($path);
    my $parent = File::Spec->catpath($vol, $dir, '');
    return unless length $parent;
    make_path($parent) unless -d $parent;
    die "Cannot create parent directory $parent\n" unless -d $parent;
}

sub load_json {
    my ($path) = @_;
    open my $fh, '<', $path or die "Cannot read $path: $!\n";
    local $/;
    my $json = <$fh>;
    close $fh;
    my $cfg = decode_json($json);
    die "JSON root must be an object: $path\n" unless ref($cfg) eq 'HASH';
    return $cfg;
}

sub load_alias_override_file {
    my ($path) = @_;
    return {} unless defined $path && length $path;
    my $cfg = load_json($path);
    validate_alias_override_spec($cfg);
    return $cfg;
}

sub merge_alias_override_specs {
    my ($base, $extra) = @_;
    $base = {} unless ref($base) eq 'HASH';
    $extra = {} unless ref($extra) eq 'HASH';
    my %merged = %{$base};
    for my $key (keys %{$extra}) {
        my @vals = ref($extra->{$key}) eq 'ARRAY' ? @{ $extra->{$key} } : ($extra->{$key});
        my @base_vals = exists $merged{$key}
          ? (ref($merged{$key}) eq 'ARRAY' ? @{ $merged{$key} } : ($merged{$key}))
          : ();
        my %seen;
        $merged{$key} = [
            grep { defined $_ && length $_ && !$seen{ normalize_header_name($_) }++ }
            (@vals, @base_vals)
        ];
    }
    return \%merged;
}

sub cfg_or {
    my ($cfg, $key, $fallback) = @_;
    return $fallback unless exists $cfg->{$key};
    return $cfg->{$key};
}

sub script_root_dir {
    my $dir = eval { abs_path($Bin) } || File::Spec->rel2abs($Bin) || $Bin;
    return normalize_unix_path($dir);
}

sub resolve_pipeline_workdir {
    my (%args) = @_;
    my $spec = $args{spec} || {};
    my $fallback = normalize_unix_path($args{fallback} // $Bin);

    if (defined $ENV{PIPELINE_WORKDIR} && length $ENV{PIPELINE_WORKDIR}) {
        my $env_workdir = normalize_unix_path($ENV{PIPELINE_WORKDIR});
        $spec->{workdir} = $env_workdir if ref($spec) eq 'HASH';
        return $env_workdir;
    }

    my $configured = normalize_unix_path(cfg_or($spec, 'workdir', $fallback));
    return $configured if $ENV{PIPELINE_RESPECT_SPEC_WORKDIR};

    if (
        length($configured)
        && length($fallback)
        && $configured ne $fallback
      )
    {
        warn "[info] Overriding spec workdir '$configured' with current pipeline directory '$fallback' for portable execution.\n";
        $spec->{workdir} = $fallback if ref($spec) eq 'HASH';
        return $fallback;
    }

    $spec->{workdir} = $configured if ref($spec) eq 'HASH';
    return $configured;
}

sub normalize_target_snp_gene_overrides {
    my ($raw) = @_;
    return '' unless defined $raw;
    if (ref($raw) eq 'HASH') {
        return join(
            ',',
            map {
                my $gene = $raw->{$_};
                defined($gene) && length($gene)
                  ? ($_.':' . $gene)
                  : ()
            } sort keys %{$raw}
        );
    }
    return $raw if !ref($raw);
    return '';
}

sub population_map_to_string {
    my ($raw) = @_;
    return '' unless defined $raw;
    if (ref($raw) eq 'HASH') {
        return join(
            ',',
            map {
                my $value = $raw->{$_};
                defined($value) && length($value) ? ($_. '=' . $value) : ()
            } sort keys %{$raw}
        );
    }
    return $raw if !ref($raw);
    return '';
}

sub safe_name {
    my ($text) = @_;
    $text = 'diff_gwas' unless defined $text && length $text;
    $text =~ s/[^\w.+-]+/_/g;
    $text =~ s/_+/_/g;
    $text =~ s/^_+|_+$//g;
    return $text;
}

sub safe_track_column_name {
    my ($label) = @_;
    $label = '' unless defined $label;
    $label =~ s/\+/_PLUS_/g;
    $label =~ s/[^A-Za-z0-9_]+/_/g;
    $label =~ s/_+/_/g;
    $label =~ s/^_+|_+$//g;
    return $label || 'GROUP';
}

sub trim {
    my ($value) = @_;
    return '' unless defined $value;
    $value =~ s/^\s+//;
    $value =~ s/\s+$//;
    return $value;
}

sub differential_threshold_fallback_value {
    my ($primary, $fallback) = @_;
    $primary = trim($primary);
    $fallback = trim($fallback);
    return $fallback if length $fallback;
    return '1e-5' if normalized_numeric_text($primary) eq normalized_numeric_text('1e-6');
    return '';
}

sub build_differential_threshold_ladder {
    my ($primary, $fallback) = @_;
    $primary = trim($primary);
    my $resolved_fallback = differential_threshold_fallback_value($primary, $fallback);
    my @vals;
    for my $value ($primary, $resolved_fallback) {
        next unless defined $value && length $value;
        push @vals, $value unless grep { $_ eq $value } @vals;
    }
    return join(' ', @vals);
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

sub resolve_project_relative_path {
    my ($path) = @_;
    return '' unless defined($path) && length($path);
    return normalize_unix_path($path)
        if $path =~ m{^(?:[A-Za-z]:[\\/]|/|\\\\)};
    return normalize_unix_path(File::Spec->catfile($Bin, $path));
}

sub build_standardize_cli_args {
    my (%args) = @_;
    my $method = trim($args{method});
    $method = 'mean_sd' unless length $method;
    my $text = qq{ --method $method};
    if (defined $args{clip_lower_quantile} && length trim($args{clip_lower_quantile})) {
        $text .= qq{ --clip-lower-quantile } . trim($args{clip_lower_quantile});
    }
    if (defined $args{clip_upper_quantile} && length trim($args{clip_upper_quantile})) {
        $text .= qq{ --clip-upper-quantile } . trim($args{clip_upper_quantile});
    }
    return $text;
}

sub infer_group_label {
    my ($tag) = @_;
    return '' unless defined $tag;
    my $label = $tag;
    $label =~ s/^.*?_W\d+_//;
    $label =~ s/^SCZ_//;
    $label =~ s/_/ /g;
    return $label;
}

sub normalize_unix_path {
    my ($path) = @_;
    return '' unless defined $path;
    my $is_unc = ($path =~ m{^(?:\\\\|//)[^\\/]+[\\/]} ) ? 1 : 0;
    $path =~ s{\\}{/}g;
    $path =~ s{//+}{/}g;
    $path = '/' . $path if $is_unc && $path !~ m{^//};
    return PipelineRuntimeEnv::cygwin_drive_path($path) if $path =~ m{^/};
    return $path;
}

sub cygpath_to_win {
    my ($path) = @_;
    #print STDERR "Path is not defined\n" and ;
    return '' unless defined $path;
    #print STDERR "Path is defined as $path\n" and ;
    return $path  if $path =~ /^[A-Za-z]:[\\\/]/;
    return $path if $^O !~ /^(?:cygwin|MSWin32)$/i;
    if ($path =~ m{^/mnt/([A-Za-z])/(.*)$}) {
        my ($drive, $rest) = ($1, $2);
        $rest =~ s{/}{\\}g;
        #print STDERR "Path is defined as $path and converted to $drive:\\$rest\n" and; 
        return uc($drive) . ":\\" . $rest;
    }
    if ($path =~ m{^/cygdrive/([A-Za-z])/(.*)$}) {
        my ($drive, $rest) = ($1, $2);
        $rest =~ s{/}{\\}g;
        return uc($drive) . ":\\" . $rest;
    }
    if ($^O eq 'cygwin') {
        open my $fh, '-|', '/usr/bin/cygpath', '-m', $path
          or die "Cannot convert Cygwin path $path: $!\n";
        my $converted = <$fh>;
        close $fh or die "cygpath failed for $path\n";
        die "cygpath returned no path for $path\n" unless defined $converted;
        $converted =~ s/[\r\n]+$//;
        return $converted;
    }
    my $win = $path;
    $win =~ s{/}{\\}g;
    #print STDERR "Path is defined as $path and converted to $win\n" and ;
    return $win;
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
    my @parts = grep { length && !$seen{$_}++ } map {
        my $population = $_ eq 'ASN' ? 'EAS' : $_;
        $population;
    } grep { length } split /[,+\s]+/, $value;
    return join(',', @parts);
}

sub haploreg_population_for_local_spec {
    my ($value) = @_;
    my @parts = grep { length } split /[,+\s]+/, uc(trim($value // 'EUR'));
    @parts = qw(EUR AFR AMR ASN) if @parts == 1 && $parts[0] eq 'MAJOR4';
    my $population = $parts[0] || 'EUR';
    $population = 'ASN' if $population eq 'EAS';
    warn "[warn] HaploReg4 backup accepts one population; using $population for local-LD fallback.\n"
        if @parts > 1;
    return $population;
}

sub plink_reference_is_available {
    my (%args) = @_;
    my $plink2 = cygpath_to_win($args{plink2} || '');
    return 0 unless length($plink2) && (-f $plink2 || $plink2 !~ m{[\\/]});
    my $pfile = cygpath_to_win($args{pfile} || '');
    if (length $pfile) {
        return 1 if -s "$pfile.pgen"
            && (-s "$pfile.pvar" || -s "$pfile.pvar.zst")
            && -s "$pfile.psam";
    }
    my $bfile = cygpath_to_win($args{bfile} || '');
    return length($bfile) && -s "$bfile.bed" && -s "$bfile.bim" && -s "$bfile.fam";
}

sub resolve_plink2_ld_cache_for_plot {
    my (%args) = @_;
    return ('', 0) unless plink_reference_is_available(%args);
    my @queries = grep { length } map { trim($_) } split /,/, ($args{query_snps} || $args{query_snp} || '');
    return ('', 0) unless @queries;
    my $helper = File::Spec->catfile(
        $Bin, 'DiffGWASDeps',
        @queries > 1 ? 'build_plink2_local_ld_cache.pl' : 'resolve_plink2_local_ld.pl'
    );
    return ('', 0) unless -f $helper;
    my $population_list = plink_local_populations($args{populations});
    my $population_tag = lc($population_list || 'all');
    $population_tag =~ s/[^a-z0-9]+/_/g;
    my $query_tag = @queries > 1
        ? scalar(@queries) . '_queries_' . substr(md5_hex(join(',', map { lc } @queries)), 0, 10)
        : safe_name($queries[0]);
    my $threshold_tag = safe_name($args{min_r2});
    my $window_tag = safe_name(0 + ($args{window_kb} // 1000));
    my $cache = File::Spec->catfile(
        $args{output_dir},
        "local_ld_${query_tag}_${population_tag}_r2_${threshold_tag}_w${window_tag}.plink2_1kg_phase3.tsv",
    );
    return ($cache, 1) if !$args{force} && -s cygpath_to_win($cache);
    my @cmd = (
        $^X, cygpath_to_win($helper),
        (@queries > 1 ? ('--query-snps', join(',', @queries)) : ('--query-snp', $queries[0])),
        '--plink2', cygpath_to_win($args{plink2}),
        '--populations', $population_list,
        '--min-r2', 0 + ($args{min_r2} // 0),
        '--window-kb', 0 + ($args{window_kb} // 1000),
        '--output', cygpath_to_win($cache),
        '--quiet',
    );
    if (length($args{pfile} || '')) {
        push @cmd, '--pfile', cygpath_to_win($args{pfile});
    }
    elsif (length($args{bfile} || '')) {
        push @cmd, '--bfile', cygpath_to_win($args{bfile});
    }
    print "[prep] Calculating local LD directly with PLINK2 using 1000 Genomes populations $population_list.\n";
    my $rc = system(@cmd);
    return ('', 0) if $rc != 0 || !-s cygpath_to_win($cache);
    return ($cache, 1);
}

sub resolve_high_ld_snps_for_plot {
    my (%args) = @_;
    my $helper = File::Spec->catfile($Bin, 'DiffGWASDeps', 'resolve_haploreg_high_ld.pl');
    unless (-f $helper) {
        warn "[warn] High-LD resolver is missing: $helper\n";
        return '';
    }
    my $cache_dir = File::Spec->catdir($Bin, 'cache', 'haploreg_ld');
    make_path($cache_dir) unless -d $cache_dir;
    my $web_cache = File::Spec->catfile($cache_dir, 'high_ld_queries.tsv');
    my @cmd = (
        $^X, $helper,
        '--query-snps', $args{query_snps},
        '--population', $args{population},
        '--min-r2', $args{min_r2},
        '--web-cache', $web_cache,
    );
    my $local_cache = normalize_unix_path($args{local_cache} || '');
    push @cmd, ('--local-cache', $local_cache)
        if length($local_cache) && -s $local_cache;
    push @cmd, '--no-web-fallback' unless $args{web_fallback};
    my ($ld_snps, $ld_r2_pairs) = ('', '');
    if (open my $pipe, '-|', @cmd) {
        while (my $line = <$pipe>) {
            chomp $line;
            $ld_snps = $1 if $line =~ /^LD_SNPS\t(.*)$/;
            $ld_r2_pairs = $1 if $line =~ /^LD_R2_PAIRS\t(.*)$/;
        }
        my $ok = close $pipe;
        warn "[warn] High-LD resolver failed; SAS plots will continue without LD marker overlays.\n"
            unless $ok;
    }
    else {
        warn "[warn] Cannot start high-LD resolver $helper: $!\n";
    }
    if (length($ld_snps)) {
        print "[prep] SAS/gnuplot high-LD marker set ($args{population}, r2 >= $args{min_r2}): $ld_snps\n";
    }
    else {
        print "[warn] No high-LD proxies resolved for $args{query_snps}; no LD marker overlay will be drawn.\n";
    }
    return ($ld_snps, $ld_r2_pairs);
}

sub usage {
    return <<"USAGE";
Usage:
  perl auto_prepare_and_run_diff_gwas.pl --spec comparison_spec.json [options]
  perl auto_prepare_and_run_diff_gwas.pl --gwas-dir /mnt/e/path/to/gwas_dir --generate-spec-only [options]

Plot selection for the SAS ODA backend:
  --plots LIST selects plot families during a normal preprocessing + plotting run.
  --step plot_NAME runs only the named plot stage from prepared data. Repeat
  --step to request several exact plot stages. Avoid combining --plots and
  --step; use --step when the goal is to regenerate only specific plots.

Options:
  --spec FILE.json      Required comparison spec
  --gwas-dir DIR        Scan a directory of potential raw GWAS summary-statistics files and draft a spec JSON
  --input-merged FILE   Import one combined GWAS table, preserving supplied meta-analysis tracks
  --spec-out FILE.json  Where to write the auto-generated spec JSON
  --raw-column-alias-config FILE.json
                       Optional JSON mapping canonical raw columns like ID/POS/PVAL
                       to exact input header names for new GWAS formats.
                       On failure, the skipped-file message lists mapped and
                       missing required fields and prints a JSON template.
  --group-label FILE_OR_ACCESSION=LABEL
                       Repeat to label accession-only inputs, for example
                       GCST90018574=EAS and GCST90018794=EUR+EAS.
  --preview-spec        Print the inferred spec JSON to STDOUT before writing it
  --mode MODE           full|configs . Default: full
  --skip-plots          Generate/prepare data but do not call SAS ODA runners
  --plots LIST          Plot families for a normal full-pipeline run. Comma-separated;
                        default: manhattan,local_manhattan,local_gtf
  --manhattan-all-snps  Include every coordinate-valid SNP in genome-wide Manhattan
                        instead of the default any-displayed-GWAS P < 0.05 filter.
  --include-x-chr       Include chromosome X / 23 in genomewide Manhattan.
                        Default: X / 23 excluded; --manhattan-all-snps does not change this.
  --[no-]compute-meta   Calculated meta-analysis is OFF by default. Enable it
                       only when cohorts do not overlap, or supply a justified rho.
                       Supplied meta tracks in merged input remain available.
  --[no-]exclude-strand-ambiguous
                       Default: exclude A/T and C/G pairs with uncertain strand.
                       This can remove real hits; inspect exclusion counts.
                       Disable only after independent allele-orientation checks.
  --max-eaf-abs-diff N|none
                       Difference in effect-allele frequency across paired GWASs.
                       Default: none. A positive limit may remove real
                       ancestry-enriched SNPs; use only for justified QC after
                       harmonizing effect alleles and checking frequency sources.
  Spec key top_hit_maf_threshold
                       Default: 0; no top-hit MAF filter, unknown MAF retained.
                       Positive cutoffs exclude unknown MAF and can remove
                       population-specific signals with low MAF in one group.
                       The schizophrenia female/male demo uses 0.01 within EUR;
                       that threshold is not a cross-ancestry default.
                       A SNP missing from either group cannot form a paired
                       differential result even with these filters off.
  --exclude-manhattan-tracks LIST  Remove comma-separated genomewide scatter tracks.
  --manhattan-top-logp N  Cap -log10(P) in each genomewide Manhattan track.
                         N is an integer of at least 8; default: 8.
  --manhattan-gwas-label-size N
                       Genomewide track-label font size. Default: 4.
  --manhattan-gwas-label-halo-size N
                       White label-underlay size. Default: 4; 0 disables it.
                       Spec keys: manhattan_gwas_label_size and
                       manhattan_gwas_label_halo_size. Uppercase environment
                       variables of the same names are also accepted.
  --top-hit-differential-p-mode MODE
                       Choose raw or standardized differential P for the local
                       top-hit cutoff top_hit_signal_thrshd (default: raw).
                       Spec key: top_hit_differential_p_mode. This changes
                       selection for local Manhattan/GTF and forest top hits;
                       it does not change the plotted P tracks. Standardized
                       P is visualization-derived; treat selected hits as
                       exploratory, not calibrated association significance.
  --[no-]standardized-p-tracks
                       Add/remove standardized differential P tracks in genomewide
                       Manhattan, local Manhattan, and local GTF plots. Default: off.
  --exclude-manhattan-track-regex PATTERN
                        Remove genomewide tracks matching a Perl regular expression.
  --manhattan-track-order LIST     Put listed genomewide tracks first, bottom to top.
  --exclude-local-manhattan-tracks LIST  Remove local Manhattan scatter tracks.
  --local-manhattan-track-order LIST     Put listed local Manhattan tracks first, bottom to top.
  --exclude-local-gtf-tracks LIST        Remove local GTF scatter tracks.
  --local-gtf-track-order LIST           Put listed local GTF tracks first, bottom to top.
                       Use META, DIFFERENTIAL, track IDs, or /PATTERN/[imsx].
                       Regex tokens may be mixed with exact names; remaining tracks retain order.
  --force               Rerun steps even if expected outputs already exist
  --step-heartbeat-seconds N
                       Print elapsed-time progress for running steps every N seconds.
                       Default: 60; use 0 to disable.
  --list-steps          Print the available step names for the current spec and exit
  --check-paths         Inspect configured local paths and exit before starting any GWAS stages
  --step NAME           Run only one named pipeline step; repeat or comma-separate for several.
                        For plot-only reruns use plot_manhattan, plot_local_manhattan,
                        plot_local_gtf, or plot_forest. Explicit plot steps run even when
                        that family is absent from --plots.
  --from-step NAME      Run from a named step onward
  --to-step NAME        Stop after a named step
  --merge-raw           Convenience alias for --step merge_raw
  --sort-long           Convenience alias for --step sort_long
  --diff-pairs          Convenience alias for --step diff_pairs
  --standardize-diff    Convenience alias for --step standardize_diff
  --extract-wide-subset Convenience alias for --step extract_wide_subset
  --step prepare_top_hit_ld
                       In common-association mode, verify candidates and build
                       the direct PLINK2/1KG LD cache before any plot upload.
  --plot-manhattan      Convenience alias for --step plot_manhattan
  --plot-local-manhattan Convenience alias for --step plot_local_manhattan
  --plot-local-gtf      Convenience alias for --step plot_local_gtf
  --plot-forest         Convenience alias for --step plot_forest
  --emit-local-sas-scripts
                      Also emit local desktop-SAS runnable plot scripts for
                      plot_manhattan, plot_local_manhattan, plot_local_gtf,
                      and plot_forest.
  --local-sas-only     Emit the local desktop-SAS plot scripts and stop before
                       any SAS ODA submit/upload work for plot steps.
  --top-hit-selection-method ld|distance
                       Select independent leads by LD clumping (default) or
                       use the legacy physical-distance rule.
  --top-hit-ld-source PLINK2_1KG|HAPLOREG4
                       Prefer direct PLINK2/1000 Genomes LD (default).
                       HaploReg4 is used only as a configured fallback when
                       the genotype reference is unavailable.
  --top-hit-ld-pfile PREFIX
                       PLINK2 1000 Genomes pfile prefix.
  --top-hit-ld-bfile PREFIX
                       Alternative biallelic PLINK bed/bim/fam prefix.
  --top-hit-ld-plink2 EXE
                       PLINK2 executable path.
  --top-hit-ld-r2-threshold N
                       Prune candidate SNPs at r2 >= N. Default: 0.1.
  --top-hit-ld-populations "EUR ASN"
                       1000 Genomes superpopulations (for example EUR EAS).
  --top-hit-ld-population-rule ANY|ALL
                       Prune when LD is present in any requested population
                       (default) or in all requested populations.
  --top-hit-ld-cache-tsv FILE
                       Normalized LD cache. Used as the HaploReg backup cache
                       when PLINK2/1000 Genomes is unavailable.
  --top-hit-ld-cache-min-r2 N
                       Minimum r2 represented by the cache. Default: 0.2.
  --top-hit-ld-cache-miss-action WEB|FAIL
                       Query HaploReg on a cache miss (default) or fail that
                       lookup without a web request.
  --top-hit-dist-bp N  Total physical span used only as the LD-query failure
                       fallback when LD selection is active.
  --top-hit-max-loci N Stop after N independent leads; 0 means no limit.
                       Spec key: top_hit_max_loci. Applies to automatic local
                       Manhattan/GTF and forest hit selection. It does not
                       limit the candidate SNPs assessed for LD.
  --top-hit-1kg-maf-filter
                       For top hits with UNKNOWN MAF, query 1000 Genomes Phase 3
                       AFR, AMR, EAS, EUR, SAS and exclude only when all five
                       have MAF below 0.01. Default: off. Missing reference SNPs
                       remain UNKNOWN. Spec key: top_hit_1kg_maf_filter.
  --top-hit-1kg-maf-threshold N
                       Change the optional 1KG cutoff (default: 0.01).
  --local-max-hits-per-fig N
                       Requested upper bound for local top-hit columns per panel.
                       Current pipeline maximum is 15.
  --local-manhattan-window-bp BP
                       Override the local Manhattan genomic half-window only.
                       Alias: --local-window-bp. Default: 1e7.
  --manhattan-title TEXT
  --local-manhattan-title TEXT
  --local-gtf-title TEXT
  --forest-title TEXT
                       Override the visible/HTML title for the corresponding
                       plot family without editing the JSON specification.
  --figure-width N --figure-height N
                       Apply one pixel size to every requested plot type.
                       Plot-specific options below take precedence.
  --manhattan-fig-width N --manhattan-fig-height N
                       Genome-wide Manhattan PNG dimensions in pixels.
  --local-manhattan-fig-width N --local-manhattan-fig-height N
                       Local Manhattan PNG dimensions in pixels.
  --local-gtf-fig-width N --local-gtf-fig-height N
                       Local association-plus-GTF PNG dimensions in pixels.
  --forest-fig-width N --forest-fig-height N
                       Forest-plot PNG dimensions in pixels. All dimensions
                       must be between 200 and 10000.
  --local-manhattan-angle4xaxis-label N
                       Override the SNP/gene label rotation angle in local
                       top-hit Manhattan panels. Default is macro-driven.
  --local-manhattan-xgrp-y-pos N
                       Override the vertical position of SNP/gene labels in
                       local top-hit Manhattan panels.
                       Please change its negative value by enlarging it,
                       such as -4 to -2 to move the labels up, avoiding overlap
                       with the bottom x-axis reference line.
  --local-manhattan-yoffset-top N
                       Override the top y-axis offset used to make room for
                       local Manhattan SNP/gene labels.
  --local-manhattan-yoffset-bottom N
                       Override the bottom y-axis offset paired with the top
                       offset for local Manhattan label layout. It does not change
                       the bottom xgrp label offset, instead which is controlled
                       by --local-manhattan-xgrp-y-pos.
  --local-manhattan-fontsize N
                       Override the base SAS font size used by the local
                       Manhattan macro, including SNP/gene label sizing.
  --local-manhattan-y-axis-label-size N
                       Override the y-axis title font size for local Manhattan.
  --local-manhattan-y-axis-value-size N
                       Override the y-axis tick font size for local Manhattan.
  --target-snps rs1,rs2,rs3
  --target-snp-genes rs1:GENE1,rs2:GENE2
                       Use an explicit SNP list, in the provided order, for the
                       local Manhattan and local GTF plot stages instead of
                       automatic top-hit picking.
  --display-gwas LIST
                       Optional comma-separated GWAS track selection shared by
                       both SAS ODA and gnuplot pipelines. Use pair prefixes
                       such as ALL,EUR,ASN for differential tracks and GWAS
                       labels such as ALL_FEMALE or EUR_MALE for single-GWAS
                       tracks. When only one GWAS track is selected, the
                       pipeline renders single-GWAS genomewide/local Manhattan
                       and local GTF plots and uses that selected GWAS for
                       top-hit selection unless --target-snps is provided.
                       LIST also accepts /PATTERN/[imsx] tokens, which match
                       track IDs, variable names, and display labels.
  --manhattan-differential-p-mode MODE
                       raw|standardized. Default: raw. Differential Manhattan
                       panels use PREFIX_DIFF_P by default; standardized mode
                       is retained only for reproducing legacy visualizations.
  --standardize-method NAME
                       Differential standardization method passed to
                       standardize_diff_gwas_zscore.pl. Supported values:
                       mean_sd, mean_sd_clipped. Default: mean_sd.
  --clip-lower-quantile Q
                       Lower winsorization quantile used by
                       --standardize-method mean_sd_clipped. Default: 0.001.
  --clip-upper-quantile Q
                       Upper winsorization quantile used by
                       --standardize-method mean_sd_clipped. Default: 0.999.
  --reference-build BUILD
                       Optional genome-build override for local gene-track
                       annotations. Accepted values: hg19, hg38, t2t. When
                       omitted, the pipeline first looks for build tokens in
                       input filenames and headers, then falls back to hg38.
  --saspy-cfgname NAME Select a SASPy profile explicitly: oda (default),
                       winlocal, winlocal_com, or linuxlocal. No retry to ODA
                       occurs if the requested local connection fails.
  --saspy-cfgfile FILE
                       SASPy configuration for the selected profile. Requires
                       SASPy and a licensed SAS installation for local profiles.
  --local-sas-macro-dir DIR
                       Use a Windows SAS autocall library with winlocal or
                       winlocal_com. An unavailable library enables the bootstrap.
  --local-sas-home DIR
  --dir4local_sas_home DIR
                       Dedicated local staging folder shared by upload, plot,
                       download and cleanup steps. Defaults to a project
                       subdirectory under output_dir for known local profiles.
                       This executes local SAS; --local-sas-only remains the
                       separate option to emit scripts without executing them.
  --sas-oda-account EMAIL
  --sas-oda-password PASS
                       Optional noninteractive SAS ODA credential bootstrap for
                       the first SAS-backed run. If omitted, the vendored SAS
                       helper now prompts interactively on first use, validates
                       the login with PROC SETINIT, and saves the working
                       account/password to the SASPy authinfo file.
  --prompt-sas-oda-auth
                       Force a SAS ODA credential refresh on the next helper
                       connection, even if an authinfo entry already exists.
  --local-gtf-label-snps rs1,rs2,rs3
                       Label these SNP names on top of the local GTF figure.
                       Default behavior labels the target/top-hit SNPs.
  --local-gtf-label-layout MODE
                       Local GTF top-label layout: auto|vertical|horizontal.
                       Auto uses font-aware Perl spacing to avoid overlap.
  --local-gtf-label-font-size N
                       SNP top-label font size in points (default: 10).
  --local-gtf-window-bp BP
                       Override the genomic half-window used only for the local
                       GTF plot stage (default: 2.5e5). Values above 5e6 warn
                       about possible SAS ODA failure (exit 73 or 74).
                       This does not change local Manhattan.
  --local-ld-snps rs1,rs2
                       Explicit LD-linked variants to mark in SAS ODA and
                       gnuplot local plots. Supplying this option enables LD
                       highlighting.
  --[no-]highlight-high-ld-snps
                       Resolve and draw high-LD markers. Default: disabled to
                       avoid clutter in wide local windows.
  --ld-marker-symbol NAME
                       star|plus|cross|circle|square|triangle|diamond.
                       Default: star when LD highlighting is enabled.
  --ld-marker-color COLOR
                       Named or #RRGGBB LD marker color. Default: black.
  --local-ld-display-mode MODE
                       none|markers|heatmap|both. Local GTF plots default to
                       heatmap (signed LD r2 x sign(Z)); other plots default
                       to none. Use none to keep Z-score coloring.
  --local-ld-r2-values MAP
                       Optional comma-separated SNP:r2 values for explicit
                       --local-ld-snps.
  --local-ld-heatmap-colors LIST
                       Space-delimited SAS CX colors, low to high. Default:
                       CXF7FBFF CX6BAED6 CX54278F.
  --local-ld-cache FILE
                       Normalized direct-PLINK2 or HaploReg TSV cache. When
                       omitted and a 1KG reference is configured, the pipeline
                       calculates the local cache directly with PLINK2.
  --local-ld-reference-snp SNP
                       Use this one target SNP as the LD reference when several
                       query SNPs share a locus. Default: first target SNP.
  --local-ld-population POP
                       1000 Genomes population(s) for local LD. Default: EUR.
                       Accepted values include AFR, AMR, ASN/EAS, EUR, a
                       comma/plus-separated list, or MAJOR4 for
                       EUR+AFR+AMR+EAS. HaploReg backup uses one population.
  --local-ld-r2-threshold N
                       Minimum retained local r2. Default: 0 so heatmap mode
                       can color every estimable in-window variant.
  --[no-]local-ld-web-fallback
                       Query HaploReg only when the local cache misses a target
                       (default enabled), then persist the result for reuse.
  --local-ld-audit-file FILE
                       Optional LD audit TSV used by gnuplot fallback. Rows
                       classified as PRUNED_LD/LD_LINKED and connected to the
                       requested lead SNPs are marked automatically.
  --[no-]gnuplot-fallback-on-sas-space
                       On by default. If a SAS plotting stage exits with the
                       non-retryable WORK/storage-exhaustion classification,
                       run its equivalent local gnuplot stage once.
  --[no-]gnuplot-fallback-on-sas-failure
                       On by default. When SAS ODA/SASPy terminates with native exit 134
                       (SIGABRT), do not resubmit the incomplete remote job;
                       run the equivalent local gnuplot stage once. Ordinary
                       SAS program errors are still reported without fallback.
                       errors are not rerouted.
  --local-gtf-yaxis-offset4max N
                       Set the starting local-GTF top headroom fraction passed
                       to the lattice macro as yaxis_offset4max. This matters
                       most for a single top SNP label and may still be updated
                       internally by the pipeline's SAS auto-tuning logic.
  --local-gtf-yoffset4textlabels N
                       Set the starting local-GTF top SNP label shift passed to
                       the lattice macro as Yoffset4textlabels. This moves the
                       SNP label up/down in y-axis-value units and may still be
                       adjusted internally by the pipeline.
  --exclude-non-protein-coding-genes-in-local-gtf
                       Legacy convenience flag. Local GTF bottom gene tracks are
                       protein-coding-only by default. To include non-coding
                       genes, set include_non_protein_coding_genes_in_local_gtf
                       to 1 in the spec JSON.
  --get-common-associations[=THR]
                       Select local top hits from replicable single-GWAS
                       associations that also show nominal association in
                       another GWAS with the same effect direction.
                       Ignored when --target-snps (or spec target_snps) supplies
                       an explicit locus list; explicit targets take precedence.
                       Optional THR sets the starting common-association
                       top-hit threshold for any single-GWAS association P;
                       default ladder starts at 5e-8.
  --common-association-top-hit-threshold THR
                       Explicit alias for the starting common-association
                       top-hit threshold for any single-GWAS association P.
  --cleanup-shared-plot-data Convenience alias for --step cleanup_shared_plot_data
  --generate-spec-only  With --gwas-dir or --input-merged, write or preview the draft spec and exit
  --project-tag TEXT    Optional override for inferred project_tag during auto-spec generation
  --artifact-stem TEXT  Optional override for inferred artifact_stem during auto-spec generation
  --print-spec-example  Print a full JSON spec example and exit
  --print-columns-help  Print required-column help and exit
  --help                Print options and their scientific filter guidance

The spec can describe:
  - raw_pgc_vcf_sumstats    : merge raw group files, sort, diff, standardize, extract, plot
  - precomputed_diff        : standardize, extract, plot
  - precomputed_diff_stdized: extract, plot
  - merged_gwas_table       : normalize one merged-wide GWAS table, then plot

If automatic spec generation fails (before plotting starts):
  1. Run --gwas-dir DIR --generate-spec-only and read the candidate counts,
     'Skipped' reasons, accepted groups, and selected source printed above
     the error. The scan reads files directly inside DIR. Check that it
     contains the original summary-statistics files with supported extensions;
     generated output files are not valid substitutes for missing inputs.
  2. Check the first header row: gzip -dc FILE.gz | head -n 1 (or head -n 1
     FILE.tsv). Raw inputs need chromosome, SNP ID, position, effect/non-effect
     alleles, BETA or OR, SE, and P; run --print-columns-help for all modes.
     Files must share genome build and allele conventions. A directory needs
     two distinguishable, compatible raw groups or one valid precomputed table.
  3. For unfamiliar raw header names, map aliases in a JSON file, e.g.
     {"ID":["MARKER_ID"],"POS":["GENOMIC_POS"],"PVAL":["PVALUE_LRT"]}
     Use only keys reported as missing and replace each value with the exact
     corresponding input header name; do not rename columns in the data file.
     Save the file as aliases.json and rerun with
     --raw-column-alias-config aliases.json. For accession-only
     filenames, add --group-label GCST_ID=EAS (repeat per group). Check the
     generated group labels, pairs, reference build, and sample overlap.
  4. For a combined wide table, use --input-merged FILE.gz; it needs CHR/BP/SNP
     and at least two cohort BETA/SE/P blocks. Supplied meta tracks are optional.
     If detection still fails, use --print-spec-example to create a reviewed
     spec JSON, then run --spec FILE.json. Use --spec-out FILE.json to save a
     successful inferred spec for later runs.

Recommended interactive pattern:
  - open this repository in VS Code
  - on Windows, use the portable Cygwin integrated terminal
  - on macOS or Ubuntu Linux, use the native integrated shell
  - keep Codex and the local shell in the same workspace when driving the
    pipeline through the MCP server
USAGE
}

sub full_help {
    my (%args) = @_;
    my $show_example = exists $args{show_example} ? $args{show_example} : 1;
    my $show_columns = exists $args{show_columns} ? $args{show_columns} : 1;

    my $text = usage();
    $text .= "\nQuick start:\n";
    $text .= "  1. Prepare a JSON spec file describing your comparison.\n";
    $text .= "  2. Run:\n";
    $text .= "       perl auto_prepare_and_run_diff_gwas.pl --spec your_spec.json\n";
    $text .= "  3. Or only generate the auto-configs first:\n";
    $text .= "       perl auto_prepare_and_run_diff_gwas.pl --spec your_spec.json --mode configs\n";
    $text .= "  4. Or let the script draft a spec from a GWAS directory:\n";
    $text .= "       perl auto_prepare_and_run_diff_gwas.pl --gwas-dir /mnt/e/path/to/gwas_dir --generate-spec-only\n";
    $text .= "  5. Or preview the inferred spec JSON without writing a file:\n";
    $text .= "       perl auto_prepare_and_run_diff_gwas.pl --gwas-dir /mnt/e/path/to/gwas_dir --preview-spec --generate-spec-only\n";
    $text .= "  6. If header auto-detection misses a new GWAS format, provide alias overrides:\n";
    $text .= "       perl auto_prepare_and_run_diff_gwas.pl --gwas-dir /mnt/e/path/to/gwas_dir --raw-column-alias-config ./raw_aliases.json --generate-spec-only\n";
    $text .= "\nEditor-centered usage:\n";
    $text .= "  - the same command works well from a VS Code workspace where Codex is active\n";
    $text .= "  - on Windows, prefer the portable Cygwin terminal opened from the repository\n";
    $text .= "  - on macOS and Ubuntu Linux, use the native integrated shell in the same workspace\n";
    $text .= "  - when using the MCP route, keep server.pl running in one integrated terminal and\n";
    $text .= "    let Codex orchestrate the same local scripts from that workspace\n";
    $text .= "\nWhat the script does in full mode:\n";
    $text .= "  - validates the comparison spec\n";
    $text .= "  - writes auto-generated merge/diff/preset/runner JSON configs\n";
    $text .= "  - reuses existing outputs unless --force is supplied\n";
    $text .= "  - prepares differential GWAS artifacts\n";
    $text .= "  - runs the requested SAS ODA plotting wrappers\n";
    $text .= "  - on the first SAS ODA run, the helper now prompts for the SAS ODA\n";
    $text .= "    account/password if they are not already saved, validates them with\n";
    $text .= "    proc setinit;run;, and then reuses the saved authinfo entry later\n";
    $text .= "\nStep-aware reruns:\n";
    $text .= "  - use --list-steps to see the exact pipeline step names for the current spec\n";
    $text .= "  - use --step plot_local_gtf when you only want one stage rerun\n";
    $text .= "  - use --step plot_forest when you want OR forest plots for the current\n";
    $text .= "    top-hit list across the selected single-GWAS association tracks\n";
    $text .= "  - use --from-step extract_wide_subset to rerun from a middle stage onward\n";
    $text .= "  - the convenience flags like --plot-manhattan and --extract-wide-subset map to the same step names\n";
    $text .= "  - use --local-max-hits-per-fig N when you want narrower local-Manhattan panels;\n";
    $text .= "    the CLI/spec layer accepts up to 10 columns per panel before dense-track auto-tightening\n";
    $text .= "  - use --local-gtf-window-bp BP when you want the local GTF plot to use a\n";
    $text .= "    custom genomic half-window without changing the local Manhattan stage\n";
        $text .= "  - use --target-snps rs1,rs2,... when you want the local Manhattan and\n";
        $text .= "  - use --target-snp-genes rs1:GENE1,rs2:GENE2 to override adjacent-gene labels\n";
        $text .= "    local GTF plots to render an explicit SNP list in your chosen order\n";
        $text .= "  - use --standardize-method mean_sd_clipped --clip-lower-quantile 0.001\n";
        $text .= "    --clip-upper-quantile 0.999 when you want robust winsorized mean/SD\n";
        $text .= "    standardization for differential Z values before plotting and ranking\n";
        $text .= "  - use --local-gtf-label-snps rs1,rs2,... when you want to label extra or\n";
        $text .= "    specific SNP names on top of the local GTF plot window\n";
    $text .= "  - use --local-gtf-label-layout vertical or --local-gtf-label-layout horizontal\n";
    $text .= "    to override the font-aware automatic label planner\n";
    $text .= "  - use --local-gtf-label-font-size N to set the font used by both the\n";
    $text .= "    collision planner and the SAS top labels (default 10 pt)\n";
    $text .= "  - use --local-gtf-yaxis-offset4max N when you want to set the starting\n";
    $text .= "    top headroom fraction for local GTF plots; this is the parameter that\n";
    $text .= "    controls single-SNP top headroom after the macro overrides\n";
    $text .= "    yoffset4max_drawmarkersontop, although the pipeline may still auto-tune it\n";
    $text .= "  - use --local-gtf-yoffset4textlabels N when you want to set the starting\n";
    $text .= "    top SNP label shift in y-axis units for local GTF plots; the pipeline may\n";
    $text .= "    still adjust it internally for readability\n";
    $text .= "  - local GTF bottom tracks are protein-coding-only by default; set\n";
    $text .= "    include_non_protein_coding_genes_in_local_gtf=1 in the spec when you\n";
    $text .= "    explicitly want non-coding genes included\n";
    $text .= "  - use --get-common-associations when you want local top hits driven by\n";
    $text .= "    strong single-GWAS association first, then retained only when another GWAS\n";
    $text .= "    shows nominal association with the same effect direction\n";
    $text .= "  - do not combine it with --target-snps unless you intentionally want the\n";
    $text .= "    explicit target list to take precedence and common discovery to be skipped\n";
    $text .= "  - you can optionally pass a starting threshold, for example\n";
    $text .= "    --get-common-associations=5e-8; this applies to single-GWAS association P,\n";
    $text .= "    and the ladder still relaxes automatically if needed\n";
    $text .= "\nPerformance note:\n";
    $text .= "  - set keep_remote_plot_data=1 in the spec when you expect to rerun plots\n";
    $text .= "    for the same comparison. That keeps the wide gz subset in SAS ODA and lets\n";
    $text .= "    later runs skip both re-upload and delete of the large plot input file.\n";

    if ($show_columns) {
        $text .= "\nRequired columns by source_mode:\n";
        $text .= "  raw_pgc_vcf_sumstats\n";
        $text .= "    Expected raw GWAS columns in each input file:\n";
        $text .= "      CHROM  chromosome\n";
        $text .= "      ID     SNP identifier, usually rsID\n";
        $text .= "      POS    base-pair position\n";
        $text .= "      A1     effect allele\n";
        $text .= "      A2     non-effect/reference allele as supplied by the source\n";
        $text .= "      FCAS   case/effect-allele frequency\n";
        $text .= "      FCON   control/effect-allele frequency\n";
        $text .= "      IMPINFO imputation/info score\n";
        $text .= "      BETA   GWAS effect estimate\n";
        $text .= "      SE     standard error of BETA\n";
        $text .= "      PVAL   association P-value\n";
        $text .= "    Optional raw GWAS columns currently tolerated:\n";
        $text .= "      NCAS NCON NEFF\n";
        $text .= "    Notes:\n";
        $text .= "      - this mode is designed for the PGC VCF-like summary-statistics tables\n";
        $text .= "      - all input GWAS files in one comparison should use the same coordinate and allele convention\n";
        $text .= "      - groups are defined in the spec under groups[].files\n";
        $text .= "      - when using --gwas-dir, the script scans candidate files, checks the header row,\n";
        $text .= "        and only includes files where all required fields can be resolved\n";
        $text .= "      - if there are not enough raw GWAS groups, the script will also try to detect\n";
        $text .= "        precomputed differential tables and draft a precomputed_diff or\n";
        $text .= "        precomputed_diff_stdized spec instead\n";
        $text .= "      - the raw merge helper will try to auto-detect common header synonyms\n";
        $text .= "        for required fields, for example:\n";
        $text .= "          chromosome: CHROM, CHR, CHROMOSOME\n";
        $text .= "          SNP id    : ID, SNP, RSID, RS, MARKERNAME\n";
        $text .= "          position  : POS, BP, POSITION, PS\n";
        $text .= "          P value   : PVAL, P, PVALUE, P_VALUE, p-value, P_LRT, P_WALD\n";
        $text .= "          A1        : A1, EA, EFFECT_ALLELE, ALLELE1\n";
        $text .= "          A2        : A2, NEA, OTHER_ALLELE, ALLELE2, REF, ALLELE0\n";
        $text .= "      - GEMMA association outputs with headers like chr/rs/ps/allele1/allele0/beta/se/p_lrt are accepted\n";
        $text .= "      - when GEMMA provides p_wald, p_lrt, and p_score together, p_lrt is used by default\n";
        $text .= "      - case/control frequencies, info, and sample-size columns are optional\n";
        $text .= "      - if a file uses unfamiliar header names, you can provide raw_column_aliases in the spec\n";
        $text .= "        or pass --raw-column-alias-config aliases.json when generating or rerunning the spec\n";
        $text .= "      - alias JSON format example:\n";
        $text .= "          {\"ID\":[\"MARKER_ID\"],\"POS\":[\"GENOMIC_POS\"],\"PVAL\":[\"PVALUE_LRT\"]}\n";
        $text .= "\n";
        $text .= "  precomputed_diff\n";
        $text .= "    Expected columns in input_diff:\n";
        $text .= "      CHR BP A1 A2 SNP PAIR_TAG\n";
        $text .= "      GROUP1_BETA GROUP2_BETA DIFF_BETA\n";
        $text .= "      GROUP1_SE   GROUP2_SE   DIFF_SE\n";
        $text .= "      GROUP1_P    GROUP2_P    DIFF_P\n";
        $text .= "      DIFF_Z\n";
        $text .= "    Optional metadata columns are fine and will be preserved downstream only when selected by configs.\n";
        $text .= "\n";
        $text .= "  precomputed_diff_stdized\n";
        $text .= "    Expected columns in input_stdized:\n";
        $text .= "      all columns from precomputed_diff plus:\n";
        $text .= "      STD_DIFF_Z STD_DIFF_P\n";
        $text .= "    This is the easiest mode when you already have a finalized standardized long differential table.\n";
        $text .= "\n";
        $text .= "  merged_gwas_table\n";
        $text .= "    Expected columns in input_merged:\n";
        $text .= "      shared locus columns such as CHR BP SNP A1 A2\n";
        $text .= "      at least two cohort-level BETA/SE/P blocks, for example:\n";
        $text .= "        BETA_DS_ALL SE_DS_ALL P_DS_ALL\n";
        $text .= "        BETA_MP2PRT SE_MP2PRT P_MP2PRT\n";
        $text .= "      optional extra association tracks with P/Z columns, for example:\n";
        $text .= "        PR_meta WEIGHTED_Z_meta\n";
        $text .= "    This mode derives pairwise differential columns automatically and can\n";
        $text .= "    also keep extra association tracks like meta-analysis P/Z columns for plotting.\n";
        $text .= "\n";
        $text .= "Meaning of the key differential columns:\n";
        $text .= "  GROUP1_BETA / GROUP2_BETA : effect sizes from the two GWASs being compared\n";
        $text .= "  DIFF_BETA                 : GROUP1_BETA - GROUP2_BETA\n";
        $text .= "  DIFF_SE                   : SE of the differential effect size\n";
        $text .= "  DIFF_Z                    : raw differential Z-score\n";
        $text .= "  DIFF_P                    : raw differential P-value\n";
        $text .= "  STD_DIFF_Z                : standardized differential Z-score used for cross-comparison plotting\n";
        $text .= "  STD_DIFF_P                : visualization-standardized value; optional exploratory top-hit cutoff only, not calibrated association significance\n";
    }

    if ($show_example) {
        $text .= "\nExample comparison spec for ancestry-style pairwise GWAS comparisons:\n\n";
        $text .= sample_spec_json();
        $text .= "\n";
        $text .= "Field notes for the spec:\n";
        $text .= "  project_tag\n";
        $text .= "    Short tag used for plot output names.\n";
        $text .= "  artifact_stem\n";
        $text .= "    Base name used for intermediate/output tables on disk.\n";
        $text .= "  groups[].tag\n";
        $text .= "    Internal GWAS name used in pair definitions, for example SCZ_W3_ASN.\n";
        $text .= "  groups[].files\n";
        $text .= "    One or more raw files that belong to that GWAS group.\n";
        $text .= "  pairs[].pair_tag\n";
        $text .= "    Name written into the long differential table, for example SCZ_W3_ASN_vs_EUR.\n";
        $text .= "  pairs[].group1 / pairs[].group2\n";
        $text .= "    The two GWAS group tags being contrasted.\n";
        $text .= "  pairs[].prefix\n";
        $text .= "    Short prefix used in the wide table and SAS plotting variables, for example ASN_EUR.\n";
        $text .= "  pairs[].label\n";
        $text .= "    Human-readable label used in plot track names.\n";
        $text .= "  top_hit_focus_prefix\n";
        $text .= "    Which pairwise comparison should drive the local top-hit selection by default.\n";
        $text .= "  reference_build\n";
        $text .= "    Optional genome-build hint for local gene-track annotations. Accepted values are hg19,\n";
        $text .= "    hg38, and t2t. If omitted, the pipeline heuristically checks input filenames and headers,\n";
        $text .= "    then falls back to hg38. Explicitly set this field when your files do not carry a clear build token.\n";
        $text .= "  standardize_method / clip_lower_quantile / clip_upper_quantile\n";
        $text .= "    Optional differential-standardization controls. The default is mean_sd.\n";
        $text .= "    Use standardize_method=mean_sd_clipped with clip_lower_quantile=0.001 and\n";
        $text .= "    clip_upper_quantile=0.999 when you want mean/SD estimated after tail clipping.\n";
        $text .= "  keep_remote_plot_data\n";
        $text .= "    When 1, keep the uploaded wide gz subset in SAS ODA for reuse across later plot reruns.\n";
        $text .= "  include_non_protein_coding_genes_in_local_gtf\n";
        $text .= "    Default is 0, so local GTF bottom tracks stay protein-coding-only. Set to 1 only when you explicitly want non-coding genes included.\n";
        $text .= "  local_manhattan_angle4xaxis_label / local_manhattan_xgrp_y_pos\n";
        $text .= "    Optional manual overrides for local Manhattan SNP/gene label rotation and vertical position.\n";
        $text .= "  local_manhattan_yoffset_top / local_manhattan_yoffset_bottom\n";
        $text .= "    Optional manual y-axis offsets used to make room for local Manhattan SNP/gene labels.\n";
        $text .= "  local_manhattan_fontsize / local_manhattan_y_axis_label_size / local_manhattan_y_axis_value_size\n";
        $text .= "    Optional manual text-size overrides for difficult local Manhattan label layouts.\n";
        $text .= "  gtf_yaxis_offset4max\n";
        $text .= "    Optional starting top headroom fraction for local GTF plots. In the patched\n";
        $text .= "    lattice macro this is the key single-SNP headroom control and can override\n";
        $text .= "    gtf_yoffset4max_drawmarkersontop after internal SAS auto-tuning.\n";
        $text .= "  gtf_yoffset4textlabels\n";
        $text .= "    Optional starting local-GTF SNP-label shift in y-axis units. This moves the\n";
        $text .= "    label itself up/down and can still be adjusted internally by the pipeline.\n";
        $text .= "\n";
        $text .= "Common demo commands:\n";
        $text .= "  Draft a spec from a directory and stop:\n";
        $text .= "    perl auto_prepare_and_run_diff_gwas.pl --gwas-dir /mnt/e/path/to/gwas_dir --generate-spec-only\n";
        $text .= "  Preview the inferred spec JSON without writing a file:\n";
        $text .= "    perl auto_prepare_and_run_diff_gwas.pl --gwas-dir /mnt/e/path/to/gwas_dir --preview-spec --generate-spec-only\n";
        $text .= "  Draft a spec to a chosen path:\n";
        $text .= "    perl auto_prepare_and_run_diff_gwas.pl --gwas-dir /mnt/e/path/to/gwas_dir --spec-out ./configs/my_auto_spec.json --generate-spec-only\n";
        $text .= "  Generate configs only:\n";
        $text .= "    perl auto_prepare_and_run_diff_gwas.pl --spec your_spec.json --mode configs\n";
        $text .= "  Full pipeline:\n";
        $text .= "    perl auto_prepare_and_run_diff_gwas.pl --spec your_spec.json\n";
        $text .= "  Full pipeline with clipped mean/SD standardization:\n";
        $text .= "    perl auto_prepare_and_run_diff_gwas.pl --spec your_spec.json --standardize-method mean_sd_clipped --clip-lower-quantile 0.001 --clip-upper-quantile 0.999\n";
        $text .= "  Only rerun selected plots:\n";
        $text .= "    perl auto_prepare_and_run_diff_gwas.pl --spec your_spec.json --plots manhattan,local_gtf\n";
        $text .= "  List the exact step names available for one spec:\n";
        $text .= "    perl auto_prepare_and_run_diff_gwas.pl --spec your_spec.json --list-steps\n";
        $text .= "  Rerun only one stage:\n";
        $text .= "    perl auto_prepare_and_run_diff_gwas.pl --spec your_spec.json --step plot_local_gtf\n";
        $text .= "  Note: local GTF now defaults to one locus per figure or batch unless you explicitly raise it with local_gtf_max_hits_per_fig in the spec or --local-max-hits-per-fig on the CLI.\n";
        $text .= "  Rerun one local GTF plot with manual top-label starting values:\n";
        $text .= "    perl auto_prepare_and_run_diff_gwas.pl --spec your_spec.json --step plot_local_gtf --target-snps rs123 --local-gtf-yaxis-offset4max 0.02 --local-gtf-yoffset4textlabels 2\n";
        $text .= "  Rerun from a middle stage onward:\n";
        $text .= "    perl auto_prepare_and_run_diff_gwas.pl --spec your_spec.json --from-step extract_wide_subset\n";
        $text .= "  Request narrower local top-hit panels:\n";
        $text .= "    perl auto_prepare_and_run_diff_gwas.pl --spec your_spec.json --step plot_local_manhattan --local-max-hits-per-fig 4\n";
        $text .= "  Allow up to 15 local Manhattan columns in one panel:\n";
        $text .= "    perl auto_prepare_and_run_diff_gwas.pl --spec your_spec.json --step plot_local_manhattan --local-max-hits-per-fig 15\n";
        $text .= "  Manually shift local Manhattan SNP/gene labels upward:\n";
        $text .= "    perl auto_prepare_and_run_diff_gwas.pl --spec your_spec.json --step plot_local_manhattan --local-manhattan-xgrp-y-pos -3.4 --local-manhattan-yoffset-top 14 --local-manhattan-yoffset-bottom 0.5\n";
        $text .= "  Rotate local Manhattan SNP/gene labels and enlarge their base font:\n";
        $text .= "    perl auto_prepare_and_run_diff_gwas.pl --spec your_spec.json --step plot_local_manhattan --local-manhattan-angle4xaxis-label 60 --local-manhattan-fontsize 3.0\n";
        $text .= "  Use a custom genomic window only for the local GTF plot:\n";
        $text .= "    perl auto_prepare_and_run_diff_gwas.pl --spec your_spec.json --step plot_local_gtf --local-gtf-window-bp 5e6\n";
        $text .= "  Plot an explicit SNP list instead of auto-picked top hits:\n";
        $text .= "    perl auto_prepare_and_run_diff_gwas.pl --spec your_spec.json --step plot_local_gtf --target-snps rs123,rs456,rs789\n";
        $text .= "  Label multiple SNPs on top of one local GTF window with vertical text:\n";
        $text .= "    perl auto_prepare_and_run_diff_gwas.pl --spec your_spec.json --step plot_local_gtf --target-snps rs123 --local-gtf-label-snps rs123,rs456,rs789 --local-gtf-label-layout vertical\n";
        $text .= "  Label multiple SNPs on top of one local GTF window with horizontal text:\n";
        $text .= "    perl auto_prepare_and_run_diff_gwas.pl --spec your_spec.json --step plot_local_gtf --target-snps rs123 --local-gtf-label-snps rs123,rs456,rs789 --local-gtf-label-layout horizontal\n";
        $text .= "  Explicitly include non-protein-coding genes in the local GTF bottom track by editing the spec:\n";
        $text .= "    \"include_non_protein_coding_genes_in_local_gtf\": 1\n";
        $text .= "  Use common/replicable association mode for local hits:\n";
        $text .= "    perl auto_prepare_and_run_diff_gwas.pl --spec your_spec.json --step plot_local_manhattan --get-common-associations\n";
        $text .= "  Use common/replicable association mode with a custom starting threshold:\n";
        $text .= "    perl auto_prepare_and_run_diff_gwas.pl --spec your_spec.json --step plot_local_manhattan --get-common-associations=5e-8\n";
        $text .= "  Render a focused forest plot for the top differential locus:\n";
        $text .= "    perl auto_prepare_and_run_diff_gwas.pl --spec your_spec.json --step plot_forest --top-hit-max-loci 1\n";
        $text .= "  Render a forest plot for explicit targets in the pooled female/male GWASs only:\n";
        $text .= "    perl auto_prepare_and_run_diff_gwas.pl --spec your_spec.json --step plot_forest --target-snps rs185665940 --display-gwas ALL_FEMALE,ALL_MALE\n";
    }

    return $text;
}

sub sample_spec_json {
    return <<'JSON';
{
  "source_mode": "raw_pgc_vcf_sumstats",
  "project_tag": "PGC_SCZ_ancestry_diff",
  "artifact_stem": "PGC_SCZ_ancestry_diff_effects",
  "input_dir": "/mnt/e/LongCOVID_HGI_GWAS/PGC_Large_GWASs/PGC_SCZ_Ancestry_Stratified_GWASs",
  "output_dir": "/mnt/e/LongCOVID_HGI_GWAS/PGC_Large_GWASs/PGC_SCZ_Ancestry_Stratified_GWASs",
  "workdir": "/mnt/g/NGS_lib/Linux_codes_SAM/Conda_and_Docker_Related_Scripts/perlMCP4Gemini_Paper",
  "reference_build": "hg19",
  "standardize_method": "mean_sd_clipped",
  "clip_lower_quantile": 0.001,
  "clip_upper_quantile": 0.999,
  "threshold": 0.05,
  "keep_remote_plot_data": 1,
  "top_hit_focus_prefix": "ASN_EUR",
  "top_hit_signal_thrshd": "1e-6",
  "top_hit_max_loci": 0,
  "manhattan_gwas_label_size": 4,
  "manhattan_gwas_label_halo_size": 4,
  "top_hit_1kg_maf_filter": 0,
  "top_hit_1kg_maf_threshold": 0.01,
  "top_hit_differential_p_mode": "raw",
  "local_window_bp": "1e7",
  "local_gtf_window_bp": "2.5e5",
  "include_non_protein_coding_genes_in_local_gtf": 0,
  "groups": [
    {
      "tag": "SCZ_W3_AFR",
      "files": ["PGC3_SCZ_wave3.afram.autosome.public.v3.vcf.tsv.gz"]
    },
    {
      "tag": "SCZ_W3_ASN",
      "files": ["PGC3_SCZ_wave3.asian.autosome.public.v3.vcf.tsv.gz"]
    },
    {
      "tag": "SCZ_W3_EUR",
      "files": ["PGC3_SCZ_wave3.european.autosome.public.v3.vcf.tsv.gz"]
    }
  ],
  "pairs": [
    {
      "pair_tag": "SCZ_W3_ASN_vs_EUR",
      "group1": "SCZ_W3_ASN",
      "group2": "SCZ_W3_EUR",
      "prefix": "ASN_EUR",
      "label": "ASN vs EUR"
    },
    {
      "pair_tag": "SCZ_W3_AFR_vs_EUR",
      "group1": "SCZ_W3_AFR",
      "group2": "SCZ_W3_EUR",
      "prefix": "AFR_EUR",
      "label": "AFR vs EUR"
    }
  ]
}
JSON
}
