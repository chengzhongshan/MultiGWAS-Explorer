#!/usr/bin/env perl
use strict;
use warnings;
use FindBin qw($Bin);
use File::Temp qw(tempdir);
use IPC::Open3;
use JSON::PP ();
use Symbol qw(gensym);
use Test::More;

my $root = tempdir('gwas paths XXXXXX', TMPDIR => 1, CLEANUP => 1);
my $source = "$root/source.tsv";
open my $data, '>', $source or die $!;
print {$data} "CHR\tBP\tSNP\n";
close $data;
my $fixture = "$root/spec.json";
my $config = {
    source_mode => 'precomputed_diff_stdized', input_stdized => $source,
    configs_dir => "$root/planned configs", output_dir => "$root/planned results",
    reference_build => 'hg19',
    pairs => [{pair_tag => 'A_vs_B', group1 => 'A', group2 => 'B', prefix => 'AB'}],
};
my $alias;
if ($^O eq 'cygwin') {
    my $windows = Cygwin::posix_to_win_path($source);
    $windows =~ s{\\}{/}g;
    my $canonical = Cygwin::win_to_posix_path($windows);
    my $other_prefix = $canonical =~ m{^/cygdrive/} ? '/mnt' : '/cygdrive';
    ($alias = $windows) =~ s{^([A-Za-z]):}{$other_prefix . '/' . lc($1)}e;
    $config->{input_stdized} = $alias;
}
write_spec($config);
for my $entry ('auto_prepare_and_run_diff_gwas.pl', 'auto_prepare_and_run_diff_gwas_with_gnuplot.pl') {
    my ($status, $text) = run_cli($entry, '--check-paths');
    is($status, 0, "$entry accepts a readable configured input");
    like($text, qr/\[paths\] OK input_stdized:/, 'report identifies the input field');
    like($text, qr/No GWAS stages were run/, 'check completes before running the workflow');
    SKIP: {
        skip 'Cygwin drive alias test', 1 unless defined $alias;
        like($text, qr/WARNING: input_stdized corrected from '\Q$alias\E' to '[^']+'/,
            'warning shows the original and resolved drive paths');
    }
    ok(!-e $config->{configs_dir} && !-e $config->{output_dir}, 'check leaves planned directories untouched');
}
open my $original, '<', $fixture or die $!;
is(do { local $/; <$original> }, JSON::PP->new->canonical(1)->encode($config), 'checking does not rewrite the source spec');
close $original;

$config->{input_stdized} = "$root/missing.tsv";
write_spec($config);
for my $entry ('auto_prepare_and_run_diff_gwas.pl', 'auto_prepare_and_run_diff_gwas_with_gnuplot.pl') {
    my ($status, $text) = run_cli($entry, '--check-paths');
    isnt($status, 0, "$entry rejects a missing input");
    like($text, qr/input_stdized: missing or unreadable file/, 'failure identifies the field and path');
    unlike($text, qr/\[run\]/, 'failure occurs before a compute stage');
}

delete $config->{input_stdized};
$config->{source_mode} = 'raw_pgc_vcf_sumstats';
$config->{input_dir} = $root;
$config->{groups} = [{tag => 'A', files => ['source.tsv']}, {tag => 'B', files => ['absent.tsv']}];
write_spec($config);
my ($merge_status, $merge_log) = run_cli('auto_prepare_and_run_diff_gwas.pl', '--step', 'merge_raw');
isnt($merge_status, 0, 'raw preprocessing requires all declared group files');
like($merge_log, qr/groups\[1\]\.files\[0\].*absent\.tsv/, 'failure identifies the nested file path');
unlike($merge_log, qr/\[run\] merge_raw/, 'missing input prevents a partial raw merge');

done_testing();

sub write_spec {
    my ($spec) = @_;
    open my $fh, '>', $fixture or die $!;
    print {$fh} JSON::PP->new->canonical(1)->encode($spec);
    close $fh or die $!;
}

sub run_cli {
    my ($entry, @args) = @_;
    my $err = gensym;
    my $pid = open3(undef, my $out, $err, $^X, "$Bin/../$entry", '--spec', $fixture, @args);
    local $/;
    my $output = (<$out> // '') . (<$err> // '');
    waitpid($pid, 0);
    return ($? >> 8, $output);
}
