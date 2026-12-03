#!/usr/bin/env perl
use strict;
use warnings;
use File::Spec;
use File::Temp qw(tempdir tempfile);
use Getopt::Long qw(GetOptions);
use HTTP::Tiny;
use JSON::PP qw(encode_json decode_json);
use Test::More;

my $url = 'http://127.0.0.1:8080/mcp';
my ($windows_config, $test_oda);
GetOptions('url=s' => \$url, 'winlocal-config=s' => \$windows_config, 'oda' => \$test_oda)
    or die "Usage: perl tests/test_mcp_http.pl [--url URL] [--winlocal-config FILE] [--oda]\n";

my $http = HTTP::Tiny->new(timeout => 45, no_proxy => '127.0.0.1,localhost');
my %headers = (Accept => 'application/json, text/event-stream', 'Content-Type' => 'application/json');
my $id = 0;

sub rpc {
    my ($method, $params, $notification) = @_;
    my %request = (jsonrpc => '2.0', method => $method);
    $request{id} = ++$id unless $notification;
    $request{params} = $params if defined $params;
    return $http->post($url, {headers => \%headers, content => encode_json(\%request)});
}

sub reply {
    my ($method, $params) = @_;
    my $response = rpc($method, $params);
    is($response->{status}, 200, "$method returns HTTP 200");
    my $message = eval { decode_json($response->{content}) };
    BAIL_OUT("No JSON-RPC reply from $url: $response->{status} $response->{reason}")
        unless ref($message) eq 'HASH';
    is($message->{jsonrpc}, '2.0', "$method responds using JSON-RPC");
    is($message->{id}, $id, "$method echoes the request ID");
    return $message;
}

sub call_tool {
    my ($name, $args) = @_;
    return reply('tools/call', {name => $name, arguments => $args})->{result} // {};
}

my $hello = reply('initialize', {
    protocolVersion => '2025-06-18', capabilities => {}, clientInfo => {name => 'explorer-test', version => '1'},
})->{result};
is($hello->{protocolVersion}, '2025-06-18', 'initialize negotiates Streamable HTTP protocol');
ok(ref($hello->{capabilities}{tools}) eq 'HASH', 'server advertises tool discovery');
$headers{'MCP-Protocol-Version'} = $hello->{protocolVersion};

my $notification = rpc('notifications/initialized', undef, 1);
is($notification->{status}, 202, 'initialization notification is accepted');
is($notification->{content}, '', 'notification response has no body');
my $events = $http->get($url, {headers => {Accept => 'text/event-stream'}});
is($events->{status}, 405, 'optional SSE stream returns method not allowed');
is_deeply(reply('ping')->{result}, {}, 'ping returns an empty result object');

my $tools = reply('tools/list')->{result}{tools};
my %tools = map { $_->{name} => $_->{inputSchema} } @$tools;
for my $name (qw(auto_prepare_and_run_diff_gwas run_gnuplot_wrapper
                run_sas_codes_or_script_in_ODA run_sas_codes_or_script_on_local_Windows)) {
    is($tools{$name}{type}, 'object', "$name exposes an object schema");
}

my $catalog = call_tool('auto_prepare_and_run_diff_gwas', {list_bundled_specs => JSON::PP::true});
like($catalog->{content}[0]{text}, qr/spec_pgc_scz_sex_common_automation\.json/,
    'GWAS catalog returns the schizophrenia spec');

my $automation = 'auto_prepare_and_run_diff_gwas';
my $scratch = tempdir('explorer-mcp-http-XXXXXX', TMPDIR => 1, CLEANUP => 1);
my $demo_spec = 'configs/spec_pgc_scz_sex_common_automation.json';
open my $demo, '<:raw', $demo_spec or die "Cannot read $demo_spec: $!";
my $spec = decode_json(do { local $/; <$demo> });
close $demo;
$spec->{$_} = $scratch for qw(configs_dir input_dir output_dir);
my $test_spec = File::Spec->catfile($scratch, 'smoke.json');
open my $fixture, '>:raw', $test_spec or die "Cannot write $test_spec: $!";
print {$fixture} encode_json($spec);
close $fixture;
my $job = call_tool($automation, {
    spec_file => $test_spec,
    list_steps => JSON::PP::true,
});
my ($job_pid) = ($job->{content}[0]{text} // '') =~ /PID:?\s+(\d+)/;
ok($job_pid, 'GWAS automation starts a worker');
if ($job_pid) {
    my $report = '';
    for (1..6) {
        my $poll = call_tool($automation, {pid => 0+$job_pid, wait_seconds => 5});
        $report = $poll->{content}[0]{text} // '';
        last unless $report =~ /STATUS: RUNNING/;
    }
    like($report, qr/outcome=success; exit_code=0/, 'GWAS worker exits successfully');
    like($report, qr/^\s+plot_local_gtf \[active\]/m, 'GWAS worker lists the real plotting stages');
}

my $precomputed_path = File::Spec->catfile($scratch, 'precomputed.tsv');
open my $precomputed, '>', $precomputed_path or die $!;
print {$precomputed} "CHR\tBP\tSNP\n";
close $precomputed;
my $path_spec = File::Spec->catfile($scratch, 'path-check.json');
my %path_config = (%$spec, source_mode => 'precomputed_diff_stdized',
    groups => [], input_stdized => $precomputed_path);
open my $path_fh, '>:raw', $path_spec or die $!;
print {$path_fh} encode_json(\%path_config);
close $path_fh;

for my $tool ($automation, 'run_gnuplot_wrapper') {
    my $pending = call_tool($tool, {spec_file => $path_spec, check_paths => JSON::PP::true});
    my ($pid) = ($pending->{content}[0]{text} // '') =~ /PID:?\s+(\d+)/;
    ok($pid, "$tool starts a path check");
    next unless $pid;
    for (1..16) {
        my $poll = call_tool($tool, {pid => 0+$pid});
        my $text = $poll->{content}[0]{text} // '';
        if ($text !~ /STATUS: RUNNING/) {
            like($text, qr/\[paths\] OK input_stdized:/, "$tool returns the path report");
            like($text, qr/No GWAS stages were run/, "$tool exits before computation");
            last;
        }
        fail("$tool path check reaches a terminal state") if $_ == 16;
        sleep 1;
    }
}

my $gnuplot = 'run_gnuplot_wrapper';
my $pair_manifest = File::Spec->catfile($scratch, "$spec->{artifact_stem}.manifest.tsv");
my $pairs = join ',', map { "$_->{pair_tag}=$_->{group1}:$_->{group2}" }
    sort { $a->{pair_tag} cmp $b->{pair_tag} } @{$spec->{pairs}};
open my $pair_fh, '>', $pair_manifest or die $!;
print {$pair_fh} "pairs\t$pairs\n";
close $pair_fh;

sub gnuplot_failure {
    my (%extra) = @_;
    my $job = call_tool($gnuplot, {spec_file => $test_spec, plots => 'local_manhattan', %extra});
    my $pid = $job->{structuredContent}{pid};
    ok($pid, 'gnuplot starts a background worker');
    return {} unless $pid;
    for (1..16) {
        my $poll = call_tool($gnuplot, {pid => $pid});
        return $poll unless ($poll->{structuredContent}{status} // '') eq 'RUNNING';
        sleep 1;
    }
    fail('gnuplot worker reaches a terminal status');
    return {};
}

my $legacy = gnuplot_failure();
is($legacy->{structuredContent}{status}, 'FAILED', 'legacy manifest stops automatic upstream processing');
ok($legacy->{isError}, 'gnuplot nonzero exit propagates as a tool error');
cmp_ok($legacy->{structuredContent}{exit_code} // 0, '>', 0, 'gnuplot exit code is recorded');
like($legacy->{content}[0]{text}, qr/omits allele-filter settings.*--reuse-legacy-preprocessing/s,
    'legacy failure explains how to reuse or rebuild the inputs');
unlike($legacy->{content}[0]{text}, qr/\[run\] merge_raw/, 'legacy manifest does not start a full merge');

my $uncached = gnuplot_failure(reuse_legacy_preprocessing => JSON::PP::true);
like($uncached->{content}[0]{text}, qr/Cannot reuse the prepared wide GWAS table/,
    'legacy opt-in requires an existing verifiable wide table');
unlike($uncached->{content}[0]{text}, qr/\[run\] merge_raw/, 'missing legacy wide table does not trigger upstream work');

open $pair_fh, '>>', $pair_manifest or die $!;
my $other_strand = $spec->{exclude_strand_ambiguous} ? 0 : 1;
print {$pair_fh} "exclude_strand_ambiguous\t$other_strand\n";
close $pair_fh;
my $mismatch = gnuplot_failure(reuse_legacy_preprocessing => JSON::PP::true);
like($mismatch->{content}[0]{text}, qr/records different allele filters.*--force-upstream/s,
    'a known filter mismatch still requires an explicit rebuild');
unlike($mismatch->{content}[0]{text}, qr/\[run\] merge_raw/, 'known filter mismatch does not silently start a rebuild');

my $stopped = tempdir('tmp_gnuplot_stopped_XXXXXX', DIR => '.', CLEANUP => 1);
my $stopped_pid = 2_147_483_000;
my $stopped_log = File::Spec->rel2abs(File::Spec->catfile($stopped, 'stopped.log'));
open my $stopped_fh, '>', File::Spec->catfile($stopped, 'gnuplot_wrapper.pid') or die $!;
print {$stopped_fh} "$stopped_pid\t$stopped_log\n";
close $stopped_fh;
my $interrupted = call_tool($gnuplot, {pid => $stopped_pid});
is($interrupted->{structuredContent}{status}, 'UNKNOWN', 'stopped worker has no confirmed completion');
ok($interrupted->{isError}, 'stopped worker cannot appear successful');

my $bad_args = reply('tools/call', {name => 'pwd', arguments => []});
is($bad_args->{error}{code}, -32602, 'invalid tool arguments return JSON-RPC Invalid Params');
my $unknown = reply('tools/call', {name => 'missing_test_tool'});
is($unknown->{error}{code}, -32602, 'unknown tool returns a JSON-RPC error');

my $failure = call_tool('auto_prepare_and_run_diff_gwas', {});
ok($failure->{isError}, 'pipeline exception becomes an MCP tool error');
like($failure->{content}[0]{text}, qr/Either spec_file or gwas_dir/, 'tool error explains missing input');

my $windows = 'run_sas_codes_or_script_on_local_Windows';
my $oda = 'run_sas_codes_or_script_in_ODA';
for my $name ($windows, $oda) {
    my $missing = call_tool($name, {pid => 0, wait_seconds => 0});
    ok($missing->{isError}, "$name marks an unknown PID as an error");
    is($missing->{structuredContent}{status}, 'FAILED', "$name returns a structured failure");
}
my $wrong_profile = call_tool($windows, {saspy_cfgname => 'oda', check_saspy_connection_only => JSON::PP::true});
ok($wrong_profile->{isError}, 'Windows SAS cannot silently use the ODA profile');

sub run_sas {
    my ($name, $args, $expected) = @_;
    my $result = call_tool($name, {%$args, wait_seconds => 0, run_timeout_seconds => 120});
    is($result->{structuredContent}{status}, 'RUNNING', "$name starts a background worker");
    my $pid = $result->{structuredContent}{pid};
    ok($pid, "$name returns a PID");
    return unless $pid;
    for (1..9) {
        $result = call_tool($name, {pid => $pid, wait_seconds => 20});
        last if ($result->{structuredContent}{status} // '') ne 'RUNNING';
    }
    my $status = $result->{structuredContent};
    is($status->{status}, $expected, "$name reports expected terminal status");
    is(!!$result->{isError}, $expected eq 'FAILED' ? 1 : '', "$name reports the SAS error flag");
    if ($expected eq 'COMPLETE') {
        is($status->{exit_code}, 0, "$name preserves the successful exit code");
    } else {
        cmp_ok($status->{exit_code}, '>', 0, "$name preserves the failing exit code");
    }
    ok($status->{log_path} && -s $status->{log_path}, "$name preserves the full SAS log");
    diag("SAS results: $status->{results_directory}") if $status->{results_directory};
    return $result;
}

if ($windows_config) {
    my ($fh, $file) = tempfile('explorer mcp input XXXXXX', SUFFIX => '.sas', TMPDIR => 1, UNLINK => 1);
    my $source = "proc print data=sashelp.class(obs=2); run;\n";
    print {$fh} $source;
    close $fh or die "Cannot close $file: $!";
    my %runtime = (saspy_cfgfile => $windows_config);
    my $result = run_sas($windows, {%runtime, sas_codes_or_file => $file}, 'COMPLETE');
    my @html = glob("$result->{structuredContent}{results_directory}/*.html");
    ok(@html && -s $html[0], 'Windows SAS saves HTML');
    open my $input, '<', $file or die "Cannot reopen $file: $!";
    is(do { local $/; <$input> }, $source, 'Windows SAS leaves the original input file intact');
    run_sas($windows, {%runtime, sas_codes_or_file => 'proc print data=work.explorer_mcp_missing; run;'}, 'FAILED');
}
if ($test_oda) {
    run_sas($oda, {persistent => JSON::PP::false, sas_codes_or_file => 'proc means data=sashelp.class n; var age; run;'}, 'COMPLETE');
}

done_testing();
