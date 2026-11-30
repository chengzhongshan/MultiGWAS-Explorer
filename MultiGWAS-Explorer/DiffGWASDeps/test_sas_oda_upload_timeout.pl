#!/usr/bin/env perl
use strict;
use warnings;
use FindBin qw($Bin);
use File::Spec;
use File::Temp qw(tempdir);
use Test::More;

my @wrappers = qw(
  run_sas_oda_local_top_hits_manhattan_download_png.sh
  run_sas_oda_local_top_hits_with_gtf_download_html.sh
);
my @bash_candidates = grep { defined($_) && length($_) } (
    $ENV{BASH},
    '/bin/bash',
    '/usr/bin/bash',
    ($^O eq 'MSWin32' && $ENV{ProgramFiles}
        ? File::Spec->catfile($ENV{ProgramFiles}, 'Git', 'bin', 'bash.exe')
        : ()),
);
my ($bash) = grep { -f $_ } @bash_candidates;
$bash //= 'bash';
my $tmp = tempdir('sas_oda_upload_timeout_XXXXXX', TMPDIR => 1, CLEANUP => 1);
my $data = File::Spec->catfile($tmp, 'large subset.tsv.gz');
open my $data_fh, '>', $data or die "Cannot create $data: $!\n";
truncate($data_fh, 353_640_315) or die "Cannot size $data: $!\n";
close $data_fh or die "Cannot close $data: $!\n";

for my $wrapper (@wrappers) {
    my $path = File::Spec->catfile($Bin, $wrapper);
    open my $fh, '<', $path or die "Cannot read $path: $!\n";
    local $/;
    my $source = <$fh>;
    close $fh or die "Cannot close $path: $!\n";

    my ($function) = $source =~ /(^oda_upload_timeout_for_file\(\) \{.*?^\})/ms;
    ok(defined($function), "$wrapper defines the size-aware timeout calculator");
    my ($upload_helper) = $source =~ /(^run_oda_upload_helper\(\) \{.*?^\})/ms;
    ok(defined($upload_helper), "$wrapper defines the upload helper");
    like(
        $source,
        qr/run_oda_upload_helper\s+"\$\{DATA_GZ\}"\s+\\\s*\n\s*--upload-file\s+"\$\{DATA_GZ\}"/,
        "$wrapper uses the size-aware timeout for its large data upload",
    );
    next unless defined($function) && defined($upload_helper);

    my $test_script = File::Spec->catfile($tmp, "$wrapper.test.sh");
    open my $out, '>', $test_script or die "Cannot write $test_script: $!\n";
    print {$out} <<"SHELL";
#!/usr/bin/env bash
set -euo pipefail
$function
$upload_helper
run_oda_helper_with_timeout() {
  test "\$1" = "\$expected_timeout"
  test "\$2" = 20
  test "\$3" = --run-timeout-seconds
  test "\$4" = "\$expected_timeout"
  test "\$5" = --upload-file
  test "\$6" = "\$data"
  test "\$SAS_ODA_SESSION_UPLOAD_TIMEOUT_SECONDS" = "\$expected_timeout"
  test "\$SAS_ODA_RUN_TIMEOUT_SECONDS" = 1200
}
data="\$1"
ODA_HELPER_TIMEOUT_SECONDS=300
ODA_HELPER_TIMEOUT_GRACE_SECONDS=20
export SAS_ODA_RUN_TIMEOUT_SECONDS=1200
unset SAS_ODA_SESSION_UPLOAD_TIMEOUT_SECONDS ODA_DATA_UPLOAD_TIMEOUT_SECONDS ODA_UPLOAD_TIMEOUT_BASE_SECONDS ODA_UPLOAD_TIMEOUT_SECONDS_PER_MB
expected_timeout=3680
run_oda_upload_helper "\$data" --upload-file "\$data"
test -z "\${SAS_ODA_SESSION_UPLOAD_TIMEOUT_SECONDS:-}"
ODA_DATA_UPLOAD_TIMEOUT_SECONDS=900
expected_timeout=900
run_oda_upload_helper "\$data" --upload-file "\$data"
test -z "\${SAS_ODA_SESSION_UPLOAD_TIMEOUT_SECONDS:-}"
SHELL
    close $out or die "Cannot close $test_script: $!\n";
    is(system($bash, $test_script, $data), 0,
        "$wrapper passes the calculated and explicit timeouts to the actual upload command");
}

done_testing();
