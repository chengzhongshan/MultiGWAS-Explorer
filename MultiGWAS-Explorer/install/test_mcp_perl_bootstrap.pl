#!/usr/bin/env perl
use strict;
use warnings;
use Cwd qw(abs_path);
use File::Copy qw(copy);
use File::Path qw(make_path);
use File::Spec;
use File::Temp qw(tempdir);
use FindBin qw($Bin);
use Test::More;

my $root = tempdir('explorer-mcp-perl-XXXXXX', TMPDIR => 1, CLEANUP => 1);
my $project = abs_path("$Bin/..");
my $deps = File::Spec->catdir($project, 'DiffGWASDeps');
my $test_deps = File::Spec->catdir($root, 'DiffGWASDeps');
my $server = File::Spec->catfile($root, 'server.pl');
my $platform = lc $^O;
$platform =~ s/[^a-z0-9]+/_/g;
my $bad_lib = File::Spec->catdir($root, 'local', "perl5-$platform", 'lib', 'perl5');
my $bad_compress = File::Spec->catdir($bad_lib, 'Compress', 'Raw');

make_path($test_deps, $bad_compress);
copy(File::Spec->catfile($project, 'server.pl'), $server) or die "Cannot copy MCP server: $!";
copy(File::Spec->catfile($deps, 'PipelineRuntimeEnv.pm'), $test_deps)
    or die "Cannot copy Perl bootstrap: $!";
my $zlib = File::Spec->catfile($bad_compress, 'Zlib.pm');
open my $fake, '>', $zlib or die "Cannot write $zlib: $!";
print {$fake} "die 'Cannot load a stale local Zlib';\n";
close $fake or die "Cannot close $zlib: $!";

delete local $ENV{PIPELINE_PERL_LOCAL_DIR};
my $separator = $^O eq 'MSWin32' ? ';' : ':';
local $ENV{PERL5LIB} = join($separator, grep { defined && length }
    $bad_lib, $ENV{PERL5LIB});

is(system($^X, '-I', $deps, '-c', $server), 0,
    'MCP server compiles with the compatible modules after rejecting a stale local Perl tree');

done_testing();
