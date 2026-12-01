#!/usr/bin/env perl
use strict;
use warnings;
use FindBin qw($Bin);
use File::Temp qw(tempdir);
use Test::More;

my $dir = tempdir(CLEANUP => 1);
my $fake = "$dir/fake_plink2.pl";
open my $fh, '>', $fake or die $!;
print {$fh} <<'FAKE';
#!/usr/bin/env perl
use strict;
use warnings;
my ($out, $keep);
for (my $i = 0; $i < @ARGV; $i++) {
    $out = $ARGV[$i + 1] if $ARGV[$i] eq '--out';
    $keep = $ARGV[$i + 1] if $ARGV[$i] eq '--keep';
}
die "missing --out\n" unless defined $out;
for my $path ($out, $keep) {
    if ($^O =~ /cygwin/i && defined($path) && $path =~ /^[A-Za-z]:[\\\/]/) {
        open my $cp, '-|', 'cygpath', '-u', $path or die $!;
        $path = <$cp> // '';
        close $cp;
        $path =~ s/[\r\n]+\z//;
    }
}
if (defined $ENV{TEST_PLINK_KEEP}) {
    open my $samples, '<', $keep or die $!;
    chomp(my @ids = <$samples>);
    die "Unexpected population samples: @ids\n"
        unless join(',', @ids) eq $ENV{TEST_PLINK_KEEP};
    close $samples;
}
open my $v, '>', "$out.vcor" or die $!;
print {$v} "#CHROM_A\tPOS_A\tID_A\tCHROM_B\tPOS_B\tID_B\tR2\n";
print {$v} "1\t100\trsQ;rsAlias\t1\t110\trsA;rsB\t0.8\n";
print {$v} "1\t100\trsQ\t1\t120\t.\t0.7\n";
print {$v} "1\t130\trsOther\t1\t140\trsUnused\t0.9\n";
close $v;
FAKE
close $fh;
chmod 0755, $fake or die $!;

my $output = "$dir/ld.tsv";
my @cmd = ($^X, "$Bin/../DiffGWASDeps/resolve_plink2_local_ld.pl",
    '--query-snp', 'rsQ', '--pfile', "$dir/ref", '--plink2', $fake,
    '--min-r2', '0.1', '--output', $output, '--quiet');
is(system(@cmd), 0, 'PLINK2 LD normalizer accepts the fixture report');
open $fh, '<', $output or die $!;
my @lines = <$fh>;
close $fh;
my $text = join('', @lines);
like($text, qr/^rsQ\trsA\t/m, 'first semicolon-delimited alias is emitted');
like($text, qr/^rsQ\trsB\t/m, 'second semicolon-delimited alias is emitted');
unlike($text, qr/\t\.\t/, 'missing-ID sentinel is discarded');
unlike($text, qr/rsA;rsB/, 'compound alias is not emitted as one unusable ID');
my $hg38_output = "$dir/ld_hg38.tsv";
my @hg38_cmd = (@cmd[0 .. $#cmd - 2], $hg38_output,
    '--reference-build', 'GRCh38_hg38');
is(system(@hg38_cmd), 0, 'PLINK2 LD normalizer accepts GRCh38 reference build');
open $fh, '<', $hg38_output or die $!;
my $hg38_text = join('', <$fh>);
close $fh;
like($hg38_text, qr/^rsQ\trsA\t[^\n]*\tGRCh38_hg38\t/m,
    'LD cache records the GRCh38 build');

open $fh, '>', "$dir/ref.psam" or die $!;
print {$fh} "#IID\tPAT\tMAT\tSEX\tSuperPop\tPopulation\n";
print {$fh} "$_\t0\t0\t1\t$_\t$_\n" for qw(EUR AFR AMR EAS SAS);
close $fh;
{
    local $ENV{TEST_PLINK_KEEP} = 'EUR,AFR,AMR,EAS';
    is(system(@cmd, '--populations', 'MAJOR4'), 0,
        'MAJOR4 selects four superpopulations and excludes SAS');
}
{
    local $ENV{TEST_PLINK_KEEP} = 'EUR,EAS';
    is(system(@cmd, '--populations', 'EUR+ASN'), 0,
        'plus-separated selection accepts ASN as an alias for EAS');
}
done_testing;
