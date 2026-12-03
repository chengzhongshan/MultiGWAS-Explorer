package GWAS_Spec_Paths;

use strict;
use warnings;
use File::Basename qw(dirname);
use File::Spec;

my @source_files = qw(input_diff input_stdized input_merged);
my @destination_dirs = qw(output_dir configs_dir gtf_cache_dir dir4local_sas_home);
my @destination_files = qw(stdized_output stdized_manifest);
my @optional_paths = qw(
    cygwin_bash saspy_cfgfile local_sas_macro_dir gnomad_freq_file
    top_hit_ld_cache_tsv local_ld_cache_tsv top_hit_ld_plink2
);
my @reference_prefixes = qw(top_hit_ld_pfile top_hit_ld_bfile);

sub normalize_paths {
    my ($spec) = @_;
    die "Spec root must be a JSON object\n" unless ref($spec) eq 'HASH';
    for my $key (qw(workdir input_dir), @source_files, @destination_dirs,
                 @destination_files, @optional_paths, @reference_prefixes) {
        my $native = $key =~ /^(?:saspy_cfgfile|local_sas_macro_dir|dir4local_sas_home)$/;
        _normalize($key, \$spec->{$key}, $native) if exists $spec->{$key};
    }
    _visit_group_files($spec, sub { _normalize(@_, 0) });
}

sub _normalize {
    my ($field, $slot, $native) = @_;
    return unless $^O eq 'cygwin' && defined($$slot) && !ref($$slot) && length($$slot);
    my $old = $$slot;
    return unless $old =~ m{^(?:/(?:cygdrive|mnt|proc/cygdrive)/[A-Za-z](?:/|$)|[A-Za-z]:[\\/])};
    my $normalized = $old;
    $normalized =~ s{\\}{/}g;
    if ($native) {
        $normalized =~ s{^/(?:cygdrive|mnt|proc/cygdrive)/([A-Za-z])(?:/(.*))?$}{uc($1) . ':/' . ($2 // '')}e;
    }
    else {
        $normalized = PipelineRuntimeEnv::cygwin_drive_path($normalized);
    }
    return if $old eq $normalized;
    $$slot = $normalized;
    warn "[paths] WARNING: $field corrected from '$old' to '$normalized'\n";
}

sub _visit_group_files {
    my ($spec, $visit) = @_;
    return unless ref($spec->{groups}) eq 'ARRAY';
    for my $i (0 .. $#{$spec->{groups}}) {
        my $group = $spec->{groups}[$i];
        next unless ref($group) eq 'HASH' && ref($group->{files}) eq 'ARRAY';
        for my $j (0 .. $#{$group->{files}}) {
            $visit->("groups[$i].files[$j]", \$group->{files}[$j]);
        }
    }
}

sub _present {
    return defined($_[0]) && !ref($_[0]) && length($_[0]);
}

sub _absolute {
    my ($path, $base) = @_;
    return $path if $path =~ m{^(?:[A-Za-z]:[\\/]|/|\\\\)};
    return File::Spec->rel2abs($path, $base);
}

sub _source_entries {
    my ($spec, $group_files) = @_;
    my @entries;
    if ($group_files) {
        my $input_dir = $spec->{input_dir};
        push @entries, ['input_dir', $input_dir, 'directory'] if _present($input_dir);
        _visit_group_files($spec, sub {
            my ($field, $slot) = @_;
            push @entries, [$field, _absolute($$slot, $input_dir), 'file'] if _present($$slot);
        });
    }
    else {
        push @entries, map { [$_, $spec->{$_}, 'file'] } grep { _present($spec->{$_}) } @source_files;
    }
    return @entries;
}

sub _readable {
    my ($path, $kind) = @_;
    return -r $path && ($kind eq 'directory' ? -d $path : -f $path);
}

sub _command_on_path {
    my ($name) = @_;
    my @names = ($name);
    if ($^O eq 'MSWin32' && $name !~ /\.[^\/.]+\z/) {
        push @names, map { $name . $_ } split /;/, ($ENV{PATHEXT} || '.COM;.EXE;.BAT;.CMD');
    }
    for my $dir (File::Spec->path()) {
        for my $candidate (@names) {
            my $path = File::Spec->catfile($dir, $candidate);
            return 1 if -f $path && -x $path;
        }
    }
    return 0;
}

sub assert_source {
    my ($spec, $field, $step) = @_;
    my $path = $spec->{$field};
    die "GWAS input path check failed before $step: $field is missing or unreadable: $path\n"
        unless _present($path) && _readable($path, 'file');
}

sub assert_group_sources {
    my ($spec) = @_;
    my @missing = grep { $_->[2] eq 'file' && !_readable($_->[1], 'file') } _source_entries($spec, 1);
    die "GWAS input path check failed before merge_raw:\n"
        . join('', map { "  $_->[0]: $_->[1]\n" } @missing) if @missing;
}

sub check_paths {
    my ($spec, %args) = @_;
    my $all = $args{report};
    my $project = $args{project_dir};
    my @errors;
    for my $key (@destination_dirs, @destination_files) {
        next unless _present($spec->{$key});
        next if $key eq 'dir4local_sas_home' && !$all && !$args{local_sas};
        my $path = $spec->{$key};
        my $directory = grep { $_ eq $key } @destination_dirs;
        my $dir = $directory ? $path : dirname($path);
        my $parent = File::Spec->rel2abs($dir);
        while (!-e $parent && !-l $parent) {
            my $next = dirname($parent);
            last if $next eq $parent;
            $parent = $next;
        }
        my $drive_ok = 1;
        if ($^O eq 'cygwin') {
            my $native = Cygwin::posix_to_win_path($dir);
            $drive_ok = -d "$1:/" if defined($native) && $native =~ /^([A-Za-z]):[\\\/]/;
        }
        my $wrong_type = -e $path && ($directory ? !-d $path : !-f $path);
        if (!$drive_ok || !-d $parent || $wrong_type) {
            push @errors, "$key: destination unavailable or wrong path type: $path";
        }
        elsif (!-w $parent) {
            my $message = "$key: destination parent is not writable: $parent";
            if ($all || !-e $path) {
                push @errors, $message;
            }
            else {
                warn "[paths] WARNING: $message\n";
            }
        }
        elsif ($all) {
            print "[paths] ", (-e $path ? 'OK' : 'PENDING'), " $key: $path\n";
        }
    }

    print "[paths] Active workdir: $args{workdir}\n" if $all && _present($args{workdir});
    for my $entry (_source_entries($spec, 1), _source_entries($spec, 0)) {
        my ($field, $path, $kind) = @$entry;
        if (_readable($path, $kind)) {
            print "[paths] OK $field: $path\n" if $all;
        }
        elsif ($all) {
            push @errors, "$field: missing or unreadable $kind: $path";
        }
        else {
            warn "[paths] WARNING: $field is missing or unreadable: $path\n";
        }
    }
    for my $key (@optional_paths, @reference_prefixes) {
        next unless _present($spec->{$key});
        my $path = $spec->{$key};
        $path = _absolute($path, $project) if $key =~ /^top_hit_ld_(?:plink2|[pb]file)$/;
        my $found = $key eq 'top_hit_ld_pfile'
            ? (-r "$path.pgen" && -r "$path.psam" && (-r "$path.pvar" || -r "$path.pvar.zst"))
            : $key eq 'top_hit_ld_bfile'
            ? (-r "$path.bed" && -r "$path.bim" && -r "$path.fam")
            : $key eq 'cygwin_bash' && $path !~ m{[\\/]} ? _command_on_path($path)
            : _readable($path, $key eq 'local_sas_macro_dir' ? 'directory' : 'file');
        warn "[paths] WARNING: optional $key is unavailable: $path\n" unless $found;
        print "[paths] OK $key: $path\n" if $found && $all;
    }
    die "GWAS path check failed:\n" . join('', map { "  $_\n" } @errors) if @errors;
    print "[paths] Check complete. No GWAS stages were run.\n" if $all;
}

1;
