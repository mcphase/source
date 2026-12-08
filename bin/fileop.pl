#!/usr/bin/env perl
use strict;
use warnings;
use Getopt::Long qw(GetOptions);

my ($rows_arg, $cols_arg);
GetOptions(
    'rows=s' => \$rows_arg,
    'cols=s' => \$cols_arg,
) or die usage();

@ARGV >= 2 or die usage();

my $formula = shift @ARGV;
my @files = @ARGV;

my @row_range = parse_range($rows_arg, '--rows');
my @columns  = parse_columns($cols_arg);

validate_formula($formula, scalar @files);

my @matrices;
my @comments;

for my $i (0 .. $#files) {
    my $comments_ref = $i == 0 ? \@comments : undef;
    push @matrices, read_matrix($files[$i], \@row_range, \@columns, $comments_ref);
}

print @comments;

my $nrows = @{$matrices[0]};
my $ncols = @{$matrices[0][0]};

for my $i (1 .. $#matrices) {
    die "Selected dimensions differ: '$files[0]' is ${nrows}x${ncols}, "
      . "'$files[$i]' is "
      . scalar(@{$matrices[$i]}) . "x"
      . (@{$matrices[$i]} ? scalar(@{$matrices[$i][0]}) : 0) . "\n"
        unless @{$matrices[$i]} == $nrows
            && @{$matrices[$i][0]} == $ncols;
}

for my $r (0 .. $nrows - 1) {
    for my $c (0 .. $ncols - 1) {
        my @values = map { $_->[$r][$c] } @matrices;
        my $result = calculate($formula, \@values);
        print $c ? " " : "", $result;
    }
    print "\n";
}

sub usage {
    return <<'USAGE';
Usage: fileop [--rows START:END] [--cols COL,COL,...] 'EXPRESSION' FILE1 FILE2 ...
Example:
  fileop --rows 2:10 --cols 1,3 'f1+cos(f2)-f3*f4' a.clc b.dat c.dat d.clc

Rows and columns are 1-based. Without options, all rows and columns are used.
USAGE
}

sub parse_range {
    my ($arg, $name) = @_;
    return () unless defined $arg;

    $arg =~ /^(\d+):(\d+)$/
        or die "$name must be written START:END\n";

    my ($start, $end) = ($1, $2);
    die "$name must use positive indices with START <= END\n"
        if $start < 1 || $end < $start;

    return ($start, $end);
}

sub parse_columns {
    my ($arg) = @_;
    return () unless defined $arg;

    my @cols = split /,/, $arg;
    die "--cols must be a comma-separated list of positive column numbers\n"
        if !@cols || grep { !/^\d+$/ || $_ < 1 } @cols;

    return @cols;
}

sub read_matrix {
    my ($file, $row_range, $columns, $comments) = @_;

    open my $fh, '<', $file or die "Cannot read '$file': $!\n";

    my @matrix;
    my $line_no = 0;
    while (my $line = <$fh>) {
        ++$line_no;

        if ($line =~ /^\s*(?:#|$)/) {
            push @$comments, $line if defined $comments;
            next;
        }
        next if $line =~ /^\s*(?:#|$)/;

        my @fields = split ' ', $line;

        # If columns were specified, select them; otherwise use every field.
        my @selected;
        if (@$columns) {
            for my $col (@$columns) {
                die "Missing column $col in '$file' at data line $line_no\n"
                    if $col > @fields;
                push @selected, $fields[$col - 1];
            }
        } else {
            @selected = @fields;
        }

        for my $value (@selected) {
            die "Non-numeric value '$value' in '$file' at data line $line_no\n"
                unless is_number($value);
        }

                if (@matrix && @selected != @{$matrix[0]}) {
            die "Inconsistent column count in '$file' at data line $line_no\n";
        }


        push @matrix, \@selected;
    }
    close $fh or die "Error closing '$file': $!\n";

    if (@$row_range) {
        my ($start, $end) = @$row_range;
        die "Requested row $end, but '$file' has only " . scalar(@matrix) . " data rows\n"
            if $end > @matrix;
        @matrix = @matrix[$start - 1 .. $end - 1];
    }

    die "No numeric data rows found in '$file'\n" unless @matrix;
    return \@matrix;
}

sub is_number {
    return defined $_[0]
        && $_[0] =~ /^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?$/;
}

sub validate_formula {
    my ($expr, $nfiles) = @_;

    # Permit only arithmetic syntax, names, whitespace, and parentheses.
    die "Unsupported character in expression\n"
        if $expr =~ /[^A-Za-z0-9_+\-*\/%^().\s]/;

    my @names = $expr =~ /\b([A-Za-z_]\w*)\b/g;
    my %allowed_functions = map { $_ => 1 } qw(cos sin tan exp log sqrt abs);
    my %seen;

    for my $name (@names) {
        next if $name =~ /^f\d+$/;
        next if $allowed_functions{$name};
        die "Unknown name '$name' in expression\n";
    }

    for my $i (1 .. $nfiles) {
        $seen{"f$i"} = 1 if $expr =~ /\bf$i\b/;
    }

    # Ensure every file has a corresponding formula variable.
    for my $i (1 .. $nfiles) {
        die "Expression must use f$i (corresponding to input file $i)\n"
            unless $seen{"f$i"};
    }

    # Catch references to files that were not supplied.
    while ($expr =~ /\bf(\d+)\b/g) {
        die "Expression refers to f$1, but only $nfiles files were supplied\n"
            if $1 > $nfiles;
    }

    # Functions must be called with parentheses.
    for my $fn (keys %allowed_functions) {
        die "Function '$fn' must be followed by parentheses\n"
            if $expr =~ /\b$fn\b(?!\s*\()/;
    }
}

sub calculate {
    my ($expr, $values) = @_;

    # Replace variables with numeric input values.
        $expr =~ s/\bf(\d+)\b/
        defined $values->[$1 - 1]
            ? "($values->[$1 - 1])"
            : die("Invalid variable f$1\n")
        /ge;


    # Qualify allowed functions so Perl calls the intended built-ins.
    $expr =~ s/\b(cos|sin|tan|exp|log|sqrt|abs)\s*\(/CORE::$1(/g;

    my $result = eval $expr;
    die "Could not evaluate expression: $@\n" if $@;
    die "Expression produced a non-finite result\n"
        unless defined $result && $result == $result
            && abs($result) < 1e300;

    return $result;
}

