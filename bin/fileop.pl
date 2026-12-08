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

my $selected_rows = parse_selection($rows_arg, '--rows');
my $selected_cols = parse_selection($cols_arg, '--cols');

validate_formula($formula, scalar @files);

my @matrices;
my @comments;

for my $i (0 .. $#files) {
    my $comments_ref = $i == 0 ? \@comments : undef;
    push @matrices, read_matrix($files[$i], $comments_ref);
}

my $nrows = @{$matrices[0]};
my $ncols = @{$matrices[0][0]};

for my $i (1 .. $#matrices) {
    die "Row count differs: '$files[0]' has $nrows data rows, "
      . "'$files[$i]' has " . scalar(@{$matrices[$i]}) . "\n"
        unless @{$matrices[$i]} == $nrows;

    die "Column count differs: '$files[0]' has $ncols columns, "
      . "'$files[$i]' has " . scalar(@{$matrices[$i][0]}) . "\n"
        unless @{$matrices[$i][0]} == $ncols;
}

my @rows = $selected_rows ? @$selected_rows : (1 .. $nrows);
my @cols = $selected_cols ? @$selected_cols : (1 .. $ncols);

for my $r (@rows) {
    die "--rows selects data row $r, but files have only $nrows data rows\n"
        if $r > $nrows;
}
for my $c (@cols) {
    die "--cols selects column $c, but files have only $ncols columns\n"
        if $c > $ncols;
}

# Calculate the selected cells, leaving all other cells from file 1 unchanged.
my @output = map { [@$_] } @{$matrices[0]};

for my $r (@rows) {
    for my $c (@cols) {
        my @values = map { $_->[$r - 1][$c - 1] } @matrices;
        $output[$r - 1][$c - 1] = calculate($formula, \@values);
    }
}

print @comments;
for my $row (@output) {
    print join(" ", @$row), "\n";
}


sub usage {
    return <<'USAGE';
Usage: fileop [--rows START:END] [--cols COL,COL,...] 'EXPRESSION' FILE1 FILE2 ...
Example:
  fileop --rows 1,3,5 --cols 1:4,7 'f1+cos(f2)-f3*f4' a.clc b.dat c.dat d.clc

Rows and columns are 1-based. Without options, all rows and columns are used.
With rows/cols option only the specified rows/cols are calculated and unmodified
rows and columns are taken from FILE1.
USAGE
}

sub parse_selection {
    my ($arg, $option) = @_;
    return undef unless defined $arg;

    my @selected;
    for my $part (split /,/, $arg) {
        if ($part =~ /^(\d+):(\d+)$/) {
            my ($start, $end) = ($1, $2);
            die "$option range must use positive indices with START <= END\n"
                if $start < 1 || $end < $start;
            push @selected, $start .. $end;
        }
        elsif ($part =~ /^\d+$/ && $part > 0) {
            push @selected, 0 + $part;
        }
        else {
            die "Invalid $option selection '$part'; use indices and ranges, "
              . "e.g. 1,3:5,8\n";
        }
    }

    # Drop duplicates, retaining the first occurrence.
    my %seen;
    @selected = grep { !$seen{$_}++ } @selected;
    return \@selected;
}


sub read_matrix {
    my ($file, $comments) = @_;

    open my $fh, '<', $file or die "Cannot read '$file': $!\n";

    my @matrix;
    my $line_no = 0;

    while (my $line = <$fh>) {
        ++$line_no;

        if ($line =~ /^\s*(?:#|$)/) {
            push @$comments, $line if defined $comments;
            next;
        }

        my @fields = split ' ', $line;
        die "No data in '$file' at line $line_no\n" unless @fields;

        for my $value (@fields) {
            die "Non-numeric value '$value' in '$file' at line $line_no\n"
                unless is_number($value);
        }

        if (@matrix && @fields != @{$matrix[0]}) {
            die "Inconsistent column count in '$file' at line $line_no\n";
        }

        push @matrix, \@fields;
    }

    close $fh or die "Error closing '$file': $!\n";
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

