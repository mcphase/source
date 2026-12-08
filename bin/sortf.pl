#!/usr/bin/perl
use strict;
use warnings;
use File::Temp qw(tempfile);
use File::Basename qw(dirname);

if (@ARGV < 2) {
    die "Usage: sortf column[:column...] filename [filename...]\n"
      . "Example: sortf 1:3:2 data.txt\n";
}

my $column_spec = shift @ARGV;
my @columns = split /:/, $column_spec;

die "Invalid column list: use positive column numbers separated by colons\n"
    if !@columns || grep { !/^\d+$/ || $_ < 1 } @columns;

# Convert from 1-based column numbers to 0-based indexes.
@columns = map { $_ - 1 } @columns;

for my $file (@ARGV) {
    open my $in, '<', $file
        or die "Cannot read '$file': $!\n";

    my (@preamble, @rows);
    my $line_number = 0;

    while (my $line = <$in>) {
        ++$line_number;

        # Keep comments and blank lines at the beginning of the output.
        if ($line =~ /^\s*(?:#|$)/) {
            push @preamble, $line;
            next;
        }

        my @fields = split ' ', $line;

           for my $col (@columns) {
            die "Line $line_number in '$file' has no column "
              . ($col + 1) . "\n"
                if $col > $#fields;
        }

        push @rows, {
            line   => $line,
            fields => \@fields,
            order  => scalar @rows,
        };

    }
    close $in or die "Error closing '$file': $!\n";

    # Stable lexicographic numeric comparison using the requested columns.
        @rows = sort {
        my $comparison = 0;

        for my $col (@columns) {
            my ($left, $right) = ($a->{fields}[$col], $b->{fields}[$col]);

            if (is_number($left) && is_number($right)) {
                $comparison = $left <=> $right;
            } else {
                $comparison = lc($left) cmp lc($right);
            }

            last if $comparison;
        }

        $comparison || ($a->{order} <=> $b->{order});
    } @rows;


    my ($out, $tempfile) = tempfile(
    ".sortf-XXXXXX",
    DIR    => dirname($file),
    UNLINK => 0,
);

    print {$out} @preamble, map { $_->{line} } @rows
        or die "Error writing temporary output for '$file': $!\n";

    close $out or die "Error closing temporary output for '$file': $!\n";

    rename $tempfile, $file
        or do {
            unlink $tempfile;
            die "Cannot replace '$file' with sorted output: $!\n";
        };

    print "Sorted $file\n";
}

sub is_number {
    return defined $_[0]
        && $_[0] =~ /^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?$/;
}
