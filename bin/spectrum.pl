#! /usr/bin/perl



# perl packages to use

use FileHandle;

use PDL;





#get filename from command line if given

if ($#ARGV<2)

{print "program spectrum: creates spectrum as xy table from file mcdisp.qom or mcdisp.dsigma

   use as spectrum h k l [filename(s)] 

          hkl  ...... scattering vector (millerindices)
	  filename... filename to be read (results/mcdisp.qom as default)

   ouput: to stdout - energy vs intensity

\n";
exit(0);
}else{print STDERR "#* $0 *\n";}



#if(($in)=($ARGV[0]=~m|\A(\d)\Z|)){shift @ARGV;}
$ARGV[0]=~s/exp/essp/g;$ARGV[0]=~s/x/*/g;$ARGV[0]=~s/essp/exp/g;
$h=eval $ARGV[0]; shift @ARGV;
$ARGV[0]=~s/exp/essp/g;$ARGV[0]=~s/x/*/g;$ARGV[0]=~s/essp/exp/g;
$k=eval $ARGV[0]; shift @ARGV;
$ARGV[0]=~s/exp/essp/g;$ARGV[0]=~s/x/*/g;$ARGV[0]=~s/essp/exp/g;
$l=eval $ARGV[0]; shift @ARGV;

$eps=0.00001;

my (@file) = @ARGV;



 unless ($file[0])

{$file[0] = "./results/mcdisp.qom";}


 

    my ($data,$Limits) = get_detector_data_2D($file[0]);

    my ($intcol,$Ecol) = @{$Limits};

    

        foreach (@file) {
        my $filename = $_;
        my $is_qei = ($filename =~ /\.qei$/i);

printf "# Input file: %s\n# Reflection (h k l): %g %g %g\n",
    $filename, $h, $k, $l;

        my ($data, $Limits) = get_detector_data_2D($filename);
        next unless defined $data;

        if ($is_qei) {
            print "#E(meV) Imag_dip Imag Inuc [barn/sr/f.u.]\n";

            for (my $kk = 0; $kk < ($data->dims)[1]; ++$kk) {
                next unless abs($data->at(4, $kk) - $h) < $eps;
                next unless abs($data->at(5, $kk) - $k) < $eps;
                next unless abs($data->at(6, $kk) - $l) < $eps;

                printf "%.10g %.10g %.10g %.10g\n",
                    $data->at(7, $kk),   # energy
                    $data->at(8, $kk),   # Imag_dip
                    $data->at(9, $kk),   # Imag
                    $data->at(10, $kk);  # Inuc
            }
        }
        else {
            my ($intcol, $Ecol) = @{$Limits};
            print "#E(meV) Imag[barn/sr/f.u.]\n";

            my $int = $data->slice("$intcol,:");

            for (my $kk = 0; $kk < ($data->dims)[1]; ++$kk) {
                next unless abs($data->at(4, $kk) - $h) < $eps;
                next unless abs($data->at(5, $kk) - $k) < $eps;
                next unless abs($data->at(6, $kk) - $l) < $eps;

                print $data->at($Ecol, $kk), " ", $int->at(0, $kk), "\n";
            }
        }
    }


# Get numerical data, reading it from file 

sub get_detector_data_2D {

    my ($info) = @_;

    {

    

    ($info->{'Numeric Data'}) = read_data_file_2D($info);

     $Ecol=7;

     $intcol=8;

     

     ($info->{'Limits'})=[$intcol,$Ecol];

    

     } 

    return ($info->{'Numeric Data'},$info->{'Limits'});

}





# Read 2D numeric data, skipping comment lines.

sub read_data_file_2D {

    my ($file) = @_;

    my $hh = new FileHandle;

    my @v=();

     my @xlist = ();

  # input data int piddle

  if(open($hh,$file))

  { 

     while(<$hh>)

     {

     if ($file =~ /\.qei$/i) {
         next if /^\s*#/;

         my @v = split;

         next unless @v >= 12;

         # Skip rows where any intensity is the -1 sentinel.
         next if grep { abs($_ + 1.0) < 1e-10 } @v[9..11];


         # Keep Ha Hb Hc T h k l, then energy and the three intensities.
         # Qinc (column 8) is omitted so h,k,l and energy occupy
         # the same internal indices used by the .qom reader.
         my @row = (@v[0..6], @v[8..11]);
         push(@xlist, new PDL(@row));

         next;
     }

      next if /^\s*#/;

      # detect > to see where int data starts [Ha Hb Hc T h k l en1 en2 en3 ... > int1 int2 int3 ...

      if (/^.*\Q>\E/)

       {($a)=(/^(.*)\Q>\E/);($b)=(/^.*\Q>\E(.*)\n/);

       $x=new PDL(split " ",$a);

       if (($x->dims)[0]>8){$xx=new PDL(split " ",$b);}

       else {$xx=new PDL($b,0);}

       }

      else

      {$x=new PDL(split " ");if (($x->dims)[0]>8) {$xx=xvals(($x->dims)[0]-8)+1;}

      } 

      # extract en and int
my $nenergy = ($x->dims)[0] - 8;
my $nint    = ($xx->dims)[0];
my $n       = $nenergy < $nint ? $nenergy : $nint;

if ($nenergy != $nint) {
    warn "#Warning: energy/intensity count mismatch: "
       . "$nenergy energies, $nint intensities;skipping line" . $x->slice("0:6") ." \n";
} else
{
my $y = $x->slice("0:6");

for (my $i = 0; $i < $n; ++$i) {
    my $z   = $x->slice((8 + $i) . ":" . (8 + $i));
    my $int = $xx->slice($i . ":" . $i);

    die "Undefined slice: i=$i, energies=$nenergy, intensities=$n\n"
        unless defined($y) && defined($z) && defined($int);

    push(@xlist, $y->append($z)->append($int));
}
}

     }

     

     close $hh; 

     return (cat @xlist);

    } else {

	print STDOUT "Warning: failed to read data file \"$file\"\n";

	return undef;

    }

}



