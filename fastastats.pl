#!/usr/bin/perl -w

# fastastats.pl
# initial version: 2017-05-06
# parse a multi-Fasta file and compute simple stats

# Stephane Plaisance (VIB-NC+BITS) 2017/05/05; v1.0
# added NXX/tot metrics (2017/05/08)
# Stephane Plaisance - VIB Nucleomics Core - 2026-12-21 v1.2:
#   three-argument open; the script stops when it cannot write the report (#12)
# Stephane Plaisance - VIB Nucleomics Core - 2026-12-23 v1.3:
#   no shell reads the input file name (list-form open, Bio::SeqIO -fh);
#   .bz2 input now runs bzip2 -dc (it ran bgzip -c, which compresses) (#13)
# visit our Git: https://github.com/BITS-VIB

use strict;
use warnings;
use File::Basename;
use Getopt::Std;
use Bio::SeqIO;
use Statistics::Descriptive;
use POSIX qw(strftime);

my $version = 1.3;
my $date = strftime "%m/%d/%Y", localtime;

############################
# handle command parameters
############################

getopts('i:m:x:p:h');
our ( $opt_i, $opt_m, $opt_x, $opt_h );

my $usage = "You must provide a Fasta file with -i
## Usage: fastastats.pl <-i fasta-file (can be compressed)>
# Additional optional filtering parameters are:
# <-m minsize in kb (0)>
# <-x maxsize in kb (1E+6 | 1Gb)>
# <-h to display this help>";

####################
# declare variables
####################

my $infile = $opt_i || die $usage . "\n";
my $minlen = $opt_m || 0;
my $maxlen = $opt_x || 1E+6;
defined($opt_h) && die $usage . "\n";

# handle IO
my $inpath = dirname($infile);
my @sufx = (
	".fa", ".fasta", ".fsa", ".fna",
	".fa.gz", ".fasta.gz", ".fsa.gz", ".fna.gz",
	".fa.zip", ".fasta.zip", ".fsa.zip", ".fna.zip",
	".fa.bz2", ".fasta.bz2", ".fsa.bz2", ".fna.bz2", 
	);
my $outbase = basename( $infile, @sufx );
my $outfile = $inpath . "/" . $outbase . "_stats.txt";

# open stream 
my ($in, $inh) = OpenArchiveFile($infile);
open(OUT, '>', $outfile) or die "Error: cannot write to $outfile: $!\n";

# working variables
my $cnttot   = 0;
my $cntflt   = 0;
my $lentot   = 0;
my $lenflt   = 0;
my $ntot     = 0;
my $nflt     = 0;

# summary variables
my @BigArray = ();
my $stat     = Statistics::Descriptive::Full->new();
my @result   = ();

################################
# parse data and store in array
################################

while ( my $seq = $in->next_seq() ) {
	my $title = $seq->id;
	my $seqlen = $seq->length;
	my $countN = $seq->seq =~ tr/Nn/Nn/;
	push( @BigArray, ( [ $seqlen, $countN ] ) );
}

###################################
# Create filtered molecule subsets
###################################

my @filtered = grep { $_->[0] >= $minlen*1000 && $_->[1] <= $maxlen*1000 } @BigArray;
my $filteredpc = sprintf( "%.1f", 100 * scalar(@filtered) / scalar(@BigArray) );

##################
# prepare summary
##################

my @sizeall = map $_->[0], @BigArray;
# total length in data
$lentot += $_ for @sizeall;
my $lentotf = reverse join ",", (reverse $lentot) =~ /(\d{1,3})/g;

my @sizedistall = map { sprintf( "%d", $_ ) } ( get_stats(@sizeall) );

my ( $n50_length_all, $n50_rank_all ) = get_NXX(50, @sizeall);
my ( $n90_length_all, $n90_rank_all ) = get_NXX(90, @sizeall);

my @nbaseall = map $_->[1], @BigArray;
$ntot += $_ for @nbaseall;
$ntot = reverse join ",", (reverse $ntot) =~ /(\d{1,3})/g;

my @sizeflt = map $_->[0], @filtered;
# total length in filtered data
$lenflt += $_ for @sizeflt;
my $lenfltf = reverse join ",", (reverse $lenflt) =~ /(\d{1,3})/g;
my @sizedistflt = map { sprintf( "%d", $_ ) } ( get_stats(@sizeflt) );

my ( $n50_length_flt, $n50_rank_flt ) = get_NXX(50, @sizeflt);
my ( $n90_length_flt, $n90_rank_flt ) = get_NXX(90, @sizeflt);

my @nbaseflt = map $_->[1], @filtered;
$nflt += $_ for @nbaseflt;
$nflt = reverse join ",", (reverse $nflt) =~ /(\d{1,3})/g;

my $topline = "# fasta length statistics report (v" . $version . "), " . $date;
push( @result, $topline );
push( @result, "# input file: " . basename($infile) );

# print stats for all molecules
push( @result, "\n## Stats for All Molecules");
push( @result, "#-------------------------");
push( @result, "# Molecule count: " . scalar(@BigArray) );
push( @result, "# Total-bases: " . $lentotf );
push( @result, "# N-bases: " . $ntot );

# molecule lengths
push( @result,
      "# molecules-length-N50 [kb]: "
        . ( sprintf( "%.3f", $n50_length_all / 1000 ) ." (".$n50_rank_all." records)" ) );
push( @result,
      "# N50/genome length: " . ( sprintf( "%.3f", 1000 * $n50_length_all / $lentot ) ) );
push( @result,
      "# molecules-length-N90 [kb]: "
        . ( sprintf( "%.3f", $n90_length_all / 1000 ) ." (".$n90_rank_all." records)" ) );
push( @result,
      "# N90/genome length: " . ( sprintf( "%.3f", 1000 * $n90_length_all / $lentot ) ) );        
push( @result,
      "\n# quantile distribution for All molecules (" . scalar(@BigArray) . ")" );

my $header = "variable\t"
  . join( "\t",
          ( "min", "25%", "median", "75%", "90%", "max", "mean") );
push( @result, $header );

my @kblengths = map {sprintf( "%.3f", $_ / 1000)} @sizedistall;
my $length = "length [kb]\t" . join( "\t", @kblengths );
push( @result, $length );

####################################
# print stats for filtered molecules

push( @result, "\n## Stats for filtered Molecules");
push( @result, "#------------------------------");
push( @result, "# minimum length [kb]: " . $minlen );
push( @result, "# maximum length [kb]: " . sprintf( "%.3f", $maxlen / 1000 ) );
push( @result, "# Molecule count: " . scalar(@filtered) );
push( @result, "# Filtered-bases: " . $lenfltf );
push( @result, "# N-bases: " . $nflt );

# molecule lengths
push( @result,
      "# molecules-length-N50 [kb]: "
        . ( sprintf( "%.3f", $n50_length_flt / 1000 ) ." (".$n50_rank_flt." records)" ) );
push( @result,
      "# N50/genome length: " . ( sprintf( "%.3f", 1000 * $n50_length_flt / $lenflt ) ) );
push( @result,
      "# molecules-length-N90 [kb]: "
        . ( sprintf( "%.3f", $n90_length_flt / 1000 ) ." (".$n90_rank_flt." records)" ) );
push( @result,
      "# N90/genome length: " . ( sprintf( "%.3f", 1000 * $n90_length_flt / $lenflt ) ) );        
push( @result,
      "\n# quantile distribution for Filtered molecules (" . scalar(@filtered) . ")" );

push( @result, $header );

my @kblengthsflt = map {sprintf( "%.3f", $_ / 1000)} @sizedistflt;
my $lengthflt = "length [kb]\t" . join( "\t", @kblengthsflt );
push( @result, $lengthflt );

# print results to STDOUT and to file
print STDOUT join( "\n", @result ) . "\n";
# echo to file
print OUT join( "\n", @result ) . "\n";
close OUT;
close($inh) or warn "Warning: reading $infile ended with an error: $! $?\n";

exit 0;

##################

sub OpenArchiveFile {
    # No shell reads the file name: plain files use a three-argument open,
    # compressed files use the list form of a pipe open (#13).
    my $infile = shift;
    # a name that starts with "-" must not read as an option
    my $path = ($infile =~ /^-/) ? "./$infile" : $infile;
    my $fh;
    if ($infile =~ /\.(?:fa|fasta|fna)$/i) {
        open($fh, '<', $path) or die "Error: cannot read $infile: $!\n";
    }
    elsif ($infile =~ /\.(?:fa|fasta|fna)\.bz2$/i) {
        open($fh, '-|', 'bzip2', '-dc', '--', $path) or die "Error: cannot run bzip2 on $infile: $!\n";
    }
    elsif ($infile =~ /\.(?:fa|fasta|fna)\.gz$/i) {
        open($fh, '-|', 'gzip', '-cd', '--', $path) or die "Error: cannot run gzip on $infile: $!\n";
    }
    elsif ($infile =~ /\.(?:fa|fasta|fna)\.zip$/i) {
        open($fh, '-|', 'unzip', '-p', $path) or die "Error: cannot run unzip on $infile: $!\n";
    } else {
        die "Error: do not recognise file type $infile\n";
        # if this happens add, the file type with correct opening proc
    }
    my $FH = Bio::SeqIO -> new( -fh => $fh, -format => 'Fasta' );
    return ($FH, $fh);
}

sub get_N50 {
    my @sort = sort { $b <=> $a } @_;
    my $totsum;
    map { $totsum += $_ } @_;
    my $cumsum = 0;     # cumulative sum
    my $ranknum = 0;    # sorted rank
    foreach my $curlength (@sort) {
        $cumsum += $curlength;
        $ranknum++;
        if ( $cumsum >= $totsum / 2 ) {
            return ($curlength, $ranknum);
            last;
        }
    }
}

sub get_NXX {
	my ( $lim, @data ) = @_;
	my $xx = 100/$lim; # 50 => 2
    my @sort = sort { $b <=> $a } @data;
    my $totsum;
    map { $totsum += $_ } @_;
    my $cumsum = 0;     # cumulative sum
    my $ranknum = 0;    # sorted rank
    foreach my $curlength (@sort) {
        $cumsum += $curlength;
        $ranknum++;
        if ( $cumsum >= $totsum / $xx ) {
            return ($curlength, $ranknum);
            last;
        }
    }
}

sub get_stats {

    # uses https://metacpan.org/module/Statistics::Descriptive
    # test input
    return undef unless ( scalar(@_) );

    my $stat = Statistics::Descriptive::Full->new();
    $stat->add_data(@_);
    my @result = (
                   $stat->quantile(0),
                   $stat->quantile(1),
                   $stat->quantile(2),
                   $stat->quantile(3),
                   scalar( $stat->percentile(90) ),
                   $stat->quantile(4),
                   $stat->mean()
                 );
    return @result;
}

