#!/usr/bin/perl -w

# script: fastaConsensusFilter.pl
#
# filter records based on the proportion of capital letters
# more capital letters means better consensus
# save only filtered subset to a new file
#
# Stephane Plaisance (VIB-NC+BITS) 2020/06/11; v1.0
# Stephane Plaisance - VIB Nucleomics Core - 2026-12-24 v1.1:
#   the default output is in the input folder (the folder was in the path two times);
#   -o is used as given; -m 0 is accepted (#33)
#
# visit our Git: https://github.com/Nucleomics-VIB

use warnings;
use strict;
use Bio::SeqIO;
use File::Basename;
use Getopt::Std;

# disable buffering to get output during long process (loop)
$|=1; 

############################
# handle command parameters
############################
getopts('i:m:o:h');
our ( $opt_i, $opt_m, $opt_o, $opt_h );
my $version="1.1, 2026_12_24";

my $usage = "## Usage: fastaConsensusFilter.pl <-i fasta-file> <-m minimum % capital Bases>
# script version ".$version."
# Additional optional parameters are:
# <-o output file (default <inputname>_gt<min>pc.fa in the input folder)>
# <-h to display this help>";

defined($opt_h) && die $usage . "\n";

# handle IO
my $inpath = $opt_i || die $usage . "\n";
my @sufx = ( ".fa", ".fasta", ".fsa" );
my ($name,$path,$suffix) = fileparse($inpath,@sufx);
my $min = $opt_m;
defined($min) || die $usage . "\n";
$min =~ m/^\d+(\.\d+)?$/ && $min <= 100 || die "# -m must be a number from 0 to 100\n";

my $defout = $path.$name."_gt".$min."pc.fa";
my $outname = defined($opt_o)?$opt_o:$defout;
my $outpath = $outname;
(my $outpathbad = $outpath) =~ s/\.fa$/_bad\.fa/;
# an output name without .fa must not get the same name for the bad records
$outpathbad eq $outpath and $outpathbad .= "_bad.fa";

# IO handles
my $seqIN = Bio::SeqIO->new(-file => "$inpath", -format=>"Fasta");
my $seqOUT = Bio::SeqIO->new(-file => ">$outpath", -format=>"Fasta");
my $seqOUTbad = Bio::SeqIO->new(-file => ">$outpathbad", -format=>"Fasta");

# count records and show progress
my $counter=0;

while (my $seq = $seqIN->next_seq) {

$counter ++;
# tell every 10000
$counter =~ m/0000$/ and print STDERR "# processed $counter sequences\r";

my $len = $seq->length;
my $uc = () = $seq->seq =~ m/\p{Uppercase}/g;
my $frac = 100*$uc/$len;

# test proportion
my $result = ( $frac >= $min ) ? $seqOUT -> write_seq($seq) : $seqOUTbad -> write_seq($seq); 

}

exit 0;
