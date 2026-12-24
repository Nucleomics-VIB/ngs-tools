#!/usr/bin/perl -w

# fastarotate.pl
# rotate a circular map with new +1 as user-provided position
# cut a fasta sequence at position <pos>
# paste the second part followed by the first
#
# Stephane Plaisance (VIB-NC+BITS) 2020/06/11; v1.0
# Stephane Plaisance - VIB Nucleomics Core - 2026-12-24 v1.1:
#   the default output is in the input folder (the folder was in the path two times);
#   -o is used as given; -b 0 is accepted; the break position is checked
#   before the output file opens (#33)
#
# visit our Git: https://github.com/Nucleomics-VIB

use warnings;
use strict;
use Bio::SeqIO;
use File::Basename;
use Getopt::Std;

############################
# handle command parameters
############################
getopts('i:b:o:h');
our ( $opt_i, $opt_b, $opt_o, $opt_h );
my $version="1.1, 2026_12_24";

my $usage = "## Usage: fastarotate.pl <-i fasta-file> <-b break position>
# script version ".$version."
# Additional optional parameters are:
# <-o output file (default <inputname>_rotate-<brk>.fa in the input folder)>
# <-h to display this help>";

defined($opt_h) && die $usage . "\n";

# handle IO
my $break = $opt_b;
defined($break) || die $usage . "\n";
my $inpath = $opt_i || die $usage . "\n";
my @sufx = ( ".fa", ".fasta", ".fsa" );
my ($name,$path,$suffix) = fileparse($inpath,@sufx);
my $defout = $path.$name."_rotate-$break.fa";
my $outname = defined($opt_o)?$opt_o:$defout;
my $outpath = $outname;

# IO handles
my $seqIN = Bio::SeqIO->new(-file => "$inpath", -format=>"Fasta");
my $seq = $seqIN->next_seq();
my $len = $seq->length;

# test the break position before the output file opens
$break =~ m/^\d+$/ || die "# the break position must be a whole number\n";
if ( $break > $len ){
die "# break is further than the sequence end\n";
}

# open the output only now
my $seqOUT = Bio::SeqIO->new(-file => ">$outpath", -format=>"Fasta");

my $full = $seq->seq();
my $newseq = substr($full,$break).substr($full,0,$break);

my $seq_obj = Bio::Seq->new(-seq => $newseq,
                         -alphabet => 'dna',
                         -display_id => $seq->display_id(),
                         -desc => $seq->desc()." rotated_at_$break"
                         );
                         
                         
$seqOUT -> write_seq($seq_obj);

exit 0;
