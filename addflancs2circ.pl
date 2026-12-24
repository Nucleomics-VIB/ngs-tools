#!/usr/bin/perl -w

# addflancs2circ.pl -in=<input_file.fa> -out=<output_file.fa> -flank=1000
# in order to better map reads crossing the sequence origin
# take a circular sequence (plasmid fasta)
# Using the current sequence
#   write addFlank (default=1000) last bases at front
#   write current sequence
#   write addFlank (default=1000) first bases at back
# if flank is more than half the length, take half the length (whole number)
# as flank. The flank is set again for each record.
#
# Stephane Plaisance - VIB Nucleomics Core - 2026-12-24 v1.1 (#36)
#   v1.1: the front flank has the asked length (was one base too many);
#         the flank is a whole number and is set for each record;
#         the usage text names -flank.

use strict;
use Bio::SeqIO;
use Getopt::Long;

# variables
my $defaultFlank=1000;
my $maxPos=undef;

GetOptions(
  'in=s'=>\my $inFile,
  'out=s'=>\my $outFile,
  'flank=i'=>\(my $addFlank = 1000),
  ) or die "syntax: addflancs2circ.pl -in=<input_file.fa> -out=<output_file.fa> -flank=<length to add at either side (default 1000bps)>\n";

print "$inFile - $outFile - $addFlank\n";

# connect to input file for reading
my $rdr=new Bio::SeqIO(-file=>$inFile);

# connect for output
my $writer=new Bio::SeqIO(-format=>'fasta',-file=>">$outFile");

# process each input sequence (accepts multifasta)
while (my $rec=$rdr->next_seq)
 {  
     my $fullSeq=$rec->seq();
     $maxPos=$rec->length;
     # flank cannot be larger than seq/2: set it for each record
     # and keep the value of the user for the next records
     my $flank=$addFlank;
     $flank=int($maxPos/2) if ($flank > int($maxPos/2));
     my $newId=$rec->id.".with-".$flank."bps-flanks";
     my ($headSeq,$tailSeq)=("","");
     if ($flank > 0)
      {
        $headSeq=$rec->subseq(1,$flank);
        $tailSeq=$rec->subseq($maxPos-$flank+1,$maxPos);
      }
     my $newSeq=new Bio::Seq(-id=>$newId,-seq=>$tailSeq.$fullSeq.$headSeq);
     $writer->write_seq($newSeq);
 }
