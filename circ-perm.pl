#!/usr/bin/env perl

# circ-perm.pl: turn circular sequences so that they start at a new position.
# http://omicsomics.blogspot.com/2013/12/assembly-could-benefit-from-more.html
# circ-perm.pl -split 200223 -max 4561237 -in orig.fa -out perm.fa
#
# Stephane Plaisance - VIB Nucleomics Core - 2026-12-24 v1.1 (#35)
# v1.1: each record gets its own end position (the end of the first record
#       was used for the next records); -id turns only that record.

use strict;
use warnings;
use Bio::SeqIO;
use Getopt::Long;

my $splitPoint=undef;  
my $inFile=undef;  
my $reverse=0;  
my $outFile=undef;  
my $prefix="";  
my $maxPos=undef;  
my $regexp=".";  
my $targetId=undef;  

&GetOptions(
  'split=i'=>\$splitPoint,
  'in=s'=>\$inFile,
  'out=s'=>\$outFile,
  'rev'=>\$reverse,
  'reg=s'=>\$regexp,
  'pre=s'=>\$prefix,
  'max=i'=>\$maxPos,
  'id=s'=>\$targetId
  );  
 
$inFile=shift if (!defined $inFile && scalar(@ARGV)==1);  

unless ( defined $splitPoint && defined $inFile && defined $outFile )  
 {  
   die <<"USAGE";
circ-perm.pl -in inFile -out outFile -split splitPoint [-rev] [-reg regexp] [-pre prefix] [-max endPos] [-id recordId]
  -in     input fasta file (or give it as the last argument)
  -out    output fasta file
  -split  the new sequence starts after this position
  -rev    write the reverse complement of the turned record (id ends in .rc)
  -reg    turn only the records whose id matches this regular expression (default: all)
  -pre    prefix added to the id of a turned record
  -max    last position to keep; a larger value is cut to the record length
  -id     turn only the record with this id (then -reg is not used)
USAGE

 }  

my $rdr=new Bio::SeqIO(-file=>$inFile);  
my $writer=new Bio::SeqIO(-format=>'fasta',-file=>">$outFile");  

while (my $rec=$rdr->next_seq)  
 {  
   my $turn = defined $targetId ? ($rec->id eq $targetId) : ($rec->id=~/$regexp/);
   if ($turn)
   {
     my $endPos = defined $maxPos ? $maxPos : $rec->length;
     if ($endPos > $rec->length)
     {
       warn "circ-perm.pl: -max $endPos is larger than record ".$rec->id." (".$rec->length." bp); using ".$rec->length."\n";
       $endPos = $rec->length;
     }
     my $headSeq=$rec->subseq(1,$splitPoint);
     my $tailSeq=$rec->subseq($splitPoint+1,$endPos);
     my $revFlag=""; $revFlag=".rc" if ($reverse);  
     my $newSeq=new Bio::Seq(
       -id=>$prefix.$rec->id.".cp.$splitPoint$revFlag",
       -seq=>$tailSeq.$headSeq
       );  
     $newSeq=$newSeq->revcom if ($reverse);  
     $writer->write_seq($newSeq);  
   }  
   else  
   {  
     $writer->write_seq($rec);  
   }  
 }
