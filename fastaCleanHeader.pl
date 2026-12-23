#!/usr/bin/perl -w

# Remove spaces from fasta headers in a  multifasta
#
# Stephane Plaisance (VIB-NC+BITS) 2017/05/19; v1.0
# supports compressed files (zip, gzip, bgzip)
# requires BioPerl and bgzip to save compressed
# v1.1 further clean after delimiter
# Stephane Plaisance - VIB Nucleomics Core - 2026-12-23 v1.2:
#   no shell reads a file name: list-form open for input, bgzip output
#   through a list-form pipe into a file that Perl opens;
#   .bz2 input now runs bzip2 -dc (it ran bgzip -c, which compresses) (#13)
#
# visit our Git: https://github.com/Nucleomics-VIB

use warnings;
use strict;
use Bio::SeqIO;
use Getopt::Std;

my $usage="## Usage: fastaCleanHeader.pl <-i fasta_file (required)>
# <-o output file name (default to \"cleaned_\"<infile>; optional)>
# <-c keep only the leftmost word (display_id field; optional)>
# <-s further delete after separator (default to <space>); optional>
# <-d output delimiter (default to \'|\'; optional)>
# <-z to compress results with bgzip>
# <-h to display this help>";

####################
# declare variables
####################
getopts('i:o:d:s:czh');
our ($opt_i, $opt_o, $opt_s, $opt_d, $opt_c, $opt_z, $opt_h);

my $infile = $opt_i || die $usage."\n";
(my $base = $infile) =~ s/\.f[nasta]+(.*z.*)?$//;
my $outfile = $opt_o || $base."_cleaned";
my $indelim = $opt_s || undef;
my $outdelim = $opt_d || "|";
my $clean = $opt_c || undef;
my $zipit = defined($opt_z) || undef;
defined($opt_h) && die $usage."\n";

# load keys from keyfile
my @header = "";

# process multifasta
my ($seq_in, $in_fh) = OpenArchiveFile($infile);
my ($seq_out, $out_fh);
if ( defined($zipit) ) {
	$out_fh = OpenBgzipOutput("$outfile.fa.gz");
} else {
	open($out_fh, '>', "$outfile.fa") or die "Error: cannot write to $outfile.fa: $!\n";
}
$seq_out = Bio::SeqIO -> new( -format => 'Fasta', -fh => $out_fh );

while ( my $seq = $seq_in->next_seq() ) {
	my $curname;
	if ( defined($clean) ) {
		$curname = $seq->display_id();
	} else {
		$curname = $seq->display_id()." ".$seq->accession_number()." ".$seq->desc();
	}
	
	my $newname = $curname;
	
	# further clean after delimiter
	if (defined($indelim)) {
		$newname =~ s/$indelim.*$//g;
	}
	
	# further clean spaces
	$newname =~ s/\ +/$outdelim/g;

	# echo changes
	print STDERR $curname." => ".$newname."\n";
	
	$seq->display_id($newname);
	$seq->accession_number("");
	$seq->desc("");
	$seq_out->write_seq($seq); 
	}

# close the handles and check that the child programs ended well
# (Bio::SeqIO closes a handle too when it is freed, so close the handles first)
close($in_fh) or die "Error: reading $infile ended with an error: $! $?\n";
close($out_fh) or die "Error: writing the output ended with an error: $! $?\n";
undef $seq_in;
undef $seq_out;

exit 0;

#### Subs ####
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

sub OpenBgzipOutput {
    # bgzip -c reads the pipe and writes to a file that Perl opened.
    # List-form exec: no shell sees the file name.
    my $file = shift;
    open(my $out, '>', $file) or die "Error: cannot write to $file: $!\n";
    my $pid = open(my $pipe, '|-') // die "Error: cannot fork: $!\n";
    if ($pid == 0) {
        open(STDOUT, '>&', $out) or die "Error: cannot redirect to $file: $!\n";
        exec('bgzip', '-c') or die "Error: cannot run bgzip: $!\n";
    }
    close($out);
    return $pipe;
}
