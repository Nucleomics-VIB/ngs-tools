package FASTX::Reader;
# Test stand-in for the CPAN module FASTX::Reader (#12). It is used only by
# tests/test_issue12_three_arg_open.sh, because pacbio01 and the Mac do not
# have the real module. It reads plain FASTQ only (4 lines per record) and
# gives the same fields as the real getRead(): name, comment, seq, qual.
#
# Stephane Plaisance - VIB Nucleomics Core - 2026-12-21 v1.0 (#12)

use strict;
use warnings;

sub new {
    my ( $class, $args ) = @_;
    my $file = $args->{filename};
    open( my $fh, '<', $file ) or die "FASTX::Reader stand-in: cannot read $file: $!\n";
    return bless { fh => $fh }, $class;
}

sub getRead {
    my $self = shift;
    my $fh   = $self->{fh};
    my $head = <$fh>;
    return undef unless defined $head;
    my $seq  = <$fh>;
    my $plus = <$fh>;
    my $qual = <$fh>;
    chomp( $head, $seq, $qual );
    $head =~ s/^@//;
    my ( $name, $comment ) = split( /\s+/, $head, 2 );
    return { name => $name, comment => ( defined $comment ? $comment : '' ),
             seq => $seq, qual => $qual };
}

1;
