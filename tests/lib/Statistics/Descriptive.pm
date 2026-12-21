package Statistics::Descriptive;
# Test stand-in for the CPAN module Statistics::Descriptive (#12). It is used
# only by tests/test_issue12_three_arg_open.sh, because pacbio01 and the Mac
# do not have the real module. It gives the methods that fastastats.pl calls:
# Full->new, add_data, quantile(0..4), percentile and mean. Its values can
# differ a little from the real module: the test checks the file handling of
# fastastats.pl, not the statistics.
#
# Stephane Plaisance - VIB Nucleomics Core - 2026-12-21 v1.0 (#12)

use strict;
use warnings;

package Statistics::Descriptive::Full;

sub new { return bless { data => [] }, shift }

sub add_data {
    my $self = shift;
    push @{ $self->{data} }, @_;
    return 1;
}

sub _sorted { return sort { $a <=> $b } @{ $_[0]->{data} } }

# quartile q (0..4): the value at position (n-1)*q/4, linear between values
sub quantile {
    my ( $self, $q ) = @_;
    my @d = $self->_sorted;
    return undef unless @d;
    my $pos = ( $#d ) * $q / 4;
    my $lo  = int($pos);
    my $hi  = $lo < $#d ? $lo + 1 : $lo;
    return $d[$lo] + ( $pos - $lo ) * ( $d[$hi] - $d[$lo] );
}

sub percentile {
    my ( $self, $p ) = @_;
    my @d = $self->_sorted;
    return unless @d;
    my $i = int( @d * $p / 100 );
    $i-- if $i == @d * $p / 100;
    $i = 0 if $i < 0;
    return wantarray ? ( $d[$i], $i ) : $d[$i];
}

sub mean {
    my $self = shift;
    my @d = @{ $self->{data} };
    return undef unless @d;
    my $s = 0;
    $s += $_ for @d;
    return $s / @d;
}

1;
