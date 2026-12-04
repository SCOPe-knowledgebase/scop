#!/lab/bin/perl5.14.1
#
# by JMC
# finds raf errors of 3 types
#  1) residue in seqres, not in atom
#  2) residue in atom, not in seqres
#  3) residue different in atom, seqres
#  4) possible malformed RAF entry

use strict;

use RAF;
use PDBChain;

MAIN: {
    my $raf = RAF::new(shift, shift);

    my $output_file = shift or die ("no output file given");
    open (OUTPUT,">$output_file") or die ("couldn't open output $output_file");

    my @chains = @{$raf->getAllChains()};
    foreach my $chainName (@chains) {
	my $chain = $raf->getChain($chainName);
	my $errorString = $chain->checkSyntax();
	print OUTPUT $errorString if defined $errorString;
    }
    close (OUTPUT);
}
