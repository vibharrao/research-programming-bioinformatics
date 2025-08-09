#!/usr/bin/env python3
# Name: Vibha (vrajeshr)
# Group: Penetha Jayakumar, Brandon Wong, Tim Lee
''' 
Pseudocode:
    loop through the sequence
	    extract codon
	    if the codon is a start codon:
	        add it to the list of start positions

	  	if the codon is a stop codon:
             add it to the list of stop positions
        iterate through start positions and find corresponding stop 
        positions:
            if stop after start:
                add it to the list of orfs
            If no stop codon found:
                assume end of sequence as stop
         iterate through stop positions to find ORFs without 
         start codons:
            if start codon found:
                add it to the list of orfs
        If no start codon found:
            assume beginning of sequence as start.
        If no start or stop codons found:
            assume entire sequence as ORF.
        Do the same after getting the reverse complement of the sequence.
'''

from sequenceAnalysis import OrfFinder, FastAreader

class CommandLine():

    """
    Handle the command line, usage and help requests.

    CommandLine uses argparse, now standard in 2.7 and beyond.
    it implements a standard command line argument parser with various argument options,
    a standard usage and help, and an error termination mechanism do-usage_and_die.

    attributes:
    all arguments received from the commandline using .add_argument will be
    avalable within the .args attribute of object instantiated from CommandLine.
    For example, if myCommandLine is an object of the class, and requiredbool was

    set as an option using add_argument, then myCommandLine.args.requiredbool will

    name that option.
    """
    def __init__(self, inOpts=None):
        """
        Implement a parser to interpret the command line argv string using argparse.
        """
        import argparse
        self.parser = argparse.ArgumentParser(
            description='Finds the largest ORF in a DNA sequence',
            epilog='Program epilog - some other stuff you feel compelled to say',
            add_help=True,  # default is True
            prefix_chars='-',
            usage='%(prog)s [options] -option1[default] <input >output'
            )
        self.parser.add_argument('-lG', '--longestGene', action='store_true', help='longest Gene in an ORF')
        self.parser.add_argument('-mG', '--minGene', type=int, choices=(0,100, 200, 300, 500, 1000), action='store',
                                 help='minimum Gene length', default = 100)
        self.parser.add_argument('-s', '--start', action='append', nargs='?',
                                 help='start Codon')  # allows multiple list options
        self.parser.add_argument('-v', '--version', action='version', version='%(prog)s 0.1')
        if inOpts is None:
            self.args = self.parser.parse_args()
        else:
            self.args = self.parser.parse_args(inOpts)


########################################################################
# Main
# Here is the main program
#
#
########################################################################

def main(inCL=None):
    """Reads in a fasta file and outputs the ORFs frame, start, stop, and length position on a output file."""
    if inCL is None:
        myCommandLine = CommandLine()
        
        fastaFile = FastAreader()
        for header, sequence in fastaFile.readFasta():
            print(header)
            
            orfData = OrfFinder(sequence)
            orfData.longestGene = myCommandLine.args.longestGene
            orfData.minGene= myCommandLine.args.minGene

            if orfData.longestGene:
                orfData.largestOrf()
            else:
                orfData.findOrfs()
                orfData.findRevOrfs()

            orfData.minimumOrf(orfData.minGene)

            filteredList = orfData.saveOrf

            for frame, start, stop, length in sorted(filteredList, key=lambda orf: (orf[3], -orf[1]), reverse=True):  # Sorts the list of ORFs by length.
                print('{:+d} {:>5d}..{:>5d} {:>5d}'.format(frame, start, stop, length))

    else:
        myCommandLine = CommandLine(inCL)

if __name__ == "__main__":
    main()