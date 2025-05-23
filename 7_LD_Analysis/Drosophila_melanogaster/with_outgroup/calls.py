#!/usr/bin/python2
'''
    This is a python module to operate on call files.
    
    #File examples:
    
    #Two-character code:
    
    CHROM   POS REF sample1 sample2 sample3 sample4 sample5 sample6 sample7 sample8
    chr_1   1   A   T/A ./. ./. A/A ./. ./. ./. ./.
    chr_1   2   C   T/C T/C ./. C/C C/C ./. C/C ./.
    chr_1   3   C   C/GCC   C/C ./. C/C C/C C/C C/C C/C
    chr_1   4   T   T/T T/T ./. T/T T/T T/T T/T T/T
    chr_2   1   A   A/A A/A ./. A/A A/A A/A A/A A/A
    chr_2   2   C   C/C C/C ./. C/C C/C C/C C/C C/C
    chr_2   3   C   AT/AT   AT/AT   AT/AT   AT/AT   AT/AT   AT/AT   AT/AT   AT/AT
    chr_2   4   C   C/C T/T C/C C/C C/C C/C C/C C/C
    chr_2   5   T   T/T C/C T/T C/T T/T C/T T/T T/T
    chr_3   1   G   G/G ./. ./. G/G ./. ./. ./. ./.
    chr_3   2   C   G/C C/C ./. C/C C/C ./. C/C ./.
    chr_3   3   CTT CTT/CTT CTT/C   CTT/C   CTT/CTT CTT/CTT CTT/CTT CTT/CTT CTT/CTT
    chr_3   4   TA  T/T T/T ./. T/T T/T T/T T/T T/TA
    chr_3   5   G   */* G/* ./. G/G G/G G/G C/C G/G
    
    
    #One-character code:
    
    CHROM   POS REF sample1 sample2 sample3 sample4 sample5 sample6 sample7 sample8
    chr_1   1   A   W   N   N   A   N   N   N   N
    chr_1   2   C   Y   Y   N   C   C   N   C   N
    chr_1   3   C   N   C   N   C   C   C   C   C
    chr_1   4   T   T   T   N   T   T   T   T   T
    chr_2   1   A   A   A   N   A   A   A   A   A
    chr_2   2   C   C   C   N   C   C   C   C   C
    chr_2   3   C   N   N   N   N   N   N   N   N
    chr_2   4   C   C   T   C   C   C   C   C   C
    chr_2   5   T   T   C   T   Y   T   Y   T   T
    chr_3   1   G   G   N   N   G   N   N   N   N
    chr_3   2   C   S   C   N   C   C   N   C   N
    chr_3   3   N   N   N   N   N   N   N   N   N
    chr_3   4   N   T   T   N   T   T   T   T   N
    chr_3   5   G   -   N   N   G   G   G   C   G
    
    Phased:
    
    Note! Some function assumes chromosome number are separated by _.
    For example, "chr_1". This format "chr1" may not work all the time.
    I am still fixing this issue.
    
    '''

############################# modules #############################

import argparse, sys  # for input options
import collections  # to perform counting
import random  # for randomization

############################# classes  ############################


class CommandLineParser(argparse.ArgumentParser):
    def error(self, message):
        sys.stderr.write('error: %s\n' % message)
        self.print_help()
        sys.exit(2)  # command line syntax errors



def complementSeq(sequence):
    '''
        Return a complement sequence.
        '''
    complement = []
    for i in sequence:
        if i == 'A' or i == 'a':
            i = 'T'
        elif i == 'T' or i == 't':
            i = 'A'
        elif i == 'G' or i == 'g':
            i = 'C'
        elif i == 'C' or i == 'c':
            i = 'G'
        complement.append(i)
    return complement


