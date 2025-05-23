#!/usr/bin/env python2
'''
This script transform the nucleotides on the 
reverse strand of the Target genome to the 
complement counterpart.

And also change the lowercase letters to uppercase.

#input:
Chr	Pos	REF	TARG	TARGchr	TARGpos	strand
SCF_9	13	T	A	1	5900890	-
SCF_9	14	C	A	1	5900889	-
SCF_9	15	A	T	1	5900888	-
SCF_9	16	C	g	1	5900887	-
SCF_9	17	C	C	1	5900886	+
SCF_9	18	T	T	1	5900885	+
SCF_9	19	T	T	1	5900884	+
SCF_9	20	C	C	1	5900883	+
 
#output:
Chr	Pos	REF	TARG	TARGchr	TARGpos	strand
SCF_9	13	T	T	1	5900890	-
SCF_9	14	C	T	1	5900889	-
SCF_9	15	A	A	1	5900888	-
SCF_9	16	C	C	1	5900887	-
SCF_9	17	C	C	1	5900886	+
SCF_9	18	T	T	1	5900885	+
SCF_9	19	T	T	1	5900884	+
SCF_9	20	C	C	1	5900883	+

tianlin.duan42@gmail.com
2020.11.02
'''
############################# options #############################

import argparse
parser = argparse.ArgumentParser()
parser.add_argument('-i', '--input', help = 'name of the input file', type=str, required=True)
parser.add_argument('-o', '--output', help = 'name of the output file', type=str, required=True)
args = parser.parse_args()

############################# program #############################

fin = open(args.input)
fout = open(args.output, 'w')
header = fin.readline()
fout.write(header)

for line in fin:
    words = line.strip().split()
    if words:
        info_ref = words[0:3]
        gt = words[3]
        info_targ = words[4:]
        strand = words[-1]
        no_complement =  {"A":"A", "T":"T","t":"T","a":"A",
                          "C":"C", "G":"G","c":"C","g":"G",
                          "N":"N", "n":"N"}
        complement = {"A":"T", "T":"A","t":"A","a":"T",
                      "C":"G", "G":"C","c":"G","g":"C",
                      "N":"N", "n":"N"}   
        if strand == "+":
            #keep the original gt. only change to uppercase
            new_gt = no_complement[gt]
        elif strand == "-":
            #Use the complement
            new_gt = complement[gt]
        new_words = info_ref + [new_gt] + info_targ
        new_line = '\t'.join(new_words) + '\n'  
        fout.write(new_line)  
fin.close()
fout.close()