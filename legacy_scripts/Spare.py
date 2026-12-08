# -*- coding: utf-8 -*-
"""
Created on Mon Mar 22 12:14:16 2021

@author: linds
"""

"""def fixed_length(text,length):
    if len(text) > length:
        text = text[:length]
    elif len(text) < length:
        text = (text + ' '*length)[:length]
    return text


#Fix the alignment of the table, but otherwise it works 
outname = input("Output file name: \n")
outfile = open(outname, 'w')
for column in AA_header:
    outfile.write('| ')
    outfile.writelines(fixed_length(column,9))
outfile.write('\n')    
for freq in AA_freq:
    outfile.write(fixed_length(str(freq),9))
outfile.close()"""

codon_dict = {'A':0, 'C':0, 'D':0, 'E':0, 
              'F':0, 'G':0, 'H':0, 'I':0, 
              'K':0, 'L':0, 'M':0, 'N':0,
              'P':0, 'Q':0, 'R':0, 'S':0,
              'T':0, 'V':0, 'W':0, 'Y':0}