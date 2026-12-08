# -*- coding: utf-8 -*-
"""
Created on Mon Apr 19 13:27:52 2021

@author: linds
"""

filename = input('What is the file name: \n')
file = open(filename, 'r')

sequenceID = ''
CDS_start = 0
CDS_end = 0
mrna_seq = []
#outname = input("Output file name: \n")
#outfile = open(outname, 'w')

for line in file:
    
    if 'LOCUS' in line:
        locus_line = line
        sequenceID = ''
        for name in range(12,21):
            nm = locus_line[name]
            sequenceID += nm
        
    elif ' CDS     ' in line:
        #CDS_line = str(CDS_line)
        CDS_line = line.replace('.', ' ')
        CDS_numbers = [int(i) for i in CDS_line.split() if i.isdigit()]
        CDS_start = CDS_numbers[0] - 1
        CDS_end = CDS_numbers[1]
        
    elif 'ORIGIN' in line[0:21]:
        
        mrna_seq.clear()
        for line in file:
            if '//' in line[0:21]:
                line = '//'
                break
            else:
                mrna_seq = line
                #mrna_seq = 
                print(mrna_seq)
                

file.close()
