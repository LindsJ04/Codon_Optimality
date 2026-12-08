# -*- coding: utf-8 -*-
"""
Created on Sun Apr 18 13:58:18 2021

@author: linds
"""

filename = input('What is the file name: \n')
file = open(filename, 'r')
file_lines = []
#outname = input("Output file name: \n")
#outfile = open(outname, 'w')

line_number_origin = 0 #origin feature line
line_number_features = 0 #features line
line_number_translation = 0 #translation line
line_number_end = 0 #end of translation line
line_number_CDS = 0 #CDS line
line_number_name = 0 #File number
file_end = 0 #end of file line
printing = False
num_inline = 0

for line in file:
    codon_list = []
    #num_inline += 1
    #if num_inline % 10000 == 0:
            #print(num_inline, line)
    if 'ORIGIN' in line: 
        line = line.rstrip('\n')
        codon_list.append(line)
        #continue 
        #codon_list.append()
        #if line == 'a' or line == 't' or line == 'c' or line == 'g':
        #    codon_list.append(line)
    elif '//' in line:
        break 
    
        print(codon_list)
    #if printing:
    #    print(codon_list)
    


file.close()                