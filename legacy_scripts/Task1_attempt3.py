# -*- coding: utf-8 -*-
"""
Created on Fri Jan 29 22:08:26 2021

@author: linds
"""

from Bio import SeqIO
filename = input('Genbank file name: \n')
filename2 = input('Input the name of the file you want to save your results as: \n')

for gb_record in SeqIO.parse(open(filename,'r'), 'genbank'):
    #pulling out the sequence part from the file
    mRNA = gb_record.seq
    #create a list to be able to call the indexes when printing
    mRNA_list = []
    codon_list = []
    
    for gb_feature in gb_record.features:
        if gb_feature.type == 'CDS':
            #Pull out the translated mRNA code, the codons
            codon = gb_feature.qualifiers['translation'][0]
    
    for i in range(0,len(mRNA),3):#you start from 0,and use 3 to skip every 3 indexes
        mRNA_val = mRNA[i:i+3]
        mRNA_list.append(mRNA_val)#you now place the adjusted values into the list
        
    for i in range(len(codon)):
        codon_val = codon[i]
        codon_list.append(codon_val)#place the values into the list
        
    mRNA_list_length = len(mRNA_list)
    
    codon_list_length = len(codon_list)
    
    if codon_list_length >= mRNA_list_length:
        codon_list_length = len(codon_list)
    else:
        mRNA_list_length = len(codon_list)
    
            
    outfile = open(filename2,'w') 
    for i in range(len(codon_list)):#we use what list is shorter, using the longer list creates an error message about running out of indexes
        sequence = i,mRNA_list[i],codon_list[i]
        outfile.writelines(str(sequence))#print out the mRNA and codons associated with a certain index  
        outfile.write('\n')
    outfile.close()