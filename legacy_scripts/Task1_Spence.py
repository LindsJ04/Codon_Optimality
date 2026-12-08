# -*- coding: utf-8 -*-
"""
Created on Thu Jan 21 18:43:24 2021

@author: Lindsay Spence
"""

from Bio import SeqIO
filename = input('Genbank file name: \n')
filename2 = input('Input file output name: \n')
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
    
    #See which length is shorter, the codon list or the mRNA
    if codon_list_length >= mRNA_list_length:
        for i in range(len(mRNA_list)):#we use what list is shorter, using the longer list creates an error message about running out of indexes
            print(i,mRNA_list[i], codon_list[i])#print out the mRNA and codons associated with a certain index            
    else:
        for i in range(len(codon_list)):
            print(i,mRNA_list[i], codon_list[i])
            
outfile = open(filename2,'w') 
    
outfile.write()
outfile.close()