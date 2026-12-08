# -*- coding: utf-8 -*-
"""
Created on Mon Feb  8 17:18:33 2021

@author: Lindsay Spence
"""

from Bio import SeqIO
answer = input('Would you like to create an output file? y/n \n')
filename = input("Input File name: \n")
#Create an output file name to hold the results for the pair you wanted 
gene_pair = input("Which AA and codon pair do you want to check? \n")
gene_pair = int(gene_pair)
for gb_record in SeqIO.parse(open(filename,'r'), 'genbank'):
    #Create lists to hold the information pulled from the text
    mRNA_list = []
    codon_list = []
    
    genome_record = SeqIO.read(filename, "genbank")
    for gb_feature in gb_record.features:
        if gb_feature.type == 'CDS':
            #Extracting the exact sequence that is translated 
            gene_sequence = gb_feature.extract(genome_record.seq)
            #Use table 1 since it is the standard table
            gene_translation = gene_sequence.translate(table=1)
            #print(gene_translation == gb_feature.qualifiers["translation"][0])
            #You start at 0, and put 3 at the end to make sure you skip every 3
            for i in range(0,len(gene_sequence),3):
                #Splicing the sequence to put it into the list for the amino acids 
                mRNA_val = gene_sequence[i:i+3]
                mRNA_list.append(mRNA_val)
            
            for i in range(0,len(gene_translation)):
                gene_val = gene_translation[i]
                codon_list.append(gene_val)
            #Writing the results into the the file to be created
            if answer == 'y':
                outname = input("Output file name: \n")
                outfile = open(outname, 'w')
                sequence = gene_pair, mRNA_list[gene_pair], codon_list[gene_pair]
                outfile.write(str(sequence))#print out the mRNA and codons associated with a certain index  
                outfile.close()
                
            else:
                print(gene_pair, mRNA_list[gene_pair], codon_list[gene_pair])