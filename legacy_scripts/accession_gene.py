# -*- coding: utf-8 -*-

def accession_to_gene(filename,accession_list):
    for line in filename:
        if 'NM_' in line:
            accession_list.append(line)
    
    return(accession_list)

'*****************************************************************************'

filename = open('refGene.txt','r')
outname = open('Accession to Genes.txt','w')

accession_list = []
accession_to_gene(filename,accession_list)

for a in range(len(accession_list)):
    outname.write(str(accession_list[a]))
    outname.write('\n')
    
outname.close()