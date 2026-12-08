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
codon_list = []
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
                mrna_seq.append(line)
                #origin_codon = []
                #origin_codon.append(mrna_seq)
                codon_list = []
                codon_string = []
                codon = ''
                RNA_list = []
                
                for i in mrna_seq:
                    print(i)
                """    for j in mrna_seq[i]:
                        if j == 'a' or j == 't' or j == 'c' or j == 'g':
                            codon_string.append(j) 
                        elif j == ' ':
                            pass
                for i in range(len(codon_string)):
                    for j in codon_string[i]:
                        if j == 'a' or j == 't' or j == 'c' or j == 'g':
                            codon += j 
                        elif j == ' ':
                            pass"""
                #for i in codon_string:
                    #codon_string += i
                
                #codon_list = str(codon_list)"""
                #codon_string.replace('\n', '')
                """for i in range(CDS_start,CDS_end,3):
                    codon_val = codon_string[i:i+3]
                    RNA_list.append(codon_val)"""
                    
                #print(codon)
                    
                """table = {'ATA':'I', 'ATC':'I', 'ATT':'I', 'ATG':'M', 
                         'ACA':'T', 'ACC':'T', 'ACG':'T', 'ACT':'T', 
                         'AAC':'N', 'AAT':'N', 'AAA':'K', 'AAG':'K', 
                         'AGC':'S', 'AGT':'S', 'AGA':'R', 'AGG':'R', 
                         'CTA':'L', 'CTC':'L', 'CTG':'L', 'CTT':'L', 
                         'CCA':'P', 'CCC':'P', 'CCG':'P', 'CCT':'P', 
                         'CAC':'H', 'CAT':'H', 'CAA':'Q', 'CAG':'Q', 
                         'CGA':'R', 'CGC':'R', 'CGG':'R', 'CGT':'R', 
                         'GTA':'V', 'GTC':'V', 'GTG':'V', 'GTT':'V', 
                         'GCA':'A', 'GCC':'A', 'GCG':'A', 'GCT':'A', 
                         'GAC':'D', 'GAT':'D', 'GAA':'E', 'GAG':'E', 
                         'GGA':'G', 'GGC':'G', 'GGG':'G', 'GGT':'G', 
                         'TCA':'S', 'TCC':'S', 'TCG':'S', 'TCT':'S', 
                         'TTC':'F', 'TTT':'F', 'TTA':'L', 'TTG':'L', 
                         'TAC':'Y', 'TAT':'Y', 'TAA':'*', 'TAG':'*', 
                         'TGC':'C', 'TGT':'C', 'TGA':'*', 'TGG':'W'}
                
                AA =''
                for i in range(0,len(RNA_list),3):
                    for j in RNA_list[i:i+3]:
                        AA += table[j]
                        
                AA_list = []    
                for i in range(0,len(AA)):
                    for j in AA[i]:
                        AA_list.append(j)
                        
                AA_dict = {'Sequence ID #':0}
                for values in table.values():
                    AA_dict[values] = 0
                    
                for amount in AA_list:
                    if amount in AA_dict:
                        AA_dict[amount] += 1
                        
                AA_values = AA_dict.values()
                AA_total = sum(AA_values)
                AA_dict['Total'] = AA_total#Updated codon total
                AA_dict['Sequence ID #'] = sequenceID"""
                
            """for zero in AA_dict:
                    if AA_dict[zero] == 0:
                        print('Warning!', zero, 'occurs 0 times.')"""
                        
            """codon_dict = {'Sequence ID #':0}
                for keys in table.keys():
                    codon_dict[keys] = 0
                    
                for amount in RNA_list:
                    if amount in codon_dict:
                        codon_dict[amount] += 1
                        
                codon_values = codon_dict.values()
                codon_total = sum(codon_values)
                codon_dict['Total'] = codon_total #updated the total amount 
                codon_dict['Sequence ID #'] = sequenceID
                
                #print(codon_dict)"""
            """for zero in codon_dict:
                    if codon_dict[zero] == 0:
                        print('Warning!', zero, 'occurs 0 times.')"""
                
#print(mrna_seq)       
file.close()
