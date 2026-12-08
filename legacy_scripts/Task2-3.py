# -*- coding: utf-8 -*-
"""
Created on Wed May  5 14:18:00 2021

@author: linds
"""

filename = input('What is the file name: \n')
file = open(filename, 'r')

sequenceID = ''
CDS_line = ''
skipped = []
CDS_start = 0
CDS_end = 0
mrna_seq = []
codon_list = []
"""outname = input("Output codon result file name: \n")
outfile = open(outname, 'w')
outname2 = input('Out AA result file name: \n')
outfile2 = open(outname2, 'w')"""
overall_codons = {}
overall_AA = {}

for line in file:
    
    if 'LOCUS' in line[0:12]:
        locus_line = line
        sequenceID = ''
        for name in range(12,26):
            nm = locus_line[name]
            sequenceID += nm

    elif ' CDS ' in line[0:12]:
        CDS_line = line
        #CDS_line = line.replace('.', ' ')
        #CDS_numbers = [int(i) for i in CDS_line.split() if i.isdigit()]
        #CDS_start = CDS_numbers[0]-1 
        #CDS_end = CDS_numbers[1]
    
    elif 'ORIGIN' in line[0:12]:
        mrna_seq.clear()
        for line in file:
            if '//' in line[0:12]:
                break
            else:
                mrna_seq.append(line)
                #origin_codon = []
                #origin_codon.append(mrna_seq)
        if 'NM_' in sequenceID:
            if 'join' in CDS_line:
                #CDS_line = line.replace('.', ' ')
                #CDS_line = CDS_line.replace('join(',' ')
                #CDS_line = CDS_line.replace(')', ' ')
                #CDS_line = CDS_line.replace(',', ' ')
                #CDS_numbers = [int(i) for i in CDS_line.split() if i.isdigit()]
            #if len(CDS_numbers) >= 3:
                skipped.append(sequenceID)
             
            else:    
                CDS_line = CDS_line.replace('.', ' ')
                CDS_numbers = [int(i) for i in CDS_line.split() if i.isdigit()]
                CDS_start = CDS_numbers[0]-1 
                CDS_end = CDS_numbers[1]
            #print(CDS_line) 
                
                codon_list = []
                codon_string = []
                codons = ''
                RNA_list = []
                        
                for i in range(len(mrna_seq)):
                    for j in mrna_seq[i]:
                        if j == 'a' or j == 't' or j == 'c' or j == 'g':
                            codon_string.append(j) 
                        elif j == ' ':
                            pass
                for i in codon_string:
                    codons += i
                codons = codons.upper()
                       
                for i in range(CDS_start,CDS_end,3):
                    codon_val = codons[i:i+3]
                    RNA_list.append(codon_val) 
                
                table = {'ATA':'I', 'ATC':'I', 'ATT':'I', 'ATG':'M', 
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
                        
                AA = ''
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
                    overall_AA[values] = 0
                            
                for amount in AA_list:
                    if amount in AA_dict:
                        AA_dict[amount] += 1
                
                
                        
                AA_values = AA_dict.values()
                AA_total = sum(AA_values)
                AA_dict['Total'] = AA_total#Updated codon total
                AA_dict['Sequence ID #'] = sequenceID
                
                """for zero in AA_dict:
                    if AA_dict[zero] == 0:
                        print('Warning!', zero, 'occurs 0 times.')"""
                                
                codon_dict = {'Sequence ID #':0}
                for keys in table.keys():
                    codon_dict[keys] = 0
                    
                for amount in RNA_list:
                    if amount in codon_dict:
                        codon_dict[amount] += 1
                                
                codon_values = codon_dict.values()
                codon_total = sum(codon_values)
                codon_dict['Total'] = codon_total #updated the total amount 
                codon_dict['Sequence ID #'] = sequenceID
                        
                
                """for zero in codon_dict:
                    if codon_dict[zero] == 0:
                        print('Warning!', zero, 'occurs 0 times.')"""
                
                def fixed_length(text,length):
                    if len(text) > length:
                        text = text[:length]
                    elif len(text) < length:
                        text = (text + ' '*length)[:length]
                    return text
                
                for columns in codon_dict:
                    outfile.writelines(fixed_length(str(columns),14))
                    outfile.write('\t')
                outfile.write('\n')
                for row in codon_values:
                    outfile.writelines(fixed_length(str(row),14))
                    outfile.write('\t')
                outfile.write('\n')
                outfile.write('\n')
                #outfile.write('\n')
                """for columns in AA_dict:
                    outfile2.writelines(fixed_length(str(columns),14))
                    outfile2.write('\t')
                outfile2.write('\n')
                for rows in AA_values:
                    outfile2.writelines(fixed_length(str(rows),14))
                    outfile2.write('\t')
                outfile2.write('\n')
                outfile2.write('\n') """  
            
        else:
            pass
        
overall_AAvalues = overall_AA.values()
overall_AAtotal = sum(overall_AAvalues)
overall_AA['Total'] = overall_AAtotal

"""overall_codonvalues = overall_codons.values()
overall_codontotal = sum(overall_codonvalues)
overall_codons['Total'] = overall_codontotal"""
                
"""outfile.write('These sequenceIDs have broken sequences: \n')
for seq in skipped:
    outfile.write(seq)
    outfile.write('\n')
    
outfile2.write('These sequenceIDs have broken sequences: \n')
for seq in skipped:
    outfile2.write(seq)
    outfile2.write('\n')
outfile2.write('\n')"""
#print(overall_AA)
file.close()
#outfile.close()
#outfile2.close()