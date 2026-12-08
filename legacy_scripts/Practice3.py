# -*- coding: utf-8 -*-
"""
Created on Sun Apr 18 22:23:44 2021

@author: linds
"""

filename = input('What is the file name: \n')
file = open(filename)
#file_lines = []
#outname = input("Output file name: \n")
#outfile = open(outname, 'w')


for line in file:
    file_lines = []
    #locus_list = []
    #end_line = []
    #CDS_line = []
    #sequence_list = []
    if 'LOCUS' in line:
        locus_lines = line
        sequenceID = ''
        for name in range(12,21):
            nm = locus_lines[name]
            sequenceID += nm
        file_lines.append(sequenceID)
    #print(sequence_list)
    
        #if 'NM_' not in sequenceID:
            #print('Not NM')
            #pass
        #else:
            #print('NM ID')
            #continue
        
        
          
    #if ' CDS     ' in line:
        #file_lines.append(line)
        #CDS_line = str(file_lines)
        #CDS_line = CDS_line.replace('.', ' ')
        #file_lines.append(CDS_line)
        #CDS_numbers = [int(i) for i in CDS_line.split() if i.isdigit()]
        #start = CDS_numbers[0] - 1
        #end = CDS_numbers[1]"""
        
        #print(CDS_numbers)
    #if 'NM_' in file_lines:
        #print(file_lines)
    #if '//' in line:
        #end_line = line
        #if 'NM_' in locus_line:"""
    print(file_lines)    
    """if 'ORIGIN' in line:
        file_lines.append(line)
        continue
        if '//' in line:
            pass
    print(file_lines) """   
    """origin_codon = str(file_lines)
        codon_list = []
        codon_string = ''
        RNA_list = []
        for j in origin_codon:
            if j == 'a' or j == 't' or j == 'c' or j == 'g':
                codon_list.append(j) 
            elif j == ' ':
                pass
            
        
        for i in codon_list:
            codon_string += i
            codon_string = codon_string.upper()
        
        for i in range(start,end,3):
            codon_val = codon_string[i:i+3]
            RNA_list.append(codon_val)"""
        
       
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
                
    def fixed_length(text,length):
            if len(text) > length:
                text = text[:length]
            elif len(text) < length:
                text = (text + ' '*length)[:length]
            return text
        
    """for columns in codon_dict:
            print(fixed_length(str(columns),11))
            print('\t')
        print('\n')
        for rows in codon_values:
            print(fixed_length(str(rows),11))
            print('\t')
        print('\n')"""
    """for columns in codon_dict:
            outfile.writelines(fixed_length(str(columns),11))
            outfile.write('\t')
        outfile.write('\n')
        for row in codon_values:
            outfile.writelines(fixed_length(str(row),11))
            outfile.write('\t')
        outfile.write('\n')
        #outfile.write('\n')"""
    """for columns in AA_dict:
            outfile.writelines(fixed_length(str(columns),11))
            outfile.write('\t')
            outfile.write('\n')
            for rows in AA_values:
                outfile.writelines(fixed_length(str(rows),11))
                outfile.write('\t')
            outfile.write('\n')
            outfile.write('\n')"""
            #if '//' in line:
            #break        
#outfile.close()
