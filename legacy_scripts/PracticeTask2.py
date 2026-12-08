# -*- coding: utf-8 -*-
"""
Created on Thu Apr  1 12:25:05 2021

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
finish = 'c'
while finish != 'q':
    num_inline = 0
    for line in file:
        num_inline += 1
        file_lines.append(line)
        #if num_inline % 10000 == 0:
            #print(num_inline, line)
    for number, line in enumerate(file_lines):
        if 'ORIGIN' in line:
            line_number_origin = number
        if 'FEATURES' in line:
            line_number_features = number
        if 'translation' in line:
            line_number_translation = number
            
        if 'sig_peptide' in line:
            line_number_end = number
        if ' CDS    ' in line:
            line_number_CDS = number
            CDS_line = file_lines[line_number_CDS]
            CDS_line = CDS_line.replace('.', ' ')
            CDS_numbers = [int(i) for i in CDS_line.split() if i.isdigit()]
                
            start = CDS_numbers[0] - 1
            end = CDS_numbers[1]
            #print(CDS_numbers)
        if 'LOCUS' in line:
            line_number_name = number
            
        if '//' in line:
            file_end = number
            locus_line = file_lines[line_number_name]
            #print(locus_line)
            #print(line_number_name)
            if 'NM_' in locus_line:
                end_of_file = file_lines[file_end]
                locus_name = ''
                for name in range(12,21):
                    nm = locus_line[name]
                    locus_name += nm
                        
                #CDS_line = file_lines[line_number_CDS]
                #CDS_line = CDS_line.replace('.', ' ')
                #CDS_numbers = [int(i) for i in CDS_line.split() if i.isdigit()]
                
                #start = CDS_numbers[0] - 1
                #end = CDS_numbers[1]
                #print(CDS_numbers)
                
                origin_codon = file_lines[line_number_origin:]
                codon_list = []
                for i in range(len(origin_codon)):
                    for j in origin_codon[i]:
                        if j == 'a' or j == 't' or j == 'c' or j == 'g':
                            codon_list.append(j)
                            
                codon_string = ''
                for i in codon_list:
                    codon_string += i
                codon_string = codon_string.upper()
                
                RNA_list = [] #Everything is good
                for i in range(start,end,3):
                    codon_val = codon_string[i:i+3]
                    RNA_list.append(codon_val)
                        
                print(codon_string)   
                #translation_lines = file_lines[line_number_translation]
                #features_lines = file_lines[line_number_features:line_number_end]
                """translation_list = []
                translation_string = []
                translation_strings = [] #use this one
                for i in range(len(translation_lines)):
                    for j in translation_lines[i]:
                        if j != ' ':
                            translation_list.append(j)
                        if j == ' ':
                            pass"""
                            
                """for i in range(14,len(translation_list)):
                    for j in translation_list[i]:
                        if j == ' ' or j == '/' or j == '\n' or i == '"':
                            pass
                        else:
                            translation_string.append(j)"""
                            
                """for i in range(-1,len(translation_string)):
                    for j in translation_string[i]:
                        if j == '"':
                            pass
                        else:
                            translation_strings.append(j)"""
                               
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
                    """else:
                        print('Warning!', amount, 'is not in the dictionary. \n')"""
                        
                AA_values = AA_dict.values()
                AA_total = sum(AA_values)
                AA_dict['Total'] = AA_total#Updated codon total
                AA_dict['Sequence ID #'] = locus_name
                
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
                codon_dict['Sequence ID #'] = locus_name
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
                    print('\t')"""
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
             
                #outfile.write()
                #outfile.write('\n')
                #outfile.write('\n')
                #if '//' in end_of_file:
                #       break
            #else:
                #pass
        

       
    finish = input("Do you want to run another file? Press q and enter to quit. \n")

#outfile.close()#keep close outside loop otherwise it stops writing during loop 
    