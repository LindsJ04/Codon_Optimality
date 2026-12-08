# -*- coding: utf-8 -*-
"""
Created on Tue Mar  9 16:40:41 2021

@author: linds
"""


filename = input('What is the file name: \n')
file = open(filename, 'r')
file_lines = []


line_number_origin = 0
line_number_features = 0
line_number_translation = 0
line_number_end = 0
line_number_CDS = 0
line_number_name = 0

for line in file:
    file_lines.append(line)
    for number, line in enumerate(file_lines):
        if 'ORIGIN' in line:
            line_number_origin = number
        if 'FEATURES' in line:
            line_number_features = number
        if 'translation' in line:
            line_number_translation = number
        if 'sig_peptide' in line:
            line_number_end = number
        if ' CDS ' in line:
            line_number_CDS = number
        if 'LOCUS' in line:
            line_number_name = number
            
locus_line = file_lines[line_number_name]
"""if 'NM_' in locus_line:
    print('True')
else:
    print('Not NM_ file')"""
locus_name = ''
for name in range(12,21):
    nm = locus_line[name]
    locus_name += nm

CDS_line = file_lines[line_number_CDS]
CDS_line = CDS_line.replace('.', ' ')
CDS_numbers = [int(i) for i in CDS_line.split() if i.isdigit()]

start = CDS_numbers[0] - 1
end = CDS_numbers[1]

origin_AA = file_lines[line_number_origin:]
aa_list = []
for i in range(len(origin_AA)):
    for j in origin_AA[i]:
        if j == 'a' or j == 't' or j == 'c' or j == 'g':
            aa_list.append(j)
            
aa_string = ''
for i in aa_list:
    aa_string += i
aa_string = aa_string.upper()
    
mRNA_list = [] #Everything is good
for i in range(start,end,3):
    aa_val = aa_string[i:i+3]
    mRNA_list.append(aa_val)
    

translation_lines = file_lines[line_number_translation:line_number_end]
features_lines = file_lines[line_number_features:line_number_end]
translation_list = []
translation_string = []
translation_strings = [] #use this one
for i in range(len(translation_lines)):
    for j in translation_lines[i]:
        if j != ' ':
            translation_list.append(j)
        if j == ' ':
            pass
        
for i in range(14,len(translation_list)):
    for j in translation_list[i]:
        if j == ' ' or j == '/' or j == '\n' or i == '"':
            pass
        else:
            translation_string.append(j)
        
for i in range(-1,len(translation_string)):
    for j in translation_string[i]:
        if j == '"':
            pass
        else:
            translation_strings.append(j)
        

    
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

codons =''
for i in range(0,len(mRNA_list),3):
    for j in mRNA_list[i:i+3]:
        codons += table[j]

codon_list = []    
for i in range(0,len(codons)):
    for j in codons[i]:
        codon_list.append(j)
        
#for i in range(0,len(mRNA_list)):
#    print(i,mRNA_list[i],codon_list[i])
    
codon_dict = {'File Number':0, 'A':0, 'C':0, 'D':0, 'E':0, 
              'F':0, 'G':0, 'H':0, 'I':0, 
              'K':0, 'L':0, 'M':0, 'N':0,
              'P':0, 'Q':0, 'R':0, 'S':0,
              'T':0, 'V':0, 'W':0, 'Y':0,
              '*':0, 'Total':0}

for amount in codon_list:
    if amount == 'A':
        codon_dict[amount] += 1
    if amount == 'C':
        codon_dict[amount] += 1
    if amount == 'D':
        codon_dict[amount] += 1
    if amount == 'E':
        codon_dict[amount] += 1
    if amount == 'F':
        codon_dict[amount] += 1
    if amount == 'G':
        codon_dict[amount] += 1
    if amount == 'H':
        codon_dict[amount] += 1
    if amount == 'I':
        codon_dict[amount] += 1
    if amount == 'K':
        codon_dict[amount] += 1
    if amount == 'L':
        codon_dict[amount] += 1
    if amount == 'M':
        codon_dict[amount] += 1
    if amount == 'N':
        codon_dict[amount] += 1
    if amount == 'P':
        codon_dict[amount] += 1
    if amount == 'Q':
        codon_dict[amount] += 1
    if amount == 'R':
        codon_dict[amount] += 1
    if amount == 'S':
        codon_dict[amount] += 1
    if amount == 'T':
        codon_dict[amount] += 1
    if amount == 'V':
        codon_dict[amount] += 1
    if amount == 'W':
        codon_dict[amount] += 1 
    if amount == 'Y':
        codon_dict[amount] += 1
    if amount == '*':
        codon_dict[amount] += 1

codon_values = codon_dict.values()
codon_total = sum(codon_values)
codon_dict['Total'] = codon_total#Updated codon total
codon_dict['File Number'] = locus_name
#print(codon_dict)

"""for zero in codon_dict:
    if codon_dict[zero] == 0:
        print('Warning!', zero, 'occurs 0 times.')"""

AA_dict = {'File Number':0, 'AAA':0, 'AAC':0, 'AAG':0, 'AAT':0,
          'ACA':0, 'ACC':0, 'ACG':0, 'ACT':0,
          'AGA':0, 'AGC':0, 'AGG':0, 'AGT':0,
          'ATA':0, 'ATC':0, 'ATG':0, 'ATT':0,
          'CAA':0, 'CAC':0, 'CAG':0, 'CAT':0,
          'CCA':0, 'CCC':0, 'CCG':0, 'CCT':0,
          'CGA':0, 'CGC':0, 'CGG':0, 'CGT':0,
          'CTA':0, 'CTC':0, 'CTG':0, 'CTT':0,
          'GAA':0, 'GAC':0, 'GAG':0, 'GAT':0,
          'GCA':0, 'GCC':0, 'GCG':0, 'GCT':0,
          'GGA':0, 'GGC':0, 'GGG':0, 'GGT':0, 
          'GTA':0, 'GTC':0, 'GTG':0, 'GTT':0,
          'TAA':0, 'TAC':0, 'TAG':0, 'TAT':0,
          'TCA':0, 'TCC':0, 'TCG':0, 'TCT':0,
          'TGA':0, 'TGC':0, 'TGG':0, 'TGT':0,
          'TTA':0, 'TTC':0, 'TTG':0, 'TTT':0, 'Total':0}

for amount in mRNA_list:
    if amount == 'AAA':
        AA_dict[amount] += 1
    if amount == 'AAC':
        AA_dict[amount] += 1
    if amount == 'AAG':
        AA_dict[amount] += 1
    if amount == 'AAT':
        AA_dict[amount] += 1
    if amount == 'ACA':
        AA_dict[amount] += 1
    if amount == 'ACC':
        AA_dict[amount] += 1
    if amount == 'ACG':
        AA_dict[amount] += 1
    if amount == 'ACT':
        AA_dict[amount] += 1
    if amount == 'AGA':
        AA_dict[amount] += 1
    if amount == 'AGC':
        AA_dict[amount] += 1
    if amount == 'AGG':
        AA_dict[amount] += 1
    if amount == 'AGT':
        AA_dict[amount] += 1
    if amount == 'ATA':
        AA_dict[amount] += 1
    if amount == 'ATC':
        AA_dict[amount] += 1 
    if amount == 'ATG':
        AA_dict[amount] += 1
    if amount == 'ATT':
        AA_dict[amount] += 1
    if amount == 'CAA':
        AA_dict[amount] += 1
    if amount == 'CAC':
        AA_dict[amount] += 1
    if amount == 'CAG':
        AA_dict[amount] += 1
    if amount == 'CAT':
        AA_dict[amount] += 1
    if amount == 'CCA':
        AA_dict[amount] += 1 
    if amount == 'CCC':
        AA_dict[amount] += 1
    if amount == 'CCG':
        AA_dict[amount] += 1
    if amount == 'CCT':
        AA_dict[amount] += 1
    if amount == 'CGA':
        AA_dict[amount] += 1
    if amount == 'CGC':
        AA_dict[amount] += 1
    if amount == 'CGG':
        AA_dict[amount] += 1
    if amount == 'CGT':
        AA_dict[amount] += 1
    if amount == 'CTA':
        AA_dict[amount] += 1
    if amount == 'CTC':
        AA_dict[amount] += 1
    if amount == 'CTG':
        AA_dict[amount] += 1
    if amount == 'CTT':
        AA_dict[amount] += 1
    if amount == 'GAA':
        AA_dict[amount] += 1 
    if amount == 'GAC':
        AA_dict[amount] += 1
    if amount == 'GAG':
        AA_dict[amount] += 1
    if amount == 'GAT':
        AA_dict[amount] += 1
    if amount == 'GCA':
        AA_dict[amount] += 1
    if amount == 'GCC':
        AA_dict[amount] += 1
    if amount == 'GCG':
        AA_dict[amount] += 1
    if amount == 'GCT':
        AA_dict[amount] += 1
    if amount == 'GGA':
        AA_dict[amount] += 1
    if amount == 'GGC':
        AA_dict[amount] += 1
    if amount == 'GGG':
        AA_dict[amount] += 1
    if amount == 'GGT':
        AA_dict[amount] += 1
    if amount == 'GTA':
        AA_dict[amount] += 1
    if amount == 'GTC':
        AA_dict[amount] += 1
    if amount == 'GTG':
        AA_dict[amount] += 1
    if amount == 'GTT':
        AA_dict[amount] += 1
    if amount == 'TAA':
        AA_dict[amount] += 1
    if amount == 'TAC':
        AA_dict[amount] += 1
    if amount == 'TAG':
        AA_dict[amount] += 1
    if amount == 'TAT':
        AA_dict[amount] += 1
    if amount == 'TCA':
        AA_dict[amount] += 1
    if amount == 'TCC':
        AA_dict[amount] += 1
    if amount == 'TCG':
        AA_dict[amount] += 1
    if amount == 'TCT':
        AA_dict[amount] += 1
    if amount == 'TGA':
        AA_dict[amount] += 1
    if amount == 'TGC':
        AA_dict[amount] += 1
    if amount == 'TGG':
        AA_dict[amount] += 1
    if amount == 'TGT':
        AA_dict[amount] += 1
    if amount == 'TTA':
        AA_dict[amount] += 1
    if amount == 'TTC':
        AA_dict[amount] += 1
    if amount == 'TTG':
        AA_dict[amount] += 1
    if amount == 'TTT':
        AA_dict[amount] += 1
        
AA_values = AA_dict.values()
AA_total = sum(AA_values)
AA_dict['Total'] = AA_total #updated the total amount 
AA_dict['File Number'] = locus_name
"""for zero in AA_dict:
    if AA_dict[zero] == 0:
        print('Warning!', zero, 'occurs 0 times.')"""
        
def fixed_length(text,length):
    if len(text) > length:
        text = text[:length]
    elif len(text) < length:
        text = (text + ' '*length)[:length]
    return text



#DO NOT TOUCH THIS BELOW HERE!! IT WORK'S PERFECTLY
"""outname = input("Output file name: \n")
outfile = open(outname, 'w')
for columns in AA_dict:
    outfile.write('| ')
    outfile.writelines(fixed_length(str(columns),9))
outfile.write('\n')
for rows in AA_values:
    outfile.write('| ')
    outfile.writelines(fixed_length(str(rows),9))           
outfile.close()""" 
#

outname = input("Output file name: \n")
outfile = open(outname, 'w')
for columns in AA_dict:
    outfile.write('| ')
    outfile.writelines(fixed_length(str(columns),11))
outfile.write('\n')
for rows in AA_values:
    outfile.write('| ')
    outfile.writelines(fixed_length(str(rows),11))
outfile.write('\n')
outfile.write('_'*853)
outfile.write('\n')
for columns in codon_dict:
    outfile.write('| ')
    outfile.writelines(fixed_length(str(columns),11))
outfile.write('\n')
for row in codon_values:
    outfile.write('| ')
    outfile.writelines(fixed_length(str(row),11))
outfile.write('\n')
outfile.write('*'*853)
outfile.close()