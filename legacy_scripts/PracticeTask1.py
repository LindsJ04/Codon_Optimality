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
    
Acodon = 0
Ccodon = 0
Dcodon = 0
Ecodon = 0
Fcodon = 0
Gcodon = 0
Hcodon = 0
Icodon = 0
Kcodon = 0
Lcodon = 0
Mcodon = 0
Ncodon = 0
Pcodon = 0
Qcodon = 0
Rcodon = 0
Scodon = 0
Tcodon = 0
Vcodon = 0
Wcodon = 0
Ycodon = 0
for i in codon_list:
    if i == 'A':
        Acodon += 1
    if i == 'C':
        Ccodon += 1
    if i == 'D':
        Dcodon += 1
    if i == 'E':
        Ecodon += 1
    if i == 'F':
        Fcodon += 1
    if i == 'G':
        Gcodon += 1
    if i == 'H':
        Hcodon += 1
    if i == 'I':
        Icodon += 1
    if i == 'K':
        Kcodon += 1
    if i == 'L':
        Lcodon += 1
    if i == 'M':
        Mcodon += 1
    if i == 'N':
        Ncodon += 1
    if i == 'P':
        Pcodon += 1
    if i == 'Q':
        Qcodon += 1
    if i == 'R':
        Rcodon += 1
    if i == 'S':
        Scodon += 1
    if i == 'T':
        Tcodon += 1
    if i == 'V':
        Vcodon += 1
    if i == 'W':
        Wcodon += 1 
    if i == 'Y':
        Ycodon += 1
Total_codon = (Acodon + Ccodon + Dcodon + Ecodon + Fcodon + Gcodon + Hcodon + Icodon + Kcodon + Lcodon + Mcodon + Ncodon + Pcodon + Qcodon + Rcodon + Scodon + Tcodon + Vcodon + Wcodon + Ycodon)

AAAcount = 0
AACcount = 0
AAGcount = 0
AATcount = 0
ACAcount = 0
ACCcount = 0
ACGcount = 0
ACTcount = 0
AGAcount = 0
AGCcount = 0
AGGcount = 0
AGTcount = 0
ATAcount = 0
ATCcount = 0
ATGcount = 0
ATTcount = 0
CAAcount = 0
CACcount = 0
CAGcount = 0
CATcount = 0
CCAcount = 0
CCCcount = 0
CCGcount = 0
CCTcount = 0
CGAcount = 0
CGCcount = 0
CGGcount = 0
CGTcount = 0
CTAcount = 0
CTCcount = 0
CTGcount = 0
CTTcount = 0
GAAcount = 0
GACcount = 0
GAGcount = 0
GATcount = 0
GCAcount = 0
GCCcount = 0
GCGcount = 0
GCTcount = 0
GGAcount = 0
GGCcount = 0
GGGcount = 0
GGTcount = 0
GTAcount = 0
GTCcount = 0
GTGcount = 0
GTTcount = 0
TAAcount = 0
TACcount = 0
TAGcount = 0
TATcount = 0
TCAcount = 0
TCCcount = 0
TCGcount = 0
TCTcount = 0
TGAcount = 0
TGCcount = 0
TGGcount = 0
TGTcount = 0
TTAcount = 0
TTCcount = 0
TTGcount = 0
TTTcount = 0
for i in mRNA_list:
    #for j in mRNA_list[i]:
    if i == 'AAA':
        AAAcount += 1
    if i == 'AAC':
        AACcount += 1
    if i == 'AAG':
        AAGcount += 1
    if i == 'AAT':
        AATcount += 1
    if i == 'ACA':
        ACAcount += 1
    if i == 'ACC':
        ACCcount += 1
    if i == 'ACG':
        ACGcount += 1
    if i == 'ACT':
        ACTcount += 1
    if i == 'AGA':
        AGAcount += 1
    if i == 'AGC':
        AGCcount += 1
    if i == 'AGG':
        AGGcount += 1
    if i == 'AGT':
        AGTcount += 1
    if i == 'ATA':
        ATAcount += 1
    if i == 'ATC':
        ATCcount += 1 
    if i == 'ATG':
        ATGcount += 1
    if i == 'ATT':
        ATTcount += 1
    if i == 'CAA':
        CAAcount += 1
    if i == 'CAC':
        CACcount += 1
    if i == 'CAG':
        CAGcount += 1
    if i == 'CAT':
        CATcount += 1
    if i == 'CCA':
        CCAcount += 1 
    if i == 'CCC':
        CCCcount += 1
    if i == 'CCG':
        CCGcount += 1
    if i == 'CCT':
        CCTcount += 1
    if i == 'CGA':
        CGAcount += 1
    if i == 'CGC':
        CGCcount += 1
    if i == 'CGG':
        CGGcount += 1
    if i == 'CGT':
        CGTcount += 1
    if i == 'CTA':
        CTAcount += 1
    if i == 'CTC':
        CTCcount += 1
    if i == 'CTG':
        CTGcount += 1
    if i == 'CTT':
        CTTcount += 1
    if i == 'GAA':
        GAAcount += 1 
    if i == 'GAC':
        GACcount += 1
    if i == 'GAG':
        GAGcount += 1
    if i == 'GAT':
        GATcount += 1
    if i == 'GCA':
        GCAcount += 1
    if i == 'GCC':
        GCCcount += 1
    if i == 'GCG':
        GCGcount += 1
    if i == 'GCT':
        GCTcount += 1
    if i == 'GGA':
        GGAcount += 1
    if i == 'GGC':
        GGCcount += 1
    if i == 'GGG':
        GGGcount += 1
    if i == 'GGT':
        GGTcount += 1
    if i == 'GTA':
        GTAcount += 1
    if i == 'GTC':
        GTCcount += 1
    if i == 'GTG':
        GTGcount += 1
    if i == 'GTT':
        GTTcount += 1
    if i == 'TAA':
        TAAcount += 1
    if i == 'TAC':
        TACcount += 1
    if i == 'TAG':
        TAGcount += 1
    if i == 'TAT':
        TATcount += 1
    if i == 'TCA':
        TCAcount += 1
    if i == 'TCC':
        TCCcount += 1
    if i == 'TCG':
        TCGcount += 1
    if i == 'TCT':
        TCTcount += 1
    if i == 'TGA':
        TGAcount += 1
    if i == 'TGC':
        TGCcount += 1
    if i == 'TGG':
        TGGcount += 1
    if i == 'TGT':
        TGTcount += 1
    if i == 'TTA':
        TTAcount += 1
    if i == 'TTC':
        TTCcount += 1
    if i == 'TTG':
        TTGcount += 1
    if i == 'TTT':
        TTTcount += 1
Total_AA = (AAAcount + AACcount + AAGcount + AATcount + ACAcount + ACCcount + ACGcount + ACTcount + AGAcount + AGCcount + AGGcount + AGTcount + ATAcount + ATCcount + ATGcount + ATTcount + CAAcount + CACcount + CAGcount + CATcount + CCAcount + CCCcount + CCGcount + CCTcount + CGAcount + CGCcount + CGGcount + CGTcount + CTAcount + CTCcount + CTGcount + CTTcount + GAAcount + GACcount + GAGcount + GATcount + GCAcount + GCCcount + GCGcount + GCTcount + GGAcount + GGCcount + GGGcount + GGTcount + GTAcount + GTCcount + GTGcount + GTTcount + TAAcount + TACcount + TAGcount + TATcount + TCAcount + TCCcount + TCGcount + TCTcount + TGAcount + TGCcount + TGGcount + TGTcount + TTAcount + TTCcount + TTGcount + TTTcount)

header = ['File Name', 'AAA Freq', 'AAC Freq', 'AAG Freq', 'AAT Freq',
          'ACA Freq', 'ACC Freq', 'ACG Freq', 'ACT Freq',
          'AGA Freq', 'AGC Freq', 'AGG Freq', 'AGT Freq',
          'ATA Freq', 'ATC Freq', 'ATG Freq', 'ATT Freq',
          'CAA Freq', 'CAC Freq', 'CAG Freq', 'CAT Freq',
          'CCA Freq', 'CCC Freq', 'CCG Freq', 'CCT Freq',
          'CGA Freq', 'CGC Freq', 'CGG Freq', 'CGT Freq',
          'CTA Freq', 'CTC Freq', 'CTG Freq', 'CTT Freq',
          'GAA Freq', 'GAC Freq', 'GAG Freq', 'GAT Freq',
          'GCA Freq', 'GCC Freq', 'GCG Freq', 'GCT Freq',
          'GGA Freq', 'GGC Freq', 'GGG Freq', 'GGT Freq', 
          'GTA Freq', 'GTC Freq', 'GTG Freq', 'GTT Freq',
          'TAA Freq', 'TAC Freq', 'TAG Freq', 'TAT Freq',
          'TCA Freq', 'TCC Freq', 'TCG Freq', 'TCT Freq',
          'TGA Freq', 'TGC Freq', 'TGG Freq', 'TGT Freq',
          'TTA Freq', 'TTC Freq', 'TTG Freq', 'TTT Freq']

def fixed_length(text,length):
    if len(text) > length:
        text = text[:length]
    elif len(text) < length:
        text = (text + ' '*length)[:length]
    return text

for column in header:
    print(fixed_length(column,10), end = '|')
print()