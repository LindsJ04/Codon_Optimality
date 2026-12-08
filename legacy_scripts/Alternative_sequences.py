import math
#import matplotlib.pyplot as plt
#from matplotlib import colors
import random
import time 

 
filename = input('What is the file name: \n')
file = open(filename, 'r')

sequenceID = ''
CDS_line = ''
skipped = []
CDS_start = 0
CDS_end = 0
mrna_seq = []
codon_list = []

translated_AA = {}
original_codon_seq = {}

overall_codons = {'ATA':0, 'ATC':0, 'ATT':0, 'ATG':0, 
                  'ACA':0, 'ACC':0, 'ACG':0, 'ACT':0, 
                  'AAC':0, 'AAT':0, 'AAA':0, 'AAG':0, 
                  'AGC':0, 'AGT':0, 'AGA':0, 'AGG':0, 
                  'CTA':0, 'CTC':0, 'CTG':0, 'CTT':0, 
                  'CCA':0, 'CCC':0, 'CCG':0, 'CCT':0, 
                  'CAC':0, 'CAT':0, 'CAA':0, 'CAG':0, 
                  'CGA':0, 'CGC':0, 'CGG':0, 'CGT':0, 
                  'GTA':0, 'GTC':0, 'GTG':0, 'GTT':0, 
                  'GCA':0, 'GCC':0, 'GCG':0, 'GCT':0, 
                  'GAC':0, 'GAT':0, 'GAA':0, 'GAG':0, 
                  'GGA':0, 'GGC':0, 'GGG':0, 'GGT':0, 
                  'TCA':0, 'TCC':0, 'TCG':0, 'TCT':0, 
                  'TTC':0, 'TTT':0, 'TTA':0, 'TTG':0, 
                  'TAC':0, 'TAT':0, 'TAA':0, 'TAG':0, 
                  'TGC':0, 'TGT':0, 'TGA':0, 'TGG':0}

overall_AA = {'I':0, 'M':0, 'T':0, 'N':0, 'K':0, 'S':0, 'R':0, 'L':0, 'P':0, 'H':0, 'Q':0, 'V':0,
              'A':0, 'D':0, 'E':0, 'G':0, 'F':0, 'Y':0, '*':0, 'C':0, 'W':0}

                
for line in file:
    
    if 'LOCUS' in line[0:12]:
        locus_line = line
        sequenceID = ''
        for name in range(12,26):
            nm = locus_line[name]
            sequenceID += nm

    elif ' CDS ' in line[0:12]:
        CDS_line = line
    
    elif 'ORIGIN' in line[0:12]:
        mrna_seq.clear()
        for line in file:
            if '//' in line[0:12]:
                break
            else:
                mrna_seq.append(line)
                
        if 'NM_' in sequenceID:
            if 'join' in CDS_line:
                skipped.append(sequenceID)
             
            else:    
                CDS_line = CDS_line.replace('.', ' ')
                CDS_numbers = [int(i) for i in CDS_line.split() if i.isdigit()]
                CDS_start = CDS_numbers[0]-1 
                CDS_end = CDS_numbers[1]
                
                #codon_list = []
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
                
                original_codon_seq[sequenceID] = RNA_list
                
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
                        'TGC':'C', 'TGT':'C', 'TGA':'*','TGG':'W'} 
                        
                AA = ''
                for i in range(0,len(RNA_list),3):
                    for j in RNA_list[i:i+3]:
                        AA += table[j]
                
                translated_AA[sequenceID] = AA
                
                
                AA_list = []    
                for i in range(0,len(AA)):
                    for j in AA[i]:
                        AA_list.append(j)
                        
                AA_dict = {}
                for values in table.values():
                    AA_dict[values] = 0
                    
                overall_AAkeys = AA_dict.keys()
                
                for amount in AA_list:
                    if amount in AA_dict:
                        AA_dict[amount] += 1
                        overall_AA[amount] += 1
                
                
                AA_values = AA_dict.values()
                AA_total = sum(AA_values)
                AA_dict['Total'] = (AA_total - 1)#Updated codon total
                
                
                """for zero in AA_dict:
                    if AA_dict[zero] == 0:
                        print('Warning!', zero, 'occurs 0 times.')"""
                                
                codon_dict = {}
                for keys in table.keys():
                    codon_dict[keys] = 0
                    
                for amount in RNA_list:
                    if amount in codon_dict:
                        codon_dict[amount] += 1
                        overall_codons[amount] += 1
                        
                codon_values = codon_dict.values()
                codon_total = sum(codon_values)
                codon_dict['Total'] = (codon_total - 1) #updated the total amount
                
                
                        
                """for zero in codon_dict:
                    if codon_dict[zero] == 0:
                        print('Warning!', zero, 'occurs 0 times.')"""
                
                """def fixed_length(text,length):
                    if len(text) > length:
                        text = text[:length]
                    elif len(text) < length:
                        text = (text + ' '*length)[:length]
                    return text
                
                outfile.write('SequenceID')
                outfile.write('\t')
                outfile.write(sequenceID)
                outfile.write('\n')
                for columns in codon_dict:
                    outfile.writelines(fixed_length(str(columns),14))
                    outfile.write('\t')
                outfile.write('\n')
                for row in codon_values:
                    outfile.writelines(fixed_length(str(row),14))
                    outfile.write('\t')
                outfile.write('\n')
                outfile.write('//')
                outfile.write('\n')
            
        else:
            pass"""
        
       
codons_used = []
codon_translated = []
for keys in overall_codons:
    codons_used.append(keys)
    new = table[keys]
    codon_translated.append(new)
        
overall_AAvalues = overall_AA.values()
overall_AAtotal = sum(overall_AAvalues)
overall_AA['Total'] = overall_AAtotal
#outfile2.write(str(overall_AA))

overall_codonvalues = overall_codons.values()
overall_codontotal = sum(overall_codonvalues)
overall_codons['Total'] = overall_codontotal

overall_I = overall_codons['ATA'] + overall_codons['ATC'] + overall_codons['ATT'] 
overall_T = overall_codons['ACA'] + overall_codons['ACC'] + overall_codons['ACG'] + overall_codons['ACT']
overall_N = overall_codons['AAC'] + overall_codons['AAT']
overall_K = overall_codons['AAA'] + overall_codons['AAG']
overall_S = overall_codons['AGC'] + overall_codons['AGT'] + overall_codons['TCA'] + overall_codons['TCC'] + overall_codons['TCG'] + overall_codons['TCT']
overall_R = overall_codons['AGA'] + overall_codons['AGG'] + overall_codons['CGA'] + overall_codons['CGC'] + overall_codons['CGG'] + overall_codons['CGT']
overall_L = overall_codons['CTA'] + overall_codons['CTC'] + overall_codons['CTG'] + overall_codons['CTT'] + overall_codons['TTA'] + overall_codons['TTG']
overall_P = overall_codons['CCA'] + overall_codons['CCC'] + overall_codons['CCG'] + overall_codons['CCT']
overall_H = overall_codons['CAC'] + overall_codons['CAT']
overall_Q = overall_codons['CAA'] + overall_codons['CAG']
overall_V = overall_codons['GTA'] + overall_codons['GTC'] + overall_codons['GTG'] + overall_codons['GTT']
overall_A = overall_codons['GCA'] + overall_codons['GCC'] + overall_codons['GCG'] + overall_codons['GCT']
overall_D = overall_codons['GAC'] + overall_codons['GAT']
overall_E = overall_codons['GAA'] + overall_codons['GAG']
overall_G = overall_codons['GGA'] + overall_codons['GGC'] + overall_codons['GGG'] + overall_codons['GGT']
overall_F = overall_codons['TTC'] + overall_codons['TTT']
overall_Y = overall_codons['TAC'] + overall_codons['TAT']
overall_end = overall_codons['TAA'] + overall_codons['TAG'] + overall_codons['TGA']
overall_C = overall_codons['TGC'] + overall_codons['TGT']


AA_totals = {'ATA':overall_I, 'ATC':overall_I, 'ATT':overall_I, 'ATG':overall_codons['ATG'], 
             'ACA':overall_T, 'ACC':overall_T, 'ACG':overall_T, 'ACT':overall_T, 
             'AAC':overall_N, 'AAT':overall_N, 'AAA':overall_K, 'AAG':overall_K, 
             'AGC':overall_S, 'AGT':overall_S, 'AGA':overall_R, 'AGG':overall_R, 
             'CTA':overall_L, 'CTC':overall_L, 'CTG':overall_L, 'CTT':overall_L, 
             'CCA':overall_P, 'CCC':overall_P, 'CCG':overall_P, 'CCT':overall_P, 
             'CAC':overall_H, 'CAT':overall_H, 'CAA':overall_Q, 'CAG':overall_Q, 
             'CGA':overall_R, 'CGC':overall_R, 'CGG':overall_R, 'CGT':overall_R, 
             'GTA':overall_V, 'GTC':overall_V, 'GTG':overall_V, 'GTT':overall_V, 
             'GCA':overall_A, 'GCC':overall_A, 'GCG':overall_A, 'GCT':overall_A, 
             'GAC':overall_D, 'GAT':overall_D, 'GAA':overall_E, 'GAG':overall_E, 
             'GGA':overall_G, 'GGC':overall_G, 'GGG':overall_G, 'GGT':overall_G, 
             'TCA':overall_S, 'TCC':overall_S, 'TCG':overall_S, 'TCT':overall_S, 
             'TTC':overall_F, 'TTT':overall_F, 'TTA':overall_L, 'TTG':overall_L, 
             'TAC':overall_Y, 'TAT':overall_Y, 'TAA':overall_end, 'TAG':overall_end, 
             'TGC':overall_C, 'TGT':overall_C, 'TGA':overall_end, 'TGG':overall_codons['TGG']}

"""overall_codons_values = overall_codons.values()
outfile.write('****************')
outfile.write('\n')
outfile.write('Overall Dictionary:')
outfile.write('\n') 
for column in overall_codons:
    outfile.writelines(str(column))
    outfile.write('\t')
    outfile.write('\t')
outfile.write('\n')
for row in overall_codons_values:
    outfile.writelines(str(row))
    outfile.write('\t')
    outfile.write('\t')
outfile.write('\n')
outfile.write('\n')              
outfile.write('These sequenceIDs have broken sequences: \n')
for seq in skipped:
    outfile.write(seq)
    outfile.write('\n')
outfile.write('\n')
outfile.write('\n')"""


overallAA_values = overall_AA.values()


triplet_freq = []
rounded_freq = []

for triplet in codons_used:
    freq = overall_codons[triplet]/AA_totals[triplet]
    triplet_freq.append(freq)
    
for rounded in triplet_freq:
    rounded_freq.append('{:.4f}'.format(rounded))
    
overall_codon_freqs = {}
for freq in codons_used:
    rel_freq = overall_codons[freq]/AA_totals[freq]
    overall_codon_freqs[freq] = '{:.4f}'.format(rel_freq)


codons_to_AA = {'A':['GCA','GCC','GCG','GCT'], 'C':['TGC','TGT'], 'D':['GAC','GAT'], 'E':['GAA','GAG'], 
                'F':['TTC','TTT'], 'G':['GGA','GGC','GGG','GGT'], 'H':['CAC','CAT'], 'I':['ATA','ATC','ATT'], 
                'K':['AAA','AAG'], 'L':['CTA','CTC','CTG','CTT','TTA','TTG'], 'M':['ATG'], 'N':['AAC','AAT'], 
                'P':['CCA','CCC','CCG','CCT'], 'Q':['CAA','CAG'], 'R':['AGA','AGG','CGA','CGC','CGG','CGT'], 
                'S':['AGC','AGT','TCA','TCC','TCG','TCT'], 
                'T':['ACA','ACC','ACG','ACT'], 'V':['GTA','GTC','GTG','GTT'], 'W':['TGG'], 'Y':['TAC','TAT'], '*':['TAA','TAG','TGA']} 

AA_freqs_dict = {'I':[], 'T':[], 'N':[], 'K':[], 'S':[], 'R':[], 'L':[], 'P':[],
                 'H':[], 'Q':[], 'V':[], 'A':[], 'D':[], 'E':[], 'G':[], 'F':[], 'Y':[],
                 '*':[], 'C':[]}




for AA in codons_to_AA.keys():
    if len(codons_to_AA[AA]) >= 2:
        for i in codons_to_AA[AA]:
            AA_freqs_dict[AA].append(overall_codon_freqs[i])
    else:
        pass        

A_freqs_list = sorted(AA_freqs_dict['A']) 
C_freqs_list = sorted(AA_freqs_dict['C'])
D_freqs_list = sorted(AA_freqs_dict['D'])
E_freqs_list = sorted(AA_freqs_dict['E'])
F_freqs_list = sorted(AA_freqs_dict['F'])
G_freqs_list = sorted(AA_freqs_dict['G'])
H_freqs_list = sorted(AA_freqs_dict['H'])
I_freqs_list = sorted(AA_freqs_dict['I'])
K_freqs_list = sorted(AA_freqs_dict['K'])
L_freqs_list = sorted(AA_freqs_dict['L'])
N_freqs_list = sorted(AA_freqs_dict['N'])
P_freqs_list = sorted(AA_freqs_dict['P'])
Q_freqs_list = sorted(AA_freqs_dict['Q'])
R_freqs_list = sorted(AA_freqs_dict['R'])
S_freqs_list = sorted(AA_freqs_dict['S'])
T_freqs_list = sorted(AA_freqs_dict['T'])
V_freqs_list = sorted(AA_freqs_dict['V'])
Y_freqs_list = sorted(AA_freqs_dict['Y'])
end_freqs_list = sorted(AA_freqs_dict['*'])

def sort_codon_list(first_list, AA, sorted_list):
    for sort in first_list:
        for codon in codons_to_AA[AA]:
            if overall_codon_freqs[codon] == sort:
                if codon not in sorted_list:
                    sorted_list.append(codon)

A_freqs_codon = []
C_freqs_codon = []
D_freqs_codon = []
E_freqs_codon = []
F_freqs_codon = []
G_freqs_codon = []
H_freqs_codon = []
I_freqs_codon = []
K_freqs_codon = []
L_freqs_codon = []
N_freqs_codon = []
P_freqs_codon = []
Q_freqs_codon = []
R_freqs_codon = []
S_freqs_codon = []
T_freqs_codon = []
V_freqs_codon = []
Y_freqs_codon = []
end_freqs_codon = []

sort_codon_list(A_freqs_list, 'A', A_freqs_codon)
sort_codon_list(C_freqs_list, 'C', C_freqs_codon)
sort_codon_list(D_freqs_list, 'D', D_freqs_codon)
sort_codon_list(E_freqs_list, 'E', E_freqs_codon)
sort_codon_list(F_freqs_list, 'F', F_freqs_codon)
sort_codon_list(G_freqs_list, 'G', G_freqs_codon)
sort_codon_list(H_freqs_list, 'H', H_freqs_codon)
sort_codon_list(I_freqs_list, 'I', I_freqs_codon)
sort_codon_list(K_freqs_list, 'K', K_freqs_codon)
sort_codon_list(L_freqs_list, 'L', L_freqs_codon)
sort_codon_list(N_freqs_list, 'N', N_freqs_codon)
sort_codon_list(P_freqs_list, 'P', P_freqs_codon)
sort_codon_list(Q_freqs_list, 'Q', Q_freqs_codon)
sort_codon_list(R_freqs_list, 'R', R_freqs_codon)
sort_codon_list(S_freqs_list, 'S', S_freqs_codon)
sort_codon_list(T_freqs_list, 'T', T_freqs_codon)
sort_codon_list(V_freqs_list, 'V', V_freqs_codon)
sort_codon_list(Y_freqs_list, 'Y', Y_freqs_codon)
sort_codon_list(end_freqs_list, '*', end_freqs_codon)


optimal_codon_for_AA = {'A':A_freqs_codon[3], 'C':C_freqs_codon[1], 'D':D_freqs_codon[1],
                        'E':E_freqs_codon[1], 'F':F_freqs_codon[1], 'G':G_freqs_codon[3], 
                        'H':H_freqs_codon[1], 'I':I_freqs_codon[2], 'K':K_freqs_codon[1], 
                        'L':L_freqs_codon[5], 'N':N_freqs_codon[1], 'P':P_freqs_codon[3], 
                        'Q':Q_freqs_codon[1], 'R':R_freqs_codon[5], 'S':S_freqs_codon[5], 
                        'T':T_freqs_codon[3], 'V':V_freqs_codon[3], 'Y':Y_freqs_codon[1],
                        '*':end_freqs_codon[2]}

sorted_codon_freqs = {'A':A_freqs_list, 'C':C_freqs_list, 'D':D_freqs_list,
                      'E':E_freqs_list, 'F':F_freqs_list, 'G':G_freqs_list,
                      'H':H_freqs_list, 'I':I_freqs_list, 'K':K_freqs_list,
                      'L':L_freqs_list, 'N':N_freqs_list, 'P':P_freqs_list,
                      'Q':Q_freqs_list, 'R':R_freqs_list, 'S':S_freqs_list,
                      'T':T_freqs_list, 'V':V_freqs_list, 'Y':Y_freqs_list, 
                      '*':end_freqs_list}

sorted_codons = {'A':A_freqs_codon, 'C':C_freqs_codon, 'D':D_freqs_codon,
                 'E':E_freqs_codon, 'F':F_freqs_codon, 'G':G_freqs_codon,
                 'H':H_freqs_codon, 'I':I_freqs_codon, 'K':K_freqs_codon,
                 'L':L_freqs_codon, 'N':N_freqs_codon, 'P':P_freqs_codon,
                 'Q':Q_freqs_codon, 'R':R_freqs_codon, 'S':S_freqs_codon,
                 'T':T_freqs_codon, 'V':V_freqs_codon, 'Y':Y_freqs_codon, 
                 '*':end_freqs_codon}

alt_sequences = {}
original_value = 0
for a in translated_AA['NM_001243745  ']:
    if a == 'M':
        original_value += 0
            
    elif a == 'W':
        original_value += 0
    
    elif a != 'M' or a != 'W':
        for b in original_codon_seq['NM_001243745  ']:
            optimal = optimal_codon_for_AA[a]
            score = 10000 * float(overall_codon_freqs[optimal])
            if b == 'ATG':
                pass
            if b == 'TGG':
                pass
            else:
                original_value += (score - (10000 * float(overall_codon_freqs[b]))) 
 

outname = input("Output codon result file name: \n")
outfile = open(outname, 'w')

outfile.write(str(translated_AA['NM_001243745  ']))
outfile.write('\n')
outfile.write('Sequence ID: NM_001243745')
outfile.write('\n')
outfile.write('Original Code:')
outfile.write('\t')
outfile.write(str(original_codon_seq['NM_001243745  ']))
outfile.write('\n')
outfile.write('Original Score: ')
outfile.write('\t')
outfile.write('{:.4f}'.format(original_value)) 
outfile.write('\n')
outfile.write('\n')
outfile.write('Alternative Sequences:')
outfile.write('\n')
value_list = []

begin_time = time.time()

for i in range(100):
    n = random.randint(0,10000)
    new_codons = []
    value = 0
    for c in translated_AA['NM_001243745  ']:
        
        
        if c == 'M':
            new_codons.append('ATG')
            value += 0
            
        elif c == 'W':
            new_codons.append('TGG')
            value += 0
        
        elif c != 'M' or c != 'W':
            current_optimal = optimal_codon_for_AA[c]
            optimal_score = 10000 * float(overall_codon_freqs[current_optimal])
            new_codon = sorted_codons[c]
            order = sorted_codon_freqs[c]
            
            if len(codons_to_AA[c]) == 2:
                first_order = 10000 * float(order[0])
                if  0 <= n <= first_order:
                    new_codons.append(new_codon[0])
                    codon = new_codon[0]
                    current_score = 10000 * float(overall_codon_freqs[codon])
                    value += (optimal_score - current_score)
                elif first_order < n <= 10000:
                    new_codons.append(new_codon[1])
                    codon = new_codon[1]
                    current_score = 10000 * float(overall_codon_freqs[codon])
                    value += (optimal_score - current_score)
                    
            elif len(codons_to_AA[c]) == 3:
                first_order = 10000 * float(order[0])
                second_order = first_order + (10000 * float(order[1]))
                if  0 <= n <= first_order:
                    new_codons.append(new_codon[0])
                    codon = new_codon[0]
                    current_score = 10000 * float(overall_codon_freqs[codon])
                    value += (optimal_score - current_score)
                elif first_order < n <= second_order:
                    new_codons.append(new_codon[1])
                    codon = new_codon[1]
                    current_score = 10000 * float(overall_codon_freqs[codon])
                    value += (optimal_score - current_score)
                elif second_order < n <= 10000: 
                    new_codons.append(new_codon[2])
                    codon = new_codon[2]
                    current_score = 10000 * float(overall_codon_freqs[codon])
                    value += (optimal_score - current_score)
                #if c == '*':
                    #break
                
            elif len(codons_to_AA[c]) == 4:
                first_order = 10000 * float(order[0])
                second_order = first_order + (10000 * float(order[1]))
                third_order = second_order + (10000 * float(order[2]))
                if  0 <= n <= first_order:
                    new_codons.append(new_codon[0])
                    codon = new_codon[0]
                    current_score = 10000 * float(overall_codon_freqs[codon])
                    value += (optimal_score - current_score)
                elif first_order < n <= second_order:
                    new_codons.append(new_codon[1])
                    codon = new_codon[1]
                    current_score = 10000 * float(overall_codon_freqs[codon])
                    value += (optimal_score - current_score)
                elif second_order < n <= third_order: 
                    new_codons.append(new_codon[2])
                    codon = new_codon[2]
                    current_score = 10000 * float(overall_codon_freqs[codon])
                    value += (optimal_score - current_score)
                elif third_order < n <= 10000:
                    new_codons.append(new_codon[3])
                    codon = new_codon[3]
                    current_score = 10000 * float(overall_codon_freqs[codon])
                    value += (optimal_score - current_score)
                    
            elif len(codons_to_AA[c]) == 6:
                first_order = 10000 * float(order[0])
                second_order = first_order + (10000 * float(order[1]))
                third_order = second_order + (10000 * float(order[2]))
                fourth_order = third_order + (10000 * float(order[3]))
                fifth_order = fourth_order + (10000 * float(order[4]))
                if  0 <= n <= first_order:
                    new_codons.append(new_codon[0])
                    codon = new_codon[0]
                    current_score = 10000 * float(overall_codon_freqs[codon])
                    value += (optimal_score - current_score)
                elif first_order < n <= second_order:
                    new_codons.append(new_codon[1])
                    codon = new_codon[1]
                    current_score = 10000 * float(overall_codon_freqs[codon])
                    value += (optimal_score - current_score)
                elif second_order < n <= third_order: 
                    new_codons.append(new_codon[2])
                    codon = new_codon[2]
                    current_score = 10000 * float(overall_codon_freqs[codon])
                    value += (optimal_score - current_score)
                elif third_order < n <= fourth_order:
                    new_codons.append(new_codon[3])
                    codon = new_codon[3]
                    current_score = 10000 * float(overall_codon_freqs[codon])
                    value += (optimal_score - current_score)
                elif fourth_order < n <= fifth_order:
                    new_codons.append(new_codon[4])
                    codon = new_codon[4]
                    current_score = 10000 * float(overall_codon_freqs[codon])
                    value += (optimal_score - current_score)
                elif fifth_order < n <= 10000:
                    new_codons.append(new_codon[5])
                    codon = new_codon[5]
                    current_score = 10000 * float(overall_codon_freqs[codon])
                    value += (optimal_score - current_score)
                    
      
    value_list.append(value)    
    #alt_sequences[str(new_codons)] = value
    outfile.write('\n')
    outfile.write(str(n))
    outfile.write('\n')
    outfile.write(str(new_codons))
    outfile.write('\t')
    outfile.write('{:.4f}'.format(value))
    outfile.write('\n')


value_total = sum(value_list)
mean = value_total/(len(value_list))
top_sd = 0
for i in value_list:
    answer = (i-mean)**2
    top_sd += answer
sd = math.sqrt(top_sd/(len(value_list)))
z_score = (original_value - mean)/sd

outfile.write('\n')
outfile.write('Z-Score:')
outfile.write('\t')
outfile.write('{:.4f}'.format(z_score))
outfile.write('\n')
"""total_time = time.time() - begin_time
outfile.write('Time =')
outfile.write('\t')
outfile.write(str(total_time))"""

sorted_scores = sorted(alt_sequences.values())
sorted_alt_seq = {}

for sort in sorted_scores:
    for name in alt_sequences.keys():
        if alt_sequences[name] == sort:
            sorted_alt_seq[name] = sort

for codon in sorted_alt_seq.keys():
    outfile.writelines(str(codon))
    outfile.write('\t')
    outfile.write('{:.4f}'.format(sorted_alt_seq[codon]))
    outfile.write('\n')          
#outfile.write(str(new_codons))
#outfile.write()    
file.close()
outfile.close()