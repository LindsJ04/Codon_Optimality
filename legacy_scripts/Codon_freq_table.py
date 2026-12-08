
"""
@author: Lindsay Spence
"""
import math 

filename = input('What is the file name: \n')
file = open(filename, 'r')

sequenceID = ''
CDS_line = ''
skipped = []
CDS_start = 0
CDS_end = 0
mrna_seq = []
codon_list = []
outname = input("Output codon result file name: \n")
#outfile = open(outname, 'w')
outname2 = input('Output AA result file name: \n')
outfile2 = open(outname2, 'w')
outname3 = input('Output Codon Frequency Table name: \n')
outfile3 = open(outname3, 'w')
#overall_AAkeys = []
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

AA_freqs = {'I':[], 'M':[], 'T':[], 'N':[], 'K':[], 'S':[], 'R':[], 'L':[], 'P':[],
            'H':[], 'Q':[], 'V':[], 'A':[], 'D':[], 'E':[], 'G':[], 'F':[], 'Y':[],
            '*':[], 'C':[], 'W':[]} 
A_freq = []
                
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
                AA_dict['Total'] = AA_total#Updated codon total
                
                AA_freqs['A'].append(AA_dict['A'])
                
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
                codon_dict['Total'] = codon_total #updated the total amount
                
                
                        
                """for zero in codon_dict:
                    if codon_dict[zero] == 0:
                        print('Warning!', zero, 'occurs 0 times.')"""
                
                def fixed_length(text,length):
                    if len(text) > length:
                        text = text[:length]
                    elif len(text) < length:
                        text = (text + ' '*length)[:length]
                    return text
                
                """outfile.write('SequenceID')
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
                outfile.write('\n')"""
                
                outfile2.write('SequenceID')
                outfile2.write('\t')
                outfile2.write(sequenceID)
                outfile2.write('\n')
                for columns in AA_dict:
                    outfile2.writelines(fixed_length(str(columns),14))
                    outfile2.write('\t')
                outfile2.write('\n')
                for rows in AA_values:
                    outfile2.writelines(fixed_length(str(rows),14))
                    outfile2.write('\t')
                outfile2.write('\n')
                outfile2.write('//')
                outfile2.write('\n')
            
        else:
            pass
        
#for i in AA_freqs['A']:
    #new = i + 2
    #print(new)
    
#mean = sum(AA_freqs['A'])/len(AA_freqs['A'])        
#print(mean)        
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
              
"""outfile.write('These sequenceIDs have broken sequences: \n')
for seq in skipped:
    outfile.write(seq)
    outfile.write('\n')
outfile.write(str(overall_codons))"""
   
"""outfile2.write('These sequenceIDs have broken sequences: \n')
for seq in skipped:
    outfile2.write(seq)
    outfile2.write('\n')
outfile2.write('\n')"""
triplet_freq = []
rounded_freq = []

for triplet in codons_used:
    freq = overall_codons[triplet]/AA_totals[triplet]
    triplet_freq.append(freq)
    
for rounded in triplet_freq:
    rounded_freq.append('{:.4f}'.format(rounded))

#overall_codonkeys = overall_codons.keys()

    

outfile3.write('Codon Usage Frequency Table:')
outfile3.write('\n')
outfile3.write('\n')
outfile3.write('Triplet:')
outfile3.write('\n')
for keys in overall_codons:
    outfile3.writelines(str(keys))
    outfile3.write('\t')
outfile3.write('\n')
outfile3.write('\n')
outfile3.write('Amino Acid:')
outfile3.write('\n')
for AA in codon_translated:
    outfile3.writelines(str(AA))
    outfile3.write('\t')
outfile3.write('\n')
outfile3.write('\n')
outfile3.write('Fraction:')
outfile3.write('\n')
for triplets in rounded_freq:
    outfile3.writelines(str(triplets))
    outfile3.write('\t')
outfile3.write('\n')
outfile3.write('\n')
outfile3.write('Number:')
outfile3.write('\n')
for values in overall_codonvalues:
    outfile3.writelines(str(values))
    outfile3.write('\t')
outfile3.write('\n')



#print(codons_used)

#outfile.close()
outfile2.close()
outfile3.close()
file.close()

AA_file = open(outname2, 'r')

rel_AAdict = {}
new_keys = []
overallAA_average = overall_AA['Total']/(len(overall_AA)-1)
correlation_coefficient = []

           
for line in AA_file:
    if 'T' in line:
        
        AA_line = line
        AA_line = AA_line.replace(' ', '')
        AA_line = AA_line.replace('\t', '')
        new_keys.clear()
        for i in AA_line[0:21]:
            new_keys.append(i)
        new_keys.append('Total')
        for line in AA_file:
            if '//' in line:
                break
        #print(AA_numbers)
            else:
                numerator = 0
                denominator = 0
                denom_x = 0
                denom_y = 0
                #top_sum = []
                #top_sum.clear()
                AA_numbers = ''
                AA_numbers = line
                line_values = [int(i) for i in AA_numbers.split() if i.isdigit()]
                rel_AAdict = dict(zip(new_keys, line_values))
                rel_y = rel_AAdict['Y']/overall_AA['Y']
                relAA_average = rel_AAdict['Total']/(len(rel_AAdict)-1)
                
                for pearson in new_keys:
                    if pearson == '*' or pearson == 'Total':
                        pass
                    else:
                        numerator = numerator + ((rel_AAdict[pearson] - relAA_average)*(overall_AA[pearson] - overallAA_average))
                        #top_sum.append(overall)
                        
                        denom_x = denom_x + ((rel_AAdict[pearson] - relAA_average)**2)
                        denom_y = denom_y + ((overall_AA[pearson] - overallAA_average)**2)
                        
                denominator = math.sqrt(denom_x*denom_y)
                correlation_coefficient = numerator/denominator 



#print(top_sum)        
#print(overallAA_average)
AA_file.close()

"""codon_file = open(outname, 'r')
rel_codondict = {}
codon_keys = []

for line in codon_file:
    if 'T' in line:
        codon_keys.clear()
        codon_line = line
        codon_line = codon_line.replace(' ', '')
        codon_line = codon_line.replace('\t', '')
        codon_line = codon_line.replace('Total', '')
        codon_line = codon_line.replace('\n', '')
        for codon in range(0,len(codon_line),3):
            codon_num = codon_line[codon: codon + 3]
            codon_keys.append(codon_num)
        codon_keys.append('Total')
        
        for line in codon_file:
            if '//' in line:
                break
            else:
                codon_numbers = ''
                codon_numbers = line
                codon_occurence = [int(i) for i in codon_numbers.split() if i.isdigit()]
                
                #rel_codondict = dict(zip(codon_keys, codon_occurence))
                #rel_ATC = rel_codondict['ATC']/overall_codons['ATC']
                
#print(rel_codondict)
codon_file.close()"""
