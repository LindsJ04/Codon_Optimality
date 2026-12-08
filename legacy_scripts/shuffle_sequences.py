import random
import math

def creating_list(filename, list_made):
    file = open(filename, 'r')
    for accession in file:
        list_made.append(accession[:-1])
    
    return(list_made)


def swapping_sequence(ortho_list, nonortho_list, r1, r2):
     
    r1_sequence = ortho_list[r1]
    r2_sequence = nonortho_list[r2]

    ortho_list.pop(r1)
    nonortho_list.pop(r2)
    
    ortho_list.insert(r1,r2_sequence)
    nonortho_list.insert(r2,r1_sequence)
    
    
def creating_codon_table(genome_file,ortho_or_non_list,codon_table_name):
    sequenceID = ''
    CDS_line = ''
    skipped = []
    CDS_start = 0
    CDS_end = 0
    mrna_seq = []
   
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


            
    file = open(genome_file,'r')
    outfile = open(codon_table_name,'w')
    for line in file:
        
        if 'LOCUS' in line[0:12]:
            locus_line = line
            sequenceID = ''
            for name in range(12,26):
                nm = locus_line[name]
                sequenceID += nm
                            
        if ' CDS ' in line[0:12]:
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
                clean_seq = sequenceID.strip()
                if clean_seq in ortho_or_non_list: 
                    if 'join' in CDS_line:
                            skipped.append(sequenceID)
                                             
                    else:    
                            CDS_line = CDS_line.replace('.', ' ')
                            CDS_numbers = [int(i) for i in CDS_line.split() if i.isdigit()]
                            CDS_start = CDS_numbers[0]-1 
                            CDS_end = CDS_numbers[1]
                            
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
                                                    
                                                                            
                            for amount in AA_list:
                                if amount in AA_dict:
                                    AA_dict[amount] += 1
                                    overall_AA[amount] += 1
                                                
                                                
                            AA_values = AA_dict.values()
                            AA_total = sum(AA_values)
                            AA_dict['Total'] = AA_total#Updated codon total
                                                
                            AA_freqs['A'].append(AA_dict['A'])
                                                                                
                            codon_dict = {}
                            for keys in table.keys():
                                codon_dict[keys] = 0
                                                    
                            for amount in RNA_list:
                                if amount in codon_dict:
                                    codon_dict[amount] += 1
                                    overall_codons[amount] += 1
                                                        
                            codon_values = codon_dict.values()
                            codon_total = sum(codon_values)
                            codon_dict['Total'] = codon_total #updated the total amount"""
                            
                else:
                        pass
                        
            else:
                pass
                    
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
        overall_codon_freqs[freq] = rel_freq


    for codons in table.keys():
        outfile.write(codons)
        outfile.write('\t')
        outfile.write(table[codons])
        outfile.write('\t')
        outfile.write(str(overall_codon_freqs[codons]))
        outfile.write('\n')


    
    outfile.close()
'****************************************************************************'

ortho_list = []
nonortho_list = []

creating_list('Current_proteins(NM_human_G3).txt', ortho_list)
creating_list('Current_proteins(NM_human_G4).txt', nonortho_list)

max_of_ortho = len(ortho_list)
max_of_nonortho = len(nonortho_list)

swaps = math.sqrt(max_of_ortho*max_of_nonortho)

for i in range(int(swaps)):
    r1 = random.randint(0,(max_of_ortho - 1))
    r2 = random.randint(0,(max_of_nonortho - 1))
    
    swapping_sequence(ortho_list, nonortho_list, r1, r2)
    
    
creating_codon_table('GRCh38_latest_rna.gbff', ortho_list, 'shuffling_sequences_G3.10.G4_G3.txt') 

creating_codon_table('GRCh38_latest_rna.gbff', nonortho_list, 'shuffling_sequences_G4.10.G4_G3.txt')   
    
    








