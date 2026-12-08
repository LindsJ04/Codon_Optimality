

def creating_NP_and_NM_dict(file,NP_and_NM,sequenceID):
    for line in file:     
        if 'LOCUS' in line[0:12]:
            locus_line = line
            sequenceID = ''
            for name in range(12,26):
                nm = locus_line[name]
                sequenceID += nm
        if 'NM_' in sequenceID:    
            if'CDS' in line[0:12]:
                for line in file:
                    if'NP_' in line[34:37]:
                        NP_and_NM[line[34:-2]] = sequenceID
                    if 'ORIGIN' in line[0:12]:
                        break
                
        
           #NP_and_NM[NP] = sequenceID 
           
    return(NP_and_NM)
"""def NM_and_seq_dict(file,NM_and_seq):
    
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
                    
                    NM_and_seq[sequenceID] = RNA_list
                    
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
                    
  
def creating_ortho_list(ortho_file,ortho_list):
    for line in ortho_file:
        ortho_list.append(line[:-2])
    return(ortho_list)

def codon_bias_table(ortho_list,NP_and_NM,NM_and_seq,table,AA_dict,codon_dict):
        
    
    for i in range(0,len(ortho_list)):
        NM = NP_and_NM[ortho_list[i]]
        RNA_list = NM_and_seq[NM]

                    
        AA = ''
        for i in range(0,len(RNA_list),3):
            for j in RNA_list[i:i+3]:
                AA += table[j]
                    
        AA_list = []    
        for i in range(0,len(AA)):
            for j in AA[i]:
                AA_list.append(j)
                           
            
        for amount in AA_list:
            if amount in AA_dict:
                AA_dict[amount] += 1
                overall_AA[amount] += 1
                    
                    
        AA_values = AA_dict.values()
        AA_total = sum(AA_values)
        AA_dict['Total'] = AA_total#Updated codon total
                    
        AA_freqs['A'].append(AA_dict['A'])
                    
                        
        for amount in RNA_list:
            if amount in codon_dict:
                codon_dict[amount] += 1
                overall_codons[amount] += 1
                            
        codon_values = codon_dict.values()
        codon_total = sum(codon_values)
        codon_dict['Total'] = codon_total #updated the total amount
    
'*****************************************************************************'
sequenceID = ''
CDS_line = ''
NP = ''
skipped = []
CDS_start = 0
CDS_end = 0
mrna_seq = []
codon_list = []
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

file = open('GRCh38_latest_rna.gbff','r')
ortho_file = open('Current_proteins(human).txt','r')
outfile = open('Human_NM_accession.txt','w')
#Creating a NP and NM dictionary, where the NP is the key, to call the NM accession

NP_and_NM = {}

creating_NP_and_NM_dict(file,NP_and_NM,sequenceID)

#file = open('first20record.gbff','r')

"""accession_and_seq = {}
for line in file:
    if 'LOCUS' in line[0:12]:
        locus_line = line
        sequenceID = ''
        for name in range(12,26):
            nm = locus_line[name]
            sequenceID += nm

    if ' CDS ' in line[0:12]:
        CDS_line = line
        for line in file:
            if'NP_' in line[34:37]:
                NP_ID = line[34:-2]
            if 'ORIGIN' in line[0:12]:
                break
            
        if 'ORIGIN' in line[0:12]:
            mrna_seq.clear()
            for line in file:
                if '//' in line[0:12]:
                    break
                else:
                    mrna_seq.append(line)
                
            if 'NM_' in sequenceID:
                    if 'join' in CDS_line:
                        skipped.append(NP_ID)
                     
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
                        
                    accession_and_seq[NP_ID] = RNA_list"""

            
#Now we created the ortholog list to use to call forth the accession
#From the accession, we can get the RNA list to use to create the codon bias
ortho_list = []
creating_ortho_list(ortho_file,ortho_list)

Ortho_NM = []
#NP_keys = list(NP_and_NM.keys())
#for ortho in range(0,len(ortho_list)):
for NP in NP_and_NM.keys():
        if NP in ortho_list:
            Ortho_NM.append(NP_and_NM[NP])
        #else:
            #continue
        
for NM in Ortho_NM:
    outfile.write(NM)
    outfile.write('\n')
outfile.close()