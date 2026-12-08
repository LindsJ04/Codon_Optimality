import math
import random
file = open('ID_sequences.txt', 'r')
file2 = open('Codon_frequencies.txt','r')
outfile = open('New_alternative_results.txt', 'w')

codon_to_AA = {}
codon_to_freqs = {}

for line in file2:
    new_dict = []
    codon = line[0:3]
    new_dict.append(codon)
    AA = line[4]
    new_dict.append(AA)
    freqs = line[6:-1]
    new_dict.append(freqs)
    codon_to_AA[codon] = AA
    
    codon_to_freqs[codon] = freqs

ID_to_sequence = {}

for sequence in file:
    if 'NM_' in sequence:
        ID = sequence[:-1]
            
    elif'A' in sequence:
        seq = sequence[:-1]
        ID_to_sequence[ID] = seq
     
"""***************************************************************************  """
codons_per_AA = {'A':['GCA','GCC','GCG','GCT'], 'C':['TGC','TGT'], 'D':['GAC','GAT'], 'E':['GAA','GAG'], 
                'F':['TTC','TTT'], 'G':['GGA','GGC','GGG','GGT'], 'H':['CAC','CAT'], 'I':['ATA','ATC','ATT'], 
                'K':['AAA','AAG'], 'L':['CTA','CTC','CTG','CTT','TTA','TTG'], 'M':['ATG'], 'N':['AAC','AAT'], 
                'P':['CCA','CCC','CCG','CCT'], 'Q':['CAA','CAG'], 'R':['AGA','AGG','CGA','CGC','CGG','CGT'], 
                'S':['AGC','AGT','TCA','TCC','TCG','TCT'], 
                'T':['ACA','ACC','ACG','ACT'], 'V':['GTA','GTC','GTG','GTT'], 'W':['TGG'], 'Y':['TAC','TAT'], 
                '*':['TAA','TAG','TGA']}

AA_freqs_dict = {'I':[], 'T':[], 'N':[], 'K':[], 'S':[], 'R':[], 'L':[], 'P':[],
                 'H':[], 'Q':[], 'V':[], 'A':[], 'D':[], 'E':[], 'G':[], 'F':[], 'Y':[],
                 '*':[], 'C':[], 'W':[], 'M':[]}


for AA in codons_per_AA.keys():#Creates the list of freqs associated with each codon/amino pair 
    for i in codons_per_AA[AA]:
        AA_freqs_dict[AA].append(codon_to_freqs[i])

def grab_highest_freq(AA):          
    A = max(AA_freqs_dict[AA]) #this grabs the highest function
    return(A)

optimal_codon = {}

for HA in codons_per_AA.keys(): #Picking out the optimal codon 
    for HC in codons_per_AA[HA]: 
        if max(AA_freqs_dict[HA]) == codon_to_freqs[HC]: #optimal codon-freqs should equal the highest freq in the list 
            optimal_codon[HA] = HC

#These are sorted codons (correlates with below dictionart (sorted_codon_freq))            
sorted_codons_dict = {'I':[], 'T':[], 'N':[], 'K':[], 'S':[], 'R':[], 'L':[], 'P':[],
                      'H':[], 'Q':[], 'V':[], 'A':[], 'D':[], 'E':[], 'G':[], 'F':[], 'Y':[],
                      '*':[], 'C':[], 'W':[], 'M':[]}
#These are sorted freqs (correlates with above dictionary (sorted_codon_dict))
sorted_codons_freq = {'I':[], 'T':[], 'N':[], 'K':[], 'S':[], 'R':[], 'L':[], 'P':[],
                      'H':[], 'Q':[], 'V':[], 'A':[], 'D':[], 'E':[], 'G':[], 'F':[], 'Y':[],
                      '*':[], 'C':[], 'W':[], 'M':[]}

def sort_codon_freqs(AA):
    B = sorted(AA_freqs_dict[AA])
    for cod in codons_per_AA[AA]:
        for number in B:
            if number == codon_to_freqs[cod]:
                sorted_codons_dict[AA].append(cod)
                sorted_codons_freq[AA].append(number)
                
for amino in sorted_codons_dict.keys():
    sort_codon_freqs(amino)

def get_z_score(scores,original):
    value_total = sum(scores)
    mean = value_total/(len(scores))
    top_sd = 0
    for i in scores:
        answer = (i-mean)**2
        top_sd += answer
    sd = math.sqrt(top_sd/(len(scores)))
    z_score = (original - mean)/sd
    print(value_total)
    return(z_score)
    
for translation in range(1):
    
    AA = []
    seq = ID_to_sequence['NM_000015     ']
    original_score = 0
    RNA_set = []
    value_list = []
    for i in range(0, len(seq),3): #translating codons into amino acids
        present_codons = seq[i:i+3]
        AA.append(codon_to_AA[present_codons])
        RNA_set.append(present_codons)
    
    for j in range(0,len(AA)):#finding original scores
        for i in AA[j]:
            current = RNA_set[j]
            original_score += float(grab_highest_freq(i)) - float(codon_to_freqs[current])
    
    """***********************************************************************************"""
    for i in range(100):
        n = random.random()
        new_codons = []
        value = 0
        for c in AA:
            #M and W have only one codon, therefore no value is associated with it
            if c == 'M':
                new_codons.append('ATG')
                value += 0
                
            elif c == 'W':
                new_codons.append('TGG')
                value += 0
            
            elif c != 'M' or c != 'W':
                current_optimal = optimal_codon[c] #picks out optimal codon from the dictionary
                optimal_score = float(codon_to_freqs[current_optimal]) #picks out freq from associated codon from current_optimal
                new_codon = sorted_codons_dict[c] #creates a list of codons in sorted order from lowest to highest 
                order = sorted_codons_freq[c] #creates a list of freqs sorted from lowest to highest 
                
                if len(codons_per_AA[c]) == 2:
                    first_order = float(order[0])
                    if  0 <= n <= first_order:
                        new_codons.append(new_codon[0])
                        codon = new_codon[0]
                        current_score = float(codon_to_freqs[codon])
                        value += (optimal_score - current_score)
                    elif first_order < n <= 1:
                        new_codons.append(new_codon[1])
                        codon = new_codon[1]
                        current_score = float(codon_to_freqs[codon])
                        value += (optimal_score - current_score)
                        
                elif len(codons_per_AA[c]) == 3:
                    first_order = float(order[0])
                    second_order = first_order + float(order[1])
                    if  0 <= n <= first_order:
                        new_codons.append(new_codon[0])
                        codon = new_codon[0]
                        current_score = float(codon_to_freqs[codon])
                        value += (optimal_score - current_score)
                    elif first_order < n <= second_order:
                        new_codons.append(new_codon[1])
                        codon = new_codon[1]
                        current_score = float(codon_to_freqs[codon])
                        value += (optimal_score - current_score)
                    elif second_order < n <= 1: 
                        new_codons.append(new_codon[2])
                        codon = new_codon[2]
                        current_score = float(codon_to_freqs[codon])
                        value += (optimal_score - current_score)
                    #if c == '*':
                        #break
                    
                elif len(codons_per_AA[c]) == 4:
                    first_order = float(order[0])
                    second_order = first_order + float(order[1])
                    third_order = second_order + float(order[2])
                    if  0 <= n <= first_order:
                        new_codons.append(new_codon[0])
                        codon = new_codon[0]
                        current_score = float(codon_to_freqs[codon])
                        value += (optimal_score - current_score)
                    elif first_order < n <= second_order:
                        new_codons.append(new_codon[1])
                        codon = new_codon[1]
                        current_score = float(codon_to_freqs[codon])
                        value += (optimal_score - current_score)
                    elif second_order < n <= third_order: 
                        new_codons.append(new_codon[2])
                        codon = new_codon[2]
                        current_score = float(codon_to_freqs[codon])
                        value += (optimal_score - current_score)
                    elif third_order < n <= 1:
                        new_codons.append(new_codon[3])
                        codon = new_codon[3]
                        current_score = float(codon_to_freqs[codon])
                        value += (optimal_score - current_score)
                        
                elif len(codons_per_AA[c]) == 6:
                    first_order = float(order[0])
                    second_order = first_order + float(order[1])
                    third_order = second_order + float(order[2])
                    fourth_order = third_order + float(order[3])
                    fifth_order = fourth_order + float(order[4])
                    if  0 <= n <= first_order:
                        new_codons.append(new_codon[0])
                        codon = new_codon[0]
                        current_score = float(codon_to_freqs[codon])
                        value += (optimal_score - current_score)
                    elif first_order < n <= second_order:
                        new_codons.append(new_codon[1])
                        codon = new_codon[1]
                        current_score = float(codon_to_freqs[codon])
                        value += (optimal_score - current_score)
                    elif second_order < n <= third_order: 
                        new_codons.append(new_codon[2])
                        codon = new_codon[2]
                        current_score = float(codon_to_freqs[codon])
                        value += (optimal_score - current_score)
                    elif third_order < n <= fourth_order:
                        new_codons.append(new_codon[3])
                        codon = new_codon[3]
                        current_score = float(codon_to_freqs[codon])
                        value += (optimal_score - current_score)
                    elif fourth_order < n <= fifth_order:
                        new_codons.append(new_codon[4])
                        codon = new_codon[4]
                        current_score = float(codon_to_freqs[codon])
                        value += (optimal_score - current_score)
                    elif fifth_order < n <= 1:
                        new_codons.append(new_codon[5])
                        codon = new_codon[5]
                        current_score = float(codon_to_freqs[codon])
                        value += (optimal_score - current_score)
        value_list.append(value) #Going to outside list to use for Z-score
        #print(value)
     
        outfile.write('Number Used:')         
        outfile.write('\t')
        outfile.write(str(n))
        outfile.write('\n')
        outfile.write('New Sequence:')
        outfile.write('\n')
        outfile.write(str(new_codons))
        outfile.write('\n')
        outfile.write('Psuedo Score Obtained:')
        outfile.write('\t')
        outfile.write('{:.4f}'.format(value))
        outfile.write('\n')
        outfile.write('\n')
    z_score = get_z_score(value_list, original_score)
    outfile.write('Original Score:')
    outfile.write('\t')
    outfile.write(str(original_score))
    outfile.write('\n')
    outfile.write('Z-score:')
    outfile.write('\t')
    outfile.write(str(z_score))
        
file.close()
file2.close()
outfile.close()