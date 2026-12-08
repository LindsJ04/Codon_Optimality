import math
import random
#Function: Creating two dictionaries with codons associated with either their freqs or AA
def creating_codon_dicts(file2, dict_name_AA, dict_name_freq, AA_codon_dict, AA_freq_dict,AA_optimal_dict, AA_range_dict): #File that the data is drawn from, codon to amino acid dictionary name(creating a dictionary), codon to frequency dictionary name (You are creating these dictionaries) 
    #Cannot add these dictionaries in here, will return nothing outside this whole definition
    for line in file2: #Goes through the file line by line
        codon = line[0:3] #Pulls out the first 3 indexes which make up the codon
        AA = line[4] #Pulls out the Amino Acid on the same line as the codon
        freqs = float(line[6:-1]) #Pulls out the frequency number, -1 gets rid of the new line symbol at the end of the frequency line
        freqs = freqs * 10000
        dict_name_AA[codon] = AA #Associates the codon (key) with its correlating AA (value)
    
        dict_name_freq[codon] = freqs #Associates the codon (key) with its correlating frequency (value)
         
        AA_codon_dict[AA] = [] #Just putting the keys in the dictionary first
        AA_freq_dict[AA] = [] #Putting the keys in the dictionary first
        
        AA_optimal_dict[AA] = [codon, freqs]
        AA_range_dict[AA] = [0]
    
    for keys in dict_name_AA.keys():#AA to codon dictionary
        AA = dict_name_AA[keys]
        freq = dict_name_freq[keys]
        AA_codon_dict[AA].append(keys)
        AA_freq_dict[AA].append(freq)
        cum_freq = freq + AA_range_dict[AA][-1];
        AA_range_dict[AA].append(cum_freq);
        if freq > AA_optimal_dict[AA][1]:  # find the highest frequency
    	    AA_optimal_dict[AA]=[keys, freq];

    return(dict_name_AA) #returns codon-AA dictionary
    return(dict_name_freq) #returns codon-freq dictionary
    return(AA_codon_dict) #returns list of codon associated with amino acid
    return(AA_freq_dict) #Dictionary with AA as key, and it's frequencies as values
    return(AA_optimal_dict) #Containing the optimal codons and values for each amino acid
    return(AA_range_dict) 
    #Placement of return function does matter, wherever return is will end the definition

#Function: To create a dictionary with ID's associated with their sequences
def creating_seq_dict(file, seq_dict): #File associated with sequences and IDs, and the new name of the sequence dictionary that you are creating
    for sequence in file: #Goes through the file line by line
        if 'NM_' in sequence: #Searches for the beginning of the sequence ID
            ID = sequence[:-1] #-1 gets rid of the create new line ('\n') at the end of the ID
            
        elif 'A' in sequence: #Uses this to search for the sequence lines
            seq = sequence[:-1] #-1 gets rid of the new line character ('\n) at the end of the sequence
        
            seq_dict[ID] = seq #creates the dictionary with the ID as the key and the sequence as the value
    
    return(seq_dict) #return sequence dictionary
            
#Function: translates codons to amino acids
def translate_codon_to_amino(seq_dict,dict_name_AA, translated_dict): #Sequence dictionary that you are going to use, codon to AA dict, dict to hold translated sequences
    for sequence in seq_dict.keys(): #Uses key from dictionary 
        AA = [] #Holds onto each new amino acid to create AA sequence
        seq = seq_dict[sequence] #uses key from dictionary to call associated codon sequence 
        for i in range(0, len(seq),3): #starts at 0, then grabs every 3 number
            present_codons = seq[i:i+3] #cuts string into every 3 nucleotides, our codons
            AA.append(dict_name_AA[present_codons]) #translates our codons into amino acids and then adds them to the AA list, creating the peptide
        
        translated_dict[sequence] = AA
    return(translated_dict) #will return our final peptide


def creating_new_sequences(AA_codon_dict, AA_range_dict, AA_freq_dict, bin_list, translated_dict, AA_optimal_freq_dict,seqID):
    for AA in translated_dict[seqID]:
        rn = random.randint(0,9999)
        codon_list = AA_codon_dict[AA]
        range_list = AA_range_dict[AA]
        
        for i in range(0,len(codon_list)):
            if range_list[i] <= rn <= range_list[i+1]:
                bin_list.append(codon_list[i])
                break 
            else:
                continue    
            
    #print(rn)
    return(bin_list)
    

def double_check_translation(bin_list, dict_name_AA, second_AA_list):
    for i in bin_list:
        second_AA_list.append(dict_name_AA[i])
    return(second_AA_list)

def compare_two_AA_seq(translated_dict, second_AA_list):
    current_sequence = translated_dict['NM_000015     ']
    for i in range(0,len(current_sequence)):
        if current_sequence[i] != second_AA_list[i]:
            #print(i)
            break
        
def get_score(bin_list, dict_name_freq, translated_dict, AA_optimal_freq_dict,seqID):
    sequence = translated_dict[seqID]
    score = 0.0
    for i in range(0,len(sequence)):
        AA = sequence[i]
        current_value = dict_name_freq[bin_list[i]]
        optimal = AA_optimal_freq_dict[AA][1]
        score += optimal - current_value
        #print(score)
    return(score)

def original_score(dict_name_freq,ID_to_seq, AA_optimal_freq_dict, translated_dict,seqID):
    original_seq = ID_to_seq[seqID]
    trans_seq = translated_dict[seqID]
    score = 0.0
    current_seq = []
    for i in range(0,len(original_seq),3):
        current_seq.append(original_seq[i:i+3])
        
    for i in range(0,len(trans_seq)):
        AA = trans_seq[i]
        current_value = dict_name_freq[current_seq[i]]
        optimal = AA_optimal_freq_dict[AA][1]
        score += optimal - current_value
        
    return(score)
def get_z_score(scores_list, original_score):
    total_value = sum(scores_list)
    mean = total_value/(len(scores_list))
    top_sd = 0
    for i in scores_list:
        answer = ((i-mean)**2)
        top_sd += answer
        
    sum_score = top_sd/(len(scores_list)-1)    
    sd = math.sqrt(sum_score)
    z_score = (original_score - mean)/sd
    return(z_score)
"""************************************************************************************************************"""    

file = open('ID_sequences.txt', 'r') #Sequence file opened and read
file2 = open('Codon_frequencies.txt','r') #Codon file opened and read
outname = open('Test_human_scores','w') #Writing output file with results


codon_AA_dict = {}
codon_freq_dict = {}
AA_codon_dict = {}
AA_freq_dict = {}
AA_optimal_freq_dict = {}
AA_range_dict = {}
codons = creating_codon_dicts(file2, codon_AA_dict, codon_freq_dict, AA_codon_dict, AA_freq_dict, AA_optimal_freq_dict, AA_range_dict) 

ID_to_seq = {}
display = creating_seq_dict(file, ID_to_seq)
 
sequences_dict = {}
translation = translate_codon_to_amino(ID_to_seq,codon_AA_dict,sequences_dict)

bin_list = []
 
#ranges = creating_new_sequences(AA_codon_dict,AA_range_dict, AA_freq_dict, bin_list, sequences_dict, AA_optimal_freq_dict)
#print(bin_list)
#second_AA_list = []
#double_check_translation(bin_list, codon_AA_dict, second_AA_list)

#compare_two_AA_seq(sequences_dict, second_AA_list)

z_score_dict = {}
#Need to have the scores run for one sequence, then be deleted
#z-scores will keep changing so need to put those in a dictionary with the seqID as the key
#for seqID in sequences_dict.keys():
    
seq_scores = {}
#seq_list = []
#score_list = []
ID_score_dict = {}
z_score_dict = {}

for seqID in sequences_dict.keys():
#seqID = 'NM_024690'
    score_list = [] 
    for i in range(1):
            bin_list = []
            creating_new_sequences(AA_codon_dict,AA_range_dict, AA_freq_dict, bin_list, sequences_dict, AA_optimal_freq_dict,seqID)
            score = get_score(bin_list, codon_freq_dict, sequences_dict, AA_optimal_freq_dict,seqID)
            #seq_scores[str(bin_list)] = score
            #seq_list.append(bin_list)
            score_list.append(score)
    
    current_score = original_score(codon_freq_dict,ID_to_seq,AA_optimal_freq_dict,sequences_dict,seqID)
    z_score = get_z_score(score_list,current_score)
    z_score_dict[seqID] = z_score
#z_score_list = []
#for current_score in score_list:
    #z_score = get_z_score(score_list,current_score)
    #z_score_list.append(z_score)
#z_score_dict[seqID] = z_score
#ID_score_dict[seqID] = current_score
    
sorted_scores = sorted(z_score_dict.values())
sorted_alt_seq = {}

for sort in sorted_scores:
    for name in z_score_dict.keys():
        if z_score_dict[name] == sort:
            sorted_alt_seq[name] = sort  
          
for score in sorted_alt_seq.keys():
    #outname.writelines(str(score))
    #outname.write('\t')
    outname.write('{:.4f}'.format(sorted_alt_seq[score]))
    outname.write('\n')
    #outname.write('\n')

"""sorted_current_scores = sorted(ID_score_dict.values())
sorted_ID_scores = {}
for sort in sorted_current_scores:
    for ID in ID_score_dict.keys():
        if ID_score_dict[ID] == sort:
            sorted_ID_scores[ID] = sort"""
    
"""for current in sorted_ID_scores.keys():
    #outname.writelines(str(current))
    #outname.write('\t')
    outname.write('{:.4f}'.format(sorted_ID_scores[current]))
    outname.write('\n')
    #outname.write('\n')"""

"""for scores in sorted(z_score_list):
    outname.write('{:.4f}'.format(scores))
    outname.write('\n')"""
    
"""outname.write('Original Score:')
outname.write('\t')
outname.write(str(current_score))
outname.write('\n')
outname.write('Z-score:')
outname.write('\t')
outname.write(str(z_score))"""


outname.close()