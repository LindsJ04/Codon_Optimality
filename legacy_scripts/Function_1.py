#Function: Creating two dictionaries with codons associated with either their freqs or AA
def creating_codon_dicts(file2, dict_name_AA, dict_name_freq, AA_codon_dict, AA_freq_dict,AA_optimal_dict): #File that the data is drawn from, codon to amino acid dictionary name(creating a dictionary), codon to frequency dictionary name (You are creating these dictionaries) 
    #Cannot add these dictionaries in here, will return nothing outside this whole definition
    for line in file2: #Goes through the file line by line
        codon = line[0:3] #Pulls out the first 3 indexes which make up the codon
        AA = line[4] #Pulls out the Amino Acid on the same line as the codon
        freqs = line[6:-1] #Pulls out the frequency number, -1 gets rid of the new line symbol at the end of the frequency line
        
        dict_name_AA[codon] = AA #Associates the codon (key) with its correlating AA (value)
    
        dict_name_freq[codon] = freqs #Associates the codon (key) with its correlating frequency (value)
         
        AA_codon_dict[AA] = [] #Just putting the keys in the dictionary first
    #You need this for loop to occur, without it and inserting keys, the dictionary will just stay empty
    for values in dict_name_AA.values():#AA dictionary with list of codons for values
        AA_codon_dict[values] = [] #Just putting the keys in the dictionary first 
        AA_freq_dict[values] = [] #Putting the keys in the dictionary first 
    
    for keys in dict_name_AA.keys():#AA to codon dictionary
        for values in AA_codon_dict.keys():
            if dict_name_AA[keys] == values:
                AA_codon_dict[values].append(keys) #Putting the AA with the codon, creating lists 
                
    for values in AA_codon_dict.keys():
        for codons in AA_codon_dict[values]: #creating AA as the keys and then frequency list as the values
            freq = dict_name_freq[codons]
            AA_freq_dict[values].append(freq)
        
       
    #Has to be a separate for loop because we need to use the dictionaries that are completed first
    for optimal in AA_codon_dict.keys():#Dictionary that has AA as key, and then associated highest freq with its correlating codon
        highest = max(AA_freq_dict[optimal])
        AA_optimal_freq_dict[optimal] = highest
        for codon in AA_codon_dict[optimal]:
            if dict_name_freq[codon] == highest:
                AA_optimal_dict[optimal] = [codon,highest]
                
    
                
    return(dict_name_AA) #returns codon-AA dictionary
    return(dict_name_freq) #returns codon-freq dictionary
    return(AA_codon_dict) #returns list of codon associated with amino acid
    return(AA_freq_dict) #Dictionary with AA as key, and it's frequencies as values
    return(AA_optimal_dict) #Containing the optimal codons and values for each amino acid 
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

#Function: Find the ranges between the codons for each AA
def ranges_between_codons(AA_freq_dict, AA_codon_dict, AA_ranges_dict):
    for keys in AA_freq_dict.keys():
        codon_set = AA_freq_dict[keys]
        if len(codon_set) == 1:
            set_0 = 1
            AA_ranges_dict[keys] = set_0
            #print(keys)
            #print(AA_codon_dict[keys])
            #print(set_0)
            #print('\n')
        
        if len(codon_set) == 2:
            set_1 = float(codon_set[0])
            AA_ranges_dict[keys] = [set_1, 1]
            #print(keys)
            #print(AA_codon_dict[keys])
            #print(set_1, '|', '1')
            #print('\n')
            
        elif len(codon_set) == 3:
            set_2 = float(codon_set[0])
            set_3 = (float(codon_set[1]) + set_2)
            AA_ranges_dict[keys] = [set_2, set_3, 1]
            #print(keys)
            #print(AA_codon_dict[keys])
            #print(set_2, '|', set_3, '|', '1')
            #print('\n')
            
        elif len(codon_set) == 4:
            set_4 = float(codon_set[0])
            set_5 = float(codon_set[1]) + set_4
            set_6 = float(codon_set[2]) + set_5
            AA_ranges_dict[keys] = [set_4, set_5, set_6, 1]
            #print(keys)
            #print(AA_codon_dict[keys])
            #print(set_4, '|', set_5, '|', set_6, '|', '1')
            #print('\n')
            
        elif len(codon_set) == 6:
            set_7 = float(codon_set[0])
            set_8 = (float(codon_set[1]) + set_7)
            set_9 = (float(codon_set[2]) + set_8)
            set_10 = (float(codon_set[3]) + set_9)
            set_11 = (float(codon_set[4]) + set_10)
            AA_ranges_dict[keys] = [set_7, set_8, set_9, set_10, set_11, 1]
            #print(keys)
            #print(AA_codon_dict[keys])
            #print(set_7, '|', set_8, '|', set_9, '|', set_10, '|', set_11, '|', '1')
            #print('\n')
            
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

#Function: To create new sequences based on ranges
import random
def creating_new_sequences(translated_dict,AA_ranges_dict,AA_codon_dict, AA_optimal_freq_dict, AA_freq_dict):
    n = random.random()
    new_codons = []
    value = 0 
    for c in translated_dict['NM_000014     ']:
        codon_list = AA_codon_dict[c]
        ranges = AA_ranges_dict[c] #list of the ranges of numbers
        freqs = AA_freq_dict[c]
        trans_AA = len(AA_ranges_dict[c]) #the length of the list of numbers
        optimal = AA_optimal_freq_dict[c]
        optimal_score = float(optimal[1])
        if trans_AA == 1:
            if c == 'M':
                new_codons.append('ATG')
                value += 0   
            elif c == 'W':
                new_codons.append('TGG')
                value += 0
        
        elif trans_AA == 2:
            if 0 <= n <= ranges[0]:
                new_codons.append(codon_list[0])
                value += optimal_score - float(freqs[0])
            else:
                new_codons.append(codon_list[1])
                value += optimal_score - float(freqs[1])
            
        elif trans_AA == 3:
            if 0 <= n <= ranges[0]:
                new_codons.append(codon_list[0])
                value += optimal_score - float(freqs[0])
            elif ranges[0] < n <= ranges[1]:
                new_codons.append(codon_list[1])
                value += optimal_score - float(freqs[1])
            else:
                new_codons.append(codon_list[2])
                value += optimal_score - float(freqs[2])
                
        
    

"""************************************************************************************************************"""    

file = open('ID_sequences.txt', 'r') #Sequence file opened and read
file2 = open('Codon_frequencies.txt','r') #Codon file opened and read
outfile = open('New_alternative_results.txt', 'w') #Writing output file with results

codon_AA_dict = {}
codon_freq_dict = {}
AA_codon_dict = {}
AA_freq_dict = {}
AA_optimal_freq_dict = {}
codons = creating_codon_dicts(file2, codon_AA_dict, codon_freq_dict, AA_codon_dict, AA_freq_dict, AA_optimal_freq_dict) 

ID_to_seq = {}
display = creating_seq_dict(file, ID_to_seq)
 
sequences_dict = {}
translation = translate_codon_to_amino(ID_to_seq,codon_AA_dict,sequences_dict)

AA_ranges_dict = {}
ranges = ranges_between_codons(AA_freq_dict,AA_codon_dict, AA_ranges_dict)

creating_new_sequences(sequences_dict,AA_ranges_dict)
