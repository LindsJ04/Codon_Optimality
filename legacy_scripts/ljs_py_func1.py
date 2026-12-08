def creating_codon_dicts(file2, dict_name_AA, dict_name_freq, AA_codon_dict, AA_freq_dict,AA_optimal_dict): #File that the data is drawn from, codon to amino acid dictionary na
me(creating a dictionary), codon to frequency dictionary name (You are creating these dictionaries)
    #Cannot add these dictionaries in here, will return nothing outside this whole definition
    for line in file2: #Goes through the file line by line
        codon = line[0:3] #Pulls out the first 3 indexes which make up the codon
        AA = line[4] #Pulls out the Amino Acid on the same line as the codon
        freqs = line[6:-1] #Pulls out the frequency number, -1 gets rid of the new line symbol at the end of the frequency line

        dict_name_AA[codon] = AA #Associates the codon (key) with its correlating AA (value)

        dict_name_freq[codon] = freqs #Associates the codon (key) with its correlating frequency (value)

        AA_codon_dict[AA] = [] #Just putting the keys in the dictionary first
        AA_freq_dict[AA] = [] #Putting the keys in the dictionary first

	AA_optimal_dict[AA] = [codon, freq]; 
   	AA_range_dict[AA] = [0];
	

    #You need this for loop to occur, without it and inserting keys, the dictionary will just stay empty
#    for values in dict_name_AA.values():#AA dictionary with list of codons for values
#        AA_codon_dict[values] = [] #Just putting the keys in the dictionary first
#        AA_freq_dict[values] = [] #Putting the keys in the dictionary first
#
#	AA_optimal_dict[values] = ["-", 0]; 

    for keys in dict_name_AA.keys():#AA to codon dictionary
	AA = dict_name_AA[keys];
        freq = dict_name_freq[keys];
	AA_codon_dict[AA].append(keys);
	AA_freq_dict[AA].append(freq);
	cum_freq = freq + AA_range_dict[AA][-1];
	AA_range_dict[AA].append(cum_freq);
	if freq > AA_optimal_dict[AA][1]:  # find the highest frequency
	    AA_optimal_dict[AA]=[keys, freq];

#        for values in AA_codon_dict.keys():
#            if dict_name_AA[keys] == values:
#                AA_codon_dict[values].append(keys) #Putting the AA with the codon, creating lists
#
#    for values in AA_codon_dict.keys():
#        for codons in AA_codon_dict[values]: #creating AA as the keys and then frequency list as the values
#           freq = dict_name_freq[codons]
#            AA_freq_dict[values].append(freq)


    #Has to be a separate for loop because we need to use the dictionaries that are completed first
#    for optimal in AA_codon_dict.keys():#Dictionary that has AA as key, and then associated highest freq with its correlating codon
#        highest = max(AA_freq_dict[optimal])
#        AA_optimal_freq_dict[optimal] = highest
#        for codon in AA_codon_dict[optimal]:
#            if dict_name_freq[codon] == highest:
#                AA_optimal_dict[optimal] = [codon,highest]



    return(dict_name_AA) #returns codon-AA dictionary
    return(dict_name_freq) #returns codon-freq dictionary
    return(AA_codon_dict) #returns list of codon associated with amino acid
    return(AA_freq_dict) #Dictionary with AA as key, and it's frequencies as values
    return(AA_optimal_dict) #Containing the optimal codons and values for each amino acid
    #Placement of return function does matter, wherever return is will end the definition


AA1->codon_list: [c1, c2, c3, cn]
AA1->freq_list: [f1, f2, f3, fn]

AA1->bin_list=[]
AA1->bin_list[0]=0
for i=0; i<n; i++ :
    AA1->bin_list[i+1] = AA1->bin_list[i] + AA1->freq_list[i]

# 0...f1....(f1+f2)...(f1+f2+f3)....fff.....1
  0    1     2           3           k      n
                ^  => the 3rd codon, but the index is 2.
