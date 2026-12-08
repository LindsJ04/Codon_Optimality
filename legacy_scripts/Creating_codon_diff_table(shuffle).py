def comparing_two_freqs(file_name,file_name2,diff_list):
    first_file = open(file_name,'r')
    second_file = open(file_name2,'r')
    first_freq = []
    second_freq = []
        
    for line in first_file:
        first_freq.append(line[6:-1])
                
    for difference in second_file:
        second_freq.append(difference[6:-1])
        
    for i in range(len(first_freq)):
        #first = first_freq[i]
        #second = second_freq[i]
        diff = float(second_freq[i]) - float(first_freq[i])
        diff_list.append(diff)
        
    #return(diff_listt)
        
def codon_and_amino_list(file_name,codon_list,amino_list):
    first_file = open(file_name,'r')
    for line in first_file:
        codon_list.append(line[0:3])
        amino_list.append(line[4])

'*****************************************************************************'

codon_list = []
amino_list = []
codon_and_amino_list('shuffling_sequences_G1.1.G3_G1.txt',codon_list,amino_list)
 
diff_list_1 = []
comparing_two_freqs('shuffling_sequences_G1.1.G3_G1.txt', 'shuffling_sequences_G3.1.G3_G1.txt', diff_list_1)
 
diff_list_2 = []
comparing_two_freqs('shuffling_sequences_G1.2.G3_G1.txt', 'shuffling_sequences_G3.2.G3_G1.txt', diff_list_2)
   
diff_list_3 = []
comparing_two_freqs('shuffling_sequences_G1.3.G3_G1.txt', 'shuffling_sequences_G3.3.G3_G1.txt', diff_list_3)

diff_list_4 = []
comparing_two_freqs('shuffling_sequences_G1.4.G3_G1.txt', 'shuffling_sequences_G3.4.G3_G1.txt', diff_list_4)

diff_list_5 = []
comparing_two_freqs('shuffling_sequences_G1.5.G3_G1.txt', 'shuffling_sequences_G3.5.G3_G1.txt', diff_list_5)

diff_list_6 = []
comparing_two_freqs('shuffling_sequences_G1.6.G3_G1.txt', 'shuffling_sequences_G3.6.G3_G1.txt', diff_list_6)

diff_list_7 = []
comparing_two_freqs('shuffling_sequences_G1.7.G3_G1.txt', 'shuffling_sequences_G3.7.G3_G1.txt', diff_list_7)

diff_list_8 = []
comparing_two_freqs('shuffling_sequences_G1.8.G3_G1.txt', 'shuffling_sequences_G3.8.G3_G1.txt', diff_list_8)

diff_list_9 = []
comparing_two_freqs('shuffling_sequences_G1.9.G3_G1.txt', 'shuffling_sequences_G3.9.G3_G1.txt', diff_list_9)

diff_list_10 = []
comparing_two_freqs('shuffling_sequences_G1.10.G3_G1.txt', 'shuffling_sequences_G3.10.G3_G1.txt', diff_list_10)


outfile = open('G3_vs_G1_codon_average(shuffling).txt','w')

for header in range(12):
    outfile.write('-')
    outfile.write('\t')
outfile.write('\n')

for ave in range(len(diff_list_1)):
    outfile.write(str(codon_list[ave]))
    outfile.write('\t')
    outfile.write(str(amino_list[ave]))
    outfile.write('\t')
    outfile.write(str(diff_list_1[ave]))
    outfile.write('\t')
    outfile.write(str(diff_list_2[ave]))
    outfile.write('\t')
    outfile.write(str(diff_list_3[ave]))
    outfile.write('\t')
    outfile.write(str(diff_list_4[ave]))
    outfile.write('\t')
    outfile.write(str(diff_list_5[ave]))
    outfile.write('\t')
    outfile.write(str(diff_list_6[ave]))
    outfile.write('\t')
    outfile.write(str(diff_list_7[ave]))
    outfile.write('\t')
    outfile.write(str(diff_list_8[ave]))
    outfile.write('\t')
    outfile.write(str(diff_list_9[ave]))
    outfile.write('\t')
    outfile.write(str(diff_list_10[ave]))
    outfile.write('\n')
    
outfile.close()

'*****************************************************************************'

original_codon = []
original_amino = []
codon_and_amino_list('G1_codon_bias_table.txt',original_codon,original_amino)

original_diff = []
comparing_two_freqs('G1_codon_bias_table.txt','G3_codon_bias_table.txt', original_diff)

outfile2 = open('G3_vs_G1_codon_average(original).txt','w')

for header in range(3):
    outfile2.write('-')
    outfile2.write('\t')
outfile2.write('\n')

for ave in range(len(original_diff)):
    outfile2.write(str(original_codon[ave]))
    outfile2.write('\t')
    outfile2.write(str(original_amino[ave]))
    outfile2.write('\t')
    outfile2.write(str(original_diff[ave])) 
    outfile2.write('\n')
    
outfile2.close()