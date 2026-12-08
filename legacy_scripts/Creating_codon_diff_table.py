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
        diff = float(first_freq[i]) - float(second_freq[i])
        diff_list.append(abs(diff))
        
    #return(diff_listt)
        
def codon_and_amino_list(file_name,codon_list,amino_list):
    first_file = open(file_name,'r')
    for line in first_file:
        codon_list.append(line[0:3])
        amino_list.append(line[4])

'*****************************************************************************'

codon_list = []
amino_list = []
codon_and_amino_list('Bootstrapping_ortholog_codon_bias_table(1).txt',codon_list,amino_list)
 
diff_list_1 = []
comparing_two_freqs('Bootstrapping_ortholog_codon_bias_table(1).txt', 'Bootstrapping_nonortholog_codon_bias_table(1).txt', diff_list_1)
 
diff_list_2 = []
comparing_two_freqs('Bootstrapping_ortholog_codon_bias_table(2).txt', 'Bootstrapping_nonortholog_codon_bias_table(2).txt', diff_list_2)
   
diff_list_3 = []
comparing_two_freqs('Bootstrapping_ortholog_codon_bias_table(3).txt', 'Bootstrapping_nonortholog_codon_bias_table(3).txt', diff_list_3)

diff_list_4 = []
comparing_two_freqs('Bootstrapping_ortholog_codon_bias_table(4).txt', 'Bootstrapping_nonortholog_codon_bias_table(4).txt', diff_list_4)

diff_list_5 = []
comparing_two_freqs('Bootstrapping_ortholog_codon_bias_table(5).txt', 'Bootstrapping_nonortholog_codon_bias_table(5).txt', diff_list_5)

diff_list_6 = []
comparing_two_freqs('Bootstrapping_ortholog_codon_bias_table(6).txt', 'Bootstrapping_nonortholog_codon_bias_table(6).txt', diff_list_6)

diff_list_7 = []
comparing_two_freqs('Bootstrapping_ortholog_codon_bias_table(7).txt', 'Bootstrapping_nonortholog_codon_bias_table(7).txt', diff_list_7)

diff_list_8 = []
comparing_two_freqs('Bootstrapping_ortholog_codon_bias_table(8).txt', 'Bootstrapping_nonortholog_codon_bias_table(8).txt', diff_list_8)

diff_list_9 = []
comparing_two_freqs('Bootstrapping_ortholog_codon_bias_table(9).txt', 'Bootstrapping_nonortholog_codon_bias_table(9).txt', diff_list_9)

diff_list_10 = []
comparing_two_freqs('Bootstrapping_ortholog_codon_bias_table(10).txt', 'Bootstrapping_nonortholog_codon_bias_table(10).txt', diff_list_10)

mean_list = []
for freq in range(len(diff_list_1)):
    total = float(diff_list_1[freq]) + float(diff_list_2[freq]) + float(diff_list_3[freq]) + float(diff_list_4[freq]) + float(diff_list_5[freq]) + float(diff_list_6[freq]) + float(diff_list_7[freq]) + float(diff_list_8[freq]) + float(diff_list_9[freq]) + float(diff_list_10[freq])
    mean = (float(total)/10)
    mean_list.append(mean)

outfile = open('Non_ortho_vs_ortho_codon_average(bootstrap).txt','w')
for ave in range(len(mean_list)):
    outfile.write(str(codon_list[ave]))
    outfile.write('\t')
    outfile.write(str(amino_list[ave]))
    outfile.write('\t')
    outfile.write(str(mean_list[ave])) 
    outfile.write('\n')
    
outfile.close()

'*****************************************************************************'

original_codon = []
original_amino = []
codon_and_amino_list('Ortho_codon_bias_table.txt',original_codon,original_amino)

original_diff = []
comparing_two_freqs('Non_ortho_codon_bias_table.txt', 'Ortho_codon_bias_table.txt', original_diff)

outfile2 = open('Non_ortho_vs_ortho_codon_average(original).txt','w')
for ave in range(len(original_diff)):
    outfile2.write(str(original_codon[ave]))
    outfile2.write('\t')
    outfile2.write(str(original_amino[ave]))
    outfile2.write('\t')
    outfile2.write(str(original_diff[ave])) 
    outfile2.write('\n')
    
outfile2.close()