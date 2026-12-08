import pandas as pd
import statistics
import scipy.stats

df = pd.read_csv('G3_vs_G1_codon_average(shuffling).txt', sep='\s{1,}')
df.columns = ['Codon','Amino Acid','Shuffle 1','Shuffle 2','Shuffle 3','Shuffle 4','Shuffle 5','Shuffle 6','Shuffle 7','Shuffle 8','Shuffle 9','Shuffle 10']

codon_list = df['Codon'].to_list()
aa_list = df['Amino Acid'].to_list()
first_list = df['Shuffle 1'].to_list()
second_list = df['Shuffle 2'].to_list()
third_list = df['Shuffle 3'].to_list()
fourth_list = df['Shuffle 4'].to_list()
fifth_list = df['Shuffle 5'].to_list()
sixth_list = df['Shuffle 6'].to_list()
seventh_list = df['Shuffle 7'].to_list()
eighth_list = df['Shuffle 8'].to_list()
ninth_list = df['Shuffle 9'].to_list()
tenth_list = df['Shuffle 10'].to_list()

codon_aa = dict(zip(codon_list,aa_list))

codon_shuffle_dif = {}
for i in range(len(codon_list)):
    codon_shuffle_dif[codon_list[i]] = first_list[i],second_list[i],third_list[i],fourth_list[i],fifth_list[i],sixth_list[i],seventh_list[i],eighth_list[i],ninth_list[i],tenth_list[i]
 
codon_means = {}
codon_sd = {}    
for codon in range(len(codon_list)):
    codon_means[codon_list[codon]] = statistics.mean(codon_shuffle_dif[codon_list[codon]])
    codon_sd[codon_list[codon]] = statistics.pstdev(codon_shuffle_dif[codon_list[codon]])
    
original = pd.read_csv('G3_vs_G1_codon_average(original).txt', sep='\s{1,}')
original.columns = ['Codons','Amino Acid','Original Diff']
original_diff = original['Original Diff'].to_list()

z_score_list = {}
diff_list = {}
for z in range(len(original_diff)):
    if original_diff[z] == 0:
        pass
    else:
        z_score = (original_diff[z] - codon_means[codon_list[z]])/codon_sd[codon_list[z]]
        z_score_list[codon_list[z]] = z_score
        diff_list[codon_list[z]] = original_diff[z]

p_value_list = {}    
for p in z_score_list.keys():
    p_value = scipy.stats.norm.sf(abs(z_score_list[p]))*2
    p_value_list[p] = p_value
    
outPfile = open('G3_vs_G1_Pvalues.txt','w')
for header in range(4):
    outPfile.write('-')
    outPfile.write('\t')
outPfile.write('\n')

for value in p_value_list.keys():
    outPfile.write(value)
    outPfile.write('\t')
    outPfile.write(codon_aa[value])
    outPfile.write('\t')
    outPfile.write(str(diff_list[value]))
    outPfile.write('\t')
    outPfile.write(str(p_value_list[value]))
    outPfile.write('\n')
    
outPfile.close()

