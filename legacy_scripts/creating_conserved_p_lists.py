import pandas as pd

#lc = least conserved
lc = pd.read_csv('G3_vs_G1_Pvalues.txt', sep='\s{1,}')
lc.columns = ['Codons','Amino Acids','Difference in Groups','P-Values']

lc_codons = lc['Codons'].to_list()
lc_aa = lc['Amino Acids'].to_list()
lc_p_values = lc['P-Values'].to_list()

#mc = medium conserved
mc = pd.read_csv('G4_vs_G1_Pvalues.txt', sep='\s{1,}')
mc.columns = ['Codons','Amino Acids','Difference in Groups','P-Values']

mc_p_values = mc['P-Values'].to_list()

#hc = highest conserved
hc = pd.read_csv('G4_vs_G3_Pvalues.txt', sep='\s{1,}')
hc.columns = ['Codons','Amino Acids','Difference in Groups','P-Values']

hc_p_values = hc['P-Values'].to_list()

codon_aa = dict(zip(lc_codons,lc_aa))

#Most conserved across three groups
most_conserved = []

#Conserved across hc and mc groups, but not lc.
conserved_hc_and_mc = []

#Conserved across hc and lc groups, but not mc.
conserved_hc_and_lc = []

#only hc conserved
conserved_hc = []

#Conserved across mc and lc groups, but not hc.
conserved_mc_and_lc = []

#only mc conserved
conserved_mc = []

#only lc conserved
conserved_lc = []

#Not a single significant p-value across 3 groups. 
not_conserved = []

#Creating a list of p-values of importantce 
for important in range(len(hc_p_values)):
    if hc_p_values[important] <= 0.05 and mc_p_values[important] <= 0.05 and lc_p_values[important] <= 0.05:
        most_conserved.append(lc_codons[important])
        
    elif hc_p_values[important] <= 0.05 and mc_p_values[important] <= 0.05 and lc_p_values[important] > 0.05:
        conserved_hc_and_mc.append(lc_codons[important])
        
    elif hc_p_values[important] <= 0.05 and mc_p_values[important] > 0.05 and lc_p_values[important] <= 0.05:
        conserved_hc_and_lc.append(lc_codons[important])
        
    elif hc_p_values[important] <= 0.05 and mc_p_values[important] > 0.05 and lc_p_values[important] > 0.05:
        conserved_hc.append(lc_codons[important])
        
    elif hc_p_values[important] > 0.05 and mc_p_values[important] <= 0.05 and lc_p_values[important] <= 0.05: 
        conserved_mc_and_lc.append(lc_codons[important])
        
    elif hc_p_values[important] > 0.05 and mc_p_values[important] <= 0.05 and lc_p_values[important] > 0.05:
        conserved_mc.append(lc_codons[important])
        
    elif hc_p_values[important] > 0.05 and mc_p_values[important] > 0.05 and lc_p_values[important] <= 0.05:
        conserved_lc.append(lc_codons[important])
        
    elif hc_p_values[important] > 0.05 and mc_p_values[important] > 0.05 and lc_p_values[important] > 0.05:
        not_conserved.append(lc_codons[important])
        
outfile = open('List_for_p_value_significance.txt','w')

outfile.write('These are the codons that have a significance across the three groups: \n')

for most in range(len(most_conserved)):
    outfile.write(str(most_conserved[most]))
    outfile.write('\n')
    
outfile.write('\n')

outfile.write('These are the codons that have the most significance in the difference in both G4 vs G3 and G4 vs G1: \n')
for hc in range(len(conserved_hc_and_mc)):
    outfile.write(str(conserved_hc_and_mc[hc]))
    outfile.write('\n')
    
outfile.write('\n')

outfile.write('These are the codons that have the most significane in the difference in both G4 vs G3 and G3 vs G1: \n')
for lc in range(len(conserved_hc_and_lc)):
    outfile.write(str(conserved_hc_and_lc[lc]))
    outfile.write('\n')
    
outfile.write('\n')

outfile.write('These are the codons that have the most significane in the difference in G4 vs G3 alone: \n')
for single in range(len(conserved_hc)):
    outfile.write(str(conserved_hc[single]))
    outfile.write('\n')
    
outfile.write('\n')

outfile.write('These are the codons that have the most significane in the difference in both G4 vs G1 and G3 vs G1: \n')
for mc in range(len(conserved_mc_and_lc)):
    outfile.write(str(conserved_mc_and_lc[mc]))
    outfile.write('\n')
    
outfile.write('\n')

outfile.write('These are the codons that have the most significane in the difference in G4 vs G1 alone: \n')
for medium in range(len(conserved_mc)):
    outfile.write(str(conserved_mc[medium]))
    outfile.write('\n')
    
outfile.write('\n')

outfile.write('These are the codons that have the most significane in the difference in G3 vs G1 alone: \n')
for lowest in range(len(conserved_lc)):
    outfile.write(str(conserved_lc[lowest]))
    outfile.write('\n')
    
outfile.write('\n')

outfile.close()