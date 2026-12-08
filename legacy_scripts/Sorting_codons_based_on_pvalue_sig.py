import pandas as pd

#lc = least conserved
lc = pd.read_csv('G3_vs_G1_Pvalues.txt', sep='\s{1,}')
lc.columns = ['Codons','Amino Acids','Differences','P-Values']

lc_codons = lc['Codons'].to_list()
lc_aa = lc['Amino Acids'].to_list()
lc_differences = lc['Differences'].to_list()
lc_p_values = lc['P-Values'].to_list()
G3vsG1_codon_pvalue = dict(zip(lc_codons,lc_p_values))
G3vsG1_codon_diff = dict(zip(lc_codons,lc_differences))

#mc = medium conserved
mc = pd.read_csv('G4_vs_G1_Pvalues.txt', sep='\s{1,}')
mc.columns = ['Codons','Amino Acids','Differences','P-Values']

mc_codons = mc['Codons'].to_list()
mc_differences = mc['Differences'].to_list()
mc_p_values = mc['P-Values'].to_list()
G4vsG1_codon_pvalue = dict(zip(mc_codons,mc_p_values))
G4vsG1_codon_diff = dict(zip(mc_codons,mc_differences))

#hc = highest conserved
hc = pd.read_csv('G4_vs_G3_Pvalues.txt', sep='\s{1,}')
hc.columns = ['Codons','Amino Acids','Differences','P-Values']

hc_codons = mc['Codons'].to_list()
hc_differences = hc['Differences'].to_list()
hc_p_values = hc['P-Values'].to_list()
G4vsG3_codon_pvalue = dict(zip(hc_codons,hc_p_values))
G4vsG3_codon_diff = dict(zip(hc_codons,hc_differences))

codon_aa = dict(zip(lc_codons,lc_aa))

def sorting_codons_by_diff(dict_codons_pvalue,dict_codons_diff,codon_increasing_dict,codon_decreasing_dict,codon_neutral_dict,not_significant):
    p_value = 0.05/64
    for sig in dict_codons_pvalue.keys():
        if dict_codons_pvalue[sig] <= p_value:
            if dict_codons_diff[sig] > 0:
                codon_increasing_dict[sig] = dict_codons_diff[sig]
            elif dict_codons_diff[sig] == 0:
                codon_neutral_dict[sig] = dict_codons_diff[sig]
            elif dict_codons_diff[sig] < 0:
                codon_decreasing_dict[sig] = dict_codons_diff[sig]
        elif dict_codons_pvalue[sig] > p_value:
            not_significant[sig] = dict_codons_pvalue[sig] 

def creating_outfile(outfile,increasing_dict,decreasing_dict,neutral_dict,notsignificant_dict):
    outfile.write('These codons are increasing:')
    outfile.write('\n')
    for increase in increasing_dict.keys():
        outfile.write(str(increase))
        outfile.write('\t')
        outfile.write(str(increasing_dict[increase]))
        outfile.write('\n')
      
    outfile.write('\n')
    outfile.write('These codons are decreasing:')
    outfile.write('\n')
    for decrease in decreasing_dict.keys():
        outfile.write(str(decrease))
        outfile.write('\t')
        outfile.write(str(decreasing_dict[decrease]))
        outfile.write('\n')
        
    outfile.write('\n')
    outfile.write('These codons are neutral:')
    outfile.write('\n')
    for neutral in neutral_dict.keys():
        outfile.write(str(neutral))
        outfile.write('\t')
        outfile.write(str(neutral_dict[neutral]))
        outfile.write('\n')
        
    outfile.write('\n')
    outfile.write('These codons are not significant:')
    outfile.write('\n')
    for nonsig in notsignificant_dict.keys():
        outfile.write(str(nonsig))
        outfile.write('\t')
        outfile.write(str(notsignificant_dict[nonsig]))
        outfile.write('\n')
    
'''*************************************************************************'''
#Sorting of G3 vs G1 codons based on p-value and difference.
G3vsG1_increasing = {}
G3vsG1_decreasing = {}
G3vsG1_neutral = {}
G3vsG1_notsignificant = {}


#Sorting of G4 vs G1 codons based on p-value and difference.
G4vsG1_increasing = {}
G4vsG1_decreasing = {}
G4vsG1_neutral = {}
G4vsG1_notsignificant = {}

#Sorting of G4 vs G3 codons based on p-value and difference.
G4vsG3_increasing = {}
G4vsG3_decreasing = {}
G4vsG3_neutral = {}
G4vsG3_notsignificant = {}

sorting_codons_by_diff(G3vsG1_codon_pvalue,G3vsG1_codon_diff,G3vsG1_increasing,G3vsG1_decreasing,G3vsG1_neutral,G3vsG1_notsignificant)

sorting_codons_by_diff(G4vsG1_codon_pvalue,G4vsG1_codon_diff,G4vsG1_increasing,G4vsG1_decreasing,G4vsG1_neutral,G4vsG1_notsignificant)

sorting_codons_by_diff(G4vsG3_codon_pvalue,G4vsG3_codon_diff,G4vsG3_increasing,G4vsG3_decreasing,G4vsG3_neutral,G4vsG3_notsignificant)


outfile = open('Increasing_and_decreasing_diff_of_codons_in_G3vsG1.txt','w')
creating_outfile(outfile,G3vsG1_increasing,G3vsG1_decreasing,G3vsG1_neutral,G3vsG1_notsignificant)

outfile2 = open('Increasing_and_decreasing_diff_of_codons_in_G4vsG1.txt','w') 
creating_outfile(outfile2,G4vsG1_increasing,G4vsG1_decreasing,G4vsG1_neutral,G4vsG1_notsignificant)

outfile3 = open('Increasing_and_decreasing_diff_of_codons_in_G4vsG3.txt','w')
creating_outfile(outfile3,G4vsG3_increasing,G4vsG3_decreasing,G4vsG3_neutral,G4vsG3_notsignificant)
   
outfile.close()
outfile2.close()
outfile3.close()