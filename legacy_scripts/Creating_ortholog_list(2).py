import pandas as pd
df = pd.read_csv('G4_HDRM.v68.2.data', sep='\s{1,}')
df.columns = ['Gene Name','Irr','Irr','Human Protein ID','Fish Protein Id','Rat Protein ID','Mouse Protein ID','Human Accession','Fish Accession','Rat Accession','Mouse Accession']
#pd.set_option('display.max_columns', None)

#hf = pd.read_csv('Human_gene_version_list.txt', sep='\s{1,}')
#hf.columns = ['Human List']
#human_list = hf['Human List'].to_list()

#Turn column into list to be used
list_of_genes = df['Gene Name'].to_list()
human_protein_ID = df['Human Protein ID'].to_list()
human_accession = df['Human Accession'].to_list()

NP_and_NM_dict = {}

for protein in range(len(human_protein_ID)):
    key = human_protein_ID[protein]
    key = key[:-2]
    value = human_accession[protein]
    value = value[:-2]
    NP_and_NM_dict[key] = value

def comparing_proteins(file, ortho, checked):
    for protein in ortho:
        for similar in file:
            if protein[:-2] == similar:
                checked.append(protein[:-2])
                
    return(checked)
        
'*****************************************************************************'



#Comes from the code 'Creating_gene_version_list(human).py'
human_file = open('Human_gene_version_list.txt','r') 
outfile = open('Missing_proteins(NM_human_G4).txt','w')
current = open('Current_proteins(NM_human_G4).txt','w')

checked_proteins = []

human_proteins = []
for line in human_file:
    human_proteins.append(line[:-3])
 
comparing_proteins(human_proteins, human_protein_ID, checked_proteins)

missing_proteins = list(set(NP_and_NM_dict.keys()).difference(checked_proteins))




for missing in missing_proteins:
    outfile.write(str(NP_and_NM_dict[missing]))
    outfile.write('\n')
outfile.close()

for usable in checked_proteins:
    current.write(str(NP_and_NM_dict[usable]))
    current.write('\n')
current.close()

#gf = df.loc[:,['Accession Name','Gene']]

#gf.to_csv(r'Gene Info.txt', sep='\t', index=False, header=None)
