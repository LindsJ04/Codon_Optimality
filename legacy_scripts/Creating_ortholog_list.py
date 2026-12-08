import pandas as pd
df = pd.read_csv('HMRDD_orth.gene', sep='\s{1,}')
df.columns = ['Length','Gene Name','Human','Mouse','Rat','Fish','Fly']
#pd.set_option('display.max_columns', None)

#hf = pd.read_csv('Human_gene_version_list.txt', sep='\s{1,}')
#hf.columns = ['Human List']
#human_list = hf['Human List'].to_list()

#Turn column into list to be used
list_of_genes = df['Gene Name'].to_list()
first_list = df['Human'].to_list()
second_list = df['Mouse'].to_list()
third_list = df['Rat'].to_list()
fourth_list = df['Fish'].to_list()
fifth_list = df['Fly'].to_list()

def comparing_proteins(file, ortho, checked):
    for protein in ortho:
        for similar in file:
            #print(protein)
            if protein[:-2] == similar:
                checked.append(protein)
                
    return(checked)
        
'*****************************************************************************'

human_file = open('Human_gene_version_list.txt','r')
outfile = open('Missing_proteins(human).txt','w')
current = open('Current_proteins(human).txt','w')

checked_proteins = []

human_proteins = []
for line in human_file:
    human_proteins.append(line[:-3])

comparing_proteins(human_proteins, first_list, checked_proteins)

missing_proteins = list(set(first_list).difference(checked_proteins))
for missing in missing_proteins:
    outfile.write(str(missing))
    outfile.write('\n')
outfile.close()

for usable in checked_proteins:
    current.write(str(usable))
    current.write('\n')
current.close()
#gf = df.loc[:,['Accession Name','Gene']]

#gf.to_csv(r'Gene Info.txt', sep='\t', index=False, header=None)
