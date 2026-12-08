import pandas as pd
df = pd.read_csv('Accession to Genes.txt', sep='\s{1,}')
df.columns = ['Length','Accession Name','Chromosome #','a','Start','Stop','Start','Stop','b','c','d','e','Gene','f','g','h']
#pd.set_option('display.max_columns', None)
#gf = df.loc[:,['Accession Name','Gene']]

#gf.to_csv(r'Gene Info.txt', sep='\t', index=False, header=None)

accession = df['Accession Name'].to_list()
gene = df['Gene'].to_list()

outfile = open('Gene Info.txt','w')

outfile.write('-')
outfile.write('\t')
outfile.write('-')
outfile.write('\n')

for assign in range(len(accession)):
    outfile.write(str(accession[assign]))
    outfile.write('\t')
    outfile.write(str(gene[assign]))
    outfile.write('\n')
    
outfile.close()