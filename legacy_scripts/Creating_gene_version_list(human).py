
#Creating a function that will create a list based on NP_ for comparison
def creating_accession_list(file,outfile):
    for line in file:
        if'CDS' in line[0:12]:
            for line in file:
                if'NP_' in line[34:37]:
                    outfile.write(line[34:-2])
                    outfile.write('\n')
                if 'ORIGIN' in line[0:12]:
                    break
        #for line in file:
            #if 'gene' in line[21:26]:
                #print(line)
    outfile.close()
#One problem with this function is that it is so restricted
#that you could miss a protein ID if it does not fit these constraints.
#These constraints were made because sometimes NP_ would show up in sentences 
#that fit the original constraint of line[34:], which we didn't need messing 
#up the list. Another way would be to create a list instead and double check 
#that all in the line[0:3] is only 'NP_'.    
'*****************************************************************************'

file = open('GRCh38_latest_rna.gbff', 'r')
outfile = open('Human_gene_version_list.txt','w')

creating_accession_list(file,outfile)#human list

