# -*- coding: utf-8 -*-
"""
Created on Thu Mar  4 17:00:24 2021

@author: lindsay
"""

from Bio import SeqIO
#answer = input('Would you like to create an output file? y/n \n')
filename = input("Input File name: \n")

for gb_record in SeqIO.parse(open(filename,'r'), 'genbank'):
    #Create lists to hold the information pulled from the text
    mRNA_list = []
    codon_list = []
    
    genome_record = SeqIO.read(filename, "genbank")
    for gb_feature in gb_record.features:
        if gb_feature.type == 'CDS':
            #Extracting the exact sequence that is translated 
            gene_sequence = gb_feature.extract(genome_record.seq)
            #Use table 1 since it is the standard table
            gene_translation = gene_sequence.translate(table=1)
            #print(gene_translation == gb_feature.qualifiers["translation"][0])
            #You start at 0, and put 3 at the end to make sure you skip every 3
            #print(len(gene_sequence))
            for i in range(0,len(gene_sequence),3):
                #Splicing the sequence to put it into the list for the amino acids 
                mRNA_val = gene_sequence[i:i+3]
                mRNA_list.append(mRNA_val)
            
            for i in range(0,len(gene_translation)):
                gene_val = gene_translation[i]
                codon_list.append(gene_val) 
            
            Acodon = 0
            Ccodon = 0
            Dcodon = 0
            Ecodon = 0
            Fcodon = 0
            Gcodon = 0
            Hcodon = 0
            Icodon = 0
            Kcodon = 0
            Lcodon = 0
            Mcodon = 0
            Ncodon = 0
            Pcodon = 0
            Qcodon = 0
            Rcodon = 0
            Scodon = 0
            Tcodon = 0
            Vcodon = 0
            Wcodon = 0
            Ycodon = 0
            for i in codon_list:
                if i == 'A':
                    Acodon += 1
                if i == 'C':
                    Ccodon += 1
                if i == 'D':
                    Dcodon += 1
                if i == 'E':
                    Ecodon += 1
                if i == 'F':
                    Fcodon += 1
                if i == 'G':
                    Gcodon += 1
                if i == 'H':
                    Hcodon += 1
                if i == 'I':
                    Icodon += 1
                if i == 'K':
                    Kcodon += 1
                if i == 'L':
                    Lcodon += 1
                if i == 'M':
                    Mcodon += 1
                if i == 'N':
                    Ncodon += 1
                if i == 'P':
                    Pcodon += 1
                if i == 'Q':
                    Qcodon += 1
                if i == 'R':
                    Rcodon += 1
                if i == 'S':
                    Scodon += 1
                if i == 'T':
                    Tcodon += 1
                if i == 'V':
                    Vcodon += 1
                if i == 'W':
                    Wcodon += 1 
                if i == 'Y':
                    Ycodon += 1
            Total_codon = (Acodon + Ccodon + Dcodon + Ecodon + Fcodon + Gcodon + Hcodon + Icodon + Kcodon + Lcodon + Mcodon + Ncodon + Pcodon + Qcodon + Rcodon + Scodon + Tcodon + Vcodon + Wcodon + Ycodon)
            #print(Total_codon)
            AAAcount = 0
            AACcount = 0
            AAGcount = 0
            AATcount = 0
            ACAcount = 0
            ACCcount = 0
            ACGcount = 0
            ACTcount = 0
            AGAcount = 0
            AGCcount = 0
            AGGcount = 0
            AGTcount = 0
            ATAcount = 0
            ATCcount = 0
            ATGcount = 0
            ATTcount = 0
            CAAcount = 0
            CACcount = 0
            CAGcount = 0
            CATcount = 0
            CCAcount = 0
            CCCcount = 0
            CCGcount = 0
            CCTcount = 0
            CGAcount = 0
            CGCcount = 0
            CGGcount = 0
            CGTcount = 0
            CTAcount = 0
            CTCcount = 0
            CTGcount = 0
            CTTcount = 0
            GAAcount = 0
            GACcount = 0
            GAGcount = 0
            GATcount = 0
            GCAcount = 0
            GCCcount = 0
            GCGcount = 0
            GCTcount = 0
            GGAcount = 0
            GGCcount = 0
            GGGcount = 0
            GGTcount = 0
            GTAcount = 0
            GTCcount = 0
            GTGcount = 0
            GTTcount = 0
            TAAcount = 0
            TACcount = 0
            TAGcount = 0
            TATcount = 0
            TCAcount = 0
            TCCcount = 0
            TCGcount = 0
            TCTcount = 0
            TGAcount = 0
            TGCcount = 0
            TGGcount = 0
            TGTcount = 0
            TTAcount = 0
            TTCcount = 0
            TTGcount = 0
            TTTcount = 0
            for i in mRNA_list:
                #for j in mRNA_list[i]:
                    if i == 'AAA':
                        AAAcount += 1
                    if i == 'AAC':
                        AACcount += 1
                    if i == 'AAG':
                        AAGcount += 1
                    if i == 'AAT':
                        AATcount += 1
                    if i == 'ACA':
                        ACAcount += 1
                    if i == 'ACC':
                        ACCcount += 1
                    if i == 'ACG':
                        ACGcount += 1
                    if i == 'ACT':
                        ACTcount += 1
                    if i == 'AGA':
                        AGAcount += 1
                    if i == 'AGC':
                        AGCcount += 1
                    if i == 'AGG':
                        AGGcount += 1
                    if i == 'AGT':
                        AGTcount += 1
                    if i == 'ATA':
                        ATAcount += 1
                    if i == 'ATC':
                        ATCcount += 1 
                    if i == 'ATG':
                        ATGcount += 1
                    if i == 'ATT':
                        ATTcount += 1
                    if i == 'CAA':
                        CAAcount += 1
                    if i == 'CAC':
                        CACcount += 1
                    if i == 'CAG':
                        CAGcount += 1
                    if i == 'CAT':
                        CATcount += 1
                    if i == 'CCA':
                        CCAcount += 1 
                    if i == 'CCC':
                        CCCcount += 1
                    if i == 'CCG':
                        CCGcount += 1
                    if i == 'CCT':
                        CCTcount += 1
                    if i == 'CGA':
                        CGAcount += 1
                    if i == 'CGC':
                        CGCcount += 1
                    if i == 'CGG':
                        CGGcount += 1
                    if i == 'CGT':
                        CGTcount += 1
                    if i == 'CTA':
                        CTAcount += 1
                    if i == 'CTC':
                        CTCcount += 1
                    if i == 'CTG':
                        CTGcount += 1
                    if i == 'CTT':
                        CTTcount += 1
                    if i == 'GAA':
                        GAAcount += 1 
                    if i == 'GAC':
                        GACcount += 1
                    if i == 'GAG':
                        GAGcount += 1
                    if i == 'GAT':
                        GATcount += 1
                    if i == 'GCA':
                        GCAcount += 1
                    if i == 'GCC':
                        GCCcount += 1
                    if i == 'GCG':
                        GCGcount += 1
                    if i == 'GCT':
                        GCTcount += 1
                    if i == 'GGA':
                        GGAcount += 1
                    if i == 'GGC':
                        GGCcount += 1
                    if i == 'GGG':
                        GGGcount += 1
                    if i == 'GGT':
                        GGTcount += 1
                    if i == 'GTA':
                        GTAcount += 1
                    if i == 'GTC':
                        GTCcount += 1
                    if i == 'GTG':
                        GTGcount += 1
                    if i == 'GTT':
                        GTTcount += 1
                    if i == 'TAA':
                        TAAcount += 1
                    if i == 'TAC':
                        TACcount += 1
                    if i == 'TAG':
                        TAGcount += 1
                    if i == 'TAT':
                        TATcount += 1
                    if i == 'TCA':
                        TCAcount += 1
                    if i == 'TCC':
                        TCCcount += 1
                    if i == 'TCG':
                        TCGcount += 1
                    if i == 'TCT':
                        TCTcount += 1
                    if i == 'TGA':
                        TGAcount += 1
                    if i == 'TGC':
                        TGCcount += 1
                    if i == 'TGG':
                        TGGcount += 1
                    if i == 'TGT':
                        TGTcount += 1
                    if i == 'TTA':
                        TTAcount += 1
                    if i == 'TTC':
                        TTCcount += 1
                    if i == 'TTG':
                        TTGcount += 1
                    if i == 'TTT':
                        TTTcount += 1
            Total_AA = (AAAcount + AACcount + AAGcount + AATcount + ACAcount + ACCcount + ACGcount + ACTcount + AGAcount + AGCcount + AGGcount + AGTcount + ATAcount + ATCcount + ATGcount + ATTcount + CAAcount + CACcount + CAGcount + CATcount + CCAcount + CCCcount + CCGcount + CCTcount + CGAcount + CGCcount + CGGcount + CGTcount + CTAcount + CTCcount + CTGcount + CTTcount + GAAcount + GACcount + GAGcount + GATcount + GCAcount + GCCcount + GCGcount + GCTcount + GGAcount + GGCcount + GGGcount + GGTcount + GTAcount + GTCcount + GTGcount + GTTcount + TAAcount + TACcount + TAGcount + TATcount + TCAcount + TCCcount + TCGcount + TCTcount + TGAcount + TGCcount + TGGcount + TGTcount + TTAcount + TTCcount + TTGcount + TTTcount)            
            #print(Total_AA)
            
            #Writing the results into the the file to be created
            """if answer == 'y':
                outname = input("Output file name: \n")
                outfile = open(outname, 'w')
                for i in range(0,len(codon_list)):
                    sequence = (i, mRNA_list[i],codon_list[i])
                    outfile.writelines(str(sequence))#print out the mRNA and codons associated with a certain index
                    outfile.write('\n')
                outfile.close()"""
                
            #else:
                #for i in range(0,len(codon_list)):
                    #print(i,mRNA_list[i],codon_list[i])
            