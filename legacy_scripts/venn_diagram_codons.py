from matplotlib_venn import venn2, venn2_circles, venn2_unweighted
from matplotlib_venn import venn3, venn3_circles
from matplotlib import pyplot as plt


def sorting_codons(file,increasing_list,decreasing_list,neutral_list,notsignificant_list):
    for line in file:
        if 'increasing' in line:
            for line in file:
                if '\n' in line[0]:
                    break
                else:
                    increasing_list.append(line[0:3])
        elif 'decreasing' in line:
            for line in file:
                if '\n' in line[0]:
                    break
                else:
                    decreasing_list.append(line[0:3])
        elif 'neutral' in line:
            for line in file:
                if '\n' in line[0]:
                    break
                else:
                    neutral_list.append(line[0:3])
                    
        elif 'not' in line:
            for line in file:
                if '\n' in line[0]:
                    break
                else:
                    notsignificant_list.append(line[0:3])

def find_intersecting_codons(group_1,group_2,intersecting_group,nonintersecting_group1,nonintersecting_group2):
    for codon in group_1:
        if codon in group_2:
            intersecting_group.append(codon)
        elif codon not in group_2:
            nonintersecting_group1.append(codon)
    for altcod in group_2:
        if altcod not in group_1:
            nonintersecting_group2.append(altcod)
            
def complete_nonintersect_codon(nonintersect_group,nonintersect_group2,complete_alone_codon_group):
    for alone in nonintersect_group:
        if alone in nonintersect_group2:
            complete_alone_codon_group.append(alone)

def creating_outfile(outfile,intersecting_dict,nonintersecting1_dict,nonintersecting2_dict,notsignificant_list,notsignificant_list2):
    outfile.write('These codons are intersecting:')
    outfile.write('\n')
    for intersect in intersecting_dict:
        outfile.write(str(intersect))
        outfile.write('\n')
      
    outfile.write('\n')
    outfile.write('These codons are not intersecting for group 1:')
    outfile.write('\n')
    for decrease in nonintersecting1_dict:
        outfile.write(str(decrease))
        outfile.write('\n')
        
    outfile.write('\n')
    outfile.write('These codons are not intersecting for group 2:')
    outfile.write('\n')
    for neutral in nonintersecting2_dict:
        outfile.write(str(neutral))
        outfile.write('\n')
        
    outfile.write('\n')
    outfile.write('These codons are not significant for group 1:')
    outfile.write('\n')
    for nonsig in notsignificant_list:
        outfile.write(str(nonsig))
        outfile.write('\n')
        
    outfile.write('\n')
    outfile.write('These codons are not significant for group 2:')
    outfile.write('\n')
    for nonsig2 in notsignificant_list2:
        outfile.write(str(nonsig2))
        outfile.write('\n')
            
'*****************************************************************************'

G3vsG1 = open('Increasing_and_decreasing_diff_of_codons_in_G3vsG1.txt','r')
G4vsG1 = open('Increasing_and_decreasing_diff_of_codons_in_G4vsG1.txt','r')
G4vsG3 = open('Increasing_and_decreasing_diff_of_codons_in_G4vsG3.txt','r')

G3vsG1_increasing = []
G3vsG1_decreasing = []
G3vsG1_neutral = []
G3vsG1_notsignificant = []

G4vsG1_increasing = []
G4vsG1_decreasing = []
G4vsG1_neutral = []
G4vsG1_notsignificant = []

G4vsG3_increasing = []
G4vsG3_decreasing = []
G4vsG3_neutral = []
G4vsG3_notsignificant = []

sorting_codons(G3vsG1,G3vsG1_increasing,G3vsG1_decreasing,G3vsG1_neutral,G3vsG1_notsignificant)
sorting_codons(G4vsG1,G4vsG1_increasing,G4vsG1_decreasing,G4vsG1_neutral,G4vsG1_notsignificant)
sorting_codons(G4vsG3,G4vsG3_increasing,G4vsG3_decreasing,G4vsG3_neutral,G4vsG3_notsignificant)


#finding the codons that do and don't intersect
G3vsG1andG4vsG1_intersecting_increasing = []
#group 1 is G3vsG1 in this group
G3vsG1andG4vsG1_nonintersecting1_increasing = []
#group 2 is G4vsG1 in this group
G3vsG1andG4vsG1_nonintersecting2_increasing = []


G3vsG1andG4vsG3_intersecting_increasing = []
#Group 1 is G3vsG1 in this group
G3vsG1andG4vsG3_nonintersecting1_increasing = []
#Group 2 is G4vsG3 in this group
G3vsG1andG4vsG3_nonintersecting2_increasing = []

G4vsG1andG4vsG3_intersecting_increasing = []
#Group 1 is G4vsG1 in this group
G4vsG1andG4vsG3_nonintersecting1_increasing = []
#Group 2 is G4vsG3 in this group
G4vsG1andG4vsG3_nonintersecting2_increasing = []

find_intersecting_codons(G3vsG1_increasing,G4vsG1_increasing,G3vsG1andG4vsG1_intersecting_increasing,G3vsG1andG4vsG1_nonintersecting1_increasing,G3vsG1andG4vsG1_nonintersecting2_increasing)
find_intersecting_codons(G3vsG1_increasing,G4vsG3_increasing,G3vsG1andG4vsG3_intersecting_increasing,G3vsG1andG4vsG3_nonintersecting1_increasing,G3vsG1andG4vsG3_nonintersecting2_increasing)
find_intersecting_codons(G4vsG1_increasing,G4vsG3_increasing,G4vsG1andG4vsG3_intersecting_increasing,G4vsG1andG4vsG3_nonintersecting1_increasing,G4vsG1andG4vsG3_nonintersecting2_increasing)


#finding the codons that do and don't intersect
G3vsG1andG4vsG1_intersecting_decreasing = []
#group 1 is G3vsG1 in this group
G3vsG1andG4vsG1_nonintersecting1_decreasing = []
#group 2 is G4vsG1 in this group
G3vsG1andG4vsG1_nonintersecting2_decreasing = []


G3vsG1andG4vsG3_intersecting_decreasing = []
#Group 1 is G3vsG1 in this group
G3vsG1andG4vsG3_nonintersecting1_decreasing = []
#Group 2 is G4vsG3 in this group
G3vsG1andG4vsG3_nonintersecting2_decreasing = []

G4vsG1andG4vsG3_intersecting_decreasing = []
#Group 1 is G4vsG1 in this group
G4vsG1andG4vsG3_nonintersecting1_decreasing = []
#Group 2 is G4vsG3 in this group
G4vsG1andG4vsG3_nonintersecting2_decreasing = []

find_intersecting_codons(G3vsG1_decreasing,G4vsG1_decreasing,G3vsG1andG4vsG1_intersecting_decreasing,G3vsG1andG4vsG1_nonintersecting1_decreasing,G3vsG1andG4vsG1_nonintersecting2_decreasing)
find_intersecting_codons(G3vsG1_decreasing,G4vsG3_decreasing,G3vsG1andG4vsG3_intersecting_decreasing,G3vsG1andG4vsG3_nonintersecting1_decreasing,G3vsG1andG4vsG3_nonintersecting2_decreasing)
find_intersecting_codons(G4vsG1_decreasing,G4vsG3_decreasing,G4vsG1andG4vsG3_intersecting_decreasing,G4vsG1andG4vsG3_nonintersecting1_decreasing,G4vsG1andG4vsG3_nonintersecting2_decreasing)


#creating venn diagram
#increasing venn diagram
G3vsG1_and_G4vsG1_venn_increase = venn2(subsets = (len(G3vsG1andG4vsG1_nonintersecting1_increasing),len(G3vsG1andG4vsG1_nonintersecting2_increasing),len(G3vsG1andG4vsG1_intersecting_increasing)), set_labels = ('G3 vs G1 increasing','G4 vs G1 increasing'))
plt.savefig('G3vsG1_and_G4vsG1_increase.png')
plt.show()

G3vsG1_and_G4vsG3_venn_increase = venn2(subsets = (len(G3vsG1andG4vsG3_nonintersecting1_increasing),len(G3vsG1andG4vsG3_nonintersecting2_increasing),len(G3vsG1andG4vsG3_intersecting_increasing)), set_labels = ('G3 vs G1 increasing','G4 vs G3 increasing'))
plt.savefig('G3vsG1_and_G4vsG3_increase.png')
plt.show()

G4vsG1_and_G4vsG3_venn_increase = venn2(subsets = (len(G4vsG1andG4vsG3_nonintersecting1_increasing),len(G4vsG1andG4vsG3_nonintersecting2_increasing),len(G4vsG1andG4vsG3_intersecting_increasing)), set_labels = ('G4 vs G1 increasing','G4 vs G3 increasing'))
plt.savefig('G4vsG1_and_G4vsG3_increase.png')
plt.show()

#decreasing venn diagram
G3vsG1_and_G4vsG1_venn_decrease = venn2(subsets = (len(G3vsG1andG4vsG1_nonintersecting1_decreasing),len(G3vsG1andG4vsG1_nonintersecting2_decreasing),len(G3vsG1andG4vsG1_intersecting_decreasing)), set_labels = ('G3 vs G1 decreasing','G4 vs G1 decreasing'))
plt.savefig('G3vsG1_and_G4vsG1_decrease.png')
plt.show()

G3vsG1_and_G4vsG3_venn_decrease = venn2(subsets = (len(G3vsG1andG4vsG3_nonintersecting1_decreasing),len(G3vsG1andG4vsG3_nonintersecting2_decreasing),len(G3vsG1andG4vsG3_intersecting_decreasing)), set_labels = ('G3 vs G1 decreasing','G4 vs G3 decreasing'))
plt.savefig('G3vsG1_and_G4vsG3_decrease.png')
plt.show()

G4vsG1_and_G4vsG3_venn_decrease = venn2(subsets = (len(G4vsG1andG4vsG3_nonintersecting1_decreasing),len(G4vsG1andG4vsG3_nonintersecting2_decreasing),len(G4vsG1andG4vsG3_intersecting_decreasing)), set_labels = ('G4 vs G1 decreasing','G4 vs G3 decreasing'))
plt.savefig('G4vsG1_and_G4vsG3_decrease.png')
plt.show()


outfile = open('G3vsG1_and_G4vsG1_intersecting_and_nonintersecting_codons_increasing.txt','w')
outfile2 = open('G3vsG1_and_G4vsG3_intersecting_and_nonintersecting_codons_increasing.txt','w')
outfile3 = open('G4vsG1_and_G4vsG3_intersecting_and_nonintersecting_codons_increasing.txt','w')
outfile4 = open('G3vsG1_and_G4vsG1_intersecting_and_nonintersecting_codons_decreasing.txt','w')
outfile5 = open('G3vsG1_and_G4vsG3_intersecting_and_nonintersecting_codons_decreasing.txt','w')
outfile6 = open('G4vsG1_and_G4vsG3_intersecting_and_nonintersecting_codons_decreasing.txt','w')

creating_outfile(outfile,G3vsG1andG4vsG1_intersecting_increasing,G3vsG1andG4vsG1_nonintersecting1_increasing,G3vsG1andG4vsG1_nonintersecting2_increasing,G3vsG1_notsignificant,G4vsG1_notsignificant)
creating_outfile(outfile2,G3vsG1andG4vsG3_intersecting_increasing,G3vsG1andG4vsG3_nonintersecting1_increasing,G3vsG1andG4vsG3_nonintersecting2_increasing,G3vsG1_notsignificant,G4vsG3_notsignificant)
creating_outfile(outfile3,G4vsG1andG4vsG3_intersecting_increasing,G4vsG1andG4vsG3_nonintersecting1_increasing,G4vsG1andG4vsG3_nonintersecting2_increasing,G4vsG1_notsignificant,G4vsG3_notsignificant)
creating_outfile(outfile4,G3vsG1andG4vsG1_intersecting_decreasing,G3vsG1andG4vsG1_nonintersecting1_decreasing,G3vsG1andG4vsG1_nonintersecting2_decreasing,G3vsG1_notsignificant,G4vsG1_notsignificant)
creating_outfile(outfile5,G3vsG1andG4vsG3_intersecting_decreasing,G3vsG1andG4vsG3_nonintersecting1_decreasing,G3vsG1andG4vsG3_nonintersecting2_decreasing,G3vsG1_notsignificant,G4vsG3_notsignificant)
creating_outfile(outfile6,G4vsG1andG4vsG3_intersecting_decreasing,G4vsG1andG4vsG3_nonintersecting1_decreasing,G4vsG1andG4vsG3_nonintersecting2_decreasing,G4vsG1_notsignificant,G4vsG3_notsignificant)

outfile.close()
outfile2.close()
outfile3.close()
outfile4.close()
outfile5.close()
outfile6.close()

#Now creating a 3 way Venn Diagram

all_three_intersecting_increasing = []
for third in G3vsG1andG4vsG1_intersecting_increasing:
    if third in G4vsG3_increasing:
        all_three_intersecting_increasing.append(third)
        
all_three_intersecting_decreasing = []
for decrease in G3vsG1andG4vsG1_intersecting_decreasing:
    if decrease in G4vsG3_decreasing:
        all_three_intersecting_decreasing.append(decrease)

G3vsG1_nonintersecting_3_increasing = []        
G4vsG1_nonintersecting_3_increasing = []
G4vsG3_nonintersecting_3_increasing = []

G3vsG1_nonintersecting_3_decreasing = []        
G4vsG1_nonintersecting_3_decreasing = []
G4vsG3_nonintersecting_3_decreasing = []

#for G3vsG1 complete not intersecting codon increasing
complete_nonintersect_codon(G3vsG1andG4vsG1_nonintersecting1_increasing,G3vsG1andG4vsG3_nonintersecting1_increasing,G3vsG1_nonintersecting_3_increasing)

#for G4vsG1 complete not intersecting codon increasing
complete_nonintersect_codon(G3vsG1andG4vsG1_nonintersecting2_increasing,G4vsG1andG4vsG3_nonintersecting1_increasing,G4vsG1_nonintersecting_3_increasing)

#for G4vsG3 complete not intersecting codon increasing
complete_nonintersect_codon(G3vsG1andG4vsG3_nonintersecting2_increasing,G4vsG1andG4vsG3_nonintersecting2_increasing,G4vsG3_nonintersecting_3_increasing)

#for G3vsG1 complete not intersecting codon decreasing
complete_nonintersect_codon(G3vsG1andG4vsG1_nonintersecting1_decreasing,G3vsG1andG4vsG3_nonintersecting1_decreasing,G3vsG1_nonintersecting_3_decreasing)

#for G4vsG1 complete not intersecting codon decreasing
complete_nonintersect_codon(G3vsG1andG4vsG1_nonintersecting2_decreasing,G4vsG1andG4vsG3_nonintersecting1_decreasing,G4vsG1_nonintersecting_3_decreasing)

#for G4vsG3 complete not intersecting codon decreasing
complete_nonintersect_codon(G3vsG1andG4vsG3_nonintersecting2_decreasing,G4vsG1andG4vsG3_nonintersecting2_decreasing,G4vsG3_nonintersecting_3_decreasing)
       
#Increasing all 3 codons intersecting 
venn_3_increasing = venn3(subsets = (len(G3vsG1_nonintersecting_3_increasing),len(G4vsG1_nonintersecting_3_increasing),len(G3vsG1andG4vsG1_intersecting_increasing),len(G4vsG3_nonintersecting_3_increasing),len(G3vsG1andG4vsG3_intersecting_increasing),len(G4vsG1andG4vsG3_intersecting_increasing),len(all_three_intersecting_increasing)), set_labels = ('G3 vs G1 Increase', 'G4 vs G1 Increase', 'G4 vs G3 Increase'))
plt.savefig('G1vsG3vsG4_codon_increase_intersection.png')
plt.show()

#Decrease all 3 codons intersecting
venn_3_decreasing = venn3(subsets = (len(G3vsG1_nonintersecting_3_decreasing),len(G4vsG1_nonintersecting_3_decreasing),len(G3vsG1andG4vsG1_intersecting_decreasing),len(G4vsG3_nonintersecting_3_decreasing),len(G3vsG1andG4vsG3_intersecting_decreasing),len(G4vsG1andG4vsG3_intersecting_decreasing),len(all_three_intersecting_decreasing)), set_labels = ('G3 vs G1 Decrease', 'G4 vs G1 Decrease', 'G4 vs G3 Decrease'))
plt.savefig('G1vsG3vsG4_codon_decrease_intersection.png')
plt.show()