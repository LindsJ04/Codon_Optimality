import math
def creating_freq_list(file,freq_list,ID_list,freq_dict):
    for line in file:
        #freq = float(line[:-2])
        #freq_list.append(freq)
        if 'NM_' in line:
            freq = float(line[-8:])
            freq_list.append(freq)
            ID = line[:12]
            ID_list.append(ID)
            freq_dict[ID] = freq
        else:
            continue
        
    return(freq_list)
    #return(ID_list)  

def standard_deviation(freq_list):
    mean = sum(freq_list)/len(freq_list)
    top_sd = 0
    for i in freq_list:
        answer = ((i-mean)**2)
        top_sd += answer
    sum_score = top_sd/(len(freq_list)-1)    
    sd = math.sqrt(sum_score)
    return(sd)
"""********************************************"""
import matplotlib.pyplot as plt
import numpy as np
from matplotlib import colors
from matplotlib.ticker import PercentFormatter

file = open('Function_1(Full).2_scores','r')
#outfile = open('500_least_Optimal_z_scores', 'w')
freq_list = []
ID_list = []
freq_dict = {}
creating_freq_list(file,freq_list,ID_list,freq_dict)

#deviation = standard_deviation(freq_list)
#print(deviation)
"""for z in freq_dict.keys():
    if -0.57 <= freq_dict[z] <= -0.56:
        outfile.write(str(z))
        outfile.write('\n')"""
        
"""for z in ID_list[-500:]:
    outfile.write(str(z))
    outfile.write('\n')"""

updated_freq_list = []

for scores in freq_list:
    if -1.5 <= scores <= 2:
        updated_freq_list.append(scores)
    else:
        continue

fig, axs = plt.subplots(figsize =(10,7))
axs.xaxis.set_tick_params(pad = 5)
axs.yaxis.set_tick_params(pad = 10)

axs.grid(b = True, color = 'black', linestyle = '-.', linewidth = 0.5, alpha = 0.6)

N, bins, patches = axs.hist(updated_freq_list, bins=100)

fracs = ((N**(1/5)) / N.max())
norm = colors.Normalize(fracs.min(), fracs.max())
for thisfrac, thispatch in zip(fracs,patches):
    color = plt.cm.viridis(norm(thisfrac))
    thispatch.set_facecolor(color)
   
plt.xlabel('Z-Scores')
plt.ylabel("Frequency")
plt.title('Histogram for Z-scores')
    

plt.savefig('Full_z_scores_histogram(3).png', dpi=300, bbox_inches='tight')
plt.show()
#outfile.close()