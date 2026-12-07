import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

plt.rcParams.update({'font.size': 7, 'font.family': 'arial', 'pdf.fonttype': 42})

data = pd.read_excel('C:/Users/guilh/Documents/POSTDOC/GL-XI Results/'
                     'GL-XI-28 man9 lnp/GL-XI-28 LNP Man9.xlsx')

print(data)

#order = ["Input","DC-SIGN","DC-SIGN T314A","DC-SIGN M270F",
   #      "ConA","SBA","BSA","Blank"]

# Create two rows of subplots, sharing the same x axis
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(4, 1), sharex=True)


order=['Input Phage-Man9', "Phage-Man9",
       "Input Phage-Biotin", "Phage-Biotin",
       "Input LNP-Man9", "LNP-Man9",
       'Input LNP-Biotin', "LNP-Biotin",
       "Blank"]


# ---- Plot 1: Recovery (log scale) ----

# Get min and max from the data (ignoring zeros to avoid log issues)
ymin = data['Recovery'][data['Recovery'] > 0].min()
ymax = data['Recovery'].max()

# Round down/up to nearest powers of 10
ymin_exp = int(np.floor(np.log10(ymin)))
ymax_exp = int(np.ceil(np.log10(ymax)))

# After you calculate ymin_exp and ymax_exp
ymin_limit = 10**ymin_exp
ymax_limit = 10**ymax_exp

# Clip values in Recovery so they are >= ymin_limit

#offset increase in height caused by "bottom" function
data['Recovery_for_bar'] = np.maximum(data['Recovery'] - ymin_limit, 0)


sns.barplot(x='Sample', y='Recovery',
             data=data, order=order,
            palette=['black','grey','grey','white'],
            edgecolor='black', ci=None, errcolor='black',
   # bottom=ymin_limit ,  # <-- this is the key fix
            capsize=0.01, errwidth=1.5, ax=ax1)

sns.stripplot(x='Sample', y='Recovery', order=order,
               jitter=0.2, dodge=True, data=data,
              palette=['#ffffff'], edgecolor='black',
              linewidth=1, size=3, ax=ax1)

ax1.set_ylabel("Recovery (%)")
ax1.set_yscale('log')



# Set axis limits
#ax1.set_ylim(ymin_limit, ymax_limit)
ax1.set_ylim(0, 0.01)

# Generate ticks at each power of 10
#ticks = [10**i for i in range(ymin_exp, ymax_exp+1)]
#labels = [(10**i)*100 for i in range(ymin_exp, ymax_exp+1)]
ticks = [0.00001, 0.0001, 0.001, 0.01]
labels = [0.001, 0.01, 0.1, 1]

ax1.set_yticks(ticks)
ax1.set_yticklabels(labels)
ax1.legend([], [], frameon=False)  # remove legend

# ---- Plot 2: Cq values (linear scale, 5–40) ----

data['Cq_for_bar'] = np.maximum(data['Cq'] - 5, 0)  #offset increase in height caused by "bottom" function



sns.barplot(x='Sample', y='Cq',
            data=data, order=order,
            palette=['black','grey','grey','white'],
            edgecolor='black', ci=None, errcolor='black',
          #  bottom=5,
            capsize=0.01, errwidth=1.5, ax=ax2)

sns.stripplot(x='Sample', y='Cq', order=order,
               jitter=0.2, dodge=True, data=data,
              palette=['#ffffff'], edgecolor='black',
              linewidth=1, size=3, ax=ax2)

ax2.set_ylabel("Cq")
ax2.set_ylim(5, 40)
ax2.set_xlabel("Sample")
ax2.legend([], [], frameon=False)  # remove legend

plt.tight_layout()
plt.savefig('GL-XI-28_recovery_and_Cq_redrawn.pdf', transparent=True)
plt.show()
