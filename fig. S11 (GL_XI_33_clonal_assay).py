import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from matplotlib.colors import LinearSegmentedColormap, LogNorm

plt.rcParams.update({'font.size': 7, 'font.family': 'arial', 'pdf.fonttype': 42})

data = pd.read_excel('C:/Users/guilh/Documents/POSTDOC/GL-XI Results/'
                     'GL-XI-34 clonal assay UEA/GL-XI-34 clonal assay StcE, polySIA and UEA.xlsx')

print(data)

# Create two rows of subplots, sharing the same x axis
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(4, 3), sharex=True)

order = ['UEA','EndoN', 'StcE', 'Blank']
hue = ['Input', 'WT', 'CMAS', 'CHST1', 'ST3GAL1', 'Blank']

# ---- Plot 1: Recovery (log scale) ----

ymin = data['Recovery'][data['Recovery'] > 0].min()
ymax = data['Recovery'].max()

ymin_exp = int(np.floor(np.log10(ymin)))
ymax_exp = int(np.ceil(np.log10(ymax)))

ymin_limit = 10**ymin_exp
ymax_limit = 10**ymax_exp

data['Recovery_for_bar'] = np.maximum(data['Recovery'] - ymin_limit, 0)

sns.barplot(x='Group', y='Recovery', hue='Sample',
            data=data, order=order, hue_order=hue,
            palette=['black', 'grey', 'grey', 'white'],
            edgecolor='black', ci=None, errcolor='black',
            capsize=0.01, errwidth=1.5, ax=ax1)

sns.stripplot(x='Group', y='Recovery', hue='Sample', order=order,
              jitter=0.2, dodge=True, data=data, hue_order=hue,
              palette=['#ffffff'], edgecolor='black',
              linewidth=1, size=3, ax=ax1)

ax1.set_ylabel("Recovery (%)")
ax1.set_yscale('log')
ax1.set_ylim(0, 0.01)

ticks = [0.00001, 0.0001, 0.001, 0.01, 0.1]
labels = [0.001, 0.01, 0.1, 1, 10]

ax1.set_yticks(ticks)
ax1.set_yticklabels(labels)
ax1.legend([], [], frameon=False)

# ---- Plot 2: Cq values ----

data['Cq_for_bar'] = np.maximum(data['Cq'] - 5, 0)

sns.barplot(x='Group', y='Cq', hue='Sample',
            data=data, order=order, hue_order=hue,
            palette=['black', 'grey', 'grey', 'white'],
            edgecolor='black', ci=None, errcolor='black',
            capsize=0.01, errwidth=1.5, ax=ax2)

sns.stripplot(x='Group', y='Cq', hue='Sample', order=order,
              jitter=0.2, dodge=True, data=data, hue_order=hue,
              palette=['#ffffff'], edgecolor='black',
              linewidth=1, size=3, ax=ax2)

ax2.set_ylabel("Cq")
ax2.set_ylim(5, 40)
ax2.set_xlabel("Sample")
ax2.legend([], [], frameon=False)

plt.tight_layout()
plt.savefig('GL-XI-33_recovery_and_Cq_redrawn.pdf', transparent=True)
plt.show()


# =========================================================
# EXTRA HEATMAP PLOT
# =========================================================

# keep only the biological samples you want in the heatmap
heatmap_samples = ['WT', 'CMAS', 'CHST1', 'ST3GAL1']

# make sure recovery is numeric
data['Recovery'] = pd.to_numeric(data['Recovery'], errors='coerce')

# pivot table: rows = lectins, columns = samples, values = mean recovery
heat_data = (
    data[data['Sample'].isin(heatmap_samples)]
    .pivot_table(index='Group',
                 columns='Sample',
                 values='Recovery',
                 aggfunc='mean')
)

# reorder rows and columns
heat_data = heat_data.reindex(index=['EndoN','StcE', 'UEA' ],
                              columns=['WT', 'CMAS', 'CHST1', 'ST3GAL1'])

# replace zeros with NaN for LogNorm
heat_data = heat_data.replace(0, np.nan)

# same heatmap style as your other script
cmap_custom = LinearSegmentedColormap.from_list(
    "yellow_red",
    ["#ffffc0", "#c80000"]
)

plt.figure(figsize=(2.8, 1.6))

vmin=np.nanmin(heat_data.values)
vmin=0.0001
vmax=np.nanmax(heat_data.values)
vmax = 1

ax = sns.heatmap(
    heat_data,
    cmap=cmap_custom,
    norm=LogNorm(vmin=vmin, vmax=vmax),
    linewidths=0.5,
    linecolor='black',
    cbar_kws={'label': 'Recovery (%)'}
)

ax.set_xlabel("Sample")
ax.set_ylabel("Lectin")
ax.set_title("Recovery Heatmap")

plt.tight_layout()
plt.savefig('GL-XI-33_recovery_heatmap.pdf', transparent=True)
plt.show()