import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import os
from matplotlib.colors import LinearSegmentedColormap, LogNorm



plt.rcParams.update({'font.size': 7, 'font.family': 'arial', 'pdf.fonttype': 42})
pd.set_option('display.max_rows', None)

code = 'LZ'
file_name = f'GL_X_46_lila-lisa-lina-{code.lower()}_master_list.csv'
file_path = os.path.join('C:/Users/guilh/Documents/POSTDOC/GL-X Results/GL-X-46 ngs LiNA cells', file_name)
dictionary = f'{code}.xlsx'
number_sdbs = pd.read_excel(os.path.join('C:/Users/guilh/Documents/POSTDOC/LiLA Dictionaries', dictionary)).shape[0]
replicates = 3
targets = 4
figure = f'LiLA_{code}.xlsx'

### PART 1

# 1 - Creates a master list of all SDBs and associated lectins
if not os.path.exists(file_path):
    master_list = pd.read_excel(os.path.join('C:/Users/guilh/Documents/POSTDOC/LiLA Dictionaries', dictionary)).iloc[:,[0,3,6]].set_index('SDB')

    # 2 - Opens the folder containing all sequencing files
    folder = os.path.join('C:/Users/guilh/Documents/POSTDOC/GL-X Results/GL-X-46 ngs LiNA cells', f'Sequencing Files')
    files = os.listdir(folder)
    for file in files:

        # 3 - Creates panda dataframe from illumina file
        data = pd.read_csv(f'{folder}/{file}', sep=' ', header=29)
        primers = list(data.columns.values)[6:]
        # 4 - Parses through each primer combination (one replicate)
        for reads in primers:
            total_reads = int(data[reads][0])
            # 5 - Combine reads with same mindex and delete all mindex != 0
            y = 0
            for x in data['mindex']:
                if x != 0:
                    data.loc[data.index == x, reads] += data[reads][y]
                y += 1
            mindex_0 = data[data['mindex'] == 0]


            # 6 - Creates a list of desirable SDBs and corresponding reads in ppm
            df = []
            for x in master_list['Sequence']:

                for y in mindex_0['Nuc']:
                    if x.upper() == y:
                        raw = (mindex_0.loc[mindex_0['Nuc'] == y][reads].tolist()[0])
                        ppm = ((mindex_0.loc[mindex_0['Nuc'] == y][reads].tolist()[0])/total_reads)*1000000
                        sequence = master_list.loc[master_list['Sequence'] == x].index[0]

                        df.append([raw, ppm, sequence])
            df = pd.DataFrame(df, columns=[reads[:-7]+'_Raw', reads[:-7]+'_CPM', 'SDB']).set_index('SDB')

            # 7 - Export data to master list


            master_list= pd.concat([master_list, df], axis=1)

            print(f'File {file}, read {reads} completed')
            print(master_list)

    # Separate column of raw reads from CPM and puts values in the correct order (i.e. input comes first followed
    # by the corresponding targets
    raw_cpm = [0,1] + list(range(2, master_list.shape[1], 2)) + list(range(3, master_list.shape[1], 2))
    master_list.iloc[:,raw_cpm].to_csv(file_path)


### PART 2


# 1 - Import data from step 1, fill Nan with 0 and convert to numpy array
data = pd.read_csv(file_path).fillna(0).to_numpy()


# 4 - Obtain Fold changes
(input, wt, cmas, chst1, st3gal) = (np.mean(data[:,22:25], axis=1).reshape(number_sdbs, 1),\
                                           data[:, 26:28],\
                                           data[:, 28:31], \
                                           data[:, 31:34],
                                           data[:, 34:37])

print(input)

fc = np.concatenate((np.divide(wt, input, out=np.zeros_like(wt), where=input!=0).reshape(number_sdbs*2, 1),
                     np.divide(cmas, input, out=np.zeros_like(cmas), where=input!=0).reshape(number_sdbs*replicates, 1),
                     np.divide(chst1, input, out=np.zeros_like(chst1), where=input!=0).reshape(number_sdbs*replicates, 1),
                     np.divide(st3gal, input, out=np.zeros_like(st3gal), where=input!=0).reshape(number_sdbs*replicates, 1),
                     input))

cells = np.array(['WT']*number_sdbs*2 + ['CMAS']*number_sdbs*replicates + ['CHST1']*number_sdbs*replicates +
                 ['ST3GAL']*number_sdbs*replicates  +
                 ['Input']*number_sdbs ).reshape(((number_sdbs*replicates*targets, 1)))

lectin = np.array([lectin for lectin in data[:,2] for _ in range(2)] + # WT (2 replicates)
                  [lectin for lectin in data[:,2] for _ in range(replicates)]*3  + # CMAS, CHST1 and St3 (all have 3 replicates)
                  [lectin for lectin in data[:,2]]).\
    reshape((number_sdbs * replicates * targets, 1))

df = pd.DataFrame(np.concatenate((cells, lectin, fc), axis=1), columns=['cells', 'lectin', 'fold'])

def p8_norm(df_cell):
    df2_cell = df_cell.copy()

    # Group by cell type
    normalized_data = []

    # Loop through each unique cell type
    for cell_type in df2_cell['cells'].unique():
        # Subset data for this cell type
        df_cell_subset = df2_cell[df2_cell['cells'] == cell_type].copy()


        # Get average fold change of 'Blank' for this cell
        blank_mean = df_cell_subset[df_cell_subset['lectin'] == 'Blank']['fold'].mean()

        # Normalize all fold values for this cell by its blank mean
        df_cell_subset['fold'] = df_cell_subset['fold'] / blank_mean

        # Append normalized data
        normalized_data.append(df_cell_subset)

    # Combine all normalized subsets
    df_normalized = pd.concat(normalized_data, ignore_index=True)

    return df_normalized

"""
def quadratic_scale(df_cell):
    new_fc = []
    for x in df_cell['fold']:
        new_fc.append(x**(1/3))

    df_cell['fold'] = new_fc

    return df_cell
"""
df_cells = df.loc[~df['cells'].isin(['Input'])]
df_input = df.loc[(df['cells'] == 'Input')]



test = p8_norm(df_cells)

# Part 2 - Export data to an excel file

export = pd.read_csv(file_path).fillna(0)
fc1, fc2, fc3, ix, nfc1, nfc2, nfc3,  = df_cells[::3], df_cells[1::3], df_cells[2::3], df_input, \
                                 test[::3], test[1::3], test[2::3]

everything = [fc1, fc2, fc3, ix, nfc1, nfc2, nfc3]

for replicate in everything:
    for cell_type in set(replicate['cells']):
        desired_column = replicate.loc[replicate['cells'] == cell_type]['fold']
        desired_column = desired_column.rename(cell_type).reset_index(drop=True)
        export = pd.concat([export,desired_column], axis=1)

export.to_excel(figure, freeze_panes=(1,4))



def assign_replicates(df):
    df = df.copy()
    rep_list = []

    for cell in df['cells'].unique():
        df_cell = df[df['cells'] == cell].copy()
        n_rows = df_cell.shape[0]

        # Number of DNA barcodes × lectins
        n_conditions = number_sdbs

        # Infer replicates
        inferred_reps = int(n_rows / n_conditions)

        # Cycle through 1 to inferred_reps repeatedly
        reps = [(i % inferred_reps) + 1 for i in range(n_rows)]

        rep_list.extend(reps)

    df['replicate'] = rep_list

    return df

# Plot graph

test = assign_replicates(test)
print(test)

r1 = test[test['replicate'] == 1]
r2 = test[test['replicate'] == 2]
r3 = test[test['replicate'] == 3]


if code == "LV":
    hue_order = ['Sc-CBM', 'Sc-Sig7', 'Sc-Sig7R', 'Sc-MBP', 'Blank']
    colors = ['#936544', '#73a051', '#d6dfd0','#808080', '#ffffff' ]
    width = 4
elif code == "LX":
    hue_order = ['SA-Lectenz','SA-CBM', 'SA-PNA',  'SA-MBP', 'Biotin', 'Blank']
    colors = ['#c991b0','#df9e39', '#23a8bd',  '#808080', '#c0c0c0', '#ffffff']
    width = 5
elif code == "LY":
    hue_order = [#'SA-Lectenz','SA-CBM', 'Sc-CBM', 'Sc-Sig7', 'Sc-Sig7R',  'SA-PNA'
                 'SA-MBP','Sc-MBP',

                 'Biotin', 'Blank'
                 ]
    colors=[#'#c991b0','#df9e39','#936544', '#73a051', '#d6dfd0', '#23a8bd',
            '#808080',   '#A0A0A0',
    '#c0c0c0', '#ffffff']
    width = 8

order = ["WT", 'CMAS', "CHST1", "ST3GAL"]
hue_order = [#'SA-Lectenz','NA-Lectenz',

            # 'SA-CBM', 'NA-CBM','Sc-CBM',
             #'Sc-Sig7', 'Sc-Sig7R',
             'NA-PolySiA',
             #'SA-PNA','NA-PNA',
             #'NA-ECL',
             'NA-StcE',
             'NA-UEA',
             #'NA-ConA',
             #'Sc-MBP', 'SA-MBP',
    #'NA-MBP',

                # 'Biotin','NA-Biotin', 'Blank'
                 ]
colors=['#c991b0']
    #,'#df9e39','#936544', '#73a051', '#d6dfd0', '#23a8bd',
            #'#e767ab',   '#ff4238',"#e5b390","#ecce79","#e7a1ab",
    #'#A0A0A0', '#c0c0c0']
# 5 - Plot the graphs




#sns.set(rc={'figure.figsize': (3.5, 3.5)}, style='ticks')
fig, ax = plt.subplots(figsize=(7, 1.3))

# Barplot
sns.barplot(x='cells', y='fold', hue='lectin',
            data=test,
            hue_order=hue_order,
            order=order,
            palette=colors,
            edgecolor='black',
            ci=None, errcolor='black', capsize=0.01, errwidth=1.5)

# Scatter points per replicate
sns.stripplot(x='cells', y='fold', hue='lectin',
              data=r1, hue_order=hue_order,             order=order,
              jitter=0.2, dodge=True,
              palette=['#000000'],  # black for replicate 1
              edgecolor='black', linewidth=1, size=4, ax=ax)

sns.stripplot(x='cells', y='fold', hue='lectin',
              data=r2, hue_order=hue_order,            order=order,
              jitter=0.2, dodge=True,
              palette=['#ABABAB'],  # gray for replicate 2
              edgecolor='black', linewidth=1, size=4, ax=ax)

if not r3.empty:
    sns.stripplot(x='cells', y='fold', hue='lectin',
                  data=r3, hue_order=hue_order,            order=order,
                  jitter=0.2, dodge=True,
                  palette=['#ffffff'],  # white for replicate 3
                  edgecolor='black', linewidth=1, size=4, ax=ax)

plt.ylabel("Fold Change (FC)")
plt.legend('')
plt.yscale ('log')
ax.axhline(y=1, xmin=0, xmax=1, color='black', linestyle='dashed', linewidth=0.5)

#plt.ylim(0**(1/3), 10000**(1/3))
#plt.ylim(0.0001, 100000)
#labels = [0, 1, 25, 100, 400, 1000, 2000, 4000, 7000, 10000]
ticks = [ 0.1, 1, 10, 100, 1000, 10000]
#ticks = [x**(1/3) for x in labels]
plt.yticks(ticks, ticks)

ax.legend_.remove()

# Add vertical hue labels under each bar
for bar, (_, row) in zip(ax.patches, test.iterrows()):
    bar_x = bar.get_x() + bar.get_width() / 2
    ax.text(bar_x, -0.1, row['lectin'], ha='center', va='top', rotation=90, fontsize=7, transform=ax.get_xaxis_transform())

plt.savefig(f'lila-blllood-{code}.pdf', transparent=True)
plt.show()


# Make it into a Heatmap
# Make sure fold is numeric in all your dataframes
for df in [test, r1, r2, r3]:
    if not df.empty:
        df['fold'] = pd.to_numeric(df['fold'], errors='coerce')


heat_data = (
    test
    .pivot_table(index='lectin',
                 columns='cells',
                 values='fold',
                 aggfunc='mean')   # in case you have multiple rows per combo
)

# Reorder rows/columns to match your barplot order, if desired
heat_data = heat_data.loc[hue_order, order]

plt.figure(figsize=(3, 3))
ax = sns.heatmap(
    heat_data,
    norm=LogNorm(),          # roughly analogous to y log-scale
    cmap=LinearSegmentedColormap.from_list(
    "yellow_red",
    ["#ffffc0", "#c80000"]   # light yellow → deep red
),          # choose any colormap you like
    linewidths=0.5,
    linecolor='black',
    cbar_kws={'label': 'Fold Change (FC)'}
)

ax.set_xlabel("Cells")
ax.set_ylabel("Lectin")
ax.set_title("Lectin Binding (Fold Change)")

plt.tight_layout()



# SECOND HEATMAP, FLOW-BASED

# ---- Load flow cytometry MFI data ----
flow = pd.read_excel("C:/Users/guilh/Documents/POSTDOC/GL-X Results/GL-X-141 flow Claire compiled/Flow lectins.xlsx")   # <-- put your real filename here
flow['MFI'] = pd.to_numeric(flow['MFI'], errors='coerce')

# Average the 3 replicates per lectin × cell
flow_pivot = flow.pivot_table(
    index='lectin',      # base lectin name, e.g. "CBM", "MBP"
    columns='cell',      # 4 cell types
    values='MFI',
    aggfunc='mean'
)

lectin_order = list(heat_data.index)   # same rows as your first heatmap
cells_order = list(heat_data.columns)  # same columns

# Empty dataframe to fill
flow_heat = pd.DataFrame(index=lectin_order, columns=cells_order, dtype=float)

for lectin in lectin_order:
    # Base lectin = last part after "-" (SA-CBM -> CBM; NA-MBP -> MBP)
    base = lectin.split('-')[-1] if '-' in lectin else lectin

    if base in flow_pivot.index:
        # Copy row from flow_pivot[base] into this lectin row
        flow_heat.loc[lectin] = flow_pivot.loc[base, cells_order].values
    else:
        # No match → stay NaN (or you could set to 0)
        flow_heat.loc[lectin] = float('nan')


from matplotlib.colors import LinearSegmentedColormap, LogNorm
import seaborn as sns
import matplotlib.pyplot as plt

# FINAL 90°-LEFT ROTATED HEATMAPS

cmap_custom = LinearSegmentedColormap.from_list(
    "yellow_red",
    ["#ffffc0", "#c80000"]
)

# Rotate both heatmaps 90° right / opposite direction
lina_rot = heat_data.T
flow_rot = flow_heat.T

fig, (ax_flow, ax_lina) = plt.subplots(
    1, 2,
    figsize=(7, 2),
    sharey=True,
    gridspec_kw={"wspace": 0.12}
)

# Flow cytometry heatmap on LEFT
sns.heatmap(
    flow_rot,
    cmap=cmap_custom,
    norm=LogNorm() if flow_heat.min().min() > 0 else None,
    linewidths=0.5,
    linecolor="black",
    cbar=True,
    cbar_kws={
        "label": "MFI",
        "location": "left",
        "pad": 0.08
    },
    ax=ax_flow
)

ax_flow.set_title("Flow Cytometry")
ax_flow.set_xlabel("Lectin")
ax_flow.set_ylabel("Cells")
ax_flow.tick_params(axis="x", rotation=90)
ax_flow.tick_params(axis="y", rotation=0)


# LiNA heatmap on RIGHT
sns.heatmap(
    lina_rot,
    cmap=cmap_custom,
    norm=LogNorm(),
    linewidths=0.5,
    linecolor="black",
    cbar=True,
    cbar_kws={
        "label": "Fold Change (FC)",
        "location": "right",
        "pad": 0.08
    },
    ax=ax_lina
)

ax_lina.set_title("LiNA")
ax_lina.set_xlabel("Lectin")
ax_lina.set_ylabel("")
ax_lina.tick_params(axis="x", rotation=90)
ax_lina.tick_params(axis="y", rotation=0)

plt.tight_layout()
plt.savefig(f'heatmapstyle-{code}_rotated_left.pdf', transparent=True)
plt.show()