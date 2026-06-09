import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.path import Path
import numpy as np
import matplotlib
import os
import shutil
import sys


# --- 1. SET FONT TO ARIAL ---
matplotlib.rcParams['font.family'] = 'sans-serif'
matplotlib.rcParams['font.sans-serif'] = ['Arial', 'Liberation Sans', 'DejaVu Sans']

# Load and Prepare Data
# Note: Ensure the path matches your local environment
df_raw = pd.read_csv('/Users/admin/MSc_Project/Converted_Results/TCGA_ecDNA_Analysis_gene_list.csv')

# --- REFINED FILTERING ---
# 1. Filter for ecDNA features
# 2. Filter for canonical oncogenes only
# We check for string 'TRUE', 'True', or boolean True to be robust
ecdna_oncogenes = df_raw[
    (df_raw['feature'].str.contains('ecDNA', na=False, case=False)) & 
    (df_raw['is_canonical_oncogene'].astype(str).str.upper() == 'TRUE')
].copy()

counts = {
    'Full Oncogene': ecdna_oncogenes['truncated'].isna().sum(),
    '5p Truncation': (ecdna_oncogenes['truncated'] == '5p').sum(),
    '3p Truncation': (ecdna_oncogenes['truncated'] == '3p').sum()
}

total_val = sum(counts.values())

# Format for the diagram logic
data = [{'Source': 'Canonical Oncogenes', 'Target': cat, 'Count': val} for cat, val in counts.items()]
df = pd.DataFrame(data)

print(df)

# Define visual order
right_order = ['Full Oncogene', '5p Truncation', '3p Truncation']
left_order = ['Canonical Oncogenes']

def draw_sankey_refined(df, left_order, right_order):
    fig, ax = plt.subplots(figsize=(14, 9), facecolor='none')
    ax.set_facecolor('none')
    
    total = df['Count'].sum()
    if total == 0:
        print("No data found for the selected filters.")
        return

    left_x, right_x, node_width, gap = 0.2, 0.8, 0.05, 0.08
    
    # Calculate heights and spacing
    available_height_right = 1.0 - (len(right_order) - 1) * gap
    available_height_left = 1.0 
    
    def get_positions(totals, order, available_height, gap_val):
        pos = {}
        curr_y = 1.0
        for cat in order:
            h_cat = (totals.get(cat, 0) / total) * available_height
            pos[cat] = (curr_y - h_cat, curr_y)
            curr_y -= (h_cat + gap_val)
        return pos

    l_pos = get_positions(df.groupby('Source')['Count'].sum(), left_order, available_height_left, 0)
    r_pos = get_positions(df.groupby('Target')['Count'].sum(), right_order, available_height_right, gap)
    
    # DRAW NODES
    for cat in left_order:
        lyb, lyt = l_pos[cat]
        ax.add_patch(patches.Rectangle((left_x, lyb), node_width, lyt-lyb, 
                                      facecolor='skyblue', edgecolor='none', alpha=0.5))
        display_label = cat.replace(' ', '\n')
        ax.text(left_x - 0.03, (lyb+lyt)/2, display_label, ha='right', va='center', weight='bold', fontsize=18)
        
    for cat in right_order:
        ryb, ryt = r_pos[cat]
        ax.add_patch(patches.Rectangle((right_x, ryb), node_width, ryt-ryb, 
                                      facecolor='lightcoral', edgecolor='none', alpha=0.5))
        display_label = cat.replace(' ', '\n')
        ax.text(right_x + node_width + 0.03, (ryb+ryt)/2, display_label, ha='left', va='center', weight='bold', fontsize=18)

    # DRAW CURVED FLOWS
    l_used = {c: l_pos[c][1] for c in left_order}
    r_used = {c: r_pos[c][1] for c in right_order}
    flow_colors = ['#3498db', '#e74c3c', '#2ecc71'] 
    
    df['Target'] = pd.Categorical(df['Target'], categories=right_order, ordered=True)
    df = df.sort_values('Target')

    for i, (_, row) in enumerate(df.iterrows()):
        s, t, count = row['Source'], row['Target'], row['Count']
        h_left, h_right = (count / total) * available_height_left, (count / total) * available_height_right
        
        ylt, ylb = l_used[s], l_used[s] - h_left
        yrt, yrb = r_used[t], r_used[t] - h_right
        l_used[s], r_used[t] = ylb, yrb
        
        verts = [
            (left_x + node_width, ylt), 
            (left_x + node_width + 0.25, ylt), (right_x - 0.25, yrt), (right_x, yrt),
            (right_x, yrb), 
            (right_x - 0.25, yrb), (left_x + node_width + 0.25, ylb), (left_x + node_width, ylb), 
            (left_x + node_width, ylt)
        ]
        codes = [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4, 
                 Path.LINETO, Path.CURVE4, Path.CURVE4, Path.CURVE4, Path.CLOSEPOLY]
        
        ax.add_patch(patches.PathPatch(Path(verts, codes), facecolor=flow_colors[i % 3], alpha=0.3, edgecolor='none'))
        
        # Mid-flow count labels
        x_mid = (left_x + right_x) / 2
        y_pos = ((ylt + ylb) / 2 + (yrt + yrb) / 2) / 2
        perc = (count / total_val) * 100
        label_text = f"{count}\n({perc:.1f}%)"

        fs = 12 + (count / total) * 12
        ax.text(x_mid, y_pos, label_text, ha='center', va='center', weight='bold', fontsize=fs, color='#333333')

    ax.set_xlim(0, 1.1)
    ax.axis('off')
    plt.savefig("/Users/admin/MSc_Project/Figure_3/Figure3d.png", dpi=300, transparent=True, bbox_inches='tight')
    plt.show()

draw_sankey_refined(df, left_order, right_order)