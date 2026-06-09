
import matplotlib
# Use 'macosx' for a popup window or 'Agg' to just save the file
matplotlib.use('macosx') 
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.path import Path
import pandas as pd
import numpy as np
import os

# --- 1. SET FONT TO ARIAL ---
matplotlib.rcParams['font.family'] = 'sans-serif'
matplotlib.rcParams['font.sans-serif'] = ['Arial', 'Liberation Sans', 'DejaVu Sans']

# File paths
script_dir = os.path.dirname(os.path.abspath(__file__))
file_path = os.path.join(script_dir, '/Users/admin/MSc_Project/Figure_3/Figure3b.csv')
output_path = os.path.join(script_dir, 'sankey_final_refined.png')

if not os.path.exists(file_path):
    print(f"Error: CSV file not found at {file_path}")
else:
    # 2. Load and Prepare Data
    df = pd.read_csv(file_path, skiprows=1)
    df.columns = ['Combination', 'Count']

    def split_comb(row):
        parts = row['Combination'].split('_')
        return pd.Series([parts[0].capitalize(), parts[1].capitalize()])

    df[['Source', 'Target']] = df.apply(split_comb, axis=1)
    order = ['Exon', 'Intron', 'Intergenic']
    df['Source'] = pd.Categorical(df['Source'], categories=order, ordered=True)
    df['Target'] = pd.Categorical(df['Target'], categories=order, ordered=True)
    df = df.sort_values(['Source', 'Target'])

    def draw_sankey(df, order):
        fig, ax = plt.subplots(figsize=(14, 9), facecolor='none')
        ax.set_facecolor('none')
        
        total = df['Count'].sum()
        max_val = df['Count'].max()
        
        left_x, right_x, node_width, gap = 0.2, 0.8, 0.05, 0.08
        available_height = 1.0 - (len(order) - 1) * gap
        
        def get_positions(totals):
            pos = {}
            curr_y = 1.0
            for cat in order:
                h_cat = (totals.get(cat, 0) / total) * available_height
                pos[cat] = (curr_y - h_cat, curr_y)
                curr_y -= (h_cat + gap)
            return pos

        l_pos, r_pos = get_positions(df.groupby('Source')['Count'].sum()), \
                       get_positions(df.groupby('Target')['Count'].sum())
        
        # 3. DRAW NODES (No borders)
        for cat in order:
            lyb, lyt = l_pos[cat]
            ax.add_patch(patches.Rectangle((left_x, lyb), node_width, lyt-lyb, 
                                          facecolor='skyblue', edgecolor='none', alpha=0.5))
            ax.text(left_x - 0.03, (lyb+lyt)/2, f"{cat}", ha='right', va='center', weight='bold', fontsize=18)
            
            ryb, ryt = r_pos[cat]
            ax.add_patch(patches.Rectangle((right_x, ryb), node_width, ryt-ryb, 
                                          facecolor='lightcoral', edgecolor='none', alpha=0.5))
            ax.text(right_x + node_width + 0.03, (ryb+ryt)/2, f"{cat}", ha='left', va='center', weight='bold', fontsize=18)

        # 4. DRAW FLOWS AND LABELS
        l_used, r_used = {c: l_pos[c][1] for c in order}, {c: r_pos[c][1] for c in order}
        colors = plt.cm.tab10(np.linspace(0, 1, len(df)))
        label_info = []

        # Pass 1: Draw ribbons
        for i, (_, row) in enumerate(df.iterrows()):
            s, t, count = row['Source'], row['Target'], row['Count']
            h_flow = (count / total) * available_height
            ylt, ylb = l_used[s], l_used[s] - h_flow
            yrt, yrb = r_used[t], r_used[t] - h_flow
            l_used[s], r_used[t] = ylb, yrb
            
            verts = [(left_x + node_width, ylt), (left_x + node_width + 0.3, ylt), (right_x - 0.3, yrt), (right_x, yrt),
                     (right_x, yrb), (right_x - 0.3, yrb), (left_x + node_width + 0.3, ylb), (left_x + node_width, ylb), (left_x + node_width, ylt)]
            codes = [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4, Path.LINETO, Path.CURVE4, Path.CURVE4, Path.CURVE4, Path.CLOSEPOLY]
            ax.add_patch(patches.PathPatch(Path(verts, codes), facecolor=colors[i], alpha=0.3, edgecolor='none'))
            
            # Position calculations for Pass 2
            x_mid = (left_x + right_x) / 2
            if count in [34]:
                # Above ribbon top edge
                y_pos = (ylt + yrt) / 2 + 0.015
                va = 'bottom'
            elif count in [114]:
                # Above ribbon top edge
                y_pos = (ylt + yrt) / 2 + 0.08
                va = 'bottom'
            else:
                # Centered inside
                y_pos = ((ylt + ylb) / 2 + (yrt + yrb) / 2) / 2
                va = 'center'
            
            label_info.append((x_mid, y_pos, count, va))

        # Pass 2: Draw text (Always on top)
        for x, y, count, va in label_info:
            fs = 10 + (count / max_val) * 16
            ax.text(x, y, f"{count}", ha='center', va=va, weight='bold', fontsize=fs, color='#333333')

        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1.1)
        ax.axis('off')
        plt.savefig("/Users/admin/MSc_Project/Figure_3/Figure3b.png", dpi=300, transparent=True, bbox_inches='tight')
        plt.show()

    draw_sankey(df, order)