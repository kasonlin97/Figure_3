import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import mannwhitneyu
import os
import shutil
import sys



# --- 1. SET FONT SETTINGS ---
plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['Arial', 'Liberation Sans', 'DejaVu Sans']

# 2. Load and Filter Data
# Ensure the path is correct for your local system
df = pd.read_csv('/Users/admin/MSc_Project/Converted_Results/TCGA_ecDNA_Analysis_gene_list.csv')

# --- REFINED FILTERING ---
# Filter for features containing 'ecDNA' AND genes that are canonical oncogenes
df_ecdna = df[
    (df['feature'].str.contains('ecDNA', na=False, case=False)) & 
    (df['is_canonical_oncogene'].astype(str).str.upper() == 'TRUE')
].copy()

# 3. Clean and Categorize
# Ensure gene_cn is numeric
df_ecdna['gene_cn'] = pd.to_numeric(df_ecdna['gene_cn'], errors='coerce')
df_ecdna = df_ecdna.dropna(subset=['gene_cn'])

# Map 'truncated' values: NaN -> Full, 5p -> 5p, 3p -> 3p
def categorize_truncation(val):
    if pd.isna(val): return 'Full Oncogene'
    if val == '5p': return '5p Truncation'
    if val == '3p': return '3p Truncation'
    return 'Other'

df_ecdna['Category'] = df_ecdna['truncated'].apply(categorize_truncation)
df_ecdna = df_ecdna[df_ecdna['Category'].isin(['Full Oncogene', '5p Truncation', '3p Truncation'])]

# Define display order
category_order = ['Full Oncogene', '5p Truncation', '3p Truncation']

# Generate summary table of box-whisker plot statistics
summary_stats = df_ecdna.groupby('Category')['gene_cn'].quantile([0, 0.25, 0.5, 0.75, 1]).unstack()
summary_stats.columns = ['Min', 'Q1', 'Median', 'Q3', 'Max']
summary_stats['IQR'] = summary_stats['Q3'] - summary_stats['Q1']
summary_stats = summary_stats[['Min', 'Max', 'Q1', 'Q3', 'Median', 'IQR']]
print("Summary Statistics (Canonical Oncogenes on ecDNA):")
print(summary_stats)

# Save summary table
summary_stats.to_csv('/Users/admin/Library/CloudStorage/Dropbox/Supplementary_tables copy/ST5.csv')

# 4. Create Visualization
# Using subplots to correctly unpack (fig, ax)
fig, ax = plt.subplots(figsize=(6, 8))
sns.set_style("white") 

# Set backgrounds to transparent
fig.patch.set_facecolor('none')
ax.set_facecolor('none')

# Define colors
my_pal = {"Full Oncogene": "#3498db", "5p Truncation": "#e74c3c", "3p Truncation": "#2ecc71"}

# Draw Boxplot
sns.boxplot(
    x='Category', 
    y='gene_cn', 
    data=df_ecdna, 
    order=category_order, 
    palette=my_pal,
    showfliers=False,
    width=0.6,
    boxprops=dict(alpha=0.6),
    ax=ax
)

# Overlay individual data points (Stripplot)
sns.stripplot(
    x='Category', 
    y='gene_cn', 
    data=df_ecdna, 
    order=category_order, 
    color='black', 
    alpha=0.2, 
    jitter=True, 
    size=2,
    ax=ax
)

# Statistical Annotation Helper
def annotate_p(ax, p1, p2, y_pos, data, order):
    group1 = data[data['Category'] == p1]['gene_cn']
    group2 = data[data['Category'] == p2]['gene_cn']
    
    # Check if groups have enough data for a test
    if len(group1) > 0 and len(group2) > 0:
        _, p_val = mannwhitneyu(group1, group2)
        label = f"p = {p_val:.4f}" if p_val >= 0.0001 else "p < 0.0001"
        
        # Coordinates
        x1, x2 = order.index(p1), order.index(p2)
        h = 10 
        ax.plot([x1, x1, x2, x2], [y_pos, y_pos + h, y_pos + h, y_pos], lw=1.5, c='black')
        ax.text((x1 + x2) * 0.5, y_pos + h, label, ha='center', va='bottom', fontweight='bold')

# Add the comparisons using full category names
# Adjust the y_pos values based on your specific data distribution
annotate_p(ax, 'Full Oncogene', '5p Truncation', 80, df_ecdna, category_order)
annotate_p(ax, '5p Truncation', '3p Truncation', 130, df_ecdna, category_order)

# 5. Refine Aesthetics
ax.set_xlabel('', fontsize=14, fontweight='bold')
ax.set_ylabel('Maximum copy number of genomic segments', fontsize=14, fontweight='bold')

# Remove chart borders
sns.despine()

plt.tight_layout()
plt.savefig('/Users/admin/MSc_Project/Figure_3/Figure3c.png', dpi=300, transparent=True)
plt.show()