
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

# Set font to Arial and set base size
plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['Arial', 'DejaVu Sans']
plt.rcParams['font.size'] = 11

# Load and prepare data
df = pd.read_csv('/Users/admin/MSc_Project/Figure_3/Figure3a.csv')
df.rename(columns={df.columns[0]: 'Breakpoint'}, inplace=True)
categories = ['Exon', 'Intron', 'Intergenic', 'N/A']
colors = ['darkseagreen', 'skyblue', 'pink', 'olive']

def plot_final_pie(ax, data, title):
    total = sum(data)
    percents = [(val / total) * 100 for val in data]
    min_idx = np.argmin(data)  # Find the smallest slice
    
    # Draw pie
    wedges, _ = ax.pie(data, startangle=140, colors=colors, 
                       wedgeprops=dict(edgecolor='white', linewidth=1))

    for i, p in enumerate(wedges):
        ang = (p.theta2 - p.theta1) / 2. + p.theta1
        y = np.sin(np.deg2rad(ang))
        x = np.cos(np.deg2rad(ang))
        perc_text = f"{percents[i]:.1f}%"
        
        if i == min_idx:
            # Stick annotation for the smallest slice
            ha = "left" if x > 0 else "right"
            kw = dict(arrowprops=dict(arrowstyle="-", color='black'), va="center")
            ax.annotate(f"{categories[i]} ({perc_text})", xy=(x, y), xytext=(1.25*x, 1.25*y),
                        horizontalalignment=ha, **kw)
        else:
            # Internal label for larger slices
            ax.text(0.7*x, 0.7*y, perc_text, ha='center', va='center', fontweight='bold')

    ax.set_title(title, fontweight='bold', pad=-5)
    return wedges

# Set up figure with space on the left for the legend
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(6, 7))
fig.patch.set_facecolor('none')  # Remove figure background
ax1.set_facecolor('none')        # Remove axes background
ax2.set_facecolor('none')

data_5bp = df[df['Breakpoint'] == '5_BP'][categories].iloc[0]
wedges = plot_final_pie(ax1, data_5bp, "5'BP Transcript Functions")

data_3bp = df[df['Breakpoint'] == '3_BP'][categories].iloc[0]
plot_final_pie(ax2, data_3bp, "3'BP Transcript Functions")

# Minimize margins and spacing
# left=0.18 and bbox_to_anchor=(0.08) brings legend and charts close
plt.subplots_adjust(left=0.18, right=0.98, hspace=0.02, top=0.98, bottom=0.02)

# Legend placement (palette)
fig.legend(wedges, categories, loc='center left', bbox_to_anchor=(0.01, 0.5), 
           title="Transcript function", frameon=False, labelspacing=0.5)

plt.savefig('/Users/admin/MSc_Project/Figure_3/Figure3a.png', dpi=300, bbox_inches='tight', transparent=True)
plt.show()