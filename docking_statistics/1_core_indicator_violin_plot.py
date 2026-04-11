import matplotlib.pyplot as plt
import seaborn as sns
import pandas as pd
import numpy as np
import os
from scipy import stats as sp_stats

# ── 路径设置 ──
INPUT_CSV = '/home/yhshao/softwares/data_alphafold3_folder_backup/inference_results/stat_results/summary.csv'
OUTPUT_DIR = '/home/yhshao/softwares/data_alphafold3_folder_backup/inference_results/stat_results/final_outputs'
PREFIX = '1_violin_'
os.makedirs(OUTPUT_DIR, exist_ok=True)

# ── 1. 读取与清洗 ──
df = pd.read_csv(INPUT_CSV)
df['plddt_pocket_protein_avg'] = pd.to_numeric(df['plddt_pocket_protein_avg'], errors='coerce').fillna(0)
df['pae_pocket_min_avg'] = pd.to_numeric(df['pae_pocket_min_avg'], errors='coerce').fillna(35)

# ── 2. 指标配置 ──
plot_configs = [
    {'col': 'iptm',                     'ylim': (0, 1.05),   'title': 'iptm Distribution',                  'ylabel': 'iptm Score',  'color': '#8DA0CB'},
    {'col': 'plddt_ligand_avg',         'ylim': (0, 105),    'title': 'Ligand pLDDT Distribution',           'ylabel': 'pLDDT Score', 'color': '#66C2A5'},
    {'col': 'plddt_pocket_protein_avg', 'ylim': (-5, 105),   'title': 'Pocket Protein pLDDT Distribution',   'ylabel': 'pLDDT Score', 'color': '#FC8D62'},
    {'col': 'pae_pocket_min_avg',       'ylim': (0, 37),     'title': 'Pocket PAE Min Distribution',         'ylabel': 'PAE Score',   'color': '#E78AC3'},
]

# ── 3. 计算详细统计量 ──
stats_rows = []
for config in plot_configs:
    col = config['col']
    s = df[col].dropna()

    row = {
        'Metric': col,
        'N (Sample Size)': len(s),
        'Mean (Arithmetic Mean)': round(s.mean(), 4),
        'SD (Standard Deviation)': round(s.std(), 4),
        'SEM (Standard Error of the Mean)': round(s.sem(), 4),
        'Median (50th Percentile)': round(s.median(), 4),
        'Min (Minimum Value)': round(s.min(), 4),
        'Max (Maximum Value)': round(s.max(), 4),
        'Range (Max − Min)': round(s.max() - s.min(), 4),
        'Q1 (25th Percentile / 1st Quartile)': round(s.quantile(0.25), 4),
        'Q3 (75th Percentile / 3rd Quartile)': round(s.quantile(0.75), 4),
        'IQR (Interquartile Range, Q3 − Q1)': round(s.quantile(0.75) - s.quantile(0.25), 4),
        'Skewness (Distribution Asymmetry)': round(s.skew(), 4),
        'Kurtosis (Distribution Tailedness, excess)': round(s.kurtosis(), 4),
        'CV% (Coefficient of Variation, SD/Mean × 100)': round((s.std() / s.mean()) * 100, 4) if s.mean() != 0 else np.nan,
        '95% CI Lower (Lower Bound of 95% Confidence Interval for Mean)': round(s.mean() - 1.96 * s.sem(), 4),
        '95% CI Upper (Upper Bound of 95% Confidence Interval for Mean)': round(s.mean() + 1.96 * s.sem(), 4),
        'Shapiro-Wilk W (Normality Test Statistic)': round(sp_stats.shapiro(s.sample(min(len(s), 5000), random_state=42))[0], 4),
        'Shapiro-Wilk p-value (Normality Test p-value)': f"{sp_stats.shapiro(s.sample(min(len(s), 5000), random_state=42))[1]:.4e}",
    }
    stats_rows.append(row)

stats_df = pd.DataFrame(stats_rows)

# ── 4. 导出统计量为 CSV ──
stats_path = os.path.join(OUTPUT_DIR, f'{PREFIX}statistics.csv')
stats_df.to_csv(stats_path, index=False)
print(f'[✓] 统计量已导出: {stats_path}')

# ── 5. 绘图 ──
sns.set_theme(style="ticks", context="paper", font_scale=1.4)
fig, axes = plt.subplots(2, 2, figsize=(14, 12))
axes = axes.flatten()

for i, config in enumerate(plot_configs):
    ax = axes[i]
    col = config['col']

    sns.violinplot(
        y=df[col], ax=ax, color=config['color'],
        inner='quartile', cut=0,
        linewidth=1.5, saturation=0.75
    )
    sns.stripplot(
        y=df[col], ax=ax, color='black',
        size=1.5, alpha=0.05, jitter=True, zorder=1
    )

    ax.set_title(config['title'], fontweight='bold', pad=12)
    ax.set_ylabel(config['ylabel'])
    ax.set_xlabel('')
    ax.set_ylim(config['ylim'])
    ax.yaxis.grid(True, linestyle='--', which='major', color='grey', alpha=0.5)
    sns.despine(ax=ax, offset=5, trim=False)

plt.tight_layout()

# ── 6. 导出图像 ──
fig_path = os.path.join(OUTPUT_DIR, f'{PREFIX}plot.pdf')
fig.savefig(fig_path, dpi=300, bbox_inches='tight')
print(f'[✓] 图像已导出: {fig_path}')

plt.show()