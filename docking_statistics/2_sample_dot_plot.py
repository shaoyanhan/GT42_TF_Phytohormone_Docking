"""
统计量导出
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

# ==========================================
# 1. 数据读取与预处理
# ==========================================
df = pd.read_csv('/home/yhshao/softwares/data_alphafold3_folder_backup/inference_results/stat_results/summary.csv')
df_clean = df.copy()

# 输出路径
output_dir = '/home/yhshao/softwares/data_alphafold3_folder_backup/inference_results/stat_results/final_outputs'
import os
os.makedirs(output_dir, exist_ok=True)

# 检测缺失值
null_mask = df_clean['plddt_pocket_protein_avg'].isna() | df_clean['pae_pocket_min_avg'].isna()
print(f"检测到 {null_mask.sum()} 个含有 null 的样本 (将被标记为黑色)")

# 数据清洗与填充
df_clean['plddt_pocket_protein_avg'] = df_clean['plddt_pocket_protein_avg'].fillna(0)
df_clean['pae_pocket_min_avg'] = df_clean['pae_pocket_min_avg'].fillna(35)

numeric_cols = ['iptm', 'plddt_ligand_avg', 'plddt_pocket_protein_avg', 'pae_pocket_min_avg', 'has_clash']
for col in numeric_cols:
    df_clean[col] = pd.to_numeric(df_clean[col], errors='coerce')

# ==========================================
# 2. 质量分类逻辑
# ==========================================
cond_high = (
    (df_clean['has_clash'] == 0) &
    (df_clean['iptm'] >= 0.8) &
    (df_clean['plddt_ligand_avg'] >= 90) &
    (df_clean['plddt_pocket_protein_avg'] >= 90) &
    (df_clean['pae_pocket_min_avg'] <= 5)
)

cond_medium = (
    (~cond_high) &
    (df_clean['has_clash'] == 0) &
    (df_clean['iptm'] >= 0.6) &
    (df_clean['plddt_ligand_avg'] >= 70) &
    (df_clean['plddt_pocket_protein_avg'] >= 70) &
    (df_clean['pae_pocket_min_avg'] <= 5)
)

df_clean['Quality'] = 'Low'
df_clean.loc[cond_medium, 'Quality'] = 'Medium'
df_clean.loc[cond_high, 'Quality'] = 'High'
df_clean.loc[null_mask, 'Quality'] = 'Missing'

quality_order = {'Low': 0, 'Medium': 1, 'High': 2, 'Missing': 3}
df_sorted = df_clean.sort_values(by='Quality', key=lambda x: x.map(quality_order))

print("\n分类统计结果：")
print(df_sorted['Quality'].value_counts())

# ==========================================
# 3. 详细统计量计算与导出
# ==========================================
# 使用原始数据（未填充）计算统计量，Missing 组不参与指标统计
df_stats_src = df.copy()
df_stats_src['Quality'] = df_clean['Quality']

metrics = ['iptm', 'plddt_ligand_avg', 'plddt_pocket_protein_avg', 'pae_pocket_min_avg', 'has_clash']
quality_groups = ['High', 'Medium', 'Low', 'Missing', 'All']

# 指标全称映射
metric_fullnames = {
    'iptm': 'interface predicted TM-score',
    'plddt_ligand_avg': 'average pLDDT of ligand atoms (predicted Local Distance Difference Test)',
    'plddt_pocket_protein_avg': 'average pLDDT of pocket protein residues (predicted Local Distance Difference Test)',
    'pae_pocket_min_avg': 'average minimum PAE of pocket residues (Predicted Aligned Error)',
    'has_clash': 'steric clash flag (0 = no clash, 1 = clash detected)',
}

rows = []

for group in quality_groups:
    if group == 'All':
        subset = df_stats_src
    else:
        subset = df_stats_src[df_stats_src['Quality'] == group]

    n = len(subset)

    for metric in metrics:
        col_data = pd.to_numeric(subset[metric], errors='coerce')
        valid = col_data.dropna()
        n_valid = len(valid)
        n_missing = n - n_valid

        if n_valid == 0:
            row = {
                'Quality_Group': group,
                'Metric': metric,
                'Metric_Full_Name': metric_fullnames[metric],
                'N (total sample count)': n,
                'N_valid (non-missing count)': 0,
                'N_missing (missing count)': n_missing,
                'Mean (arithmetic mean)': np.nan,
                'Std (standard deviation)': np.nan,
                'Min (minimum)': np.nan,
                'Q1 (25th percentile)': np.nan,
                'Median (50th percentile)': np.nan,
                'Q3 (75th percentile)': np.nan,
                'Max (maximum)': np.nan,
                'IQR (interquartile range, Q3-Q1)': np.nan,
                'Skewness (distribution asymmetry)': np.nan,
                'Kurtosis (distribution tail heaviness, excess)': np.nan,
                'CV (coefficient of variation, Std/Mean)': np.nan,
                'SE (standard error of the mean, Std/sqrt(N))': np.nan,
            }
        else:
            q1 = valid.quantile(0.25)
            q3 = valid.quantile(0.75)
            mean_val = valid.mean()
            std_val = valid.std()
            row = {
                'Quality_Group': group,
                'Metric': metric,
                'Metric_Full_Name': metric_fullnames[metric],
                'N (total sample count)': n,
                'N_valid (non-missing count)': n_valid,
                'N_missing (missing count)': n_missing,
                'Mean (arithmetic mean)': round(mean_val, 4),
                'Std (standard deviation)': round(std_val, 4),
                'Min (minimum)': round(valid.min(), 4),
                'Q1 (25th percentile)': round(q1, 4),
                'Median (50th percentile)': round(valid.median(), 4),
                'Q3 (75th percentile)': round(q3, 4),
                'Max (maximum)': round(valid.max(), 4),
                'IQR (interquartile range, Q3-Q1)': round(q3 - q1, 4),
                'Skewness (distribution asymmetry)': round(valid.skew(), 4),
                'Kurtosis (distribution tail heaviness, excess)': round(valid.kurtosis(), 4),
                'CV (coefficient of variation, Std/Mean)': round(std_val / mean_val, 4) if mean_val != 0 else np.nan,
                'SE (standard error of the mean, Std/sqrt(N))': round(std_val / np.sqrt(n_valid), 4),
            }
        rows.append(row)

df_stats = pd.DataFrame(rows)

# 追加一个质量分类汇总表
summary_rows = []
for group in quality_groups:
    if group == 'All':
        n = len(df_stats_src)
    else:
        n = (df_stats_src['Quality'] == group).sum()
    pct = round(n / len(df_stats_src) * 100, 2)
    # has_clash 统计
    if group == 'All':
        clash_count = (pd.to_numeric(df_stats_src['has_clash'], errors='coerce') == 1).sum()
    else:
        sub = df_stats_src[df_stats_src['Quality'] == group]
        clash_count = (pd.to_numeric(sub['has_clash'], errors='coerce') == 1).sum()
    summary_rows.append({
        'Quality_Group': group,
        'Count': n,
        'Percentage (%)': pct,
        'Clash_Count (samples with has_clash=1)': int(clash_count),
    })
df_summary = pd.DataFrame(summary_rows)

# 导出为 CSV
stats_path = os.path.join(output_dir, '2_dot_descriptive_statistics.csv')
df_stats.to_csv(stats_path, index=False)
print(f"\n统计量已导出: {stats_path}")

summary_path = os.path.join(output_dir, '2_dot_quality_summary.csv')
df_summary.to_csv(summary_path, index=False)
print(f"分类汇总已导出: {summary_path}")

# ==========================================
# 4. 拼接三张散点图为一张图像
# ==========================================
colors = {'High': '#2ca02c', 'Medium': '#ff7f0e', 'Low': '#d62728', 'Missing': 'black'}

def plot_panel(ax, data, x_col, y_col, x_lines, y_lines, x_label, y_label, panel_label, force_ylim=None):
    for quality in ['Low', 'Medium', 'High', 'Missing']:
        subset = data[data['Quality'] == quality]
        if len(subset) == 0:
            continue
        alpha_val = 0.5 if quality == 'Missing' else 0.6
        ax.scatter(
            subset[x_col], subset[y_col],
            c=colors[quality], label=quality,
            s=2, alpha=alpha_val, edgecolors='none'
        )

    line_style = {'color': 'gray', 'linestyle': '--', 'linewidth': 1}
    for x_val in x_lines:
        ax.axvline(x=x_val, **line_style)
    for y_val in y_lines:
        ax.axhline(y=y_val, **line_style)

    ax.set_xlabel(x_label, fontsize=11, fontweight='bold')
    ax.set_ylabel(y_label, fontsize=11, fontweight='bold')
    ax.tick_params(labelsize=9)

    if force_ylim:
        ax.set_ylim(force_ylim)

    # 子图编号
    ax.text(-0.12, 1.05, panel_label, transform=ax.transAxes,
            fontsize=14, fontweight='bold', va='top', ha='left')

fig, axes = plt.subplots(1, 3, figsize=(21, 6), dpi=300)

# (A) iptm vs plddt_ligand_avg
plot_panel(axes[0], df_sorted, 'iptm', 'plddt_ligand_avg',
           [0.6, 0.8], [70, 90],
           'iptm', 'plddt_ligand_avg', 'A')

# (B) iptm vs plddt_pocket_protein_avg
plot_panel(axes[1], df_sorted, 'iptm', 'plddt_pocket_protein_avg',
           [0.6, 0.8], [70, 90],
           'iptm', 'plddt_pocket_protein_avg', 'B',
           force_ylim=(-5, 105))

# (C) iptm vs pae_pocket_min_avg
plot_panel(axes[2], df_sorted, 'iptm', 'pae_pocket_min_avg',
           [0.6, 0.8], [5],
           'iptm', 'pae_pocket_min_avg', 'C',
           force_ylim=(-2, 40))

# 统一图例（只取一个子图的句柄，避免重复）
handles, labels = axes[0].get_legend_handles_labels()
fig.legend(handles, labels, title='Quality', loc='upper right',
           bbox_to_anchor=(0.99, 0.98), frameon=False, markerscale=6, fontsize=10)

plt.tight_layout(rect=[0, 0, 0.95, 1])

fig_path = os.path.join(output_dir, '2_dot_scatter_combined.png')
plt.savefig(fig_path, bbox_inches='tight')
plt.close()
print(f"拼接图像已导出: {fig_path}")

print("\n===== 全部导出完成 =====")