import sys
import pandas as pd
import numpy as np
import seaborn as sns
import os
import collections
from pycirclize import Circos

print(f"Python Executable: {sys.executable}")

input_file = "/home/yhshao/softwares/data_alphafold3_folder_backup/inference_results/stat_results/plot/phase2_stat_results.csv"
output_dir = "/home/yhshao/softwares/data_alphafold3_folder_backup/inference_results/stat_results/final_outputs"
os.makedirs(output_dir, exist_ok=True)

df = pd.read_csv(input_file)

print("Generating Chord Diagram (hit_rate) with pycirclize...")

# ==========================================
# 1. 准备数据：不进行 fdr 过滤，仅保留 hit_count > 0
# ==========================================
sig_links = df[df['hit_count'] > 0].copy()
sig_links['link_width'] = sig_links['hit_rate'] * 5

# 动态计算扇区大小
tf_sizes = sig_links.groupby('tf_family')['link_width'].sum().to_dict()
hormone_sizes = sig_links.groupby('phytohormone')['link_width'].sum().to_dict()
sectors = {}
sectors.update(tf_sizes)
sectors.update(hormone_sizes)

# 初始化 Circos
circos = Circos(sectors, space=2)

# 绘制扇区
hormones = df['phytohormone'].unique()
hormone_colors = dict(zip(hormones, sns.color_palette("Set2", len(hormones))))

for sector in circos.sectors:
    color = hormone_colors.get(sector.name, "lightgrey")
    sector.text(sector.name, r=120, size=10, orientation="vertical")
    sector.axis(fc=color, ec="white", alpha=0.8)

# 绘制连线
sector_cursors = collections.defaultdict(float)
for _, row in sig_links.iterrows():
    tf = row['tf_family']
    hormone = row['phytohormone']
    width = row['link_width']
    tf_start = sector_cursors[tf]
    tf_end = tf_start + width
    sector_cursors[tf] += width
    h_start = sector_cursors[hormone]
    h_end = h_start + width
    sector_cursors[hormone] += width
    link_color = hormone_colors[hormone]
    circos.link((tf, tf_start, tf_end), (hormone, h_start, h_end), color=link_color, alpha=0.4)

# 保存图像
fig_path = os.path.join(output_dir, "6_chord_hit_rate.png")
circos.savefig(fig_path, dpi=300)
print(f"Chord diagram (hit_rate) saved to: {fig_path}")


# ==========================================
# 2. 统计量计算与导出
# ==========================================
print("Exporting statistics for hit_rate chord diagram...")

total_link_width = sig_links['link_width'].sum()

# ------------------------------------------
# 2.1 Link-level statistics（每条弦的统计）
# ------------------------------------------
link_stats = sig_links[['tf_family', 'phytohormone', 'total_count', 'hit_count',
                         'hit_rate', 'avg_interaction_score', 'p_value', 'fdr']].copy()
link_stats.rename(columns={
    'tf_family':              'TF_Family',
    'phytohormone':           'Phytohormone',
    'total_count':            'N_Total (total number of docking pairs in this TF-hormone combination)',
    'hit_count':              'N_Hit (number of pairs exceeding the interaction threshold)',
    'hit_rate':               'Hit_Rate (N_Hit / N_Total, proportion of positive interactions)',
    'avg_interaction_score':  'Avg_IS (average interaction score of hit pairs)',
    'p_value':                'P_Value (one-sided Fisher exact test p-value)',
    'fdr':                    'FDR (Benjamini-Hochberg false discovery rate adjusted p-value)',
}, inplace=True)
link_stats['Link_Width (hit_rate * 5, scaled chord width used in diagram)'] = sig_links['link_width'].values
link_stats['Link_Width_Pct (percentage contribution to total chord width)'] = (
    sig_links['link_width'].values / total_link_width * 100
).round(4)

link_stats_path = os.path.join(output_dir, "6_chord_hit_rate_link_stats.csv")
link_stats.to_csv(link_stats_path, index=False)
print(f"  Link-level stats saved to: {link_stats_path}")

# ------------------------------------------
# 2.2 Sector-level statistics（每个扇区的统计）
# ------------------------------------------
# TF family 侧
tf_sector = sig_links.groupby('tf_family').agg(
    Degree=('phytohormone', 'nunique'),
    N_Hit_Sum=('hit_count', 'sum'),
    N_Total_Sum=('total_count', 'sum'),
    Link_Width_Sum=('link_width', 'sum'),
    Hit_Rate_Mean=('hit_rate', 'mean'),
    Hit_Rate_Median=('hit_rate', 'median'),
    Hit_Rate_SD=('hit_rate', 'std'),
).reset_index()
tf_sector.insert(0, 'Sector_Type', 'TF_Family')
tf_sector.rename(columns={'tf_family': 'Sector_Name'}, inplace=True)

# Phytohormone 侧
h_sector = sig_links.groupby('phytohormone').agg(
    Degree=('tf_family', 'nunique'),
    N_Hit_Sum=('hit_count', 'sum'),
    N_Total_Sum=('total_count', 'sum'),
    Link_Width_Sum=('link_width', 'sum'),
    Hit_Rate_Mean=('hit_rate', 'mean'),
    Hit_Rate_Median=('hit_rate', 'median'),
    Hit_Rate_SD=('hit_rate', 'std'),
).reset_index()
h_sector.insert(0, 'Sector_Type', 'Phytohormone')
h_sector.rename(columns={'phytohormone': 'Sector_Name'}, inplace=True)

sector_stats = pd.concat([tf_sector, h_sector], ignore_index=True)
sector_stats['Link_Width_Pct'] = (sector_stats['Link_Width_Sum'] / total_link_width * 100).round(4)
sector_stats['Weighted_Hit_Rate'] = (sector_stats['N_Hit_Sum'] / sector_stats['N_Total_Sum']).round(4)

sector_stats.rename(columns={
    'Sector_Type':       'Sector_Type (TF_Family or Phytohormone)',
    'Sector_Name':       'Sector_Name',
    'Degree':            'Degree (number of unique interaction partners)',
    'N_Hit_Sum':         'N_Hit_Sum (total hit count summed across all partners)',
    'N_Total_Sum':       'N_Total_Sum (total docking pairs summed across all partners)',
    'Link_Width_Sum':    'Link_Width_Sum (sum of chord widths at this sector)',
    'Hit_Rate_Mean':     'Hit_Rate_Mean (arithmetic mean of hit_rate across partners)',
    'Hit_Rate_Median':   'Hit_Rate_Median (median hit_rate across partners)',
    'Hit_Rate_SD':       'Hit_Rate_SD (standard deviation of hit_rate across partners)',
    'Link_Width_Pct':    'Link_Width_Pct (sector arc as percentage of total chord width)',
    'Weighted_Hit_Rate': 'Weighted_Hit_Rate (N_Hit_Sum / N_Total_Sum, sample-size-weighted hit rate)',
}, inplace=True)

sector_stats_path = os.path.join(output_dir, "6_chord_hit_rate_sector_stats.csv")
sector_stats.to_csv(sector_stats_path, index=False)
print(f"  Sector-level stats saved to: {sector_stats_path}")

# ------------------------------------------
# 2.3 Network-level summary（全局网络统计量）
# ------------------------------------------
n_tf = sig_links['tf_family'].nunique()
n_hormone = sig_links['phytohormone'].nunique()
n_links = len(sig_links)
max_possible_links = n_tf * n_hormone
network_density = n_links / max_possible_links if max_possible_links > 0 else 0

network_rows = [
    ('N_TF_Families',        n_tf,
     'Number of TF (transcription factor) families with at least one hit'),
    ('N_Phytohormones',      n_hormone,
     'Number of phytohormones with at least one hit'),
    ('N_Sectors_Total',      n_tf + n_hormone,
     'Total number of sectors (arcs) in the chord diagram'),
    ('N_Links',              n_links,
     'Total number of chords (TF-hormone pairs with hit_count > 0)'),
    ('Max_Possible_Links',   max_possible_links,
     'Maximum possible links (N_TF_Families * N_Phytohormones)'),
    ('Network_Density',      round(network_density, 4),
     'Bipartite network density (N_Links / Max_Possible_Links)'),
    ('Total_Link_Width',     round(total_link_width, 4),
     'Sum of all chord widths (sum of hit_rate * 5)'),
    ('Mean_Link_Width',      round(sig_links['link_width'].mean(), 4),
     'Arithmetic mean of chord width across all links'),
    ('Median_Link_Width',    round(sig_links['link_width'].median(), 4),
     'Median chord width across all links'),
    ('SD_Link_Width',        round(sig_links['link_width'].std(), 4),
     'SD (standard deviation) of chord width across all links'),
    ('Mean_Hit_Rate',        round(sig_links['hit_rate'].mean(), 4),
     'Arithmetic mean of hit_rate across all links'),
    ('Median_Hit_Rate',      round(sig_links['hit_rate'].median(), 4),
     'Median hit_rate across all links'),
    ('SD_Hit_Rate',          round(sig_links['hit_rate'].std(), 4),
     'SD (standard deviation) of hit_rate across all links'),
    ('Min_Hit_Rate',         round(sig_links['hit_rate'].min(), 4),
     'Minimum hit_rate among all links'),
    ('Max_Hit_Rate',         round(sig_links['hit_rate'].max(), 4),
     'Maximum hit_rate among all links'),
    ('IQR_Hit_Rate',         round(sig_links['hit_rate'].quantile(0.75) - sig_links['hit_rate'].quantile(0.25), 4),
     'IQR (interquartile range, Q3 - Q1) of hit_rate'),
    ('Total_Hit_Count',      int(sig_links['hit_count'].sum()),
     'Sum of hit_count across all links'),
    ('Total_Docking_Pairs',  int(sig_links['total_count'].sum()),
     'Sum of total_count (docking pairs) across all links'),
    ('Overall_Hit_Rate',     round(sig_links['hit_count'].sum() / sig_links['total_count'].sum(), 4),
     'Weighted overall hit rate (Total_Hit_Count / Total_Docking_Pairs)'),
    ('N_FDR_Sig_Links',      int((sig_links['fdr'] < 0.05).sum()),
     'Number of links with FDR (Benjamini-Hochberg) < 0.05'),
    ('Pct_FDR_Sig_Links',    round((sig_links['fdr'] < 0.05).sum() / n_links * 100, 2),
     'Percentage of links with FDR < 0.05'),
]

network_df = pd.DataFrame(network_rows, columns=['Statistic', 'Value', 'Description (full name and explanation)'])
network_stats_path = os.path.join(output_dir, "6_chord_hit_rate_network_stats.csv")
network_df.to_csv(network_stats_path, index=False)
print(f"  Network-level stats saved to: {network_stats_path}")

print("Done.")


print(f"Python Executable: {sys.executable}")

input_file = "/home/yhshao/softwares/data_alphafold3_folder_backup/inference_results/stat_results/plot/phase2_stat_results.csv"
output_dir = "/home/yhshao/softwares/data_alphafold3_folder_backup/inference_results/stat_results/final_outputs"
os.makedirs(output_dir, exist_ok=True)

df = pd.read_csv(input_file)

print("Generating Chord Diagram (avg_interaction_score) with pycirclize...")

# ==========================================
# 1. 准备数据：不进行 fdr 过滤，仅保留 hit_count > 0
# ==========================================
sig_links = df[df['hit_count'] > 0].copy()
sig_links['link_width'] = sig_links['avg_interaction_score'] * 5

# 动态计算扇区大小
tf_sizes = sig_links.groupby('tf_family')['link_width'].sum().to_dict()
hormone_sizes = sig_links.groupby('phytohormone')['link_width'].sum().to_dict()
sectors = {}
sectors.update(tf_sizes)
sectors.update(hormone_sizes)

# 初始化 Circos
circos = Circos(sectors, space=2)

# 绘制扇区 —— 使用 husl 调色板
hormones = df['phytohormone'].unique()
hormone_colors = dict(zip(hormones, sns.color_palette("husl", len(hormones))))

for sector in circos.sectors:
    color = hormone_colors.get(sector.name, "silver")
    sector.text(sector.name, r=120, size=10, orientation="vertical")
    sector.axis(fc=color, ec="white", alpha=0.8)

# 绘制连线
sector_cursors = collections.defaultdict(float)
for _, row in sig_links.iterrows():
    tf = row['tf_family']
    hormone = row['phytohormone']
    width = row['link_width']
    tf_start = sector_cursors[tf]
    tf_end = tf_start + width
    sector_cursors[tf] += width
    h_start = sector_cursors[hormone]
    h_end = h_start + width
    sector_cursors[hormone] += width
    link_color = hormone_colors[hormone]
    circos.link((tf, tf_start, tf_end), (hormone, h_start, h_end), color=link_color, alpha=0.4)

# 保存图像
fig_path = os.path.join(output_dir, "6_chord_avg_interaction_score.png")
circos.savefig(fig_path, dpi=300)
print(f"Chord diagram (avg_interaction_score) saved to: {fig_path}")


# ==========================================
# 2. 统计量计算与导出
# ==========================================
print("Exporting statistics for avg_interaction_score chord diagram...")

total_link_width = sig_links['link_width'].sum()

# ------------------------------------------
# 2.1 Link-level statistics（每条弦的统计）
# ------------------------------------------
link_stats = sig_links[['tf_family', 'phytohormone', 'total_count', 'hit_count',
                         'hit_rate', 'avg_interaction_score', 'p_value', 'fdr']].copy()
link_stats.rename(columns={
    'tf_family':              'TF_Family',
    'phytohormone':           'Phytohormone',
    'total_count':            'N_Total (total number of docking pairs in this TF-hormone combination)',
    'hit_count':              'N_Hit (number of pairs exceeding the interaction threshold)',
    'hit_rate':               'Hit_Rate (N_Hit / N_Total, proportion of positive interactions)',
    'avg_interaction_score':  'Avg_IS (average interaction score of hit pairs)',
    'p_value':                'P_Value (one-sided Fisher exact test p-value)',
    'fdr':                    'FDR (Benjamini-Hochberg false discovery rate adjusted p-value)',
}, inplace=True)
link_stats['Link_Width (avg_interaction_score * 5, scaled chord width used in diagram)'] = sig_links['link_width'].values
link_stats['Link_Width_Pct (percentage contribution to total chord width)'] = (
    sig_links['link_width'].values / total_link_width * 100
).round(4)

link_stats_path = os.path.join(output_dir, "6_chord_avg_interaction_score_link_stats.csv")
link_stats.to_csv(link_stats_path, index=False)
print(f"  Link-level stats saved to: {link_stats_path}")

# ------------------------------------------
# 2.2 Sector-level statistics（每个扇区的统计）
# ------------------------------------------
# TF family 侧
tf_sector = sig_links.groupby('tf_family').agg(
    Degree=('phytohormone', 'nunique'),
    N_Hit_Sum=('hit_count', 'sum'),
    N_Total_Sum=('total_count', 'sum'),
    Link_Width_Sum=('link_width', 'sum'),
    Avg_IS_Mean=('avg_interaction_score', 'mean'),
    Avg_IS_Median=('avg_interaction_score', 'median'),
    Avg_IS_SD=('avg_interaction_score', 'std'),
).reset_index()
tf_sector.insert(0, 'Sector_Type', 'TF_Family')
tf_sector.rename(columns={'tf_family': 'Sector_Name'}, inplace=True)

# Phytohormone 侧
h_sector = sig_links.groupby('phytohormone').agg(
    Degree=('tf_family', 'nunique'),
    N_Hit_Sum=('hit_count', 'sum'),
    N_Total_Sum=('total_count', 'sum'),
    Link_Width_Sum=('link_width', 'sum'),
    Avg_IS_Mean=('avg_interaction_score', 'mean'),
    Avg_IS_Median=('avg_interaction_score', 'median'),
    Avg_IS_SD=('avg_interaction_score', 'std'),
).reset_index()
h_sector.insert(0, 'Sector_Type', 'Phytohormone')
h_sector.rename(columns={'phytohormone': 'Sector_Name'}, inplace=True)

sector_stats = pd.concat([tf_sector, h_sector], ignore_index=True)
sector_stats['Link_Width_Pct'] = (sector_stats['Link_Width_Sum'] / total_link_width * 100).round(4)

# 加权平均交互分数：以 hit_count 为权重
weighted_avg_is_tf = sig_links.groupby('tf_family').apply(
    lambda g: np.average(g['avg_interaction_score'], weights=g['hit_count'])
).reset_index()
weighted_avg_is_tf.columns = ['Sector_Name', 'Weighted_Avg_IS']

weighted_avg_is_h = sig_links.groupby('phytohormone').apply(
    lambda g: np.average(g['avg_interaction_score'], weights=g['hit_count'])
).reset_index()
weighted_avg_is_h.columns = ['Sector_Name', 'Weighted_Avg_IS']

weighted_avg_is = pd.concat([weighted_avg_is_tf, weighted_avg_is_h], ignore_index=True)
sector_stats = sector_stats.merge(weighted_avg_is, on='Sector_Name', how='left')

sector_stats.rename(columns={
    'Sector_Type':      'Sector_Type (TF_Family or Phytohormone)',
    'Sector_Name':      'Sector_Name',
    'Degree':           'Degree (number of unique interaction partners)',
    'N_Hit_Sum':        'N_Hit_Sum (total hit count summed across all partners)',
    'N_Total_Sum':      'N_Total_Sum (total docking pairs summed across all partners)',
    'Link_Width_Sum':   'Link_Width_Sum (sum of chord widths at this sector)',
    'Avg_IS_Mean':      'Avg_IS_Mean (arithmetic mean of avg_interaction_score across partners)',
    'Avg_IS_Median':    'Avg_IS_Median (median avg_interaction_score across partners)',
    'Avg_IS_SD':        'Avg_IS_SD (SD, standard deviation of avg_interaction_score across partners)',
    'Link_Width_Pct':   'Link_Width_Pct (sector arc as percentage of total chord width)',
    'Weighted_Avg_IS':  'Weighted_Avg_IS (hit_count-weighted mean of avg_interaction_score)',
}, inplace=True)

sector_stats_path = os.path.join(output_dir, "6_chord_avg_interaction_score_sector_stats.csv")
sector_stats.to_csv(sector_stats_path, index=False)
print(f"  Sector-level stats saved to: {sector_stats_path}")

# ------------------------------------------
# 2.3 Network-level summary（全局网络统计量）
# ------------------------------------------
n_tf = sig_links['tf_family'].nunique()
n_hormone = sig_links['phytohormone'].nunique()
n_links = len(sig_links)
max_possible_links = n_tf * n_hormone
network_density = n_links / max_possible_links if max_possible_links > 0 else 0

# 全局加权平均交互分数
overall_weighted_avg_is = np.average(sig_links['avg_interaction_score'], weights=sig_links['hit_count'])

network_rows = [
    ('N_TF_Families',           n_tf,
     'Number of TF (transcription factor) families with at least one hit'),
    ('N_Phytohormones',         n_hormone,
     'Number of phytohormones with at least one hit'),
    ('N_Sectors_Total',         n_tf + n_hormone,
     'Total number of sectors (arcs) in the chord diagram'),
    ('N_Links',                 n_links,
     'Total number of chords (TF-hormone pairs with hit_count > 0)'),
    ('Max_Possible_Links',      max_possible_links,
     'Maximum possible links (N_TF_Families * N_Phytohormones)'),
    ('Network_Density',         round(network_density, 4),
     'Bipartite network density (N_Links / Max_Possible_Links)'),
    ('Total_Link_Width',        round(total_link_width, 4),
     'Sum of all chord widths (sum of avg_interaction_score * 5)'),
    ('Mean_Link_Width',         round(sig_links['link_width'].mean(), 4),
     'Arithmetic mean of chord width across all links'),
    ('Median_Link_Width',       round(sig_links['link_width'].median(), 4),
     'Median chord width across all links'),
    ('SD_Link_Width',           round(sig_links['link_width'].std(), 4),
     'SD (standard deviation) of chord width across all links'),
    ('Mean_Avg_IS',             round(sig_links['avg_interaction_score'].mean(), 4),
     'Arithmetic mean of Avg_IS (average interaction score) across all links'),
    ('Median_Avg_IS',           round(sig_links['avg_interaction_score'].median(), 4),
     'Median Avg_IS across all links'),
    ('SD_Avg_IS',               round(sig_links['avg_interaction_score'].std(), 4),
     'SD (standard deviation) of Avg_IS across all links'),
    ('Min_Avg_IS',              round(sig_links['avg_interaction_score'].min(), 4),
     'Minimum Avg_IS among all links'),
    ('Max_Avg_IS',              round(sig_links['avg_interaction_score'].max(), 4),
     'Maximum Avg_IS among all links'),
    ('IQR_Avg_IS',              round(sig_links['avg_interaction_score'].quantile(0.75) - sig_links['avg_interaction_score'].quantile(0.25), 4),
     'IQR (interquartile range, Q3 - Q1) of Avg_IS'),
    ('Weighted_Mean_Avg_IS',    round(overall_weighted_avg_is, 4),
     'Hit_count-weighted mean of Avg_IS across all links'),
    ('Total_Hit_Count',         int(sig_links['hit_count'].sum()),
     'Sum of hit_count across all links'),
    ('Total_Docking_Pairs',     int(sig_links['total_count'].sum()),
     'Sum of total_count (docking pairs) across all links'),
    ('Overall_Hit_Rate',        round(sig_links['hit_count'].sum() / sig_links['total_count'].sum(), 4),
     'Weighted overall hit rate (Total_Hit_Count / Total_Docking_Pairs)'),
    ('N_FDR_Sig_Links',         int((sig_links['fdr'] < 0.05).sum()),
     'Number of links with FDR (Benjamini-Hochberg) < 0.05'),
    ('Pct_FDR_Sig_Links',       round((sig_links['fdr'] < 0.05).sum() / n_links * 100, 2),
     'Percentage of links with FDR < 0.05'),
]

network_df = pd.DataFrame(network_rows, columns=['Statistic', 'Value', 'Description (full name and explanation)'])
network_stats_path = os.path.join(output_dir, "6_chord_avg_interaction_score_network_stats.csv")
network_df.to_csv(network_stats_path, index=False)
print(f"  Network-level stats saved to: {network_stats_path}")

print("Done.")