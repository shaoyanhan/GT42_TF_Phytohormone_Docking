"""
统计量导出
"""


import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
from scipy import stats
import os
import warnings
warnings.filterwarnings('ignore')

# ============================
# 0. 路径配置
# ============================
input_file = '/home/yhshao/softwares/data_alphafold3_folder_backup/inference_results/stat_results/high_mid.csv'
output_dir = '/home/yhshao/softwares/data_alphafold3_folder_backup/inference_results/stat_results/final_outputs'
prefix = '4_violin_'

os.makedirs(output_dir, exist_ok=True)

# ============================
# 1. 读取数据
# ============================
try:
    df = pd.read_csv(input_file)
except FileNotFoundError:
    print(f"错误：找不到文件 {input_file}，请确保已生成该文件。")
    raise

# ============================
# 2. 计算详细描述性统计量
# ============================
col = 'pae_pocket_min_avg'
groups = df.groupby('phytohormone')[col]

stats_records = []
for name, group in groups:
    data = group.dropna().values
    n = len(data)

    # --- 基础描述统计 ---
    mean_val = np.mean(data)
    std_val = np.std(data, ddof=1)           # 样本标准差
    sem_val = stats.sem(data)                 # 均值标准误
    median_val = np.median(data)
    min_val = np.min(data)
    max_val = np.max(data)
    range_val = max_val - min_val

    # --- 分位数 ---
    q25 = np.percentile(data, 25)
    q75 = np.percentile(data, 75)
    iqr_val = q75 - q25                      # 四分位距
    q05 = np.percentile(data, 5)
    q95 = np.percentile(data, 95)
    q10 = np.percentile(data, 10)
    q90 = np.percentile(data, 90)

    # --- 95% 置信区间 (基于 t 分布) ---
    ci95 = stats.t.interval(0.95, df=n - 1, loc=mean_val, scale=sem_val)

    # --- 分布形态指标 ---
    skew_val = stats.skew(data, bias=False)
    kurt_val = stats.kurtosis(data, bias=False)  # excess kurtosis
    cv_val = (std_val / mean_val * 100) if mean_val != 0 else np.nan

    # --- 正态性检验 ---
    if 8 <= n <= 5000:
        shapiro_stat, shapiro_p = stats.shapiro(data)
    else:
        shapiro_stat, shapiro_p = np.nan, np.nan

    # D'Agostino-Pearson omnibus test (需要 n >= 20)
    if n >= 20:
        dagostino_stat, dagostino_p = stats.normaltest(data)
    else:
        dagostino_stat, dagostino_p = np.nan, np.nan

    stats_records.append({
        'Phytohormone': name,
        'N (Sample Size)': n,
        'Mean': round(mean_val, 4),
        'SD (Standard Deviation)': round(std_val, 4),
        'SEM (Standard Error of Mean)': round(sem_val, 4),
        'Median': round(median_val, 4),
        'Min (Minimum)': round(min_val, 4),
        'Max (Maximum)': round(max_val, 4),
        'Range (Max - Min)': round(range_val, 4),
        'Q1 (25th Percentile)': round(q25, 4),
        'Q3 (75th Percentile)': round(q75, 4),
        'IQR (Interquartile Range, Q3 - Q1)': round(iqr_val, 4),
        'P5 (5th Percentile)': round(q05, 4),
        'P10 (10th Percentile)': round(q10, 4),
        'P90 (90th Percentile)': round(q90, 4),
        'P95 (95th Percentile)': round(q95, 4),
        '95% CI Lower (Confidence Interval)': round(ci95[0], 4),
        '95% CI Upper (Confidence Interval)': round(ci95[1], 4),
        'Skewness': round(skew_val, 4),
        'Kurtosis (Excess)': round(kurt_val, 4),
        'CV% (Coefficient of Variation, %)': round(cv_val, 2) if not np.isnan(cv_val) else np.nan,
        'Shapiro-Wilk W': round(shapiro_stat, 4) if not np.isnan(shapiro_stat) else np.nan,
        'Shapiro-Wilk p-value': f'{shapiro_p:.2e}' if not np.isnan(shapiro_p) else np.nan,
        "D'Agostino-Pearson K2": round(dagostino_stat, 4) if not np.isnan(dagostino_stat) else np.nan,
        "D'Agostino-Pearson p-value": f'{dagostino_p:.2e}' if not np.isnan(dagostino_p) else np.nan,
    })

stats_df = pd.DataFrame(stats_records)

# ============================
# 3. 导出统计量表格 (CSV)
# ============================
stats_csv_path = os.path.join(output_dir, f'{prefix}descriptive_statistics.csv')
stats_df.to_csv(stats_csv_path, index=False)
print(f"[✓] 描述性统计量已导出: {stats_csv_path}")

# ============================
# 4. 导出缩写说明表 (CSV)
# ============================
abbr_records = [
    ('N',              'Sample Size',                               'Number of valid (non-NaN) observations in each group'),
    ('Mean',           'Arithmetic Mean',                           'Sum of all values divided by N'),
    ('SD',             'Standard Deviation',                        'Sample standard deviation (Bessel-corrected, ddof=1)'),
    ('SEM',            'Standard Error of the Mean',                'SD / sqrt(N); estimates precision of the sample mean'),
    ('Median',         'Median (50th Percentile)',                  'Middle value when data are sorted'),
    ('Min',            'Minimum',                                   'Smallest observed value'),
    ('Max',            'Maximum',                                   'Largest observed value'),
    ('Range',          'Range (Max − Min)',                         'Spread between the extreme values'),
    ('Q1',             '25th Percentile (First Quartile)',          'Value below which 25% of data fall'),
    ('Q3',             '75th Percentile (Third Quartile)',          'Value below which 75% of data fall'),
    ('IQR',            'Interquartile Range (Q3 − Q1)',            'Spread of the central 50% of the data'),
    ('P5',             '5th Percentile',                            'Value below which 5% of data fall'),
    ('P10',            '10th Percentile',                           'Value below which 10% of data fall'),
    ('P90',            '90th Percentile',                           'Value below which 90% of data fall'),
    ('P95',            '95th Percentile',                           'Value below which 95% of data fall'),
    ('95% CI',         '95% Confidence Interval of the Mean',       'Interval estimate (t-distribution based) within which the true population mean lies with 95% confidence'),
    ('Skewness',       'Skewness (Fisher)',                         'Measure of distribution asymmetry; 0 = symmetric, >0 = right-skewed, <0 = left-skewed'),
    ('Kurtosis',       'Excess Kurtosis (Fisher)',                  'Measure of tail heaviness relative to a normal distribution; 0 = normal, >0 = heavy tails (leptokurtic), <0 = light tails (platykurtic)'),
    ('CV%',            'Coefficient of Variation (%)',              '(SD / Mean) × 100; relative variability expressed as a percentage'),
    ('Shapiro-Wilk W', 'Shapiro-Wilk Test Statistic',              'Normality test; W close to 1 suggests normality. p < 0.05 rejects the null hypothesis of normality'),
    ("D'Agostino-Pearson K2", "D'Agostino-Pearson Omnibus Test Statistic (K²)", 'Combines skewness and kurtosis tests; p < 0.05 rejects the null hypothesis of normality. Requires N ≥ 20'),
]

abbr_df = pd.DataFrame(abbr_records, columns=['Abbreviation', 'Full Name', 'Description'])
abbr_csv_path = os.path.join(output_dir, f'{prefix}abbreviation_glossary.csv')
abbr_df.to_csv(abbr_csv_path, index=False)
print(f"[✓] 缩写说明表已导出: {abbr_csv_path}")

# ============================
# 5. 设置全局学术风格 & 绘图
# ============================
sns.set_theme(style="ticks", font="Arial", font_scale=1.2)
custom_palette = sns.color_palette("Set2")

plt.figure(figsize=(12, 7), dpi=300)

ax = sns.violinplot(
    data=df,
    x='phytohormone',
    y='pae_pocket_min_avg',
    palette=custom_palette,
    cut=0,
    inner='quartile',
    linewidth=1.5,
    alpha=0.8
)

sns.stripplot(
    data=df,
    x='phytohormone',
    y='pae_pocket_min_avg',
    color='black',
    size=1.5,
    alpha=0.15,
    jitter=0.25,
    ax=ax
)

plt.xlabel('Phytohormone Type', fontsize=14, fontweight='bold', labelpad=10)
plt.ylabel('Average PAE (Pocket)', fontsize=14, fontweight='bold', labelpad=10)
plt.xticks(rotation=45, ha='right')
sns.despine(trim=False)

for l in ax.lines:
    l.set_linestyle('--')
    l.set_linewidth(1.0)
    l.set_color('black')
    l.set_alpha(0.6)

plt.tight_layout()

fig_path = os.path.join(output_dir, f'{prefix}distribution.pdf')
plt.savefig(fig_path, dpi=300, bbox_inches='tight')
print(f"[✓] 小提琴图已导出: {fig_path}")
plt.show()

# ============================
# 6. 统计量汇总表可视化 (热力图式表格)
# ============================
# 选取核心指标用于可视化展示
display_cols = [
    'Phytohormone', 'N (Sample Size)', 'Mean',
    'SD (Standard Deviation)', 'SEM (Standard Error of Mean)',
    'Median', 'Q1 (25th Percentile)', 'Q3 (75th Percentile)',
    'IQR (Interquartile Range, Q3 - Q1)',
    '95% CI Lower (Confidence Interval)', '95% CI Upper (Confidence Interval)',
    'Skewness', 'Kurtosis (Excess)', 'CV% (Coefficient of Variation, %)',
    'Shapiro-Wilk p-value',
]

display_df = stats_df[display_cols].copy()

# 简化列名用于表格绘制（全称保留在 CSV 和缩写表中）
short_cols = [
    'Phytohormone', 'N', 'Mean', 'SD', 'SEM', 'Median',
    'Q1', 'Q3', 'IQR', '95%CI_L', '95%CI_U',
    'Skew.', 'Kurt.', 'CV%', 'S-W p'
]
display_df.columns = short_cols

fig2, ax2 = plt.subplots(figsize=(18, 0.6 * len(display_df) + 2.5), dpi=300)
ax2.axis('off')

table = ax2.table(
    cellText=display_df.values,
    colLabels=display_df.columns,
    cellLoc='center',
    loc='center'
)

# 样式调整
table.auto_set_font_size(False)
table.set_fontsize(8)
table.scale(1.0, 1.6)

# 表头背景色
for j in range(len(display_df.columns)):
    cell = table[0, j]
    cell.set_facecolor('#4472C4')
    cell.set_text_props(color='white', fontweight='bold')

# 数据行交替底色
for i in range(1, len(display_df) + 1):
    for j in range(len(display_df.columns)):
        cell = table[i, j]
        if i % 2 == 0:
            cell.set_facecolor('#D9E2F3')
        else:
            cell.set_facecolor('#FFFFFF')

ax2.set_title('Descriptive Statistics Summary for Average PAE (Pocket) by Phytohormone',
              fontsize=12, fontweight='bold', pad=20)

plt.tight_layout()
table_fig_path = os.path.join(output_dir, f'{prefix}statistics_table.pdf')
fig2.savefig(table_fig_path, dpi=300, bbox_inches='tight')
print(f"[✓] 统计量可视化表格已导出: {table_fig_path}")
plt.show()

# ============================
# 7. 打印汇总信息
# ============================
print("\n" + "=" * 70)
print("导出文件汇总:")
print("=" * 70)
print(f"  1. 小提琴分布图:     {fig_path}")
print(f"  2. 描述性统计量表:   {stats_csv_path}")
print(f"  3. 统计量可视化表格: {table_fig_path}")
print(f"  4. 缩写说明表:       {abbr_csv_path}")
print("=" * 70)
print("\n描述性统计量预览:")
print(stats_df.to_string(index=False))