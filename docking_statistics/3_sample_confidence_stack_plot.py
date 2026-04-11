import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as mtick

# ==========================================
# 1. 数据读取与预处理
# ==========================================
file_path = '/home/yhshao/softwares/data_alphafold3_folder_backup/inference_results/stat_results/summary.csv' 

# 读取数据
df = pd.read_csv(file_path)

# 定义需要清洗的数值列
numeric_cols = ['iptm', 'plddt_ligand_avg', 'plddt_pocket_protein_avg', 'pae_pocket_min_avg']

# 强制转换为数值类型，无法识别的字符（如字符串"null"）将变为NaN
for col in numeric_cols:
    df[col] = pd.to_numeric(df[col], errors='coerce')

# 按照需求填补缺失值
# plddt_pocket_protein_avg 为空或"null"时 -> 0
df['plddt_pocket_protein_avg'] = df['plddt_pocket_protein_avg'].fillna(0)
# pae_pocket_min_avg 为空或"null"时 -> 35
df['pae_pocket_min_avg'] = df['pae_pocket_min_avg'].fillna(35)

# ==========================================
# 2. 定义分类逻辑
# ==========================================
def classify_confidence(row):
    # 基础条件：如果有 clash，直接判定为低置信度
    if row['has_clash'] != 0:
        return 'Low Confidence'
    
    # 提取指标以便书写逻辑
    iptm = row['iptm']
    plddt_l = row['plddt_ligand_avg']
    plddt_p = row['plddt_pocket_protein_avg']
    pae = row['pae_pocket_min_avg']
    
    # 判断 High Confidence
    # 条件：iptm:[0.8, 1], plddt_l:[90, 100], plddt_p:[90, 100], pae:[0, 5]
    if (iptm >= 0.8) and (plddt_l >= 90) and (plddt_p >= 90) and (pae <= 5):
        return 'High Confidence'
    
    # 判断 Medium Confidence (前提是已经排除了 High)
    # 条件：iptm >= 0.6, plddt_l >= 70, plddt_p >= 70, pae:[0, 5]
    if (iptm >= 0.6) and (plddt_l >= 70) and (plddt_p >= 70) and (pae <= 5):
        return 'Medium Confidence'
    
    # 剩余情况均为 Low Confidence
    return 'Low Confidence'

# 应用分类逻辑
df['Quality_Class'] = df.apply(classify_confidence, axis=1)

# ==========================================
# 3. 统计占比
# ==========================================
# 计算每个激素类别中各质量等级的占比
pivot_df = pd.crosstab(
    index=df['phytohormone'], 
    columns=df['Quality_Class'], 
    normalize='index' # 按行归一化，和为1
)

# 确保所有列都存在（即使某些等级计数为0）
desired_order = ['High Confidence', 'Medium Confidence', 'Low Confidence']
for col in desired_order:
    if col not in pivot_df.columns:
        pivot_df[col] = 0.0

# 按指定顺序排列列
pivot_df = pivot_df[desired_order]

# ==========================================
# 4. 绘制学术风格图表
# ==========================================
# 设置全局字体和风格
plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['Arial', 'Helvetica', 'DejaVu Sans']
plt.rcParams['font.size'] = 12

fig, ax = plt.subplots(figsize=(10, 6), dpi=300)

# 定义颜色 (High: 深绿, Medium: 橙黄, Low: 灰色)
colors = ['#2E8B57', '#EDAA25', '#A9A9A9']

# 绘制堆叠柱状图
# 使用 manual loop 绘制以确保图例顺序和堆叠顺序完全可控
bottom = np.zeros(len(pivot_df))
x_labels = pivot_df.index

for i, col in enumerate(desired_order):
    ax.bar(
        x_labels, 
        pivot_df[col], 
        bottom=bottom, 
        label=col, 
        color=colors[i], 
        edgecolor='black', 
        linewidth=0.8, 
        width=0.65,
        alpha=0.9
    )
    bottom += pivot_df[col]

# 坐标轴与标签设置
ax.set_xlabel('Phytohormone Type', fontsize=14, weight='bold', labelpad=10)
ax.set_ylabel('Proportion of Results', fontsize=14, weight='bold', labelpad=10)
ax.set_title('Docking Confidence Distribution by Phytohormone', fontsize=16, weight='bold', pad=20)

# Y轴设置为百分比格式
ax.yaxis.set_major_formatter(mtick.PercentFormatter(1.0))
ax.set_ylim(0, 1)

# X轴标签旋转
plt.xticks(rotation=45, ha='right')

# 图例设置 (放在图外侧以免遮挡数据)
ax.legend(
    title='Confidence Level', 
    loc='upper left', 
    bbox_to_anchor=(1, 1), 
    frameon=False
)

# 美化图表元素 (去除上方和右方边框，保留左和下)
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)
ax.spines['left'].set_linewidth(1.2)
ax.spines['bottom'].set_linewidth(1.2)

# 添加水平网格线
ax.yaxis.grid(True, linestyle='--', alpha=0.5, color='grey', zorder=0)
ax.set_axisbelow(True) # 确保网格线在柱子下方

plt.tight_layout()

# 保存并展示
plt.savefig('docking_confidence_distribution.png', bbox_inches='tight', dpi=300)
plt.show()


# ==========================================
# 5. 详细数据统计 (用于论文描述)
# ==========================================

# 5.1 计算具体数量 (Count)
counts_df = pd.crosstab(
    index=df['phytohormone'], 
    columns=df['Quality_Class']
)

# 5.2 计算比例 (Proportion)
ratios_df = pd.crosstab(
    index=df['phytohormone'], 
    columns=df['Quality_Class'], 
    normalize='index'
)

# 确保列顺序一致 (High -> Medium -> Low)
desired_order = ['High Confidence', 'Medium Confidence', 'Low Confidence']

# 补全可能缺失的列（防止某类完全没有数据导致报错）
for col in desired_order:
    if col not in counts_df.columns:
        counts_df[col] = 0
    if col not in ratios_df.columns:
        ratios_df[col] = 0.0

counts_df = counts_df[desired_order]
ratios_df = ratios_df[desired_order]

# 5.3 生成“原始数据汇总表” (Raw Data Table)
# 包含 Count 和 Proportion 两个层级，方便导出 CSV 做进一步分析
summary_raw = pd.concat([counts_df, ratios_df], axis=1, keys=['Count', 'Proportion'])
# 调整列的层级顺序，使得每一类下同时显示数量和比例
summary_raw = summary_raw.swaplevel(0, 1, axis=1).sort_index(axis=1, level=0, key=lambda x: pd.Index([desired_order.index(i) for i in x]))

print("\n>>> 表格 1: 原始统计数据 (Raw Data)")
print(summary_raw)
# 导出到 CSV
summary_raw.to_csv('docking_stats_raw.csv')


# 5.4 生成“论文描述专用表” (Paper Formatting Table)
# 格式化为: "Count (Percentage)" 形式
paper_table = pd.DataFrame(index=counts_df.index)

for col in desired_order:
    # 提取数量和比例
    c = counts_df[col]
    r = ratios_df[col]
    # 组合字符串
    paper_table[col] = [f"{int(count)} ({ratio:.2%})" for count, ratio in zip(c, r)]

# 添加总样本数列 (Total N)
paper_table['Total Samples'] = counts_df.sum(axis=1)

print("\n>>> 表格 2: 论文描述专用格式 (Formatted for Manuscript)")
print(paper_table)
# 导出到 CSV
paper_table.to_csv('docking_stats_formatted.csv')

print("\n统计文件已保存为: 'docking_stats_raw.csv' 和 'docking_stats_formatted.csv'")