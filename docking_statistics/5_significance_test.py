import pandas as pd
import numpy as np
import os

# ==========================================
# 1. 路径与环境设置
# ==========================================
input_path = "/home/yhshao/softwares/data_alphafold3_folder_backup/inference_results/stat_results/final_summary.csv"
output_dir = "/home/yhshao/softwares/data_alphafold3_folder_backup/inference_results/stat_results/plot/"

# 检查并创建输出目录
if not os.path.exists(output_dir):
    os.makedirs(output_dir)
    print(f"Directory created: {output_dir}")
else:
    print(f"Directory already exists: {output_dir}")

# ==========================================
# 2. 数据加载与Hit定义
# ==========================================
print("Loading data...")
df = pd.read_csv(input_path)

# 定义命中的置信度级别 (High + Medium)
# 注意：请确保你的csv中confidence_level列的值与此处大小写一致
hit_levels = ['High', 'Medium'] 

# 创建一个辅助列 'is_hit'：如果是High或Medium则为True，否则为False
df['is_hit'] = df['confidence_level'].isin(hit_levels)

print(f"Data loaded. Total rows: {len(df)}")
print(f"Total Hits (High+Medium): {df['is_hit'].sum()}")

# ==========================================
# 3. 计算核心评价指标 (Hit Rate & Avg Interaction Score)
# ==========================================
# 3.1 基础聚合：计算每个家族针对每个激素的总数、命中数
# grouping key: [tf_family, phytohormone]
group_stats = df.groupby(['tf_family', 'phytohormone']).agg(
    total_count=('protein_id', 'count'),    # 分母：该家族测试该激素的总次数
    hit_count=('is_hit', 'sum')             # 分子：命中的次数
).reset_index()

# 3.2 计算命中率 (Hit Rate)
group_stats['hit_rate'] = group_stats['hit_count'] / group_stats['total_count']

# 3.3 计算结合强度均值 (Avg Interaction Score)
# 注意：只计算 'is_hit' 为 True 的样本的 iptm 均值
hits_only = df[df['is_hit'] == True]
avg_iptm = hits_only.groupby(['tf_family', 'phytohormone'])['iptm'].mean().reset_index()
avg_iptm.rename(columns={'iptm': 'avg_interaction_score'}, inplace=True)

# 将均值数据合并回主统计表
# 使用 left join，因为有些家族可能对某种激素完全没有命中，此时 avg_iptm 会产生 NaN
final_stats = pd.merge(group_stats, avg_iptm, on=['tf_family', 'phytohormone'], how='left')

# 将没有命中的组合的 avg_interaction_score 填充为 0 (或者保留为NaN，取决于后续绘图需求，这里填0方便处理)
final_stats['avg_interaction_score'] = final_stats['avg_interaction_score'].fillna(0)

# ==========================================
# 4. 构建列联表 (为 Fisher 检验做准备)
# ==========================================
# 我们需要计算 a, b, c, d 四个值
# a = hit_count (该家族结合该激素) -> 已经在 final_stats 中
# b = total_count - hit_count (该家族未结合该激素)

# 为了计算 c 和 d，我们需要先计算每种激素在"全域"（所有家族）的统计量
hormone_global = df.groupby('phytohormone').agg(
    global_hits=('is_hit', 'sum'),
    global_total=('protein_id', 'count')
).reset_index()

# 合并全局数据
final_stats = pd.merge(final_stats, hormone_global, on='phytohormone', how='left')

# 计算 2x2 列联表数值
# [0][0] a: 该家族中结合 (Hit)
final_stats['contingency_a'] = final_stats['hit_count']

# [0][1] b: 该家族中未结合 (Non-Hit)
final_stats['contingency_b'] = final_stats['total_count'] - final_stats['hit_count']

# [1][0] c: 其他家族结合 (Global Hits - Current Family Hits)
final_stats['contingency_c'] = final_stats['global_hits'] - final_stats['hit_count']

# [1][1] d: 其他家族未结合 (Global Non-Hits - Current Family Non-Hits)
# Global Non-Hits = global_total - global_hits
global_non_hits = final_stats['global_total'] - final_stats['global_hits']
final_stats['contingency_d'] = global_non_hits - final_stats['contingency_b']

# ==========================================
# 5. 检查与保存第一阶段结果
# ==========================================
print("\nFirst 5 rows of the processed statistics table:")
print(final_stats[['tf_family', 'phytohormone', 'hit_rate', 'avg_interaction_score', 
                   'contingency_a', 'contingency_b', 'contingency_c', 'contingency_d']].head())

# 保存中间结果供检查，或直接用于下一阶段
phase1_output_file = os.path.join(output_dir, "phase1_stats_matrix.csv")
final_stats.to_csv(phase1_output_file, index=False)
print(f"\nPhase 1 data saved to: {phase1_output_file}")



import pandas as pd
import numpy as np
import scipy.stats as stats
from statsmodels.stats.multitest import multipletests
import os

# ==========================================
# 1. 准备数据
# ==========================================
# 如果上一阶段的 final_stats 还在内存中，直接使用；否则从文件读取
if 'final_stats' not in locals():
    input_file = "/home/yhshao/softwares/data_alphafold3_folder_backup/inference_results/stat_results/plot/phase1_stats_matrix.csv"
    print(f"Reading data from: {input_file}")
    final_stats = pd.read_csv(input_file)
else:
    print("Using dataframe from memory.")

output_dir = "/home/yhshao/softwares/data_alphafold3_folder_backup/inference_results/stat_results/plot/"

# ==========================================
# 2. 执行 Fisher 精确检验
# ==========================================
print("Running Fisher's Exact Test for each family-hormone pair...")

def run_fisher(row):
    # 构建 2x2 列联表
    # [[a, b], 
    #  [c, d]]
    # a: 家族内命中, b: 家族内未命中
    # c: 家族外命中, d: 家族外未命中
    table = [[row['contingency_a'], row['contingency_b']],
             [row['contingency_c'], row['contingency_d']]]
    
    # alternative='greater' 检验该家族的结合比例是否显著 > 外部背景
    oddsr, p = stats.fisher_exact(table, alternative='greater')
    return p

# 应用函数计算 P-value
final_stats['p_value'] = final_stats.apply(run_fisher, axis=1)

# ==========================================
# 3. 多重假设检验校正 (Benjamini-Hochberg)
# ==========================================
print("Applying Benjamini-Hochberg correction...")

# 提取所有 P-value
pvals = final_stats['p_value'].values

# 计算 FDR (corrected p-values)
reject, pvals_corrected, _, _ = multipletests(pvals, alpha=0.05, method='fdr_bh')

final_stats['fdr'] = pvals_corrected

# 计算可视化所需的显著性强度指标: -log10(FDR)
# 注意：如果FDR为0（极度显著），log10会由负无穷，需要处理一下极小值
min_fdr = final_stats[final_stats['fdr'] > 0]['fdr'].min() # 找到非0的最小值
safe_fdr = final_stats['fdr'].replace(0, min_fdr if pd.notna(min_fdr) else 1e-300) 
final_stats['neg_log10_fdr'] = -np.log10(safe_fdr)

# ==========================================
# 4. 计算特异性系数 (Z-score per Hormone)
# ==========================================
print("Calculating Z-scores per hormone...")

def calc_zscore(x):
    # 如果该激素下所有家族hit_rate都一样（比如都是0），标准差为0，zscore会产生NaN
    # 这种情况下填充为0
    if x.std() == 0:
        return np.zeros(len(x))
    return stats.zscore(x)

# 按激素分组，对 Hit Rate 进行标准化
final_stats['hit_rate_zscore'] = final_stats.groupby('phytohormone')['hit_rate'].transform(calc_zscore)

# ==========================================
# 5. 结果检查与保存
# ==========================================
# 统计有多少显著结果 (FDR < 0.05)
sig_count = final_stats[final_stats['fdr'] < 0.05].shape[0]
total_tests = final_stats.shape[0]

print("-" * 30)
print(f"Total hypothesis tests performed: {total_tests}")
print(f"Significant interactions found (FDR < 0.05): {sig_count}")
print(f"Percentage of significant findings: {sig_count/total_tests*100:.2f}%")
print("-" * 30)

# 查看显著性最高的几个组合
print("\nTop 5 most significant interactions:")
print(final_stats.sort_values('fdr').head(5)[['tf_family', 'phytohormone', 'hit_rate', 'p_value', 'fdr', 'hit_rate_zscore']])

# 保存结果
phase2_output_file = os.path.join(output_dir, "phase2_stat_results.csv")
final_stats.to_csv(phase2_output_file, index=False)
print(f"\nPhase 2 results saved to: {phase2_output_file}")