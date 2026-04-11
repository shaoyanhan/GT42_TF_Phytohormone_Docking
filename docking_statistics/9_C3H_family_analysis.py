import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from sklearn.cluster import KMeans
from sklearn.metrics import silhouette_score
import os

# ==========================================
# 1. 全局配置与参数设定
# ==========================================
summary_path = "/home/yhshao/softwares/data_alphafold3_folder_backup/inference_results/stat_results/final_summary.csv"
expr_path = "/home/yhshao/softwares/data_alphafold3_folder_backup/inference_results/origin_results/expression/transcript_tpm_table_zscore.tsv"
stage_path = "/home/yhshao/softwares/data_alphafold3_folder_backup/inference_results/origin_results/expression/sortedHeaderDevelopment.txt"
out_dir = "/home/yhshao/softwares/data_alphafold3_folder_backup/inference_results/stat_results/plot/test/C3H_control/"

os.makedirs(out_dir, exist_ok=True)

TARGET_FAMILY = 'C3H'
TARGET_HORMONES = ['ethylene', 'kinetin', 'salicylic_acid']
# TARGET_FAMILY = 'PLATZ'
# TARGET_HORMONES = ['auxin', 'salicylic_acid', 'strigolactones']
# TARGET_FAMILY = 'C3H'
# TARGET_HORMONES = ['abscisic_acid', 'brassinosteroids', 'gibberellic_acid']
K_CLUSTERS = 4 # 设定最终进行下游分析的 K 值

# 全局绘图字体设置 (Publication Ready)
plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['pdf.fonttype'] = 42
plt.rcParams['axes.unicode_minus'] = False

print(f"=== 开始整合分析 Pipeline: 靶标家族 {TARGET_FAMILY} ===")

# ==========================================
# 2. 数据加载与靶标基因筛选
# ==========================================
print("[1/6] 加载对接数据与转录组矩阵...")
df_summary = pd.read_csv(summary_path)

target_records = df_summary[
    (df_summary['tf_family'] == TARGET_FAMILY) & 
    (df_summary['phytohormone'].isin(TARGET_HORMONES)) & 
    (df_summary['confidence_level'].isin(['High', 'Medium']))
    # (df_summary['confidence_level'].isin(['Low']))
].copy()

target_genes = target_records['protein_id'].unique().tolist()
print(f" -> 发现 {len(target_genes)} 个符合条件的高/中置信度 {TARGET_FAMILY} 基因。")
if len(target_genes) == 0:
    print("未找到符合条件的基因，程序退出。")
    exit()

# 解析发育期映射
df_stage = pd.read_csv(stage_path, sep='\s+')
expected_stages = ['Callus', 'Trefoil', 'Elongation', 'Florescence', 'Biennial'] 
stage_order = []
sample_to_stage = {}

for es in expected_stages:
    for actual_s in df_stage['development_stage'].unique():
        if es.lower() in actual_s.lower() and actual_s not in stage_order:
            stage_order.append(actual_s)

# 处理表达量矩阵
df_expr = pd.read_csv(expr_path, sep='\t')
df_expr.rename(columns={df_expr.columns[0]: 'transcriptID'}, inplace=True)
df_expr.set_index('transcriptID', inplace=True)

df_target_expr = df_expr[df_expr.index.isin(target_genes)].copy()
ordered_samples = []
for stage in stage_order:
    samples = df_stage[df_stage['development_stage'] == stage]['sample_id'].tolist()
    valid_samples = [s for s in samples if s in df_target_expr.columns]
    ordered_samples.extend(valid_samples)
    for s in valid_samples:
        sample_to_stage[s] = stage

df_target_expr = df_target_expr[ordered_samples]

df_stage_mean = pd.DataFrame(index=df_target_expr.index)
for stage in stage_order:
    cols = [s for s, t in sample_to_stage.items() if t == stage]
    if cols:
        df_stage_mean[stage] = df_target_expr[cols].mean(axis=1)

# ==========================================
# 3. K 值评估 (WCSS 手肘法与轮廓系数)
# ==========================================
print("[2/6] 评估最佳聚类数 K...")
n_samples = len(df_stage_mean)
max_k = min(10, n_samples - 1)
k_range = range(2, max_k + 1)

wcss_list, silhouette_list = [], []
for k in k_range:
    km = KMeans(n_clusters=k, random_state=42, n_init=10)
    labels = km.fit_predict(df_stage_mean)
    wcss_list.append(km.inertia_)
    silhouette_list.append(silhouette_score(df_stage_mean, labels))

metrics_df = pd.DataFrame({'k': k_range, 'WCSS': wcss_list, 'Silhouette_Score': silhouette_list})
metrics_df.to_csv(os.path.join(out_dir, f"1_{TARGET_FAMILY}_Optimal_K_Metrics.csv"), index=False)

fig, ax1 = plt.subplots(figsize=(9, 6))
color1 = 'tab:blue'
ax1.set_xlabel('Number of Clusters (k)', fontweight='bold')
ax1.set_ylabel('WCSS (Elbow Method)', color=color1, fontweight='bold')
ax1.plot(metrics_df['k'], metrics_df['WCSS'], marker='o', color=color1, lw=2)
ax1.tick_params(axis='y', labelcolor=color1)
ax1.set_xticks(k_range)
ax1.grid(True, linestyle='--', alpha=0.5)

ax2 = ax1.twinx()  
color2 = 'tab:red'
ax2.set_ylabel('Silhouette Score', color=color2, fontweight='bold')
ax2.plot(metrics_df['k'], metrics_df['Silhouette_Score'], marker='s', color=color2, lw=2)
ax2.tick_params(axis='y', labelcolor=color2)

plt.title("Evaluation of Optimal k (Elbow Method & Silhouette Score)", fontweight='bold', pad=15)
fig.tight_layout()
plt.savefig(os.path.join(out_dir, f"1_{TARGET_FAMILY}_Optimal_K_Evaluation.jpg"),dpi = 1500)
plt.close()

# ==========================================
# 4. 执行正式 K-Means 聚类
# ==========================================
print(f"[3/6] 执行正式 K-Means 聚类 (k={K_CLUSTERS})...")
kmeans_final = KMeans(n_clusters=K_CLUSTERS, random_state=42, n_init=10)
df_stage_mean['Cluster'] = kmeans_final.fit_predict(df_stage_mean)
df_stage_mean['Cluster_Label'] = "Cluster " + df_stage_mean['Cluster'].astype(str)
df_stage_mean.to_csv(os.path.join(out_dir, f"2_{TARGET_FAMILY}_Clustered_Expression.csv"))

# ==========================================
# 5. 可视化 1: 时空表达模式热图与趋势线
# ==========================================
print("[4/6] 生成时空表达热图...")
stage_colors = sns.color_palette("Set2", len(stage_order))
lut = dict(zip(stage_order, stage_colors))
col_colors = pd.Series(sample_to_stage).map(lut)

# 【关键修改 1】动态计算宽度和高度：列数越多，画布越宽，防止挤在一起
fig_width = max(14, len(df_target_expr.columns) * 0.25)  # 保证每个样本至少有 0.25 英寸的宽度
fig_height = max(3.5, len(target_genes) * 0.25)

cg = sns.clustermap(
    df_target_expr, cmap='RdBu_r', center=0, vmin=-2, vmax=2,
    col_cluster=False, row_cluster=True, col_colors=col_colors, 
    figsize=(fig_width, fig_height),  # 使用动态计算的 fig_width
    cbar_pos=(1.02, 0.3, 0.02, 0.4),
    colors_ratio=0.008,           
    dendrogram_ratio=(0.15, 0.01),
    xticklabels=True  
)
cg.ax_col_dendrogram.set_visible(False)

# 将标题直接绑定在列分类色块上
cg.ax_col_colors.set_title(f"Spatio-temporal Expression of {TARGET_FAMILY} Targets", pad=10, fontweight='bold', fontsize=14)

# 【关键修改 2】添加 fontsize=9 稍微缩小字号，让排列更宽松
cg.ax_heatmap.set_xticklabels(cg.ax_heatmap.get_xticklabels(), rotation=45, ha='right', fontsize=9)

cg.savefig(os.path.join(out_dir, f"3_{TARGET_FAMILY}_Expression_Heatmap.pdf"), bbox_inches='tight')
plt.close()

print("[5/6] 生成聚类趋势分面图并导出趋势数据...")
sns.set_theme(style="whitegrid", context="paper", font_scale=1.2)
fig, axes = plt.subplots(1, K_CLUSTERS, figsize=(16, 5), sharey=True)
colors = ['#d62728', '#1f77b4', '#2ca02c', '#9467bd', '#8c564b', '#e377c2'] 

cluster_mean_dict = {}

for i in range(K_CLUSTERS):
    ax = axes[i]
    cluster_data = df_stage_mean[df_stage_mean['Cluster'] == i].drop(columns=['Cluster', 'Cluster_Label'])
    for _, row in cluster_data.iterrows():
        ax.plot(stage_order, row.values, color='grey', alpha=0.15, lw=1)
    
    cluster_mean = cluster_data.mean(axis=0)
    cluster_mean_dict[f'Cluster_{i}'] = cluster_mean
    
    ax.plot(stage_order, cluster_mean.values, marker='o', color=colors[i%len(colors)], lw=3, label=f'Mean (n={len(cluster_data)})')
    
    ax.set_title(f"Cluster {i}", fontweight='bold')
    ax.set_xticks(range(len(stage_order)))
    ax.set_xticklabels(stage_order, rotation=45)
    ax.axhline(0, color='black', linestyle='--', lw=1)
    ax.legend(loc='upper right')
    if i == 0:
        ax.set_ylabel("Average Z-score", fontweight='bold')

plt.suptitle(f"Expression Patterns of {TARGET_FAMILY} Sub-clusters", fontweight='bold', fontsize=16, y=1.05)
plt.tight_layout()
plt.savefig(os.path.join(out_dir, f"4_{TARGET_FAMILY}_Expression_Trend_Clustered.jpg"),dpi = 1500, bbox_inches='tight')
plt.close()

# 导出各聚类的总趋势线数据为 DataFrame 并保存
df_cluster_trends = pd.DataFrame(cluster_mean_dict).T
df_cluster_trends.index.name = 'Cluster'
trend_csv_path = os.path.join(out_dir, f"4_{TARGET_FAMILY}_Cluster_Mean_Trends.csv")
df_cluster_trends.to_csv(trend_csv_path)
print(f" -> 已导出各个簇的总趋势线数据至: {trend_csv_path}")

# ==========================================
# 6. 结合强度(ipTM) 绘图与四分位数导出
# ==========================================
print("[6/6] 生成结合强度(ipTM)箱线图并导出四分位数...")

# 将聚类结果映射回对接记录
cluster_map = df_stage_mean['Cluster_Label'].to_dict()
target_records['Cluster_Label'] = target_records['protein_id'].map(cluster_map)
target_records = target_records.dropna(subset=['Cluster_Label']).sort_values('Cluster_Label')

# ================= 新增：计算并导出四分位数数据 =================
# 按聚类标签和激素类型分组，计算 iptm 的统计值
quartile_stats = target_records.groupby(['Cluster_Label', 'phytohormone'])['iptm'].describe()

# 提取需要的列并重命名，使其更符合箱线图的术语
quartile_stats = quartile_stats[['count', 'mean', 'std', 'min', '25%', '50%', '75%', 'max']]
quartile_stats = quartile_stats.rename(columns={'25%': 'Q1(25th)', '50%': 'Median(50th)', '75%': 'Q3(75th)'})

# 保存为 CSV
stats_csv_path = os.path.join(out_dir, f"5_{TARGET_FAMILY}_ipTM_Boxplot_Quartiles.csv")
quartile_stats.to_csv(stats_csv_path)
print(f" -> 已导出箱线图四分位数等统计数据至: {stats_csv_path}")
# ==============================================================

sns.reset_orig()
plt.rcParams['font.family'] = 'sans-serif'

fig, ax = plt.subplots(figsize=(11, 7))

# 绘制基础箱线图
sns.boxplot(
    data=target_records, x='Cluster_Label', y='iptm', hue='phytohormone', 
    hue_order=TARGET_HORMONES, palette='Set2', showmeans=True, ax=ax,
    meanprops={"marker":"o", "markerfacecolor":"white", "markeredgecolor":"black"}
)

plt.title(f"Subfunctionalization: ipTM Scores Across Expression Clusters ({TARGET_FAMILY})", fontweight='bold', pad=15)
plt.ylabel('Interaction Score (ipTM)', fontweight='bold')
plt.xlabel('Expression K-Means Clusters', fontweight='bold')

# 调整图例位置，防止遮挡
plt.legend(title='Hormone', bbox_to_anchor=(1.02, 1), loc='upper left', borderaxespad=0.)
plt.tight_layout()
plt.savefig(os.path.join(out_dir, f"5_{TARGET_FAMILY}_Subfunctionalization_ipTM_Boxplot.jpg"),dpi = 1500)
plt.close()

print("=== Pipeline 执行完毕！所有图表与报表已输出。 ===")