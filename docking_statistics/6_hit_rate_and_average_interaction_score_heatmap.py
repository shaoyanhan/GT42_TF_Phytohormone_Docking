import sys
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import os

# ==========================================
# 1. 全局设置与数据读取
# ==========================================
print(f"Python Executable: {sys.executable}")

input_file = "/home/yhshao/softwares/data_alphafold3_folder_backup/inference_results/stat_results/plot/phase2_stat_results.csv"
output_dir = "/home/yhshao/softwares/data_alphafold3_folder_backup/inference_results/stat_results/plot/"

# 确保输出目录存在
os.makedirs(output_dir, exist_ok=True)

df = pd.read_csv(input_file)

# 设置绘图风格 (统一应用于两张图)
sns.set_theme(style="white", context="paper", font_scale=1.2)
plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['pdf.fonttype'] = 42 # 保证导出PDF文字可编辑

# ==========================================
# 2. 绘制第一张图：双向层级聚类热图 (Z-score)
#    目的：展示特异性，并确定聚类顺序
# ==========================================
print("\n[Plot 1/2] Generating Hierarchical Clustering Heatmap (Z-score)...")

# 2.1 准备矩阵数据
heatmap_data = df.pivot(index='tf_family', columns='phytohormone', values='hit_rate_zscore')
heatmap_data = heatmap_data.fillna(0) 

# 2.2 绘制 Clustermap (这是主聚类图)
g = sns.clustermap(
    heatmap_data,
    cmap="RdBu_r",
    center=0,
    vmin=-2, vmax=2,
    figsize=(14, 22),              # 保持你调整后的高度
    dendrogram_ratio=(0.15, 0.15),
    cbar_pos=(1.02, 0.4, 0.02, 0.2),
    linewidths=0.5,
    linecolor='white'
)

# 2.3 调整标签 (强制显示所有Y轴标签)
g.ax_heatmap.set_yticks(np.arange(len(heatmap_data.index)) + 0.5)
g.ax_heatmap.set_yticklabels(g.data2d.index, rotation=0, fontsize=10)

g.ax_heatmap.set_xlabel("")
g.ax_heatmap.set_ylabel("Transcription Factor Families")
g.ax_col_dendrogram.set_title("Specificity Z-Score Clustering", fontweight='bold')

# 旋转 X 轴标签
plt.setp(g.ax_heatmap.get_xticklabels(), rotation=45, ha='right', rotation_mode='anchor')

# 2.4 保存图片
heatmap_path = os.path.join(output_dir, "3_heatmap_zscore_clustering.pdf")
g.savefig(heatmap_path, dpi=900, bbox_inches='tight')
print(f"Heatmap 1 saved to: {heatmap_path}")

# ==========================================
# 关键步骤：提取聚类后的顺序
# ==========================================
# 获取图1聚类后的行(TF家族)和列(激素)的顺序
reordered_families = g.data2d.index.tolist()
reordered_hormones = g.data2d.columns.tolist()

print("\nCluster order extracted. Applying to second heatmap...")


# ==========================================
# 3. 绘制第二张图：结合强度热图 (Interaction Strength)
#    目的：展示物理强度，但必须与图1顺序一致
# ==========================================
print("[Plot 2/2] Generating Interaction Strength Heatmap (Aligned)...")

# 3.1 准备矩阵数据
strength_matrix = df.pivot(index='tf_family', columns='phytohormone', values='avg_interaction_score').fillna(0)

# 3.2 【核心修改】根据图1的顺序重排矩阵
# 这样两张图的行和列就是一一对应的
strength_matrix = strength_matrix.reindex(index=reordered_families, columns=reordered_hormones)

# 3.3 绘制 Clustermap
# 注意：这里设置 row_cluster=False 和 col_cluster=False
# 因为我们不希望根据强度重新聚类，而是希望它“听从”Z-score的聚类结果
g_strength = sns.clustermap(
    strength_matrix,
    cmap="Greens",                 # 绿色渐变
    vmin=0, vmax=1.0,              
    figsize=(14, 22),              # 【建议】保持与图1相同的尺寸，方便拼图
    row_cluster=False,             # 禁用行聚类（使用固定顺序）
    col_cluster=False,             # 禁用列聚类（使用固定顺序）
    dendrogram_ratio=(0.15, 0.15), # 即使不画树，保留这个比例可以保持图框大小一致
    cbar_pos=(1.02, 0.4, 0.02, 0.2), # 保持色条位置一致
    linewidths=0.5,
    linecolor='white'
)

# 3.4 调整标签 (保持与图1完全一致的逻辑)
g_strength.ax_heatmap.set_yticks(np.arange(len(strength_matrix.index)) + 0.5)
g_strength.ax_heatmap.set_yticklabels(strength_matrix.index, rotation=0, fontsize=10)

g_strength.ax_heatmap.set_xlabel("")
g_strength.ax_heatmap.set_ylabel("Transcription Factor Families")
# 这里由于禁用了聚类，dendrogram title可能不会显示，我们手动加在 heatmap上方或者忽略
g_strength.ax_heatmap.set_title("Interaction Strength (ipTM) - Aligned to Specificity", fontweight='bold', pad=20)

# 旋转 X 轴标签
plt.setp(g_strength.ax_heatmap.get_xticklabels(), rotation=45, ha='right', rotation_mode='anchor')

# 3.5 优化颜色条标签
g_strength.cax.set_title("ipTM", fontsize=10)

# 3.6 保存图片
strength_heatmap_path = os.path.join(output_dir, "3_heatmap_strength_iptm_aligned.pdf")
g_strength.savefig(strength_heatmap_path, dpi=900, bbox_inches='tight')

print(f"Heatmap 2 saved to: {strength_heatmap_path}")

# 显示图片 (可选)
plt.show()