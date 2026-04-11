# ==========================================
# 3. 绘制结合偏好气泡图 (Bubble Plot)，点的颜色为FDR
# ==========================================
print("Generating Bubble Plot...")

# 3.1 准备绘图数据
# 为了保持顺序，我们将 'tf_family' 设置为 Categorical 类型，顺序由热图聚类决定
df['tf_family'] = pd.Categorical(df['tf_family'], categories=reordered_families, ordered=True)
df['phytohormone'] = pd.Categorical(df['phytohormone'], categories=reordered_hormones, ordered=True)

# 排序数据
plot_df = df.sort_values(['tf_family', 'phytohormone'])

# 根据行数（TF Families）动态调整高度，确保每行有足够像素
num_families = len(reordered_families)
height_per_row = 0.4  # 每行分配 0.4 英寸，您可以根据需要调整这个值
total_height = max(10, num_families * height_per_row) 

plt.figure(figsize=(10, total_height))

# 3.3 绘制散点
# 过滤掉 Hit Rate = 0 的点，避免图面太乱
subset = plot_df[plot_df['hit_rate'] > 0]

# --- 关键修改点 2: 适当减小缩放系数 ---
# 如果依然重叠，将 300 调小（例如 200 或 150）
size_factor = 250

scatter = plt.scatter(
    x=subset['phytohormone'],
    y=subset['tf_family'],
    s=subset['hit_rate'] * size_factor,  
    c=subset['neg_log10_fdr'],   
    cmap='OrRd',                 
    alpha=0.9,
    edgecolors='grey',
    linewidth=0.5,
    vmin=0, vmax=5               
)

# 3.4 美化坐标轴
plt.xticks(rotation=45, ha='right')
plt.xlabel("Phytohormones", fontweight='bold')
plt.ylabel("TF Families (Clustered)", fontweight='bold')
plt.title("Interaction Landscape: Hit Rate & Significance", fontweight='bold', pad=20)
plt.grid(True, linestyle='--', alpha=0.3)

# --- 关键修改点 3: 调整轴限位，增加上下边距 ---
# 防止最顶部和最底部的气泡被切掉或显得拥挤
plt.margins(y=0.05) 

plt.grid(True, linestyle='--', alpha=0.3)

# 3.5 添加图例 (Size Legend & Colorbar)

# 颜色条 (Colorbar) - 代表显著性
cbar = plt.colorbar(scatter, fraction=0.03, pad=0.04)
cbar.set_label("-log10(FDR)", rotation=270, labelpad=15)
# 在颜色条上标记 FDR=0.05 的阈值 (-log10(0.05) ≈ 1.3)
cbar.ax.axhline(1.3, c='blue', linewidth=1)
cbar.ax.text(1.1, 1.35, 'FDR=0.05', color='blue', fontsize=8)

# 大小图例 (Size Legend) - 代表命中率
# 手动创建几个dummy points作为图例
sizes = [0.1, 0.5, 1.0]
labels = ['10%', '50%', '100%']
legend_patches = [plt.scatter([], [], s=s*300, c='gray', alpha=0.6, edgecolors='none') for s in sizes]
plt.legend(legend_patches, labels, title="Hit Rate", bbox_to_anchor=(1.15, 1), loc='upper left', frameon=False)

# 3.6 保存图片
bubble_path = os.path.join(output_dir, "3_bubble_plot_landscape.pdf")
plt.savefig(bubble_path, dpi=900, bbox_inches='tight')
print(f"Bubble plot saved to: {bubble_path}")
plt.show()


# ==========================================
# 3. 绘制结合偏好气泡图 (Bubble Plot)，点的颜色为iptm均值
# ==========================================

print("Generating Interaction Score Bubble Plot...")

# 根据行数（TF Families）动态调整高度，确保每行有足够像素
num_families = len(reordered_families)
height_per_row = 0.4  # 每行分配 0.4 英寸，您可以根据需要调整这个值
total_height = max(10, num_families * height_per_row) 

plt.figure(figsize=(10, total_height))

# 过滤掉 Hit Rate = 0 的点，避免图面太乱
subset = plot_df[plot_df['hit_rate'] > 0]

# --- 关键修改点 2: 适当减小缩放系数 ---
# 如果依然重叠，将 300 调小（例如 200 或 150）
size_factor = 250

# 绘制散点
scatter = plt.scatter(
    x=subset['phytohormone'],
    y=subset['tf_family'],
    s=subset['hit_rate'] * size_factor,        # 大小 = 命中率 (广度)
    c=subset['avg_interaction_score'], # 颜色 = 结合强度 (质量)
    cmap='viridis_r',                     # 使用 viridis (紫->黄)，黄色代表高强度，视觉对比度高
    alpha=0.9,
    edgecolors='grey',
    linewidth=0.5,
    vmin=0.6, vmax=1.0                  # ipTM范围通常在0-1，我们重点关注0.6以上的高质量区
)

#美化与图例
# --- 关键修改点 3: 调整轴限位，增加上下边距 ---
# 防止最顶部和最底部的气泡被切掉或显得拥挤
plt.margins(y=0.05) 
plt.xticks(rotation=45, ha='right')
plt.xlabel("Phytohormones", fontweight='bold')
plt.ylabel("TF Families", fontweight='bold')
plt.title("Interaction Landscape: Hit Rate & Strength (ipTM)", fontweight='bold', pad=20)
plt.grid(True, linestyle='--', alpha=0.3)

# 颜色条 (Colorbar) - 代表结合强度
cbar = plt.colorbar(scatter, fraction=0.03, pad=0.04)
cbar.set_label("Avg Interaction Score (ipTM)", rotation=270, labelpad=15)

# 大小图例 (Size Legend) - 代表命中率
sizes = [0.1, 0.5, 1.0]
labels = ['10%', '50%', '100%']
legend_patches = [plt.scatter([], [], s=s*300, c='gray', alpha=0.6, edgecolors='none') for s in sizes]
plt.legend(legend_patches, labels, title="Hit Rate", bbox_to_anchor=(1.2, 1), loc='upper left', frameon=False)

# 保存
output_path = os.path.join(output_dir, "3_bubble_plot_strength.pdf")
plt.savefig(output_path, dpi=900, bbox_inches='tight')
print(f"Strength Bubble plot saved to: {output_path}")

plt.show()