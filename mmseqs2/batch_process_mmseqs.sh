#!/bin/bash

# 批量处理mmseqs2聚类脚本
# 用于处理GT42_tf_fasta文件夹中的所有FASTA文件

echo "开始批量处理mmseqs2聚类..."
echo "处理时间: $(date)"

# 记录开始时间
start_time=$(date +%s)

# 确保在mmseqs2_cluster目录中执行
cd "$(dirname "$0")"

# 统计要处理的文件数量
total_files=$(ls ../GT42_tf_fasta/tf*.fasta | wc -l)
echo "总共需要处理 $total_files 个FASTA文件"

# 计数器
processed=0
failed=0

# 遍历所有tf*.fasta文件
for fasta_file in ../GT42_tf_fasta/tf*.fasta; do
    # 提取文件名（不含路径和扩展名）
    filename=$(basename "$fasta_file" .fasta)
    
    processed=$((processed + 1))
    echo ""
    echo "========================================="
    echo "正在处理文件 $processed/$total_files: $filename"
    echo "========================================="
    
    # 执行mmseqs2命令序列
    echo "步骤1/4: 创建数据库..."
    if mmseqs createdb "$fasta_file" "createdb/${filename}_db"; then
        echo "✓ 数据库创建成功"
    else
        echo "✗ 数据库创建失败"
        failed=$((failed + 1))
        continue
    fi
    
    echo "步骤2/4: 执行聚类..."
    if mmseqs cluster "createdb/${filename}_db" "cluster/${filename}_db_clu" tmp --cov-mode 0 -c 0.95 --min-seq-id 0.95 --threads 256; then
        echo "✓ 聚类完成"
    else
        echo "✗ 聚类失败"
        failed=$((failed + 1))
        continue
    fi
    
    echo "步骤3/4: 创建TSV文件..."
    if mmseqs createtsv "createdb/${filename}_db" "createdb/${filename}_db" "cluster/${filename}_db_clu" "createtsv/${filename}_clu.tsv"; then
        echo "✓ TSV文件创建成功"
    else
        echo "✗ TSV文件创建失败"
        failed=$((failed + 1))
        continue
    fi
    
    echo "步骤4/4: 提取代表序列ID..."
    if cut -f1 "createtsv/${filename}_clu.tsv" | sort | uniq > "repid/${filename}_rep_id.txt"; then
        echo "✓ 代表序列ID提取完成"
        echo "✓ $filename 处理完成！"
    else
        echo "✗ 代表序列ID提取失败"
        failed=$((failed + 1))
        continue
    fi
    
    # 显示进度
    percent=$((processed * 100 / total_files))
    echo "进度: $processed/$total_files ($percent%)"
done

# 计算总时间
end_time=$(date +%s)
duration=$((end_time - start_time))
hours=$((duration / 3600))
minutes=$(((duration % 3600) / 60))
seconds=$((duration % 60))

echo ""
echo "========================================="
echo "批量处理完成！"
echo "========================================="
echo "总处理文件数: $total_files"
echo "成功处理: $((total_files - failed))"
echo "失败文件数: $failed"
echo "总用时: ${hours}小时${minutes}分钟${seconds}秒"
echo "完成时间: $(date)"

if [ $failed -eq 0 ]; then
    echo "🎉 所有文件处理成功！"
    exit 0
else
    echo "⚠️  有 $failed 个文件处理失败，请检查日志"
    exit 1
fi 