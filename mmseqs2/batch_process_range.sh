#!/bin/bash

# 批量处理mmseqs2聚类脚本（指定范围版本）
# 用法: ./batch_process_range.sh [start_num] [end_num]
# 例如: ./batch_process_range.sh 1 10  # 处理tf1.fasta到tf10.fasta

# 获取命令行参数
start_num=${1:-1}
end_num=${2:-67}

echo "开始批量处理mmseqs2聚类..."
echo "处理时间: $(date)"
echo "处理范围: tf${start_num}.fasta 到 tf${end_num}.fasta"

# 记录开始时间
start_time=$(date +%s)

# 确保在mmseqs2_cluster目录中执行
cd "$(dirname "$0")"

# 验证参数
if [ $start_num -gt $end_num ]; then
    echo "错误: 起始编号不能大于结束编号"
    exit 1
fi

if [ $start_num -lt 1 ] || [ $end_num -gt 67 ]; then
    echo "错误: 文件编号范围应该在1-67之间"
    exit 1
fi

# 计数器
processed=0
failed=0
total_files=$((end_num - start_num + 1))

echo "总共需要处理 $total_files 个FASTA文件"

# 遍历指定范围的tf*.fasta文件
for i in $(seq $start_num $end_num); do
    fasta_file="../GT42_tf_fasta/tf${i}.fasta"
    filename="tf${i}"
    
    # 检查文件是否存在
    if [ ! -f "$fasta_file" ]; then
        echo "警告: 文件 $fasta_file 不存在，跳过"
        continue
    fi
    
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
    if mmseqs cluster "createdb/${filename}_db" "cluster/${filename}_db_clu" tmp --cov-mode 0 -c 0.9 --min-seq-id 0.9 --threads 256; then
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
echo "处理范围: tf${start_num}.fasta 到 tf${end_num}.fasta"
echo "预期处理文件数: $total_files"
echo "实际处理文件数: $processed"
echo "成功处理: $((processed - failed))"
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