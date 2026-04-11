# MMseqs2 批量聚类处理脚本

本目录包含用于批量处理FASTA文件的MMseqs2聚类脚本。

## 脚本说明

### 1. batch_process_mmseqs.sh
**完整批量处理脚本** - 处理所有67个FASTA文件

**用法:**
```bash
cd mmseqs2_cluster
./batch_process_mmseqs.sh
```

**功能:**
- 自动处理 `../GT42_tf_fasta/` 目录下所有的 tf*.fasta 文件
- 对每个文件执行完整的MMseqs2聚类流程
- 显示详细的进度信息和处理状态
- 统计成功/失败的文件数量
- 计算总处理时间

### 2. batch_process_range.sh
**范围批量处理脚本** - 处理指定范围的FASTA文件

**用法:**
```bash
cd mmseqs2_cluster

# 处理所有文件（默认）
./batch_process_range.sh

# 处理前10个文件
./batch_process_range.sh 1 10

# 处理第20到30号文件
./batch_process_range.sh 20 30

# 处理单个文件
./batch_process_range.sh 5 5
```

**参数说明:**
- `start_num`: 起始文件编号（默认为1）
- `end_num`: 结束文件编号（默认为67）

## 处理流程

每个FASTA文件都会经过以下4个步骤的处理：

1. **创建数据库**
   ```bash
   mmseqs createdb ../GT42_tf_fasta/tf{N}.fasta createdb/tf{N}_db
   ```

2. **执行聚类**
   ```bash
   mmseqs cluster createdb/tf{N}_db cluster/tf{N}_db_clu tmp --cov-mode 0 -c 0.9 --min-seq-id 0.9 --threads 256
   ```

3. **创建TSV文件**
   ```bash
   mmseqs createtsv createdb/tf{N}_db createdb/tf{N}_db cluster/tf{N}_db_clu createtsv/tf{N}_clu.tsv
   ```

4. **提取代表序列ID**
   ```bash
   cut -f1 createtsv/tf{N}_clu.tsv | sort | uniq > repid/tf{N}_rep_id.txt
   ```

## 输出文件结构

处理完成后，每个文件会在相应目录下生成以下文件：

```
mmseqs2_cluster/
├── createdb/
│   ├── tf{N}_db*           # 数据库文件
├── cluster/
│   ├── tf{N}_db_clu*       # 聚类结果文件
├── createtsv/
│   ├── tf{N}_clu.tsv       # TSV格式聚类结果
└── repid/
    ├── tf{N}_rep_id.txt    # 代表序列ID列表
```

## 聚类参数说明

- `--cov-mode 0`: 覆盖模式设置
- `-c 0.9`: 最小覆盖度阈值（90%）
- `--min-seq-id 0.9`: 最小序列相似度阈值（90%）
- `--threads 256`: 使用256个线程并行处理

## 使用建议

1. **测试运行**: 建议先用 `batch_process_range.sh 1 3` 处理前几个文件进行测试
2. **分批处理**: 如果文件较大，可以分批处理，例如每次处理10-20个文件
3. **监控资源**: 256线程会消耗大量CPU和内存资源，请确保系统有足够资源
4. **备份数据**: 处理前建议备份重要数据

## 故障排除

- 如果某个文件处理失败，脚本会继续处理下一个文件
- 检查失败文件的错误信息，可能是文件格式问题或系统资源不足
- 可以单独重新处理失败的文件：`./batch_process_range.sh N N` 