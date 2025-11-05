# ProteinMPNN R 示例：展示常见应用场景
library(reticulate)
use_condaenv("/Users/daying/miniforge3/envs/proteinmpnn-r", required = T)
use_condaenv("proteinmpnn-r", required = T)
# 先加载封装好的 helper（确保 mpnn_r_helpers.R）
setwd("/Users/daying/document/ML/ProteinMPNN_for_R/")
source("/Users/daying/document/ML/ProteinMPNN_for_R/mpnn_r_helpers.R")

# 1) 基本序列设计（Monomer 或多链）
# - 输入：PDB 文件（示例 6MRR，如不存在先下载：https://files.rcsb.org/download/6MRR.pdb）
# - 输出：out_folder/seqs/ 下的 .fa，含原生序列与多温度采样的序列
pdb_path1 <- "/Users/daying/document/ML/ProteinMPNN_for_R/inputs/PDB_monomers/pdbs/6MRR.pdb"
out_folder <- "/Users/daying/document/ML/ProteinMPNN_for_R/outputs/r_outputs"
python_bin <- "/Users/daying/miniforge3/envs/proteinmpnn-r/bin/python"

res_design <- mpnn_generate_sequences(
  pdb_path = pdb_path1,
  out_folder = out_folder,
  model_name = "v_48_020",
  use_soluble_model = T,
  num_seq_per_target = 10,        # 每个目标生成的序列条数
  temperatures = c(0.1),     # 多温度采样，提升多样性
  batch_size = 2,           # 批大小（显存/内存允许下可增大）
  python_bin = python_bin
)

# 查看生成的序列和得分（score、global_score、seq_recovery）
print(res_design)
# 原生信息（包含 fixed/designed_chains、seed 等）
print(attr(res_design, "native_info"))
# 对应的 .fa 路径
print(attr(res_design, "fa_path"))

# 2) 指定链设计（仅设计某些链，其余链固定）
# - 假设 PDB 有链 A/B/C，你只想设计链 A 和 C：
# - 注意：mpnn_generate_sequences 支持传入 chains 参数
pdb_path2 <- "/Users/daying/document/ML/ProteinMPNN_for_R/inputs/PDB_complexes/pdbs/4YOW.pdb"
res_design_subset <- mpnn_generate_sequences(
  pdb_path = pdb_path2,
  out_folder = file.path(out_folder, "subset_design"),
  model_name = "v_48_020",
  chains = c("A"),           # 仅设计 A、C 链
  num_seq_per_target = 5,
  temperatures = c(0.1),
  batch_size = 1,
  python_bin = python_bin
)
print(head(res_design_subset))
print(attr(res_design_subset, "native_info"))

# 3) 只打分（Score Only）的使用思路
# - 该模式会把分数写入 out_folder/score_only/*.npz
# - R 里解析 .npz 可用 reticulate（import numpy）或 RcppCNPy 等包
# - 这里演示系统调用，随后用 reticulate 去读 npz

# 使用 system2 直接调用 score_only（必要时可封到 helper 函数里）
score_out_folder <- file.path(out_folder, "score_only_demo")
#dir.create(score_out_folder, showWarnings = FALSE, recursive = TRUE)

cmd_args <- c(
  "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/protein_mpnn_run.py",
  "--suppress_print", "1",
  "--model_name", "v_48_020",
  "--out_folder", score_out_folder,
  "--pdb_path", pdb_path1,
  "--num_seq_per_target", "5",              # 取样个数
  "--batch_size", "1",
  "--score_only", "1"                       # 开启只打分模式
)
# 传入 conda 环境的 python
score_out <- system2(python_bin, args = cmd_args, stdout = TRUE, stderr = TRUE)
status <- attr(score_out, "status")
if (!is.null(status) && status != 0) {
  cat(paste(score_out, collapse = "\n"))
  stop("score_only 运行失败")
}

# 用 reticulate 读取 npz（如果没安装，先 install.packages('reticulate')）
# 只打分的结果路径形如 out_folder/score_only/<pdb_name>_pdb.npz
np <- import("numpy")
npz_files <- list.files(file.path(score_out_folder, "score_only"), pattern = "\\.npz$", full.names = TRUE)
if (length(npz_files) > 0) {
  npz <- np$load(npz_files[[1]], allow_pickle = TRUE)
  # 数组包含：score（每次采样的设计区域分数），global_score（全局分数），S（序列索引），seq_str（序列字符串）
  scores <- npz[["score"]]
  global_scores <- npz[["global_score"]]
  cat(sprintf("Score only: mean=%.4f, std=%.4f; Global mean=%.4f, std=%.4f\n",
              mean(scores), sd(scores), mean(global_scores), sd(global_scores)))
}

# 4) 场景说明
# - 序列设计：适合在给定结构骨架下，为新蛋白或改造蛋白生成兼容序列，用于后续实验筛选。
# - 指定链设计：在多链复合物中，仅优化目标链的序列，保持配对链不变。
# - 只打分：评估现有序列与结构的一致性/不确定性，筛选/比较多个候选序列。