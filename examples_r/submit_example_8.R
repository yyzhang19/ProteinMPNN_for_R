# 使用 r_helper_scripts_converted.R 提供的工具函数
library(reticulate)
source("/Users/daying/document/ML/ProteinMPNN_for_R/helper_scripts_r/r_helper_scripts_converted.R")
use_condaenv("proteinmpnn-r", required = TRUE)

python_bin <- "/Users/daying/miniforge3/envs/proteinmpnn-r/bin/python"

# 路径配置（与 submit_example_8.sh 保持一致）
folder_with_pdbs <- "/Users/daying/document/ML/ProteinMPNN_for_R/inputs/PDB_monomers/pdbs"
output_dir <- "/Users/daying/document/ML/ProteinMPNN_for_R/outputs/example_8_outputs"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# 1) 构建全局 AA 偏置字典（Doug Tischer 的极性氨基酸列表）
path_for_bias <- file.path(output_dir, "bias_pdbs.jsonl")
AA_list <- c("D", "E", "H", "K", "N", "Q", "R", "S", "T", "W", "Y")
bias_list <- rep(1.39, length(AA_list))
r_make_bias_AA(output_path = path_for_bias, AA_list = AA_list, bias_list = bias_list)
cat("已写出 bias JSONL: ", path_for_bias, "\n", sep = "")

# 2) 解析 PDB 文件夹 → parsed_pdbs.jsonl（NaN→null；二进制写出）
path_for_parsed_chains <- file.path(output_dir, "parsed_pdbs.jsonl")
r_parse_multiple_chains_py(
  python_bin = python_bin,
  input_path = folder_with_pdbs,
  output_path = path_for_parsed_chains,
  ca_only = FALSE
)
cat("已写出 parsed JSONL: ", path_for_parsed_chains, "\n", sep = "")

# 3) 运行 ProteinMPNN（加载 AA 偏置字典）
r_protein_mpnn_run(
  out_folder = output_dir,
  jsonl_path = path_for_parsed_chains,
  bias_AA_jsonl = path_for_bias,
  num_seq_per_target = 2L,
  sampling_temp = 0.1,
  seed = 37L,
  batch_size = 1L
)
cat("ProteinMPNN 已完成，输出目录：", output_dir, "\n", sep = "")

# 简单结果检查：列出最新的序列文件
seqs_dir <- file.path(output_dir, "seqs")
fa_files <- list.files(seqs_dir, pattern = "\\.fa$", full.names = TRUE)
if (length(fa_files) > 0) {
  fi <- fa_files[which.max(file.info(fa_files)$mtime)]
  cat("最新序列文件：", fi, "\n", sep = "")
} else {
  cat("未找到序列输出，请检查日志与参数。\n")
}
