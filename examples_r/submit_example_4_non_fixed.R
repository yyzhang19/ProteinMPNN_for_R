# 等价转换：examples/submit_example_4_non_fixed.sh → R
# 依赖工具函数：helper_scripts_r/r_helper_scripts_converted.R

# 1) 载入 R 封装工具
library(reticulate)
source("/Users/daying/document/ML/ProteinMPNN_for_R/helper_scripts_r/r_helper_scripts_converted.R")
use_condaenv("proteinmpnn-r", required = TRUE)

# 2) 路径与参数
folder_with_pdbs <- "/Users/daying/document/ML/ProteinMPNN_for_R/inputs/PDB_complexes/pdbs/"
output_dir <- "/Users/daying/document/ML/ProteinMPNN_for_R/outputs/example_4_non_fixed_outputs"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

path_for_parsed_chains   <- file.path(output_dir, "parsed_pdbs.jsonl")
path_for_assigned_chains <- file.path(output_dir, "assigned_pdbs.jsonl")
path_for_fixed_positions <- file.path(output_dir, "fixed_pdbs.jsonl")

chains_to_design <- c("A")
# 注意：位置索引以链的一号残基为 1（非 PDB 真实编号）
design_only_positions_str <- "1 2 3 4 5 6 7 8 9 10, 3 4 5 6 7 8"
design_only_positions_str <- "1 2 3 4 5 6 7 8 9 10"
parts <- strsplit(design_only_positions_str, ",")[[1]]
position_list <- lapply(parts, function(s) as.integer(strsplit(trimws(s), "\\s+")[[1]]))

# 3) 解析 PDB 文件夹为 JSONL（Python 解析器）
python_bin <- "/Users/daying/miniforge3/envs/proteinmpnn-r/bin/python" # 如需自定义解释器，改为你的 conda/env Python
r_parse_multiple_chains_py(
  python_bin = python_bin,
  input_path = folder_with_pdbs,
  output_path = path_for_parsed_chains,
  ca_only = FALSE
)

# 4) 生成链分配 JSONL（R 封装；设计链 + 其他固定链）
r_assign_fixed_chains(
  input_path = path_for_parsed_chains,
  output_path = path_for_assigned_chains,
  chain_list = chains_to_design,
  sanitize_nan = TRUE
)

# 5) 生成固定残基位置字典（“非固定”模式：仅设计给定位置，其余全部固定）
r_make_fixed_positions_dict(
  input_path = path_for_parsed_chains,
  output_path = path_for_fixed_positions,
  chain_list = chains_to_design,
  position_list = position_list,
  specify_non_fixed = TRUE
)

# 6) 运行 ProteinMPNN（按原脚本，不显式传 sampling_temp）
res <- r_protein_mpnn_run(
  out_folder = output_dir,
  jsonl_path = path_for_parsed_chains,
  chain_id_jsonl = path_for_assigned_chains,
  fixed_positions_jsonl = path_for_fixed_positions,
  num_seq_per_target = 20,
  seed = 37,
  sampling_temp = "0.5",
  batch_size = 1,
  ca_only = FALSE,
  model_name = "v_48_020",
  prefer_device = "mps"
)

# 7) 基本校验与输出路径提示
seqs_dir <- file.path(output_dir, "seqs")
fa_files <- list.files(seqs_dir, pattern = "\\.fa$", full.names = TRUE)
stopifnot(length(fa_files) > 0)
cat("最新的输出FA文件：", fa_files[which.max(file.info(fa_files)$mtime)], "\n")
cat("示例 4（非固定模式）运行完成，输出目录：", output_dir, "\n")
