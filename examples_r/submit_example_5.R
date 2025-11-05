# 等价转换：examples/submit_example_5.sh → R
# 依赖工具函数：helper_scripts_r/r_helper_scripts_converted.R

# 1) 载入 R 封装工具
library(reticulate)
source("/Users/daying/document/ML/ProteinMPNN_for_R/helper_scripts_r/r_helper_scripts_converted.R")
use_condaenv("proteinmpnn-r", required = TRUE)


# 3) 路径与参数
folder_with_pdbs <- "/Users/daying/document/ML/ProteinMPNN_for_R/inputs/PDB_complexes/pdbs/"
output_dir <- "/Users/daying/document/ML/ProteinMPNN_for_R/outputs/example_5_outputs"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

path_for_parsed_chains             <- file.path(output_dir, "parsed_pdbs.jsonl")
path_for_parsed_chains_sanitized   <- file.path(output_dir, "parsed_pdbs.sanitized.jsonl")
path_for_assigned_chains           <- file.path(output_dir, "assigned_pdbs.jsonl")
path_for_fixed_positions           <- file.path(output_dir, "fixed_pdbs.jsonl")
path_for_tied_positions            <- file.path(output_dir, "tied_pdbs.jsonl")

chains_to_design <- c("A", "C")
fixed_positions_str <- "9 10 11 12 13 14 15 16 17 18 19 20 21 22 23, 10 11 18 19 20 22"
tied_positions_str  <- "1 2 3 4 5 6 7 8, 1 2 3 4 5 6 7 8"

# 将位置字符串转为列表（与 chains_to_design 顺序一致）
to_pos_list <- function(s) {
  parts <- strsplit(s, ",")[[1]]
  lapply(parts, function(x) as.integer(strsplit(trimws(x), "\\s+")[[1]]))
}
fixed_position_list <- to_pos_list(fixed_positions_str)
tied_position_list  <- to_pos_list(tied_positions_str)

# 4) 解析 PDB 文件夹为 JSONL（Python 解析器）
python_bin <- "/Users/daying/miniforge3/envs/proteinmpnn-r/bin/python" # 如需自定义解释器，改为你的 conda/env Python 路径
r_parse_multiple_chains_py(
  python_bin = python_bin,
  input_path = folder_with_pdbs,
  output_path = path_for_parsed_chains,
  ca_only = FALSE
)

# 6) 生成链分配 JSONL（R 封装；设计链 + 其他固定链）
r_assign_fixed_chains(
  input_path = path_for_parsed_chains,
  output_path = path_for_assigned_chains,
  chain_list = chains_to_design,
  sanitize_nan = T
)

# 7) 生成固定残基位置字典（R 封装；按示例 5）
r_make_fixed_positions_dict(
  input_path = path_for_parsed_chains,
  output_path = path_for_fixed_positions,
  chain_list = chains_to_design,
  position_list = fixed_position_list,
  specify_non_fixed = F
)

# 8) 生成 tied positions 字典（R 封装；两链位置列表长度需一致）
r_make_tied_positions_dict(
  input_path = path_for_parsed_chains,
  output_path = path_for_tied_positions,
  chain_list = chains_to_design,
  position_list = tied_position_list,
  homooligomer = 0L
)

# 9) 运行 ProteinMPNN（Python 端读原始 parsed_pdbs.jsonl）
res <- r_protein_mpnn_run(
  out_folder = output_dir,
  jsonl_path = path_for_parsed_chains,
  chain_id_jsonl = path_for_assigned_chains,
  fixed_positions_jsonl = path_for_fixed_positions,
  tied_positions_jsonl = path_for_tied_positions,
  num_seq_per_target = 20,
  sampling_temp = "0.1",
  seed = 37,
  batch_size = 1,
  ca_only = FALSE,
  model_name = "v_48_020",
  prefer_device = "mps"
)

# 10) 基本校验与输出路径提示
seqs_dir <- file.path(output_dir, "seqs")
fa_files <- list.files(seqs_dir, pattern = "\\.fa$", full.names = TRUE)
stopifnot(length(fa_files) > 0)
cat("最新的输出FA文件：", fa_files[which.max(file.info(fa_files)$mtime)], "\n")
cat("示例 5 运行完成，输出目录：", output_dir, "\n")
