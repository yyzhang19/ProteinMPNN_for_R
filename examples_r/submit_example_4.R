# 示例 4：指定固定残基位置进行设计

library(reticulate)
source("/Users/daying/document/ML/ProteinMPNN_for_R/helper_scripts_r/r_helper_scripts_converted.R")
use_condaenv("proteinmpnn-r", required = TRUE)

# 路径与参数
folder_with_pdbs <- "/Users/daying/document/ML/ProteinMPNN_for_R/inputs/PDB_complexes/pdbs"
output_dir <- "/Users/daying/document/ML/ProteinMPNN_for_R/outputs/example_4_outputs"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

path_for_parsed_chains   <- file.path(output_dir, "parsed_pdbs.jsonl")
path_for_assigned_chains <- file.path(output_dir, "assigned_pdbs.jsonl")
path_for_fixed_positions <- file.path(output_dir, "fixed_pdbs.jsonl")

chains_to_design <- c("A","C")
# 固定位置示例，与链顺序一致
fixed_positions_str <- "1 2 3 4 5 6 7 8 23 25, 10 11 12 13 14 15 16 17 18 19 20 30"
#fixed_positions_str <- "1 2 3 4 5 6 7 8 23 25"
parts <- strsplit(fixed_positions_str, ",")[[1]]
position_list <- lapply(parts, function(s) as.integer(strsplit(trimws(s), "\\s+")[[1]]))

# 1) 解析 PDB 文件夹为 JSONL（Python 解析器）
python_bin <- "/Users/daying/miniforge3/envs/proteinmpnn-r/bin/python"
r_parse_multiple_chains_py(
  python_bin = python_bin,
  input_path = folder_with_pdbs,
  output_path = path_for_parsed_chains,
  ca_only = FALSE
)

# 2) 生成链分配 JSONL（R 封装，内部处理 NaN/BOM/空行）
r_assign_fixed_chains(
  input_path = path_for_parsed_chains,
  output_path = path_for_assigned_chains,
  chain_list = chains_to_design,
  sanitize_nan = TRUE
)

# 3) 生成固定残基位置字典 JSONL（R 封装，内部处理 NaN/BOM/空行）
r_make_fixed_positions_dict(
  input_path = path_for_parsed_chains,
  output_path = path_for_fixed_positions,
  chain_list = chains_to_design,
  position_list = position_list,
  specify_non_fixed = FALSE
)

# 4) 运行 ProteinMPNN（Python 端读原始 parsed_pdbs.jsonl）
res <- r_protein_mpnn_run(
  out_folder = output_dir,
  jsonl_path = path_for_parsed_chains,
  chain_id_jsonl = path_for_assigned_chains,
  fixed_positions_jsonl = path_for_fixed_positions,
  num_seq_per_target = 20,
  sampling_temp = "0.1",
  seed = 37,
  batch_size = 1,
  ca_only = FALSE,
  model_name = "v_48_020",
  prefer_device = "mps"
)

cat("示例 4 运行完成，输出目录：", output_dir, "\n")
