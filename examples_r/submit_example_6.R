# 示例 6：同源寡聚体（homooligomer）全链 tied 设计（等价于 examples/submit_example_6.sh）

library(reticulate)
source("/Users/daying/document/ML/ProteinMPNN_for_R/helper_scripts_r/r_helper_scripts_converted.R")
use_condaenv("proteinmpnn-r", required = TRUE)


# 路径与参数（与原 shell 脚本一致）
folder_with_pdbs <- "/Users/daying/document/ML/ProteinMPNN_for_R/inputs/PDB_homooligomers/pdbs/"
output_dir <- "/Users/daying/document/ML/ProteinMPNN_for_R/outputs/example_6_outputs"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

path_for_parsed_chains <- file.path(output_dir, "parsed_pdbs.jsonl")
path_for_parsed_chains_sanitized <- file.path(output_dir, "parsed_pdbs.sanitized.jsonl")  # 仅供 R 端
path_for_tied_positions <- file.path(output_dir, "tied_pdbs.jsonl")

# 选择 Python 解释器（优先使用 RETICULATE_PYTHON，否则回退到系统 python3）
python_bin <- "/Users/daying/miniforge3/envs/proteinmpnn-r/bin/python"
if (python_bin == "" || !file.exists(python_bin)) {
  python_bin <- "python3"
}

# 1) 解析 PDB 文件夹为 JSONL（Python 解析器）
r_parse_multiple_chains_py(
  python_bin = python_bin,
  input_path = folder_with_pdbs,
  output_path = path_for_parsed_chains,
  ca_only = FALSE
)

# 3) 生成 tied positions 字典（R 封装；homooligomer=1 表示所有链按同位置绑在一起）
r_make_tied_positions_dict(
  input_path = path_for_parsed_chains,
  output_path = path_for_tied_positions,
  chain_list = character(),     # homooligomer 模式无需显式链列表
  position_list = NULL,         # homooligomer 模式无需位置列表
  homooligomer = 1L
)

# 4) 运行 ProteinMPNN（Python 端读原始 parsed_pdbs.jsonl）
res <- r_protein_mpnn_run(
  out_folder = output_dir,
  jsonl_path = path_for_parsed_chains,
  tied_positions_jsonl = path_for_tied_positions,
  num_seq_per_target = 20,
  sampling_temp = c("0.2"),
  seed = 37,
  batch_size = 1,
  ca_only = FALSE,
  prefer_device = "mps"
)

# 5) 基本校验与输出路径提示
seqs_dir <- file.path(output_dir, "seqs")
fa_files <- list.files(seqs_dir, pattern = "\\.fa$", full.names = TRUE)
stopifnot(length(fa_files) > 0)
cat("最新的输出FA文件：", fa_files[which.max(file.info(fa_files)$mtime)], "\n")
cat("示例 6 运行完成，输出目录：", output_dir, "\n")