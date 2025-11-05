# 示例 2：解析复合体、指定设计链并生成序列（等价于 examples/submit_example_2.sh）
library(reticulate)
source("/Users/daying/document/ML/ProteinMPNN_for_R/helper_scripts_r/r_helper_scripts_converted.R")
use_condaenv("proteinmpnn-r", required = TRUE)
# 路径与参数（与原 shell 脚本一致）
folder_with_pdbs <- "/Users/daying/document/ML/ProteinMPNN_for_R/inputs/PDB_complexes/pdbs/"
output_dir <- "/Users/daying/document/ML/ProteinMPNN_for_R/outputs/example_2_outputs"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
path_for_parsed_chains <- file.path(output_dir, "parsed_pdbs.jsonl")
path_for_assigned_chains <- file.path(output_dir, "assigned_pdbs.jsonl")
chains_to_design <- c("A", "C")  # 原脚本中的 "A B"

# 选择 Python 解释器（优先使用 RETICULATE_PYTHON，否则回退到系统 python3）
python_bin <- "/Users/daying/miniforge3/envs/proteinmpnn-r/bin/python"
if (python_bin == "" || !file.exists(python_bin)) {
  python_bin <- "python3"
}

# 1) 解析 PDB 文件夹为 JSONL（使用封装函数）
# 如需 CA-only（仅含 CA 坐标），设置 ca_only=TRUE；否则为全原子（需要 N/CA/C 键）。
r_parse_multiple_chains_py(
  python_bin = python_bin,
  input_path = folder_with_pdbs,
  output_path = path_for_parsed_chains,
  ca_only = FALSE
)

# 2) 为复合体指定需要设计的链
#使用 R 封装生成 assigned_pdbs.jsonl（带 NaN 清洗，严格单行 JSON）
r_assign_fixed_chains(
  input_path  = path_for_parsed_chains,   # 直接使用原始 parsed_pdbs.jsonl
  output_path = path_for_assigned_chains, # 输出到 assigned_pdbs.jsonl
  chain_list  = chains_to_design,         # 例如 c("A","B")
  sanitize_nan = TRUE
)

# 运行前简单校验：确保 assigned_pdbs.jsonl 仅一行
assigned_lines <- readLines(path_for_assigned_chains, warn = FALSE)
if (length(assigned_lines) != 1L) {
  stop(sprintf("assigned_pdbs.jsonl 行数为 %d，期望为 1 行。", length(assigned_lines)))
}

# 使用原始 parsed_pdbs.jsonl 进行设计（Python 能处理 NaN）
r_protein_mpnn_run(
  out_folder = output_dir,
  jsonl_path = path_for_parsed_chains,
  chain_id_jsonl = path_for_assigned_chains,
  num_seq_per_target = 20L,
  sampling_temp = "0.1",
  seed = 37L,
  batch_size = 5L,
  ca_only = FALSE,
  prefer_device = "cpu"
)

cat("示例 2 完成：输出目录为 ", output_dir, "\n")
