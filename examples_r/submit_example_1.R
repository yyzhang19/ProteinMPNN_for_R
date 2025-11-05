# 示例 1：批量解析并设计（等价于 examples/submit_example_1.sh）

# 可选：若已创建虚拟环境，可绑定到该 Python 以确保 reticulate 使用同一解释器
# Sys.setenv(RETICULATE_PYTHON = "/Users/daying/document/ML/ProteinMPNN_for_R/.venv/bin/python")

library(reticulate)
use_condaenv("proteinmpnn-r", required = TRUE)
# 加载 R 封装工具（确保路径正确）
source("/Users/daying/document/ML/ProteinMPNN_for_R/helper_scripts_r/r_helper_scripts_converted.R")

# 路径设置（与原 shell 脚本一致）
folder_with_pdbs <- "/Users/daying/document/ML/ProteinMPNN_for_R/inputs/PDB_monomers/pdbs/"
output_dir <- "/Users/daying/document/ML/ProteinMPNN_for_R/outputs/example_1_outputs"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
path_for_parsed_chains <- file.path(output_dir, "parsed_pdbs.jsonl")

# 选择 Python 解释器（优先使用 RETICULATE_PYTHON，否则回退到系统 python3）
python_bin <- "/Users/daying/miniforge3/envs/proteinmpnn-r/bin/python"
if (python_bin == "" || !file.exists(python_bin)) {
  python_bin <- "python3"
}

# 1) 解析 PDB 文件夹为 JSONL（调用原 Python 脚本）
parse_script <- "/Users/daying/document/ML/ProteinMPNN_for_R/helper_scripts/parse_multiple_chains.py"
cmd_args <- c(parse_script,
              paste0("--input_path=", folder_with_pdbs),
              paste0("--output_path=", path_for_parsed_chains))
status <- system2(python_bin, args = cmd_args)
if (status != 0L) stop("解析 PDB 失败：请检查 Python 环境或输入路径。")

# 使用封装的 r_parse_multiple_chains_py 解析 PDB 文件夹为 JSONL
# 如需 CA-only（仅含 CA 坐标），设置 ca_only=TRUE；否则为全原子（需要 N/CA/C 键）。
r_parse_multiple_chains_py(
  python_bin = python_bin,
  input_path = folder_with_pdbs,
  output_path = path_for_parsed_chains,
  ca_only = F
)

# 2) 调用 R 封装的设计入口（对应 protein_mpnn_run.py 的参数）
# - 注意：如果 JSONL 仅包含 CA 坐标，请将 ca_only=TRUE；否则保持 FALSE。
r_protein_mpnn_run(
  out_folder = output_dir,
  jsonl_path = path_for_parsed_chains,
  num_seq_per_target = 100L,
  sampling_temp = c("0.1","0.2","0.3","0.4","0.9"),
  seed = 37L,
  batch_size = 10L,
  ca_only = FALSE,
  prefer_device = "mps"
)

cat("示例 1 完成：输出目录为 ", output_dir, "\n")
