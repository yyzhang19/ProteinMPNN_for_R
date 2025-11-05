# 示例 7：unconditional 概率，仅输出概率（等价于 examples/submit_example_7.sh）

library(reticulate)
source("/Users/daying/document/ML/ProteinMPNN_for_R/helper_scripts_r/r_helper_scripts_converted.R")
use_condaenv("proteinmpnn-r", required = TRUE)

# 路径与参数（与原 shell 脚本一致）
folder_with_pdbs <- "/Users/daying/document/ML/ProteinMPNN_for_R/inputs/PDB_monomers/pdbs/"
output_dir <- "/Users/daying/document/ML/ProteinMPNN_for_R/outputs/example_7_outputs"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

path_for_parsed_chains <- file.path(output_dir, "parsed_pdbs.jsonl")

# 选择 Python 解释器（优先使用 RETICULATE_PYTHON，否则回退到系统 python3）
python_bin <- "/Users/daying/miniforge3/envs/proteinmpnn-r/bin/python"
if (python_bin == "" || !file.exists(python_bin)) {
  python_bin <- "python3"
}

# 1) 解析 PDB 文件夹为 JSONL（Python 解析器；已内联 NaN→null 清洗）
r_parse_multiple_chains_py(
  python_bin = python_bin,
  input_path = folder_with_pdbs,
  output_path = path_for_parsed_chains,
  ca_only = FALSE
)

# 2) 运行 ProteinMPNN（仅输出 unconditional 概率）
res <- r_protein_mpnn_run(
  out_folder = output_dir,
  jsonl_path = path_for_parsed_chains,
  num_seq_per_target = 10,
  sampling_temp = c("0.1"),
  unconditional_probs_only = TRUE,
  conditional_probs_only = TRUE,
  seed = 37,
  batch_size = 1,
  ca_only = FALSE,
  prefer_device = "mps"
)

cat("示例 7 运行完成，输出目录：", output_dir, "\n")
