# 端到端验证：解析 -> 设计 -> 打分
library(reticulate)
use_condaenv("/Users/daying/miniforge3/envs/proteinmpnn-r", required = TRUE)

source("/Users/daying/document/ML/ProteinMPNN_for_R/helper_scripts_r/r_helper_scripts_converted.R")

root <- "/Users/daying/document/ML/ProteinMPNN_for_R"
pdb_path <- file.path(root, "inputs", "PDB_monomers", "pdbs", "6MRR.pdb")
out_dir  <- file.path(root, "outputs", "r_outputs", "end_to_end")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# 1) 设计（从单个 PDB）
r_protein_mpnn_run(
  out_folder = out_dir,
  pdb_path = pdb_path,
  num_seq_per_target = 10L,
  sampling_temp = c(0.1, 0.2),
  batch_size = 1L,
  ca_only = FALSE,
  use_soluble_model = F,
  model_name = "v_48_020"
)

cat("设计完成。序列输出目录：", file.path(out_dir, "seqs"), "\n")

# 2) 只打分（score_only）
r_protein_mpnn_run(
  out_folder = out_dir,
  pdb_path = pdb_path,
  score_only = 1L,
  batch_size = 1L,
  ca_only = FALSE,
  use_soluble_model = TRUE,
  model_name = "v_48_020",
  save_score = 1L
)

cat("打分完成。结果目录：", file.path(out_dir, "score_only"), "\n")

# 3) 读取 npz 打分结果（numpy）
np <- import("numpy")
npz_files <- list.files(file.path(out_dir, "score_only"), pattern = "\\.npz$", full.names = TRUE)
if (length(npz_files) > 0) {
  npz <- np$load(npz_files[[1]], allow_pickle = TRUE)
  score <- npz[["score"]]
  global <- npz[["global_score"]]
  cat(sprintf("Score-only: mean=%.4f, std=%.4f; Global: mean=%.4f, std=%.4f\n",
              mean(score), sd(score), mean(global), sd(global)))
} else {
  warning("未发现 score_only 的 .npz 输出。")
}

# 端到端验证：解析 -> 设计 -> 打分
library(reticulate)
use_condaenv("/Users/daying/miniforge3/envs/proteinmpnn-r", required = TRUE)

source("/Users/daying/document/ML/ProteinMPNN_for_R/helper_scripts_r/r_helper_scripts_converted.R")

root <- "/Users/daying/document/ML/ProteinMPNN_for_R"
pdb_path <- file.path(root, "inputs", "PDB_monomers", "pdbs", "6MRR.pdb")
out_dir  <- file.path(root, "outputs", "r_outputs", "end_to_end")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# 1) 设计（从单个 PDB）
r_protein_mpnn_run(
  out_folder = out_dir,
  pdb_path = pdb_path,
  num_seq_per_target = 5L,
  sampling_temp = c(0.1, 0.2),
  batch_size = 1L,
  ca_only = FALSE,
  use_soluble_model = TRUE,
  model_name = "v_48_020"
)

cat("设计完成。序列输出目录：", file.path(out_dir, "seqs"), "\n")

# 2) 只打分（score_only）
r_protein_mpnn_run(
  out_folder = out_dir,
  pdb_path = pdb_path,
  score_only = 1L,
  batch_size = 1L,
  ca_only = FALSE,
  use_soluble_model = TRUE,
  model_name = "v_48_020",
  save_score = 1L
)

cat("打分完成。结果目录：", file.path(out_dir, "score_only"), "\n")

# 3) 读取 npz 打分结果（numpy）
np <- import("numpy")
npz_files <- list.files(file.path(out_dir, "score_only"), pattern = "\\.npz$", full.names = TRUE)
if (length(npz_files) > 0) {
  npz <- np$load(npz_files[[1]], allow_pickle = TRUE)
  score <- npz[["score"]]
  global <- npz[["global_score"]]
  cat(sprintf("Score-only: mean=%.4f, std=%.4f; Global: mean=%.4f, std=%.4f\n",
              mean(score), sd(score), mean(global), sd(global)))
} else {
  warning("未发现 score_only 的 .npz 输出。")
}
