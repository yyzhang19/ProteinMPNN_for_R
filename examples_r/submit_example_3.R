# 示例 3：单 PDB，指定设计链，生成序列
# 依赖：reticulate 配置正确且能导入 ProteinMPNN；模型权重已放置在 ProteinMPNN 目录。

library(reticulate)
source("/Users/daying/document/ML/ProteinMPNN_for_R/helper_scripts_r/r_helper_scripts_converted.R")
use_condaenv("proteinmpnn-r", required = TRUE)

# 路径与参数
pdb_path <- "/Users/daying/document/ML/ProteinMPNN_for_R/inputs/PDB_complexes/pdbs/3HTN.pdb"
fasta_path <- "/Users/daying/document/ML/ProteinMPNN_for_R/outputs/example_3_outputs/seqs/3HTN.fa"
out_folder <- "/Users/daying/document/ML/ProteinMPNN_for_R/outputs/example_3_outputs"
chains_to_design <- c("A", "B")  # 等价于 "--pdb_path_chains \"A B\""

# 确保输出目录存在
dir.create(out_folder, showWarnings = FALSE, recursive = TRUE)

# 运行 ProteinMPNN
res <- r_protein_mpnn_run(
  out_folder = out_folder,
  pdb_path = pdb_path,
  pdb_path_chains = chains_to_design,
  num_seq_per_target = 10,
  sampling_temp = "0.1",
  seed = 37,
  batch_size = 1,
  score_only = F,
  ca_only = FALSE,          # 与示例一致：不使用 CA-only
  model_name = "v_48_020",  # 默认模型，和示例保持一致
  prefer_device = "mps"     # 在 macOS 上优先用 MPS；不支持则自动回退 CPU
)


# 简单检查输出
seqs_dir <- file.path(out_folder, "seqs")
fa_files <- list.files(seqs_dir, pattern = "\\.fa$", full.names = TRUE)
stopifnot(length(fa_files) > 0)
cat("最新的输出FA文件：", fa_files[which.max(file.info(fa_files)$mtime)], "\n")
