# 示例 3：从 FASTA 进行 score-only
# 如需指定 Python，请先设置：
# Sys.setenv(RETICULATE_PYTHON = "/path/to/conda/envs/proteinmpnn/bin/python")

library(reticulate)
source("/Users/daying/document/ML/ProteinMPNN_for_R/helper_scripts_r/r_helper_scripts_converted.R")
use_condaenv("proteinmpnn-r", required = TRUE)

# 路径与参数
pdb_path <- "/Users/daying/document/ML/ProteinMPNN_for_R/inputs/PDB_complexes/pdbs/3HTN.pdb"
fasta_path <- "/Users/daying/document/ML/ProteinMPNN_for_R/outputs/example_3_outputs/seqs/3HTN.fa"
out_folder <- "/Users/daying/document/ML/ProteinMPNN_for_R/outputs/example_3_score_only_outputs"
chains_to_design <- c("A", "B")  # 等价于 "--pdb_path_chains \"A B\""

if (!file.exists(pdb_path)) stop(sprintf("PDB 未找到: %s", pdb_path))
if (!file.exists(fasta_path)) stop(sprintf("FA 未找到: %s", fasta_path))
dir.create(out_folder, showWarnings = FALSE, recursive = TRUE)

res <- r_protein_mpnn_run(
  out_folder = out_folder,
  pdb_path = pdb_path,
  pdb_path_chains = chains_to_design,
  path_to_fasta = fasta_path,
  num_seq_per_target = 5,
  sampling_temp = "0.1",
  score_only = TRUE,       # 等价于 --score_only 1
  seed = 13,
  batch_size = 1,
  ca_only = FALSE,
  model_name = "v_48_020",
  prefer_device = "mps"
)

cat("Score-only 运行完成，输出目录：", out_folder, "\n")
