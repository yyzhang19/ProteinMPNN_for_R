setwd("/Users/daying/document/ML/ProteinMPNN_for_R/")
source("/Users/daying/document/ML/ProteinMPNN_for_R/mpnn_r_helpers.R")

res <- mpnn_generate_sequences(
  pdb_path = "/Users/daying/document/ML/ProteinMPNN_for_R/inputs/PDB_monomers/pdbs/6MRR.pdb",
  out_folder = "/Users/daying/document/ML/ProteinMPNN_for_R/outputs/r_outputs",
  model_name = "v_48_020",
  use_soluble_model = T,
  num_seq_per_target = 20,
  temperatures = c(0.2),
  batch_size = 1,
  python_bin = "/Users/daying/miniforge3/envs/proteinmpnn-r/bin/python"  # 替换为你的实际路径
)

print(res)
attr(res, "native_info")
attr(res, "fa_path")
