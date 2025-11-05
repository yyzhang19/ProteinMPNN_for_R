# ======================================================================
# ProteinMPNN PSSM 示例（R 版本）
# - 目标：复刻 examples/submit_example_pssm.sh 的流程，使用 R 的工具函数
# - 步骤：
#   1) 解析 PDB 文件夹为 parsed_pdbs.jsonl（自动清洗 NaN；二进制写出杜绝 BOM/空行）
#   2) 指定设计链（assign_fixed_chains）得到 assigned_pdbs.jsonl
#   3) 从 inputs/PSSM_inputs/*.npz 构建 pssm.jsonl（包含 pssm_coef / pssm_bias / pssm_log_odds）
#   4) 运行 ProteinMPNN，按 PSSM 融合权重生成序列
#
# - 与 .sh 对齐的关键参数：
#   --chain_id_jsonl    ← assigned_pdbs.jsonl
#   --pssm_jsonl        ← pssm.jsonl（由 r_make_pssm_input_dict 生成）
#   --pssm_multi 0.3    ← 全局融合系数，0=仅MPNN；1=仅PSSM
#   --pssm_bias_flag 1  ← 使用 PSSM bias（概率分布）
#
# - PSSM融合公式（供理解）：
#     new_probs = (1 - pssm_multi * pssm_coef) * mpnn_probs
#                 + (pssm_multi * pssm_coef) * pssm_bias
#   其中：
#     pssm_multi  为全局系数（脚本中设置为 0.3）
#     pssm_coef   为每残基系数（来自 pssm.jsonl，可为 1 或位置特异值）
#     pssm_bias   为 PSSM 概率分布（21 维，和为 1）
#
# 注意：
# - 你需要在 inputs/PSSM_inputs 下准备相应 *.npz 文件（示例库含 3HTN.npz / 4YOW.npz）。
# - 解析与写出均使用 r_helper_scripts_converted.R 的工具函数，避免 BOM/空行导致的 JSONL 解析问题。
# ======================================================================

# 载入工具函数：包含 JSONL 读写、PDB解析、PSSM字典构建、ProteinMPNN运行等
source("/Users/daying/document/ML/ProteinMPNN_for_R/helper_scripts_r/r_helper_scripts_converted.R")

# ----------------------------------------------------------------------
# 选择 Python 解释器
# - 优先使用你的 conda 环境（与之前脚本一致），否则回退到系统 python3。
# - r_parse_multiple_chains_py 会通过 system2(python_bin, ...) 调用 Python 脚本；
#   如 python_bin 不可用，可能出现“Permission denied”或“command not found”。
# ----------------------------------------------------------------------
python_bin <- "/Users/daying/miniforge3/envs/proteinmpnn-r/bin/python"
if (!file.exists(python_bin)) {
  python_bin <- Sys.which("python3")
}
if (!nzchar(python_bin)) {
  stop("未找到可用的 Python，请设置 RETICULATE_PYTHON 或安装 python3。")
}
cat("使用的 Python: ", python_bin, "\n", sep = "")

# ----------------------------------------------------------------------
# 路径配置（与 submit_example_pssm.sh 保持一致）
# - pssm_input_path：存放 *.npz 的目录
# - folder_with_pdbs：待解析的复合物 PDB 文件夹
# - output_dir：输出目录（将写入 parsed/assigned/pssm.jsonl 及 seqs/）
# ----------------------------------------------------------------------
pssm_input_path    <- "/Users/daying/document/ML/ProteinMPNN_for_R/inputs/PSSM_inputs"
folder_with_pdbs   <- "/Users/daying/document/ML/ProteinMPNN_for_R/inputs/PDB_complexes/pdbs"
output_dir         <- "/Users/daying/document/ML/ProteinMPNN_for_R/outputs/example_pssm_outputs"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# 生成各输出 JSONL 路径
path_for_parsed_chains   <- file.path(output_dir, "parsed_pdbs.jsonl")
path_for_assigned_chains <- file.path(output_dir, "assigned_pdbs.jsonl")
path_for_pssm_jsonl      <- file.path(output_dir, "pssm.jsonl")

# ----------------------------------------------------------------------
# 1) 解析 PDB 文件夹 → parsed_pdbs.jsonl
# - r_parse_multiple_chains_py：
#   * 调用 ProteinMPNN 原始 Python 脚本 parse_multiple_chains.py
#   * 成功后会对输出 JSONL 做 NaN→null 清洗（确保 R/Python 读取一致）
#   * 用二进制方式写出，杜绝 BOM/空行问题
# - ca_only=FALSE：解析全原子（默认为全原子；你也可改为 CA-only）
# ----------------------------------------------------------------------
r_parse_multiple_chains_py(
  python_bin  = python_bin,
  input_path  = folder_with_pdbs,
  output_path = path_for_parsed_chains,
  ca_only     = FALSE
)
cat("已写出 parsed JSONL: ", path_for_parsed_chains, "\n", sep = "")

# ----------------------------------------------------------------------
# 2) 指定要设计的链 → assigned_pdbs.jsonl
# - r_assign_fixed_chains：
#   * 与 Python 的 assign_fixed_chains.py 对齐
#   * chain_list 指明“设计链”（其余视为固定链）
#   * sanitize_nan=TRUE：再次保守清洗 NaN
# ----------------------------------------------------------------------
chains_to_design <- c("A", "B")
r_assign_fixed_chains(
  input_path   = path_for_parsed_chains,
  output_path  = path_for_assigned_chains,
  chain_list   = chains_to_design,
  sanitize_nan = TRUE
)
cat("已写出 assigned JSONL: ", path_for_assigned_chains, "\n", sep = "")

# ----------------------------------------------------------------------
# 3) 生成 PSSM 输入字典 → pssm.jsonl
# - r_make_pssm_input_dict：
#   * 读取 pssm_input_path 下的 *.npz，按 parsed_pdbs.jsonl 中的 name 组织字典
#   * 每个 name（结构）包含：pssm_coef / pssm_bias / pssm_log_odds
#     - pssm_coef：每残基融合系数（0~1）；
#     - pssm_bias：21 维概率分布（和=1）；用于与 MPNN 概率融合；
#     - pssm_log_odds：对数几率，可配合 pssm_log_odds_flag 使用。
# ----------------------------------------------------------------------
r_make_pssm_input_dict(
  jsonl_input_path = path_for_parsed_chains,
  PSSM_input_path  = pssm_input_path,   # 这里指向目录；函数会聚合其中的 npz
  output_path      = path_for_pssm_jsonl
)
cat("已写出 PSSM JSONL: ", path_for_pssm_jsonl, "\n", sep = "")

# ----------------------------------------------------------------------
# 4) 运行 ProteinMPNN（应用 PSSM）
# - r_protein_mpnn_run：
#   * 等价于 Python CLI 的 main()，参数 1:1 映射
#   * pssm_multi：全局融合系数（0=仅MPNN；1=仅PSSM）
#   * pssm_bias_flag：是否使用 PSSM bias 分布（本示例设为 1）
#   * 你也可以设置：
#       pssm_log_odds_flag = 1L   → 使用 log-odds
#       pssm_threshold     = 0.5  → 应用某些阈值逻辑（视 Python 端实现）
# ----------------------------------------------------------------------
r_protein_mpnn_run(
  out_folder         = output_dir,
  jsonl_path         = path_for_parsed_chains,
  chain_id_jsonl     = path_for_assigned_chains,
  pssm_jsonl         = path_for_pssm_jsonl,
  pssm_multi         = 0.3,    # 与 .sh 一致（0.3）
  pssm_bias_flag     = 1L,     # 与 .sh 一致（1）
  num_seq_per_target = 2L,     # 生成 2 条样本序列
  sampling_temp      = 0.1,    # 采样温度（可向量，如 c(0.2, 0.1)）
  seed               = 37L,
  batch_size         = 1L
)
cat("ProteinMPNN 已完成，输出目录：", output_dir, "\n", sep = "")

# ----------------------------------------------------------------------
# 结果检查：列出最新的序列文件
# - 若未找到 .fa 文件，通常是前面解析或参数阶段失败，可检查控制台日志。
# ----------------------------------------------------------------------
seqs_dir <- file.path(output_dir, "seqs")
fa_files <- list.files(seqs_dir, pattern = "\\.fa$", full.names = TRUE)
if (length(fa_files) > 0) {
  fi <- fa_files[which.max(file.info(fa_files)$mtime)]
  cat("最新序列文件：", fi, "\n", sep = "")
} else {
  cat("未找到序列输出，请检查日志与参数。\n")
}