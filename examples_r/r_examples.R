# R examples mirroring ProteinMPNN/examples shell scripts

# 读取 .fa 输出（native 与样本），用于示例展示
read_fa_results <- function(fa_path) {
  lines <- readLines(fa_path, warn = FALSE)
  if (length(lines) < 2) stop("FA 文件内容异常。")
  parse_header <- function(h) {
    list(
      name = sub("^>([^,]+),.*$", "\\1", h),
      native_score = as.numeric(sub(".*score=([0-9\\.]+).*", "\\1", h)),
      native_global = as.numeric(sub(".*global_score=([0-9\\.]+).*", "\\1", h)),
      fixed_chains = gsub(".*fixed_chains=\\[([^\\]]+)\\].*", "\\1", h),
      designed_chains = gsub(".*designed_chains=\\[([^\\]]+)\\].*", "\\1", h),
      model_name = sub(".*model_name=([^,]+).*", "\\1", h),
      seed = as.integer(sub(".*seed=([0-9]+).*", "\\1", h))
    )
  }
  parse_sample <- function(h, seq) {
    data.frame(
      temperature   = as.numeric(sub(".*T=([0-9\\.]+).*", "\\1", h)),
      sample        = as.integer(sub(".*sample=([0-9]+).*", "\\1", h)),
      score         = as.numeric(sub(".*score=([0-9\\.]+).*", "\\1", h)),
      global_score  = as.numeric(sub(".*global_score=([0-9\\.]+).*", "\\1", h)),
      seq_recovery  = as.numeric(sub(".*seq_recovery=([0-9\\.]+).*", "\\1", h)),
      sequence      = seq,
      stringsAsFactors = FALSE
    )
  }
  native <- parse_header(lines[1])
  i <- 3
  out_df <- NULL
  while (i <= length(lines)) {
    h <- lines[i]
    if (!startsWith(h, ">")) break
    s <- if (i + 1 <= length(lines)) lines[i + 1] else ""
    out_df <- rbind(out_df, parse_sample(h, s))
    i <- i + 2
  }
  attr(out_df, "native_info") <- native
  out_df
}

# 示例 3：从 .pdb 路径设计（映射 submit_example_3.sh）
r_submit_example_3 <- function(
  python_bin = "/Users/daying/miniforge3/envs/proteinmpnn-r/bin/python",
  script_path = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/protein_mpnn_run.py",
  pdb_path = "/Users/daying/document/ML/ProteinMPNN_for_R/inputs/PDB_complexes/pdbs/3HTN.pdb",
  chains_to_design = c("A","B"),
  out_dir = "/Users/daying/document/ML/ProteinMPNN_for_R/outputs/example_3_outputs",
  num_seq_per_target = 2,
  sampling_temp = c(0.1),
  seed = 37,
  batch_size = 1
) {
  if (!file.exists(pdb_path)) stop(sprintf("PDB 不存在: %s", pdb_path))
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  args <- c(
    script_path,
    "--pdb_path", pdb_path,
    "--pdb_path_chains", shQuote(paste(chains_to_design, collapse = " ")),
    "--out_folder", out_dir,
    "--num_seq_per_target", as.character(num_seq_per_target),
    "--sampling_temp", shQuote(paste(sampling_temp, collapse = " ")),
    "--seed", as.character(seed),
    "--batch_size", as.character(batch_size)
  )
  out <- system2(python_bin, args = args, stdout = TRUE, stderr = TRUE)
  status <- attr(out, "status")
  if (!is.null(status) && status != 0) stop(paste(out, collapse = "\n"))
  fa_dir <- file.path(out_dir, "seqs")
  fa_files <- list.files(fa_dir, pattern = "\\.fa$", full.names = TRUE)
  if (length(fa_files) == 0) stop("未生成 .fa 输出，请检查参数。")
  # 返回最新的 .fa 解析结果
  fa <- fa_files[which.max(file.info(fa_files)$mtime)]
  res <- read_fa_results(fa)
  attr(res, "fa_path") <- fa
  res
}

# 示例 3（Score Only）：只打分（映射 submit_example_3_score_only.sh）
r_submit_example_3_score_only <- function(
  python_bin = "/Users/daying/miniforge3/envs/proteinmpnn-r/bin/python",
  script_path = "/Users/daying/document/ML/ProteinMPNN_for_R/protein_mpnn_run.py",
  pdb_path = "/Users/daying/document/ML/ProteinMPNN_for_R/inputs/PDB_complexes/pdbs/3HTN.pdb",
  chains_to_design = c("A","B"),
  out_dir = "/Users/daying/document/ML/ProteinMPNN_for_R/outputs/example_3_score_only_outputs",
  num_seq_per_target = 10,
  sampling_temp = c(0.1),
  seed = 37,
  batch_size = 1
) {
  if (!file.exists(pdb_path)) stop(sprintf("PDB 不存在: %s", pdb_path))
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  args <- c(
    script_path,
    "--pdb_path", pdb_path,
    "--pdb_path_chains", shQuote(paste(chains_to_design, collapse = " ")),
    "--out_folder", out_dir,
    "--num_seq_per_target", as.character(num_seq_per_target),
    "--sampling_temp", shQuote(paste(sampling_temp, collapse = " ")),
    "--score_only", "1",
    "--seed", as.character(seed),
    "--batch_size", as.character(batch_size)
  )
  out <- system2(python_bin, args = args, stdout = TRUE, stderr = TRUE)
  status <- attr(out, "status")
  if (!is.null(status) && status != 0) stop(paste(out, collapse = "\n"))
  # 返回 score_only 的 npz 路径列表，解析可用 reticulate::import("numpy")
  score_dir <- file.path(out_dir, "score_only")
  npz_files <- list.files(score_dir, pattern = "\\.npz$", full.names = TRUE)
  if (length(npz_files) == 0) stop("未生成 score_only 的 .npz 输出。")
  npz_files
}

# 生成 jsonl：将一个 PDB 文件夹解析为 jsonl（供固定/选择设计等用）
r_prepare_jsonl_for_folder <- function(
  python_bin = "/Users/daying/miniforge3/envs/proteinmpnn-r/bin/python",
  parse_script = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/helper_scripts/parse_multiple_chains.py",
  pdb_folder = "/Users/daying/document/ML/ProteinMPNN_for_R/inputs/PDB_complexes/pdbs",
  out_jsonl = "/Users/daying/document/ML/ProteinMPNN_for_R/inputs/PDB_complexes/parsed.jsonl",
  ca_only = FALSE
) {
  if (!dir.exists(pdb_folder)) stop(sprintf("PDB 文件夹不存在: %s", pdb_folder))
  args <- c(
    parse_script,
    "--input_path", pdb_folder,
    "--output_path", out_jsonl
  )
  if (isTRUE(ca_only)) args <- c(args, "--ca_only")
  out <- system2(python_bin, args = args, stdout = TRUE, stderr = TRUE)
  status <- attr(out, "status")
  if (!is.null(status) && status != 0) stop(paste(out, collapse = "\n"))
  out_jsonl
}

# 示例 4：固定残基字典并设计（映射 submit_example_4.sh）
# 使用 helper_scripts/make_fixed_positions_dict.py 生成 fixed_positions.jsonl
r_submit_example_4_fixed_positions <- function(
  python_bin = "/Users/daying/miniforge3/envs/proteinmpnn-r/bin/python",
  script_path = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/protein_mpnn_run.py",
  make_fixed_script = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/helper_scripts/make_fixed_positions_dict.py",
  parsed_jsonl = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/inputs/PDB_complexes/parsed.jsonl",
  out_dir = "/Users/daying/document/ML/ProteinMPNN_for_R/outputs/example_4_outputs",
  chains_to_design = c("A","B"),
  fixed_positions = list( # 与 chains_to_design 对应，示例：A 链固定 11,12,14,18；B 链固定 1,2,3,4
    c(11,12,14,18),
    c(1,2,3,4)
  ),
  num_seq_per_target = 2,
  sampling_temp = c(0.1),
  batch_size = 1,
  seed = 37
) {
  if (!file.exists(parsed_jsonl)) stop("缺少 parsed.jsonl，请先调用 r_prepare_jsonl_for_folder() 生成。")
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  # 生成 fixed_positions.jsonl
  fixed_dict_path <- file.path(out_dir, "fixed_positions.jsonl")
  position_list_str <- paste(vapply(fixed_positions, function(v) paste(v, collapse = " "), ""), collapse = ",")
  args_fixed <- c(
    make_fixed_script,
    "--input_path", parsed_jsonl,
    "--output_path", fixed_dict_path,
    "--chain_list", paste(chains_to_design, collapse = " "),
    "--position_list", position_list_str
  )
  out_fixed <- system2(python_bin, args = args_fixed, stdout = TRUE, stderr = TRUE)
  status_fixed <- attr(out_fixed, "status")
  if (!is.null(status_fixed) && status_fixed != 0) stop(paste(out_fixed, collapse = "\n"))

  # 运行设计（从 jsonl 路径）
  args_run <- c(
    script_path,
    "--jsonl_path", parsed_jsonl,
    "--chain_id_jsonl", "",                 # 不指定即默认设计所有链或依赖其他 dict
    "--fixed_positions_jsonl", fixed_dict_path,
    "--out_folder", out_dir,
    "--num_seq_per_target", as.character(num_seq_per_target),
    "--sampling_temp", shQuote(paste(sampling_temp, collapse = " ")),
    "--seed", as.character(seed),
    "--batch_size", as.character(batch_size)
  )
  out_run <- system2(python_bin, args = args_run, stdout = TRUE, stderr = TRUE)
  status_run <- attr(out_run, "status")
  if (!is.null(status_run) && status_run != 0) stop(paste(out_run, collapse = "\n"))

  # 返回生成的 .fa 结果
  fa_dir <- file.path(out_dir, "seqs")
  fa_files <- list.files(fa_dir, pattern = "\\.fa$", full.names = TRUE)
  if (length(fa_files) == 0) stop("未生成 .fa 输出。")
  fa <- fa_files[which.max(file.info(fa_files)$mtime)]
  res <- read_fa_results(fa)
  attr(res, "fa_path") <- fa
  res
}

# 用法示例（按需取消注释）
# 1) 从 .pdb 路径设计
res3 <- r_submit_example_3(
  pdb_path = "/Users/daying/document/ML/ProteinMPNN_for_R/inputs/PDB_complexes/pdbs/3HTN.pdb",
  chains_to_design = c("A"),
  num_seq_per_target = 20,
  sampling_temp = c(0.1)
)
print(head(res3)); print(attr(res3, "native_info")); print(attr(res3, "fa_path"))

# 2) 只打分
npzs <- r_submit_example_3_score_only(
  pdb_path = "/Users/daying/document/ML/ProteinMPNN_for_R/inputs/PDB_complexes/pdbs/3HTN.pdb",
  chains_to_design = c("A"),
  sampling_temp = c(0.1)
 )
 print(npzs)

#3) 生成 parsed.jsonl（用于固定残基/选择设计等）
 parsed <- r_prepare_jsonl_for_folder(
  pdb_folder = "/Users/daying/document/ML/ProteinMPNN_for_R/inputs/PDB_complexes/pdbs",
  out_jsonl = "/Users/daying/document/ML/ProteinMPNN_for_R/inputs/PDB_complexes/parsed.jsonl"
 )
print(parsed)

# 4) 固定残基设计（先保证 parsed.jsonl 已生成）
 res4 <- r_submit_example_4_fixed_positions(
  parsed_jsonl = "/Users/daying/document/ML/ProteinMPNN_for_R/inputs/PDB_complexes/parsed.jsonl",
  chains_to_design = c("A"),
   fixed_positions = list(c(11,12,14,18), c(1,2,3,4)),
  sampling_temp = c(0.1)
)
# print(head(res4)); print(attr(res4, "native_info")); print(attr(res4, "fa_path"))

# 示例 1：单体蛋白文件夹解析并设计（submit_example_1.sh）
r_submit_example_1 <- function(
  python_bin = "/Users/daying/miniforge3/envs/proteinmpnn-r/bin/python",
  parse_script = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/helper_scripts/parse_multiple_chains.py",
  script_path = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/protein_mpnn_run.py",
  pdb_folder = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/inputs/PDB_monomers/pdbs",
  out_dir = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/outputs/example_1_outputs",
  num_seq_per_target = 2,
  sampling_temp = c(0.1),
  seed = 37,
  batch_size = 1
) {
  if (!dir.exists(pdb_folder)) stop(sprintf("PDB 文件夹不存在: %s", pdb_folder))
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  parsed_jsonl <- file.path(out_dir, "parsed_pdbs.jsonl")
  out <- system2(python_bin, args = c(parse_script, "--input_path", pdb_folder, "--output_path", parsed_jsonl), stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(out, "status")) && attr(out, "status") != 0) stop(paste(out, collapse = "\n"))
  args_run <- c(
    script_path,
    "--jsonl_path", parsed_jsonl,
    "--out_folder", out_dir,
    "--num_seq_per_target", as.character(num_seq_per_target),
    "--sampling_temp", shQuote(paste(sampling_temp, collapse = " ")),
    "--seed", as.character(seed),
    "--batch_size", as.character(batch_size)
  )
  out_run <- system2(python_bin, args = args_run, stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(out_run, "status")) && attr(out_run, "status") != 0) stop(paste(out_run, collapse = "\n"))
  fa_dir <- file.path(out_dir, "seqs")
  fa_files <- list.files(fa_dir, pattern = "\\.fa$", full.names = TRUE)
  if (length(fa_files) == 0) stop("未生成 .fa 输出。")
  fa <- fa_files[which.max(file.info(fa_files)$mtime)]
  res <- read_fa_results(fa); attr(res, "fa_path") <- fa; res
}

# 示例 2：复合体文件夹解析 + 指定设计链（submit_example_2.sh）
r_submit_example_2 <- function(
  python_bin = "/Users/daying/miniforge3/envs/proteinmpnn-r/bin/python",
  parse_script = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/helper_scripts/parse_multiple_chains.py",
  assign_script = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/helper_scripts/assign_fixed_chains.py",
  script_path = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/protein_mpnn_run.py",
  pdb_folder = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/inputs/PDB_complexes/pdbs",
  chains_to_design = c("A","B"),
  out_dir = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/outputs/example_2_outputs",
  num_seq_per_target = 2,
  sampling_temp = c(0.1),
  seed = 37,
  batch_size = 1
) {
  if (!dir.exists(pdb_folder)) stop(sprintf("PDB 文件夹不存在: %s", pdb_folder))
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  parsed_jsonl <- file.path(out_dir, "parsed_pdbs.jsonl")
  assigned_jsonl <- file.path(out_dir, "assigned_pdbs.jsonl")
  out1 <- system2(python_bin, args = c(parse_script, "--input_path", pdb_folder, "--output_path", parsed_jsonl), stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(out1, "status")) && attr(out1, "status") != 0) stop(paste(out1, collapse = "\n"))
  out2 <- system2(python_bin, args = c(assign_script, "--input_path", parsed_jsonl, "--output_path", assigned_jsonl, "--chain_list", paste(chains_to_design, collapse = " ")), stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(out2, "status")) && attr(out2, "status") != 0) stop(paste(out2, collapse = "\n"))
  args_run <- c(
    script_path,
    "--jsonl_path", parsed_jsonl,
    "--chain_id_jsonl", assigned_jsonl,
    "--out_folder", out_dir,
    "--num_seq_per_target", as.character(num_seq_per_target),
    "--sampling_temp", shQuote(paste(sampling_temp, collapse = " ")),
    "--seed", as.character(seed),
    "--batch_size", as.character(batch_size)
  )
  out_run <- system2(python_bin, args = args_run, stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(out_run, "status")) && attr(out_run, "status") != 0) stop(paste(out_run, collapse = "\n"))
  fa_dir <- file.path(out_dir, "seqs"); fa_files <- list.files(fa_dir, pattern = "\\.fa$", full.names = TRUE)
  if (length(fa_files) == 0) stop("未生成 .fa 输出。")
  fa <- fa_files[which.max(file.info(fa_files)$mtime)]
  res <- read_fa_results(fa); attr(res, "fa_path") <- fa; res
}

# 示例 4（只设计指定残基，非固定）：--specify_non_fixed（submit_example_4_non_fixed.sh）
r_submit_example_4_non_fixed <- function(
  python_bin = "/Users/daying/miniforge3/envs/proteinmpnn-r/bin/python",
  parse_script = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/helper_scripts/parse_multiple_chains.py",
  assign_script = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/helper_scripts/assign_fixed_chains.py",
  make_fixed_script = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/helper_scripts/make_fixed_positions_dict.py",
  script_path = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/protein_mpnn_run.py",
  pdb_folder = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/inputs/PDB_complexes/pdbs",
  chains_to_design = c("A","C"),
  design_only_positions = list(c(1,2,3,4,5,6,7,8,9,10), c(3,4,5,6,7,8)),
  out_dir = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/outputs/example_4_non_fixed_outputs",
  num_seq_per_target = 2,
  sampling_temp = c(0.1),
  seed = 37,
  batch_size = 1
) {
  if (!dir.exists(pdb_folder)) stop(sprintf("PDB 文件夹不存在: %s", pdb_folder))
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  parsed_jsonl <- file.path(out_dir, "parsed_pdbs.jsonl")
  assigned_jsonl <- file.path(out_dir, "assigned_pdbs.jsonl")
  fixed_jsonl <- file.path(out_dir, "fixed_pdbs.jsonl")
  out1 <- system2(python_bin, args = c(parse_script, "--input_path", pdb_folder, "--output_path", parsed_jsonl), stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(out1, "status")) && attr(out1, "status") != 0) stop(paste(out1, collapse = "\n"))
  out2 <- system2(python_bin, args = c(assign_script, "--input_path", parsed_jsonl, "--output_path", assigned_jsonl, "--chain_list", paste(chains_to_design, collapse = " ")), stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(out2, "status")) && attr(out2, "status") != 0) stop(paste(out2, collapse = "\n"))
  position_list_str <- paste(vapply(design_only_positions, function(v) paste(v, collapse = " "), ""), collapse = ",")
  out3 <- system2(python_bin, args = c(make_fixed_script, "--input_path", parsed_jsonl, "--output_path", fixed_jsonl, "--chain_list", paste(chains_to_design, collapse = " "), "--position_list", position_list_str, "--specify_non_fixed"), stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(out3, "status")) && attr(out3, "status") != 0) stop(paste(out3, collapse = "\n"))
  args_run <- c(
    script_path,
    "--jsonl_path", parsed_jsonl,
    "--chain_id_jsonl", assigned_jsonl,
    "--fixed_positions_jsonl", fixed_jsonl,
    "--out_folder", out_dir,
    "--num_seq_per_target", as.character(num_seq_per_target),
    "--sampling_temp", shQuote(paste(sampling_temp, collapse = " ")),
    "--seed", as.character(seed),
    "--batch_size", as.character(batch_size)
  )
  out_run <- system2(python_bin, args = args_run, stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(out_run, "status")) && attr(out_run, "status") != 0) stop(paste(out_run, collapse = "\n"))
  fa_dir <- file.path(out_dir, "seqs"); fa_files <- list.files(fa_dir, pattern = "\\.fa$", full.names = TRUE)
  if (length(fa_files) == 0) stop("未生成 .fa 输出。")
  fa <- fa_files[which.max(file.info(fa_files)$mtime)]
  res <- read_fa_results(fa); attr(res, "fa_path") <- fa; res
}

# 示例 5：固定 + tied 残基（submit_example_5.sh）
r_submit_example_5_tied_and_fixed <- function(
  python_bin = "/Users/daying/miniforge3/envs/proteinmpnn-r/bin/python",
  parse_script = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/helper_scripts/parse_multiple_chains.py",
  assign_script = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/helper_scripts/assign_fixed_chains.py",
  make_fixed_script = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/helper_scripts/make_fixed_positions_dict.py",
  make_tied_script = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/helper_scripts/make_tied_positions_dict.py",
  script_path = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/protein_mpnn_run.py",
  pdb_folder = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/inputs/PDB_complexes/pdbs",
  chains_to_design = c("A","C"),
  fixed_positions = list(c(9,10,11,12,13,14,15,16,17,18,19,20,21,22,23), c(10,11,18,19,20,22)),
  tied_positions = list(c(1,2,3,4,5,6,7,8), c(1,2,3,4,5,6,7,8)),
  out_dir = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/outputs/example_5_outputs",
  num_seq_per_target = 2,
  sampling_temp = c(0.1),
  seed = 37,
  batch_size = 1
) {
  if (!dir.exists(pdb_folder)) stop(sprintf("PDB 文件夹不存在: %s", pdb_folder))
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  parsed_jsonl <- file.path(out_dir, "parsed_pdbs.jsonl")
  assigned_jsonl <- file.path(out_dir, "assigned_pdbs.jsonl")
  fixed_jsonl <- file.path(out_dir, "fixed_pdbs.jsonl")
  tied_jsonl <- file.path(out_dir, "tied_pdbs.jsonl")
  out1 <- system2(python_bin, args = c(parse_script, "--input_path", pdb_folder, "--output_path", parsed_jsonl), stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(out1, "status")) && attr(out1, "status") != 0) stop(paste(out1, collapse = "\n"))
  out2 <- system2(python_bin, args = c(assign_script, "--input_path", parsed_jsonl, "--output_path", assigned_jsonl, "--chain_list", paste(chains_to_design, collapse = " ")), stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(out2, "status")) && attr(out2, "status") != 0) stop(paste(out2, collapse = "\n"))
  fixed_str <- paste(vapply(fixed_positions, function(v) paste(v, collapse = " "), ""), collapse = ",")
  out3 <- system2(python_bin, args = c(make_fixed_script, "--input_path", parsed_jsonl, "--output_path", fixed_jsonl, "--chain_list", paste(chains_to_design, collapse = " "), "--position_list", fixed_str), stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(out3, "status")) && attr(out3, "status") != 0) stop(paste(out3, collapse = "\n"))
  tied_str <- paste(vapply(tied_positions, function(v) paste(v, collapse = " "), ""), collapse = ",")
  out4 <- system2(python_bin, args = c(make_tied_script, "--input_path", parsed_jsonl, "--output_path", tied_jsonl, "--chain_list", paste(chains_to_design, collapse = " "), "--position_list", tied_str), stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(out4, "status")) && attr(out4, "status") != 0) stop(paste(out4, collapse = "\n"))
  args_run <- c(
    script_path,
    "--jsonl_path", parsed_jsonl,
    "--chain_id_jsonl", assigned_jsonl,
    "--fixed_positions_jsonl", fixed_jsonl,
    "--tied_positions_jsonl", tied_jsonl,
    "--out_folder", out_dir,
    "--num_seq_per_target", as.character(num_seq_per_target),
    "--sampling_temp", shQuote(paste(sampling_temp, collapse = " ")),
    "--seed", as.character(seed),
    "--batch_size", as.character(batch_size)
  )
  out_run <- system2(python_bin, args = args_run, stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(out_run, "status")) && attr(out_run, "status") != 0) stop(paste(out_run, collapse = "\n"))
  fa_dir <- file.path(out_dir, "seqs"); fa_files <- list.files(fa_dir, pattern = "\\.fa$", full.names = TRUE)
  if (length(fa_files) == 0) stop("未生成 .fa 输出。")
  fa <- fa_files[which.max(file.info(fa_files)$mtime)]
  res <- read_fa_results(fa); attr(res, "fa_path") <- fa; res
}

# 示例 6：同源寡聚体，自动 tie 所有链同位点（submit_example_6.sh）
r_submit_example_6_homooligomer <- function(
  python_bin = "/Users/daying/miniforge3/envs/proteinmpnn-r/bin/python",
  parse_script = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/helper_scripts/parse_multiple_chains.py",
  make_tied_script = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/helper_scripts/make_tied_positions_dict.py",
  script_path = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/protein_mpnn_run.py",
  pdb_folder = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/inputs/PDB_homooligomers/pdbs",
  out_dir = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/outputs/example_6_outputs",
  num_seq_per_target = 2,
  sampling_temp = c(0.2),
  seed = 37,
  batch_size = 1
) {
  if (!dir.exists(pdb_folder)) stop(sprintf("PDB 文件夹不存在: %s", pdb_folder))
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  parsed_jsonl <- file.path(out_dir, "parsed_pdbs.jsonl")
  tied_jsonl <- file.path(out_dir, "tied_pdbs.jsonl")
  out1 <- system2(python_bin, args = c(parse_script, "--input_path", pdb_folder, "--output_path", parsed_jsonl), stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(out1, "status")) && attr(out1, "status") != 0) stop(paste(out1, collapse = "\n"))
  out2 <- system2(python_bin, args = c(make_tied_script, "--input_path", parsed_jsonl, "--output_path", tied_jsonl, "--homooligomer", "1"), stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(out2, "status")) && attr(out2, "status") != 0) stop(paste(out2, collapse = "\n"))
  args_run <- c(
    script_path,
    "--jsonl_path", parsed_jsonl,
    "--tied_positions_jsonl", tied_jsonl,
    "--out_folder", out_dir,
    "--num_seq_per_target", as.character(num_seq_per_target),
    "--sampling_temp", shQuote(paste(sampling_temp, collapse = " ")),
    "--seed", as.character(seed),
    "--batch_size", as.character(batch_size)
  )
  out_run <- system2(python_bin, args = args_run, stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(out_run, "status")) && attr(out_run, "status") != 0) stop(paste(out_run, collapse = "\n"))
  fa_dir <- file.path(out_dir, "seqs"); fa_files <- list.files(fa_dir, pattern = "\\.fa$", full.names = TRUE)
  if (length(fa_files) == 0) stop("未生成 .fa 输出。")
  fa <- fa_files[which.max(file.info(fa_files)$mtime)]
  res <- read_fa_results(fa); attr(res, "fa_path") <- fa; res
}

# 示例 7：unconditional 概率，仅输出概率（submit_example_7.sh）
r_submit_example_7_unconditional_probs <- function(
  python_bin = "/Users/daying/miniforge3/envs/proteinmpnn-r/bin/python",
  parse_script = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/helper_scripts/parse_multiple_chains.py",
  script_path = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/protein_mpnn_run.py",
  pdb_folder = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/inputs/PDB_monomers/pdbs",
  out_dir = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/outputs/example_7_outputs",
  num_seq_per_target = 1,
  sampling_temp = c(0.1),
  seed = 37,
  batch_size = 1
) {
  if (!dir.exists(pdb_folder)) stop(sprintf("PDB 文件夹不存在: %s", pdb_folder))
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  parsed_jsonl <- file.path(out_dir, "parsed_pdbs.jsonl")
  out <- system2(python_bin, args = c(parse_script, "--input_path", pdb_folder, "--output_path", parsed_jsonl), stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(out, "status")) && attr(out, "status") != 0) stop(paste(out, collapse = "\n"))
  args_run <- c(
    script_path,
    "--jsonl_path", parsed_jsonl,
    "--out_folder", out_dir,
    "--num_seq_per_target", as.character(num_seq_per_target),
    "--sampling_temp", shQuote(paste(sampling_temp, collapse = " ")),
    "--unconditional_probs_only", "1",
    "--seed", as.character(seed),
    "--batch_size", as.character(batch_size)
  )
  out_run <- system2(python_bin, args = args_run, stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(out_run, "status")) && attr(out_run, "status") != 0) stop(paste(out_run, collapse = "\n"))
  file.path(out_dir, "unconditional")
}

# 示例 8：按氨基酸表设置全局 bias（submit_example_8.sh）
r_submit_example_8_bias_aa <- function(
  python_bin = "/Users/daying/miniforge3/envs/proteinmpnn-r/bin/python",
  make_bias_script = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/helper_scripts/make_bias_AA.py",
  parse_script = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/helper_scripts/parse_multiple_chains.py",
  script_path = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/protein_mpnn_run.py",
  pdb_folder = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/inputs/PDB_monomers/pdbs",
  AA_list = c("D","E","H","K","N","Q","R","S","T","W","Y"),
  bias_list = rep(1.39, 11),
  out_dir = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/outputs/example_8_outputs",
  num_seq_per_target = 2,
  sampling_temp = c(0.1),
  seed = 37,
  batch_size = 1
) {
  if (!dir.exists(pdb_folder)) stop(sprintf("PDB 文件夹不存在: %s", pdb_folder))
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  bias_jsonl <- file.path(out_dir, "bias_pdbs.jsonl")
  parsed_jsonl <- file.path(out_dir, "parsed_pdbs.jsonl")
  out_bias <- system2(python_bin, args = c(make_bias_script, "--output_path", bias_jsonl, "--AA_list", paste(AA_list, collapse = " "), "--bias_list", paste(bias_list, collapse = " ")), stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(out_bias, "status")) && attr(out_bias, "status") != 0) stop(paste(out_bias, collapse = "\n"))
  out_parse <- system2(python_bin, args = c(parse_script, "--input_path", pdb_folder, "--output_path", parsed_jsonl), stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(out_parse, "status")) && attr(out_parse, "status") != 0) stop(paste(out_parse, collapse = "\n"))
  args_run <- c(
    script_path,
    "--jsonl_path", parsed_jsonl,
    "--out_folder", out_dir,
    "--bias_AA_jsonl", bias_jsonl,
    "--num_seq_per_target", as.character(num_seq_per_target),
    "--sampling_temp", shQuote(paste(sampling_temp, collapse = " ")),
    "--seed", as.character(seed),
    "--batch_size", as.character(batch_size)
  )
  out_run <- system2(python_bin, args = args_run, stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(out_run, "status")) && attr(out_run, "status") != 0) stop(paste(out_run, collapse = "\n"))
  fa_dir <- file.path(out_dir, "seqs"); fa_files <- list.files(fa_dir, pattern = "\\.fa$", full.names = TRUE)
  if (length(fa_files) == 0) stop("未生成 .fa 输出。")
  fa <- fa_files[which.max(file.info(fa_files)$mtime)]
  res <- read_fa_results(fa); attr(res, "fa_path") <- fa; res
}

# 示例 3（from FASTA，仅打分）：submit_example_3_score_only_from_fasta.sh
r_submit_example_3_score_only_from_fasta <- function(
  python_bin = "/Users/daying/miniforge3/envs/proteinmpnn-r/bin/python",
  script_path = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/protein_mpnn_run.py",
  fasta_path = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/outputs/example_3_outputs/seqs/3HTN.fa",
  pdb_path = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/inputs/PDB_complexes/pdbs/3HTN.pdb",
  chains_to_design = c("A","B"),
  out_dir = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/outputs/example_3_score_only_from_fasta_outputs",
  num_seq_per_target = 5,
  sampling_temp = c(0.1),
  seed = 13,
  batch_size = 1
) {
  if (!file.exists(fasta_path)) stop(sprintf("FASTA 不存在: %s", fasta_path))
  if (!file.exists(pdb_path)) stop(sprintf("PDB 不存在: %s", pdb_path))
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  args <- c(
    script_path,
    "--path_to_fasta", fasta_path,
    "--pdb_path", pdb_path,
    "--pdb_path_chains", shQuote(paste(chains_to_design, collapse = " ")),
    "--out_folder", out_dir,
    "--num_seq_per_target", as.character(num_seq_per_target),
    "--sampling_temp", shQuote(paste(sampling_temp, collapse = " ")),
    "--score_only", "1",
    "--seed", as.character(seed),
    "--batch_size", as.character(batch_size)
  )
  out <- system2(python_bin, args = args, stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(out, "status")) && attr(out, "status") != 0) stop(paste(out, collapse = "\n"))
  file.path(out_dir, "score_only")
}

# PSSM：示例封装（submit_example_pssm.sh）
r_submit_example_pssm <- function(
  python_bin = "/Users/daying/miniforge3/envs/proteinmpnn-r/bin/python",
  parse_script = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/helper_scripts/parse_multiple_chains.py",
  assign_script = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/helper_scripts/assign_fixed_chains.py",
  make_pssm_script = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/helper_scripts/make_pssm_input_dict.py",
  script_path = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/protein_mpnn_run.py",
  pdb_folder = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/inputs/PDB_complexes/pdbs",
  pssm_input_path = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/inputs/PSSM_inputs",
  chains_to_design = c("A","B"),
  out_dir = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/outputs/example_pssm_outputs",
  num_seq_per_target = 2,
  sampling_temp = c(0.1),
  seed = 37,
  batch_size = 1,
  pssm_multi = 0.3,
  pssm_bias_flag = 1
) {
  if (!dir.exists(pdb_folder)) stop(sprintf("PDB 文件夹不存在: %s", pdb_folder))
  if (!dir.exists(pssm_input_path)) stop(sprintf("PSSM 输入文件夹不存在: %s", pssm_input_path))
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  parsed_jsonl <- file.path(out_dir, "parsed_pdbs.jsonl")
  assigned_jsonl <- file.path(out_dir, "assigned_pdbs.jsonl")
  pssm_jsonl <- file.path(out_dir, "pssm.jsonl")
  out1 <- system2(python_bin, args = c(parse_script, "--input_path", pdb_folder, "--output_path", parsed_jsonl), stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(out1, "status")) && attr(out1, "status") != 0) stop(paste(out1, collapse = "\n"))
  out2 <- system2(python_bin, args = c(assign_script, "--input_path", parsed_jsonl, "--output_path", assigned_jsonl, "--chain_list", paste(chains_to_design, collapse = " ")), stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(out2, "status")) && attr(out2, "status") != 0) stop(paste(out2, collapse = "\n"))
  out3 <- system2(python_bin, args = c(make_pssm_script, "--jsonl_input_path", parsed_jsonl, "--PSSM_input_path", pssm_input_path, "--output_path", pssm_jsonl), stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(out3, "status")) && attr(out3, "status") != 0) stop(paste(out3, collapse = "\n"))
  args_run <- c(
    script_path,
    "--jsonl_path", parsed_jsonl,
    "--chain_id_jsonl", assigned_jsonl,
    "--out_folder", out_dir,
    "--num_seq_per_target", as.character(num_seq_per_target),
    "--sampling_temp", shQuote(paste(sampling_temp, collapse = " ")),
    "--seed", as.character(seed),
    "--batch_size", as.character(batch_size),
    "--pssm_jsonl", pssm_jsonl,
    "--pssm_multi", as.character(pssm_multi),
    "--pssm_bias_flag", as.character(pssm_bias_flag)
  )
  out_run <- system2(python_bin, args = args_run, stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(out_run, "status")) && attr(out_run, "status") != 0) stop(paste(out_run, collapse = "\n"))
  fa_dir <- file.path(out_dir, "seqs"); fa_files <- list.files(fa_dir, pattern = "\\.fa$", full.names = TRUE)
  if (length(fa_files) == 0) stop("未生成 .fa 输出。")
  fa <- fa_files[which.max(file.info(fa_files)$mtime)]
  res <- read_fa_results(fa); attr(res, "fa_path") <- fa; res
}