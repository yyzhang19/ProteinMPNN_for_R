# ... existing code ...
mpnn_generate_sequences <- function(
  pdb_path,
  out_folder = file.path(getwd(), "ProteinMPNN", "outputs", "r_outputs"),
  model_name = "v_48_020",
  chains = NULL,                 # character vector, e.g. c("A","B")
  num_seq_per_target = 1,
  temperatures = c(0.1),
  ca_only = FALSE,
  use_soluble_model = FALSE,
  batch_size = 1,
  suppress_print = 1,
  python_bin = "python",         # or provide full path to conda python
  script_path = file.path(getwd(), "ProteinMPNN", "protein_mpnn_run.py")
) {
  # ... existing code ...
  if (!file.exists(script_path)) {
    stop(sprintf("ProteinMPNN脚本未找到: %s", script_path))
  }
  if (!file.exists(pdb_path)) {
    stop(sprintf("PDB文件未找到: %s", pdb_path))
  }
  dir.create(out_folder, showWarnings = FALSE, recursive = TRUE)
  # ... existing code ...
  args <- c(
    script_path,
    "--suppress_print", as.character(suppress_print),
    if (ca_only) "--ca_only" else NULL,
    if (use_soluble_model) "--use_soluble_model" else NULL,
    "--model_name", model_name,
    "--out_folder", out_folder,
    "--pdb_path", pdb_path,
    "--num_seq_per_target", as.character(num_seq_per_target),
    "--batch_size", as.character(batch_size),
    "--sampling_temp", paste(temperatures, collapse = " ")
  )
  if (!is.null(chains) && length(chains) > 0) {
    args <- c(args, "--pdb_path_chains", paste(chains, collapse = " "))
  }
  # ... existing code ...
  res <- tryCatch({
    out <- system2(python_bin, args = args, stdout = TRUE, stderr = TRUE)
    list(ok = TRUE, out = out)
  }, error = function(e) {
    list(ok = FALSE, out = NULL, err = e$message)
  })
  if (!isTRUE(res$ok)) {
    stop(sprintf("运行ProteinMPNN失败: %s", res$err))
  }
  # ... existing code ...
  seqs_dir <- file.path(out_folder, "seqs")
  fa_files <- list.files(seqs_dir, pattern = "\\.fa$", full.names = TRUE)
  if (length(fa_files) == 0) {
    stop(sprintf("未发现输出FA文件，请检查 out_folder: %s", out_folder))
  }
  # 选最新的结果文件
  fi <- fa_files[which.max(file.info(fa_files)$mtime)]
  lines <- readLines(fi, warn = FALSE)
  # 解析结果
  parse_header <- function(h) {
    # 解析native头部：包含 score / global_score / fixed_chains / designed_chains / model_name / seed
    list(
      type = "native",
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
    t <- as.numeric(sub(".*T=([0-9\\.]+).*", "\\1", h))
    sample <- as.integer(sub(".*sample=([0-9]+).*", "\\1", h))
    sc <- as.numeric(sub(".*score=([0-9\\.]+).*", "\\1", h))
    gsc <- as.numeric(sub(".*global_score=([0-9\\.]+).*", "\\1", h))
    rec <- as.numeric(sub(".*seq_recovery=([0-9\\.]+).*", "\\1", h))
    data.frame(
      temperature = t,
      sample = sample,
      score = sc,
      global_score = gsc,
      seq_recovery = rec,
      sequence = seq,
      stringsAsFactors = FALSE
    )
  }
  # 第一对是native，之后成对是 (header, seq)
  if (length(lines) < 2) {
    stop("FA输出文件格式异常，内容过短。")
  }
  native <- parse_header(lines[1])
  # 跳过native的序列（第2行），从第3行开始读取每一对
  out_df <- NULL
  i <- 3
  while (i <= length(lines)) {
    h <- lines[i]
    if (!startsWith(h, ">")) break
    s <- if (i + 1 <= length(lines)) lines[i + 1] else ""
    out_df <- rbind(out_df, parse_sample(h, s))
    i <- i + 2
  }
  attr(out_df, "native_info") <- native
  attr(out_df, "fa_path") <- fi
  attr(out_df, "out_folder") <- out_folder
  out_df
}
# ... existing code ...