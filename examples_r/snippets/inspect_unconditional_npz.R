library(reticulate)

# 可选：绑定同一 Python 解释器，避免环境不一致
# Sys.setenv(RETICULATE_PYTHON="/Users/daying/miniforge3/envs/proteinmpnn-r/bin/python")

np <- import("numpy")

npz_path <- "/Users/daying/document/ML/ProteinMPNN_for_R/outputs/example_7_outputs/unconditional_probs_only/6MRR.npz"
data <- np$load(npz_path, allow_pickle=TRUE)
stopifnot("log_p" %in% data$files, "S" %in% data$files, "mask" %in% data$files, "design_mask" %in% data$files)

log_p <- data[["log_p"]]         # (B, L, 21)
S_idx <- as.integer(data[["S"]]) # (L,)
mask <- as.numeric(data[["mask"]])
design_mask <- as.numeric(data[["design_mask"]])

# 概率：对数转概率并在批次维做均值 (B → 1)
p <- np$exp(log_p)               # (B, L, 21)
p_mean <- np$mean(p, axis=0L)    # (L, 21)

alphabet <- strsplit("ACDEFGHIKLMNPQRSTVWYX", "")[[1]]

# 解析 JSONL，定位到与 NPZ 文件同名的记录，建立链边界映射
library(jsonlite)
parsed_jsonl_path<-"/Users/daying/document/ML/ProteinMPNN_for_R/outputs/example_7_outputs/parsed_pdbs.jsonl"
lines <- readLines(parsed_jsonl_path, warn = FALSE)
stopifnot(length(lines) > 0)
npz_name <- sub("\\.npz$", "", basename(npz_path))

match_idx <- NA_integer_
for (i in seq_along(lines)) {
  rec <- tryCatch(fromJSON(lines[i], simplifyVector = TRUE), error = function(e) NULL)
  if (!is.null(rec) && !is.null(rec$name) && identical(rec$name, npz_name)) {
    match_idx <- i; break
  }
}
# 在匹配 JSONL 记录后，补齐未找到时的报错，并构建链边界与定位函数
if (is.na(match_idx)) {
  stop("在 parsed_pdbs.jsonl 中未找到与 NPZ 文件名匹配的记录: ", npz_name)
}
rec <- fromJSON(lines[match_idx], simplifyVector = TRUE)

chains <- sort(sub("^seq_chain_", "", grep("^seq_chain_", names(rec), value = TRUE)))
lens <- vapply(chains, function(ch) nchar(rec[[paste0("seq_chain_", ch)]], type = "chars"), 1L)

# 构建线性索引到 (chain, 1-based 位置) 映射
bounds <- data.frame(chain = chains, start = integer(length(chains)), end = integer(length(chains)))
start <- 0L
for (k in seq_along(chains)) {
  bounds$start[k] <- start
  bounds$end[k] <- start + lens[k]  # 半开区间 [start, end)
  start <- start + lens[k]
}
stopifnot(sum(lens) == length(design_mask))

locate_pos <- function(i1_based) {
  i0 <- as.integer(i1_based - 1L)
  row <- bounds[bounds$start <= i0 & bounds$end > i0, ]
  if (nrow(row) == 1) {
    list(chain = row$chain, pos_in_chain = as.integer(i0 - row$start + 1L))
  } else {
    list(chain = NA_character_, pos_in_chain = NA_integer_)
  }
}

# 仅设计区域导出 Top-3（也可改为 mask==1 的所有位点）
design_idxs <- which(design_mask == 1)
res <- vector("list", length(design_idxs))

# 构造每一行记录，增加 top2_aa / native_prob / native_rank / entropy
for (kk in seq_along(design_idxs)) {
  i <- design_idxs[kk]
  pm <- as.numeric(p_mean[i, ])  # (21,)
  ord <- order(pm, decreasing = TRUE)
  top3 <- ord[1:3]
  loc <- locate_pos(i)
  native_aa <- if (!is.na(S_idx[i])) alphabet[S_idx[i] + 1L] else NA_character_
  native_prob <- if (!is.na(S_idx[i])) pm[S_idx[i] + 1L] else NA_real_
  native_rank <- if (!is.na(S_idx[i])) match(S_idx[i] + 1L, ord) else NA_integer_
  entropy <- -sum(pm * log(pmax(pm, .Machine$double.eps)))  # 信息熵，越小越确定
  res[[kk]] <- data.frame(
    name = npz_name,
    global_idx = i,
    chain = loc$chain,
    pos_in_chain = loc$pos_in_chain,
    native_aa = native_aa,
    top1_aa = alphabet[top3[1]],
    top1_prob = pm[top3[1]],
    top2_aa = alphabet[top3[2]],
    top2_prob = pm[top3[2]],
    top3_aa = alphabet[top3[3]],
    top3_prob = pm[top3[3]],
    native_prob = native_prob,
    native_rank = native_rank,
    entropy = entropy,
    mask = mask[i],
    design_mask = design_mask[i],
    row.names = NULL,
    stringsAsFactors = FALSE
  )
}

out_df <- do.call(rbind, res)
csv_out_path <- file.path(dirname(npz_path), paste0(npz_name, "_unconditional_top3.csv"))
dir.create(dirname(csv_out_path), showWarnings = FALSE, recursive = TRUE)
write.csv(out_df, csv_out_path, row.names = FALSE)
cat("导出完成：", csv_out_path, "\n")

# 简单一致性检查：概率和≈1
sum_p <- vapply(design_idxs, function(i) sum(as.numeric(p_mean[i, ])), 1.0)
cat("设计位点概率和的范围：[", format(min(sum_p), digits = 4), ", ", format(max(sum_p), digits = 4), "]\n", sep="")
