# Utilities: JSONL read/write helpers
read_jsonl_list <- function(path) {
  if (!file.exists(path)) stop(sprintf("输入文件不存在: %s", path))
  lines <- readLines(path, warn = FALSE)
  if (length(lines) == 0) stop("输入 JSONL 为空。")
  lapply(lines, function(x) jsonlite::fromJSON(x, simplifyVector = FALSE))
}

write_singleline_json <- function(obj, path) {
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  txt <- jsonlite::toJSON(obj, auto_unbox = TRUE)
  con <- file(path, open = "wb")
  writeBin(charToRaw(paste0(txt, "\n")), con)
  close(con)
}

get_chain_letters <- function(rec) {
  keys <- names(rec)
  chains <- sub("^seq_chain_", "", grep("^seq_chain_", keys, value = TRUE))
  chains[order(chains)]
}

# assign_fixed_chains.py → R
# r_assign_fixed_chains()
r_assign_fixed_chains <- function(input_path, output_path, chain_list = character(), sanitize_nan = TRUE) {
    # 读取并清理 JSONL 行：去 BOM、去空行、可选 NaN->null
    lines <- readLines(input_path, warn = FALSE)
    if (length(lines) > 0 && grepl("^\ufeff", lines[1])) {
        lines[1] <- sub("^\ufeff", "", lines[1])
    }
    lines <- lines[nzchar(trimws(lines))]
    if (isTRUE(sanitize_nan)) {
        lines <- gsub("\\bNaN\\b", "null", lines)
    }
    json_list <- lapply(seq_along(lines), function(i) {
        x <- lines[i]
        tryCatch(jsonlite::fromJSON(x, simplifyVector = FALSE),
                 error = function(e) stop(sprintf("JSONL 解析失败: %s (行 %d): %s", input_path, i, e$message)))
    })

    # 宽容解析链列表
    norm_chain_list <- chain_list
    if (length(norm_chain_list) == 1L) {
        s <- norm_chain_list[[1]]
        if (grepl("\\s", s)) {
            norm_chain_list <- strsplit(s, "\\s+")[[1]]
        } else if (grepl("^[A-Za-z]+$", s)) {
            norm_chain_list <- strsplit(s, "")[[1]]
        }
    }
    norm_chain_list <- toupper(norm_chain_list)

    # 构造字典：设计链 + 固定链
    my_dict <- list()
    for (rec in json_list) {
        all_chains <- get_chain_letters(rec)
        designed <- if (length(norm_chain_list) > 0) intersect(norm_chain_list, all_chains) else c("A")
        fixed <- setdiff(all_chains, designed)
        my_dict[[rec$name]] <- list(designed, fixed)
    }

    # 严格单行 JSON 写出（避免 BOM/空行）
    dir.create(dirname(output_path), showWarnings = FALSE, recursive = TRUE)
    json_txt <- jsonlite::toJSON(my_dict, auto_unbox = FALSE)
    con <- file(output_path, open = "wb")
    writeBin(charToRaw(paste0(json_txt, "\n")), con)
    close(con)

    invisible(output_path)
}

# make_fixed_positions_dict.py → R
# r_make_fixed_positions_dict()
r_make_fixed_positions_dict <- function(input_path, output_path, chain_list, position_list, specify_non_fixed = FALSE) {
    # 宽容解析链列表（支持 "A C"/"AC"/c("A","C")），并在检查长度前规范化
    norm_chain_list <- chain_list
    if (length(norm_chain_list) == 1L) {
        s <- norm_chain_list[[1]]
        if (grepl("\\s", s)) {
            norm_chain_list <- strsplit(s, "\\s+")[[1]]
        } else if (grepl("^[A-Za-z]+$", s)) {
            norm_chain_list <- strsplit(s, "")[[1]]
        }
    }
    norm_chain_list <- toupper(norm_chain_list)
    if (length(norm_chain_list) != length(position_list)) {
        stop("chain_list 与 position_list 长度需一致。")
    }

    # 读取并清理 JSONL 行：去 BOM、去空行、NaN->null
    lines <- readLines(input_path, warn = FALSE)
    if (length(lines) > 0 && grepl("^\ufeff", lines[1])) {
        lines[1] <- sub("^\ufeff", "", lines[1])
    }
    lines <- lines[nzchar(trimws(lines))]
    lines <- gsub("\\bNaN\\b", "null", lines)
    json_list <- lapply(seq_along(lines), function(i) {
        x <- lines[i]
        tryCatch(jsonlite::fromJSON(x, simplifyVector = FALSE),
                 error = function(e) stop(sprintf("JSONL 解析失败: %s (行 %d): %s", input_path, i, e$message)))
    })

    my_dict <- list()
    for (rec in json_list) {
        all_chains <- get_chain_letters(rec)
        fixed_position_dict <- list()

        if (!specify_non_fixed) {
            # 指定固定的残基位置
            for (i in seq_along(norm_chain_list)) {
                ch <- norm_chain_list[i]
                if (!(ch %in% all_chains)) next
                fixed_position_dict[[ch]] <- as.integer(position_list[[i]])
            }
            for (ch in all_chains) {
                if (!(ch %in% norm_chain_list)) fixed_position_dict[[ch]] <- integer()
            }
        } else {
            # 指定非固定位置：未列出链固定全部；列出链固定除指定位置外的所有残基
            for (ch in all_chains) {
                seq_len_ch <- nchar(rec[[paste0("seq_chain_", ch)]])
                all_res <- seq_len(seq_len_ch)
                if (!(ch %in% norm_chain_list)) {
                    fixed_position_dict[[ch]] <- as.integer(all_res)
                } else {
                    idx <- which(norm_chain_list == ch)[1]
                    fixed_position_dict[[ch]] <- as.integer(setdiff(all_res, position_list[[idx]]))
                }
            }
        }

        my_dict[[rec$name]] <- fixed_position_dict
    }

    # 严格单行 JSON 写出（避免 BOM/空行）
    dir.create(dirname(output_path), showWarnings = FALSE, recursive = TRUE)
    json_txt <- jsonlite::toJSON(my_dict, auto_unbox = FALSE)
    con <- file(output_path, open = "wb")
    writeBin(charToRaw(paste0(json_txt, "\n")), con)
    close(con)

    invisible(output_path)
}

# make_tied_positions_dict.py → R
r_make_tied_positions_dict <- function(input_path, output_path, chain_list = character(), position_list = NULL, homooligomer = 0L) {
  json_list <- read_jsonl_list(input_path)
  my_dict <- list()
  if (homooligomer == 0L) {
    if (length(chain_list) == 0L || is.null(position_list)) stop("非同源模式需要提供 chain_list 和 position_list。")
    if (length(chain_list) != length(position_list)) stop("chain_list 与 position_list 长度需一致。")
    len0 <- length(position_list[[1]])
    if (!all(vapply(position_list, length, 1L) == len0)) stop("各链的 position_list 长度需一致。")
    for (rec in json_list) {
      tied_positions_list <- list()
      for (i in seq_len(len0)) {
        temp <- setNames(vector("list", length(chain_list)), chain_list)
        for (j in seq_along(chain_list)) temp[[chain_list[j]]] <- list(as.integer(position_list[[j]][i]))
        tied_positions_list[[length(tied_positions_list) + 1]] <- temp
      }
      my_dict[[rec$name]] <- tied_positions_list
    }
  } else {
    for (rec in json_list) {
      all_chains <- get_chain_letters(rec)
      # 取每条链长度并检查一致性
      chain_lengths <- vapply(all_chains, function(ch) nchar(rec[[paste0("seq_chain_", ch)]]), 1L)
      if (!all(chain_lengths == chain_lengths[1])) stop("同源模式要求所有链长度一致。")
      chain_length <- chain_lengths[1]
      tied_positions_list <- list()
      for (i in seq_len(chain_length)) {
        temp <- setNames(vector("list", length(all_chains)), all_chains)
        for (ch in all_chains) temp[[ch]] <- list(i)
        tied_positions_list[[length(tied_positions_list) + 1]] <- temp
      }
      my_dict[[rec$name]] <- tied_positions_list
    }
  }
  write_singleline_json(my_dict, output_path)
  invisible(output_path)
}

# make_pos_neg_tied_positions_dict.py → R
r_make_pos_neg_tied_positions_dict <- function(input_path, output_path, pos_neg_chain_list, pos_neg_chain_betas, homooligomer = 1L) {
  json_list <- read_jsonl_list(input_path)
  my_dict <- list()
  chain_list_flat <- unique(unlist(pos_neg_chain_list))
  chain_betas_flat <- unlist(pos_neg_chain_betas)
  chain_betas_dict <- setNames(chain_betas_flat, chain_list_flat)
  for (rec in json_list) {
    all_chains <- get_chain_letters(rec)
    # 使用 nchar 获取链长度
    chain_length <- nchar(rec[[paste0("seq_chain_", all_chains[1])]])
    tied_positions_list <- list()
    for (chains in pos_neg_chain_list) {
      for (i in seq_len(chain_length)) {
        temp <- list()
        for (chain in chains) {
          beta <- if (!is.null(chain_betas_dict[[chain]])) chain_betas_dict[[chain]] else 1.0
          temp[[chain]] <- list(list(i), list(beta))
        }
        tied_positions_list[[length(tied_positions_list) + 1]] <- temp
      }
    }
    my_dict[[rec$name]] <- tied_positions_list
  }
  write_singleline_json(my_dict, output_path)
  invisible(output_path)
}

# make_bias_AA.py → R
r_make_bias_AA <- function(output_path, AA_list, bias_list) {
  if (length(AA_list) != length(bias_list)) stop("AA_list 与 bias_list 长度需一致。")
  my_dict <- as.list(setNames(as.numeric(bias_list), AA_list))
  write_singleline_json(my_dict, output_path)
  invisible(output_path)
}

# make_bias_per_res_dict.py → R（示例逻辑与原脚本一致）
r_make_bias_per_res_dict <- function(input_path, output_path) {
  json_list <- read_jsonl_list(input_path)
  my_dict <- list()
  for (rec in json_list) {
    all_chains <- get_chain_letters(rec)
    bias_by_res_dict <- list()
    for (chain in all_chains) {
      # 使用 nchar 获取链长度
      chain_length <- nchar(rec[[paste0("seq_chain_", chain)]])
      bias_per_residue <- matrix(0, nrow = chain_length, ncol = 21)
      if (chain == "A") {
        residues <- c(0, 1, 2, 3, 4, 5, 11, 12, 13, 14, 15) + 1L
        amino_acids_idx <- c(6, 10) # G(6), L(10) 1-based
        for (res in residues) for (aa in amino_acids_idx) bias_per_residue[res, aa] <- 100.5
      }
      if (chain == "C") {
        residues <- c(0, 1, 2, 3, 4, 5, 11, 12, 13, 14, 15) + 1L
        amino_acids_idx <- 2:21
        for (res in residues) for (aa in amino_acids_idx) bias_per_residue[res, aa] <- -100.5
      }
      row_list <- lapply(seq_len(nrow(bias_per_residue)), function(r) as.list(bias_per_residue[r, ]))
      bias_by_res_dict[[chain]] <- row_list
    }
    my_dict[[rec$name]] <- bias_by_res_dict
  }
  write_singleline_json(my_dict, output_path)
  invisible(output_path)
}

# make_pssm_input_dict.py → R（通过 reticulate + numpy 读取 .npz）
r_make_pssm_input_dict <- function(jsonl_input_path, PSSM_input_path, output_path) {
  if (!requireNamespace("reticulate", quietly = TRUE)) stop("需要 reticulate 包以读取 .npz。")
  np <- reticulate::import("numpy")
  # 函数：r_make_pssm_dict_from_folder（示例名称，依你的实际函数名）
  # 目的：读取 PSSM 输入目录的 .npz 文件，构建 ProteinMPNN 所需的 pssm_dict 并写入 JSON（单行）。
  # 参数：
  # - PSSM_input_path：NPZ 存放目录；
  # - jsonl_input_path：已解析结构的 JSONL；
  # - output_path：输出 JSON 文件路径；
  # 行为：
  # - 为每个条目（按 name 匹配 npz 文件）构建每条链的 pssm_coef / pssm_bias / pssm_log_odds；
  # - 输出为单行 JSON，键为结构 name，值为链字典。
  make_pssm_dict_from_npz <- function(PSSM_input_path, jsonl_input_path, output_path) {
      # 读取 jsonl 列表（每行一个条目），npz 按 name 命名
      json_list <- read_jsonl_list(jsonl_input_path)
      my_dict <- list()
      for (rec in json_list) {
          all_chains <- get_chain_letters(rec)
          path_to_npz <- file.path(PSSM_input_path, paste0(rec$name, ".npz"))
          if (!file.exists(path_to_npz)) stop(sprintf("缺少 PSSM NPZ: %s", path_to_npz))
          pssm_input <- np$load(path_to_npz)
          pssm_dict <- list()
          for (chain in all_chains) {
              coef <- pssm_input[[paste0(chain, "_coef")]]
              bias <- pssm_input[[paste0(chain, "_bias")]]
              odds <- pssm_input[[paste0(chain, "_odds")]]
              pssm_dict[[chain]] <- list(
                  pssm_coef = as.numeric(coef),
                  pssm_bias = lapply(seq_len(nrow(bias)), function(i) as.list(as.numeric(bias[i, ]))),
                  pssm_log_odds = lapply(seq_len(nrow(odds)), function(i) as.list(as.numeric(odds[i, ])))
              )
          }
          my_dict[[rec$name]] <- pssm_dict
      }
      write_singleline_json(my_dict, output_path)
      invisible(output_path)
  }
}

# 可选：调用原 Python 的 parse_multiple_chains.py（若暂不做 R 原生解析）
# 函数：r_parse_multiple_chains_py
# 目的：调用原 Python helper_scripts/parse_multiple_chains.py，把一个 PDB 文件夹解析为 JSONL。
# 参数：
# - python_bin：Python 解释器路径；
# - parse_script：解析脚本绝对路径；
# - input_path：PDB 文件夹；
# - output_path：输出 JSONL 文件路径；
# - ca_only：是否仅解析 CA（Alpha Carbon）骨架。
# r_parse_multiple_chains_py：调用 Python 解析后，内联执行 NaN→null 清洗
r_parse_multiple_chains_py <- function(python_bin,
                                       parse_script = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN/helper_scripts/parse_multiple_chains.py",
                                       input_path,
                                       output_path,
                                       ca_only = FALSE) {
    args <- c(parse_script, "--input_path", input_path, "--output_path", output_path)
    if (isTRUE(ca_only)) args <- c(args, "--ca_only")

    out <- system2(python_bin, args = args, stdout = TRUE, stderr = TRUE)
    status <- attr(out, "status")
    if (!is.null(status) && status != 0) stop(paste(out, collapse = "\n"))

    # 新增：NaN→null 清洗（避免下游 JSONL 行解析失败）
    if (!file.exists(output_path)) stop(sprintf("解析输出不存在: %s", output_path))
    lines <- readLines(output_path, warn = FALSE)
    if (length(lines) == 0) stop(sprintf("解析输出为空: %s", output_path))
    lines <- gsub("\\bNaN\\b", "null", lines)

    # 二进制回写（无 BOM、无多余换行；保持一行一 JSON）
    con <- file(output_path, open = "wb")
    writeBin(charToRaw(paste0(paste0(lines, collapse = "\n"), "\n")), con)
    close(con)

    invisible(output_path)
}

# 函数：r_parse_multiple_chains_native
# 目的：R 原生解析 PDB/CIF 文件夹为 JSONL；支持插入码与异位原子策略。
# 关键参数（如已实现）：
# - alt_priority：字符向量，优先选择的 altLoc 标签（如 c("A","",NA)）；
# - occupancy_threshold：只保留占有率 >= 阈值的原子；
# - aa3_map：三字母氨基酸到一字母映射；
# - include_hetatm：是否包含 HETATM；
# - insertion_order：插入码排序策略（"alpha" 或 "numeric"）。
# 返回：输出 JSONL 路径；每行包含 name/num_of_chains/seq/seq_chain_X/coords_chain_X 等键。
r_parse_multiple_chains_native <- function(input_path, output_path, ca_only = FALSE,
                                           alt_priority = c("A", "", NA),
                                           occupancy_threshold = 0.5,
                                           aa3_map = NULL,
                                           include_hetatm = FALSE,
                                           insertion_order = c("alpha", "numeric")) {
    if (!requireNamespace("bio3d", quietly = TRUE)) stop("需要安装 bio3d 包：install.packages('bio3d')")
    if (!requireNamespace("jsonlite", quietly = TRUE)) stop("需要安装 jsonlite 包：install.packages('jsonlite')")
    if (!dir.exists(input_path)) stop(sprintf("输入文件夹不存在: %s", input_path))
    files <- list.files(input_path, pattern = "\\.(pdb|cif|mmcif)$", full.names = TRUE, ignore.case = TRUE)
    if (length(files) == 0) stop(sprintf("未在文件夹中找到 .pdb/.cif 文件: %s", input_path))

    insertion_order <- match.arg(insertion_order, c("alpha", "pdb"))
    chain_alphabet <- c(LETTERS, letters, as.character(0:299))

    aa3_to_aa1 <- function(res3, mapping) {
      if (length(res3) == 0) return(character(0))
      res3 <- toupper(res3)
      idx <- res3 %in% names(mapping)
      if (any(idx)) res3[idx] <- unlist(mapping[res3[idx]])
      out <- suppressWarnings(bio3d::aa321(res3))
      out[is.na(out)] <- "-"
      out
    }

    pick_atom_xyz <- function(rows_elem, alt_priority, occupancy_threshold) {
      if (nrow(rows_elem) == 0) return(c(NaN, NaN, NaN))
      alt_col <- if ("alt" %in% names(rows_elem)) "alt" else NULL
      occ_col <- if ("o" %in% names(rows_elem)) "o" else if ("occ" %in% names(rows_elem)) "occ" else NULL

      # 先按占据度阈值过滤（若提供）
      if (!is.null(occupancy_threshold) && !is.null(occ_col)) {
        rows_elem <- rows_elem[is.na(rows_elem[[occ_col]]) | rows_elem[[occ_col]] >= occupancy_threshold, , drop = FALSE]
        if (nrow(rows_elem) == 0) return(c(NaN, NaN, NaN))
      }

      chosen <- rows_elem
      if (!is.null(alt_col)) {
        # 按优先级匹配
        for (ap in alt_priority) {
          if (is.na(ap)) {
            idx <- which(is.na(rows_elem[[alt_col]]))
          } else {
            idx <- which(rows_elem[[alt_col]] == ap)
          }
          if (length(idx) > 0) { chosen <- rows_elem[idx[1], , drop = FALSE]; break }
        }
        # 若无匹配，按最大占据度或首条
        if (identical(chosen, rows_elem)) {
          if (!is.null(occ_col) && all(is.finite(rows_elem[[occ_col]]))) {
            chosen <- rows_elem[which.max(rows_elem[[occ_col]]), , drop = FALSE]
          } else {
            chosen <- rows_elem[1, , drop = FALSE]
          }
        }
      } else {
        if (!is.null(occ_col) && all(is.finite(rows_elem[[occ_col]]))) {
          chosen <- rows_elem[which.max(rows_elem[[occ_col]]), , drop = FALSE]
        } else {
          chosen <- rows_elem[1, , drop = FALSE]
        }
      }
      as.numeric(chosen[1, c("x", "y", "z")])
    }

    entries <- vector("list", length(files))
    for (fi in seq_along(files)) {
      f <- files[fi]
      ext <- tolower(tools::file_ext(f))
      pdb <- if (ext %in% c("cif", "mmcif")) bio3d::read.cif(f) else bio3d::read.pdb(f)
      atoms <- pdb$atom
      if (is.null(atoms) || nrow(atoms) == 0) next

      # 标准化残基名并应用映射
      atoms$resid <- toupper(atoms$resid)
      idx_map <- atoms$resid %in% names(aa3_map)
      if (any(idx_map)) atoms$resid[idx_map] <- unlist(aa3_map[atoms$resid[idx_map]])

      # 兼容 PDB/CIF：过滤主链原子；可选保留 HETATM
      if ("type" %in% names(atoms)) {
        allowed_types <- if (isTRUE(include_hetatm)) c("ATOM", "HETATM") else c("ATOM")
        atoms <- atoms[(atoms$type %in% allowed_types), , drop = FALSE]
      }
      atoms <- atoms[(atoms$elety %in% c("N", "CA", "C", "O")), , drop = FALSE]

      # 统一插入码列名
      ins_col <- if ("insert" %in% names(atoms)) "insert" else if ("inscode" %in% names(atoms)) "inscode" else if ("icode" %in% names(atoms)) "icode" else NULL
      if (is.null(ins_col)) {
        atoms$insert <- ""
      } else {
        atoms$insert <- atoms[[ins_col]]
      }
      atoms$insert[is.na(atoms$insert)] <- ""

      s <- 0L
      concat_seq <- ""
      my_dict <- list()

      # 只遍历实际存在的链，但按 chain_alphabet 顺序输出
      present_chains <- intersect(chain_alphabet, unique(atoms$chain))
      for (letter in present_chains) {
        chain_rows <- atoms[atoms$chain == letter, , drop = FALSE]
        if (nrow(chain_rows) == 0) next

        resnos_present <- sort(unique(chain_rows$resno))
        if (length(resnos_present) == 0) next
        res_min <- min(resnos_present)
        res_max <- max(resnos_present)

        seq_vec <- character(0)
        N_list <- list(); CA_list <- list(); C_list <- list(); O_list <- list()

        for (rn in res_min:res_max) {
          rows_rn <- chain_rows[chain_rows$resno == rn, , drop = FALSE]
          if (nrow(rows_rn) == 0) {
            seq_vec <- c(seq_vec, "-")
            CA_list[[length(CA_list) + 1]] <- c(NaN, NaN, NaN)
            if (!ca_only) {
              N_list[[length(N_list) + 1]] <- c(NaN, NaN, NaN)
              C_list[[length(C_list) + 1]] <- c(NaN, NaN, NaN)
              O_list[[length(O_list) + 1]] <- c(NaN, NaN, NaN)
            }
            next
          }

          # 插入码展开顺序
          ins_codes <- unique(rows_rn$insert)
          if (insertion_order == "alpha") ins_codes <- sort(ins_codes)
          if (length(ins_codes) == 0) ins_codes <- ""

          for (ins in ins_codes) {
            rows_rn_ins <- rows_rn[rows_rn$insert == ins, , drop = FALSE]
            if (nrow(rows_rn_ins) == 0) next
            res3 <- rows_rn_ins$resid[1]
            seq_vec <- c(seq_vec, aa3_to_aa1(res3, aa3_map))

            # 选原子坐标（按 alt_priority 与 occupancy_threshold）
            ca_xyz <- pick_atom_xyz(rows_rn_ins[rows_rn_ins$elety == "CA", , drop = FALSE], alt_priority, occupancy_threshold)
            CA_list[[length(CA_list) + 1]] <- ca_xyz
            if (!ca_only) {
              N_list[[length(N_list) + 1]] <- pick_atom_xyz(rows_rn_ins[rows_rn_ins$elety == "N", , drop = FALSE], alt_priority, occupancy_threshold)
              C_list[[length(C_list) + 1]] <- pick_atom_xyz(rows_rn_ins[rows_rn_ins$elety == "C", , drop = FALSE], alt_priority, occupancy_threshold)
              O_list[[length(O_list) + 1]] <- pick_atom_xyz(rows_rn_ins[rows_rn_ins$elety == "O", , drop = FALSE], alt_priority, occupancy_threshold)
            }
          }
        }

        if (length(seq_vec) == 0) next
        seq_str <- paste(seq_vec, collapse = "")
        my_dict[[paste0("seq_chain_", letter)]] <- seq_str
        concat_seq <- paste0(concat_seq, seq_str)

        coords_dict_chain <- list()
        if (ca_only) {
          CA_mat <- do.call(rbind, CA_list)
          coords_dict_chain[[paste0("CA_chain_", letter)]] <- lapply(seq_len(nrow(CA_mat)), function(i) unname(as.numeric(CA_mat[i, ])))
        } else {
          N_mat  <- do.call(rbind, N_list)
          CA_mat <- do.call(rbind, CA_list)
          C_mat  <- do.call(rbind, C_list)
          O_mat  <- do.call(rbind, O_list)
          coords_dict_chain[[paste0("N_chain_", letter)]]  <- lapply(seq_len(nrow(N_mat)),  function(i) unname(as.numeric(N_mat[i, ])))
          coords_dict_chain[[paste0("CA_chain_", letter)]] <- lapply(seq_len(nrow(CA_mat)), function(i) unname(as.numeric(CA_mat[i, ])))
          coords_dict_chain[[paste0("C_chain_", letter)]]  <- lapply(seq_len(nrow(C_mat)),  function(i) unname(as.numeric(C_mat[i, ])))
          coords_dict_chain[[paste0("O_chain_", letter)]]  <- lapply(seq_len(nrow(O_mat)),  function(i) unname(as.numeric(O_mat[i, ])))
        }
        my_dict[[paste0("coords_chain_", letter)]] <- coords_dict_chain
        s <- s + 1L
      }

      base <- basename(f)
      name <- sub("\\.(pdb|cif|mmcif)$", "", base, ignore.case = TRUE)
      my_dict[["name"]] <- name
      my_dict[["num_of_chains"]] <- s
      my_dict[["seq"]] <- concat_seq

      entries[[fi]] <- my_dict
    }

    con <- file(output_path, open = "w", encoding = "UTF-8")
    on.exit(close(con), add = TRUE)
    for (entry in entries) {
      if (is.null(entry)) next
      writeLines(jsonlite::toJSON(entry, auto_unbox = TRUE), con = con, useBytes = TRUE)
    }
    invisible(output_path)
}

# ===== 新增：reticulate 封装，R 中直接调用 Python ProteinMPNN =====
# 函数：r_protein_mpnn_py_imports
# 目的：初始化 reticulate 的 Python 侧并以 import 方式加载 ProteinMPNN 的两个模块（run/utils）。
# 用法约束：
# - 若本进程 Python 已初始化（例如已调用 use_condaenv），尊重现状，不再切换解释器；
# - 如未初始化，优先尝试 conda 环境 "proteinmpnn-r"，否则回退系统 python3；
# - 使用 import，保证模块内 __file__ 正常（避免 source_python 导致路径相关错误）。
r_protein_mpnn_py_imports <- function(python_bin = NULL,
                                      proteinmpnn_root = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN") {
    # 依赖检查与路径存在性校验
    if (!requireNamespace("reticulate", quietly = TRUE)) {
        stop("需要安装 reticulate 包：install.packages('reticulate')")
    }
    if (!dir.exists(proteinmpnn_root)) {
        stop(sprintf("ProteinMPNN 根目录不存在: %s", proteinmpnn_root))
    }

    if (reticulate::py_available(initialize = FALSE)) {
        sys <- reticulate::import("sys", convert = FALSE)
        paths <- as.character(sys$path)
        if (!(proteinmpnn_root %in% paths)) {
            sys$path$insert(0L, proteinmpnn_root)
        }
        mod_run   <- reticulate::import("protein_mpnn_run",   convert = FALSE)
        mod_utils <- reticulate::import("protein_mpnn_utils", convert = FALSE)
        return(list(env_run = mod_run, env_utils = mod_utils))
    }

    if (!is.null(python_bin) && nzchar(python_bin) && file.exists(python_bin)) {
        reticulate::use_python(python_bin, required = TRUE)
    } else {
        try(reticulate::use_condaenv("proteinmpnn-r", required = FALSE), silent = TRUE)
        if (!reticulate::py_available(initialize = FALSE)) {
            py_sys <- Sys.which("python3")
            if (nzchar(py_sys)) {
                try(reticulate::use_python(py_sys, required = FALSE), silent = TRUE)
            }
        }
    }

    if (!reticulate::py_available(initialize = TRUE)) {
        stop("未找到可用的 Python。请传入有效的 python_bin，或确保 conda 环境 proteinmpnn-r 可用。")
    }

    sys <- reticulate::import("sys", convert = FALSE)
    paths <- as.character(sys$path)
    if (!(proteinmpnn_root %in% paths)) {
        sys$path$insert(0L, proteinmpnn_root)
    }

    try(reticulate::import("numpy"), silent = TRUE)
    try(reticulate::import("torch"), silent = TRUE)

    mod_run   <- reticulate::import("protein_mpnn_run",   convert = FALSE)
    mod_utils <- reticulate::import("protein_mpnn_utils", convert = FALSE)

    list(env_run = mod_run, env_utils = mod_utils)
}

# 函数：r_protein_mpnn_run
# 作用：以与 Python CLI 等价的参数调用 ProteinMPNN 主入口 main()。
# 关键点：
# - path_to_model_weights：未提供时，依据 ca_only/use_soluble_model 自动选择并校验；
# - sampling_temp：字符或数值向量，统一转换为 Python list[float]；兼容 argparse 的 nargs='+';
# - 其他参数与 Python argparse Namespace 保持 1:1。
r_protein_mpnn_run <- function(
    out_folder,
    pdb_path = NULL,
    jsonl_path = NULL,
    chain_id_jsonl = "",
    num_seq_per_target = 1L,
    sampling_temp = "0.1",
    use_soluble_model = FALSE,
    model_name = "v_48_020",
    prefer_device = c("mps", "cpu"),
    seed = 37L,
    batch_size = 1L,
    score_only = FALSE,
    save_score = FALSE,
    save_probs = FALSE,
    unconditional_probs_only = FALSE,
    conditional_probs_only = FALSE,
    ca_only = FALSE,
    fixed_positions_jsonl = "",
    tied_positions_jsonl = "",
    omit_AA_jsonl = "",
    bias_AA_jsonl = "",
    bias_by_res_jsonl = "",
    pssm_jsonl = "",
    pssm_multi = 0.0,
    pssm_threshold = 0.0,
    pssm_log_odds_flag = 0L,
    pssm_bias_flag = 0L,
    pdb_path_chains = NULL,   # 新增：单 PDB 模式下要设计的链
    path_to_fasta = NULL      # 新增：score-only 从 FASTA 的输入
) {
#    // 设备与 Python 导入
    dev <- r_pmnn_device(prefer_device = prefer_device)
    imps <- r_protein_mpnn_py_imports()
    torch <- reticulate::import("torch", convert = FALSE)

    # 统一 sampling_temp 为 Python 期望的“空格分隔字符串”
    sampling_temp_str <- NULL
    if (is.null(sampling_temp)) {
        sampling_temp_str <- "0.1"
    } else if (is.numeric(sampling_temp)) {
        sampling_temp_str <- paste(as.numeric(sampling_temp), collapse = " ")
    } else if (is.character(sampling_temp)) {
        sampling_temp_str <- paste(sampling_temp, collapse = " ")
    } else {
        stop("sampling_temp 必须为数值或字符类型（如 0.1 或 c(0.1,0.2) 或 \"0.1 0.2\"）")
    }

    # 使用 argparse.Namespace 构造 main() 需要的参数对象
    argp <- reticulate::import("argparse", convert = FALSE)
    args <- argp$Namespace(
        suppress_print = as.integer(0),
        ca_only = as.logical(ca_only),
        path_to_model_weights = "",
        model_name = model_name,
        use_soluble_model = as.logical(use_soluble_model),
        seed = as.integer(seed),

        save_score = as.integer(save_score),
        save_probs = as.integer(save_probs),
        score_only = as.integer(score_only),

        path_to_fasta = "",
        conditional_probs_only = as.integer(conditional_probs_only),
        conditional_probs_only_backbone = as.integer(0),
        unconditional_probs_only = as.integer(unconditional_probs_only),

        backbone_noise = as.numeric(0.00),
        num_seq_per_target = as.integer(num_seq_per_target),
        batch_size = as.integer(batch_size),
        max_length = as.integer(200000),
        sampling_temp = sampling_temp_str,

        out_folder = out_folder,
        pdb_path = if (!is.null(pdb_path)) pdb_path else "",
        pdb_path_chains = if (!is.null(pdb_path_chains)) paste(pdb_path_chains, collapse = " ") else "",
        jsonl_path = if (!is.null(jsonl_path)) jsonl_path else "",
        chain_id_jsonl = chain_id_jsonl,
        fixed_positions_jsonl = fixed_positions_jsonl,

        omit_AAs = 'X',
        bias_AA_jsonl = bias_AA_jsonl,
        bias_by_res_jsonl = bias_by_res_jsonl,
        omit_AA_jsonl = omit_AA_jsonl,

        pssm_jsonl = pssm_jsonl,
        pssm_multi = as.numeric(pssm_multi),
        pssm_threshold = as.numeric(pssm_threshold),
        pssm_log_odds_flag = as.integer(pssm_log_odds_flag),
        pssm_bias_flag = as.integer(pssm_bias_flag),

        tied_positions_jsonl = tied_positions_jsonl,
        path_to_fasta = if (!is.null(path_to_fasta)) path_to_fasta else ""  # 新增：FASTA 路径
    )

    # 调用 Python 端入口
    result <- imps$env_run$main(args)
    return(result)
    imps$env_run$main(args)
    invisible(out_folder)
}

# 函数：r_pmnn_device
# 目的：返回 Python 侧的 torch.device，用于下游张量/模型操作。
# 设计要点：
# - 保持 convert=FALSE 返回 Python 对象；
# - 显式将 is_available() 的结果转换为 R 布尔值，避免参与 R 逻辑运算时报类型错误；
# - prefer="mps" 时优先选择 MPS；不可用则警告并回退到 CPU。

# 函数：r_pmnn_device
# 目的：返回 Python 侧的 torch.device 对象，用于指定张量/模型设备。
# 参数：
# - prefer：字符，"mps" 或 "cpu"，默认优先尝试 "mps"。
# - prefer_device：兼容旧调用方式；若提供，则覆盖 prefer。
r_pmnn_device <- function(prefer = c("mps", "cpu"), prefer_device = NULL) {
    prefer <- match.arg(prefer)
    torch <- reticulate::import("torch", convert = FALSE)
    has_mps <- tryCatch({
        reticulate::py_to_r(torch$backends$mps$is_available())
    }, error = function(e) FALSE)

    if (prefer == "mps" && isTRUE(has_mps)) {
        torch$device("mps")
    } else {
        if (prefer == "mps" && !isTRUE(has_mps)) {
            warning("MPS 不可用，已回退到 CPU。")
        }
        torch$device("cpu")
    }
}

# 函数：r_make_dataset_from_jsonl
# 目的：用 Python ProteinMPNN 的 StructureDataset 从 JSONL 构建数据集对象。
# 参数：
# - jsonl_path：解析后的 JSONL 路径；
# - truncate：可选，截断长度；
# - max_length：允许的最大长度（默认 10000）；
# - verbose：是否打印丢弃条目统计。
# 返回：Python 对象（convert=FALSE），可用于 r_dataset_len / r_dataset_get。
r_make_dataset_from_jsonl <- function(jsonl_path,
                                      truncate = NULL,
                                      max_length = 10000L,
                                      verbose = TRUE,
                                      python_bin = NULL,
                                      proteinmpnn_root = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN") {
    imps <- r_protein_mpnn_py_imports(python_bin = python_bin, proteinmpnn_root = proteinmpnn_root)
    imps$env_utils$StructureDataset(jsonl_path, truncate = truncate, max_length = as.integer(max_length), verbose = as.logical(verbose))
}

# 函数：r_make_dataset_from_pdb
# 目的：先用 Python 侧 parse_PDB 解析单个 PDB，再用 StructureDatasetPDB 构建数据集。
# 参数：
# - pdb_path：PDB 文件；
# - ca_only：是否 CA-only；
# - truncate/max_length：同上。
r_make_dataset_from_pdb <- function(pdb_path,
                                    ca_only = FALSE,
                                    truncate = NULL,
                                    max_length = 10000L,
                                    python_bin = NULL,
                                    proteinmpnn_root = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN") {
    if (!file.exists(pdb_path)) stop(sprintf("PDB 文件不存在: %s", pdb_path))
    imps <- r_protein_mpnn_py_imports(python_bin = python_bin, proteinmpnn_root = proteinmpnn_root)
    imps$env_utils$parse_PDB(pdb_path, ca_only = as.logical(ca_only))
    imps$env_utils$StructureDatasetPDB(pdb_dict_list, truncate = truncate, max_length = as.integer(max_length))
}

# 函数：r_dataset_len / r_dataset_get
# 目的：访问 Python 数据集对象长度与条目（注意 Python 索引从 0 开始）。
# - r_dataset_len：返回长度；
# - r_dataset_get：返回第 i 个条目的 Python dict（convert=FALSE），R 中用 $ 访问键名。
r_dataset_len <- function(dataset_py) {
    length(dataset_py)
}
r_dataset_get <- function(dataset_py, i) {
    dataset_py$`__getitem__`(as.integer(i - 1L))
}

# 函数：r_tied_featurize_py
# 目的：调用 Python utils.tied_featurize，对批次克隆（batch_clones）进行特征化。
# 参数：
# - batch_clones：list，每个元素为 dataset_get 返回的条目；
# - chain_id_dict / fixed_positions_dict / omit_AA_dict / tied_positions_dict / pssm_dict / bias_by_res_dict：可选的约束/偏置字典；
# - ca_only：是否 CA-only；
# - prefer_device："mps" 或 "cpu"，优先尝试 MPS；
# 返回：Python list，包含模型输入特征。
r_tied_featurize_py <- function(batch_clones,
                                chain_id_dict = NULL,
                                fixed_positions_dict = NULL,
                                omit_AA_dict = NULL,
                                tied_positions_dict = NULL,
                                pssm_dict = NULL,
                                bias_by_res_dict = NULL,
                                ca_only = FALSE,
                                prefer_device = c("mps", "cpu"),
                                python_bin = NULL,
                                proteinmpnn_root = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN") {
  imps <- r_protein_mpnn_py_imports(python_bin = python_bin, proteinmpnn_root = proteinmpnn_root)
  dev <- r_pmnn_device(prefer_device)
  imps$env_utils$tied_featurize(batch_clones, dev, chain_id_dict, fixed_positions_dict, omit_AA_dict, tied_positions_dict, pssm_dict, bias_by_res_dict, ca_only = as.logical(ca_only))
}

# 函数：r_parse_PDB_py
# 目的：调用 Python utils.parse_PDB 解析单个 PDB 文件，返回 Python dict list（convert=FALSE）。
# 参数：
# - pdb_path：PDB 文件绝对路径；
# - ca_only：是否 CA-only。
r_parse_PDB_py <- function(pdb_path,
                           ca_only = FALSE,
                           python_bin = NULL,
                           proteinmpnn_root = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN") {
  if (!file.exists(pdb_path)) stop(sprintf("PDB 文件不存在: %s", pdb_path))
  imps <- r_protein_mpnn_py_imports(python_bin = python_bin, proteinmpnn_root = proteinmpnn_root)
  imps$env_utils$parse_PDB(pdb_path, ca_only = as.logical(ca_only))
}

# 函数：r_parse_fasta_py
# 目的：调用 Python utils.parse_fasta 解析 FASTA，返回 Python dict（convert=FALSE）。
# 参数：
# - path_to_fasta：FASTA 文件绝对路径；
# - omit：分隔符（默认 "/"），与 Python 侧一致。
r_parse_fasta_py <- function(path_to_fasta,
                             omit = "/",
                             python_bin = NULL,
                             proteinmpnn_root = "/Users/daying/document/ML/ProteinMPNN_for_R/ProteinMPNN") {
    if (!file.exists(path_to_fasta)) stop(sprintf("FASTA 文件不存在: %s", path_to_fasta))
    imps <- r_protein_mpnn_py_imports(python_bin = python_bin, proteinmpnn_root = proteinmpnn_root)
    imps$env_utils$parse_fasta(path_to_fasta, omit = omit)
}