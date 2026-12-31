# ============================================================
# EWAS_DMP_DMR_template.R
# DNA 甲基化（Illumina EPIC 850K）兩組比較的範本程式：位點 → 區域 → 功能富集
# CSBM Lab
# ============================================================
#
# 【適用情境】
#   已經有：(1) 前處理完成的 M 值矩陣（例如 minfi 讀 IDAT → SWAN 標準化 → QC → ComBat 批次校正）
#           (2) 一張臨床大表（每人一列），已經決定好要比較的分組與要校正的共變數
#   想做：兩組（例如病例 vs 對照）的
#     位點層級（DMP 或 DVP）→ 區域層級（DMR 或 DVMR）→ 功能富集（GO、KEGG）
#
# 【兩種分析，只要改一個設定 ANALYSIS】
#   ANALYSIS = "differential"（預設）：比較兩組的「平均值」
#       位點：limma（lmFit + eBayes）→ 找出 DMP（differentially methylated positions）
#       區域：DMRcate::cpg.annotate(analysis.type = "differential") → DMR
#   ANALYSIS = "diffVar"：比較兩組的「變異程度」（組內每個人彼此差異的大小）
#       位點：missMethyl::varFit + topVar → 找出 DVP（differentially variable positions）
#       區域：DMRcate::cpg.annotate(analysis.type = "diffVar") → DVMR
#   兩種分析共用：讀資料、設計矩陣、RUV 雜訊因子、gometh／goregion 富集、QQ plot、註解表。
#   不同的只有「位點層級用 limma 還是 varFit」與「DMRcate 的 analysis.type」，
#   以及輸出欄位名稱（見下方【兩種分析的差別】）。
#
# 【兩種分析的差別】
#   differential（平均值）：問「病例組的甲基化程度，整體是不是比對照組高或低？」
#       例：某位點對照組平均 Beta 0.40、病例組平均 0.43 → 平均值差異。
#       結果欄位：logFC（M 值差異，> 0 代表病例組較高）、P.Value、adj.P.Val（FDR）
#   diffVar（變異度）：問「病例組的人彼此之間，甲基化是不是比較分散（或比較集中）？」
#       例：兩組平均都是 0.40，但病例組有人 0.20、有人 0.60，對照組都在 0.38–0.42 → 變異度差異。
#       可以找到「平均值看不出來，但病例組內部異質性較大」的位點；也容易受少數極端值影響，
#       顯著位點建議畫出每個人的 Beta 值確認。
#       結果欄位：LogVarRatio（兩組變異比的對數，> 0 代表病例組變異較大）、P.Value、Adj.P.Value（FDR）
#   兩者互補：常見寫法是以 differential 為主分析，diffVar 為補充分析。
#
# 【流程】
#   步驟 1  讀 M 值、臨床資料、（選用）細胞組成；依 SAMPLE_ID 對齊；移除共變數有缺值的人
#   步驟 2  設計矩陣：~ 分組 + 共變數（類別變數用 factor；沒有人的類別自動移除）
#   步驟 3  RUV 雜訊因子（選用，USE_RUV）：missMethyl::RUVfit(method = "ruv4", k = RUV_K)，
#           控制探針 = 第一階段（只放分組）adj.P.Val > 0.5 的位點；W 加入設計矩陣
#   步驟 4  位點層級：differential → limma；diffVar → varFit + topVar；計算 genomic inflation λ
#   步驟 5  p 值分布圖 + QQ plot：用來判斷整體結果有沒有偏差，看圖前先不要看顯著位點
#           p 值分布圖（直方圖）：大部分位點沒有差異時，p 值應在 0–1 間大致平均分布（紅色虛線），
#             只有最左邊（p 接近 0）略高；若整張圖往左堆高，代表 p 值整體偏小（可能有沒校正到的
#             批次或干擾因子）；若往右堆高或中間凹陷，代表模型過度校正或資料有問題。
#           QQ plot：橫軸是「完全沒有差異時預期的 −log10(P)」，縱軸是實際觀察到的 −log10(P)。
#             點沿著紅色對角線走、只有最右上角少數點往上翹 → 正常，翹起的點就是可能的真實訊號；
#             點從左下角就整條偏到對角線上方 → 膨脹（偽陽性多）；整條在對角線下方 → 過度保守。
#           λ（genomic inflation）把 QQ plot 濃縮成一個數字：0.95–1.05 良好；1.05–1.10 輕微，可接受；
#             > 1.10 明顯膨脹（先檢查批次、細胞組成、RUV 設定）；< 0.95 偏保守（容易漏掉真實訊號）。
#   步驟 6  gometh（GO、KEGG）：用 FDR < 0.05 的位點；若太少，另外用原始 P < 0.05 的位點
#   步驟 7  區域層級：DMRcate::cpg.annotate → dmrcate(lambda = 1000, C = 2) → extractRanges
#           門檻為 kernel-smoothed FDR（DMRcate 參數 pcutoff），預設 0.05 與 0.01 各存一份
#   步驟 8  goregion（GO、KEGG），用 smoothed FDR < 0.05 的區域
#   步驟 9  註解表：FDR < 0.05 的位點 + P 值前 N 名，附基因、基因區域、CpG island、是否落在區域內
#
# 【使用方式】
#   1. 只需要修改下方「設定區」：檔案路徑、欄位名稱、共變數、ANALYSIS。
#   2. 在 server 的 tmux 中執行：Rscript EWAS_DMP_DMR_template.R 2>&1 | tee run.log.txt
#      （82 萬個位點、約 300 人：differential 約 10 分鐘，diffVar 約 10–30 分鐘；依電腦而定）
#
# 【需要的套件】data.table、limma、missMethyl、DMRcate、IlluminaHumanMethylationEPICanno.ilm10b4.hg19
#   安裝：BiocManager::install(c("limma", "missMethyl", "DMRcate", "IlluminaHumanMethylationEPICanno.ilm10b4.hg19"))
#
# 【輸入檔案格式】
#   M 值 CSV：第一欄為 CpG 名稱（cg 開頭），其餘每欄一個樣本，欄名 = 樣本 ID（可設定要去掉的字尾）
#   臨床 CSV：每人一列，需有 SAMPLE_ID 欄、分組欄（0 = 對照、1 = 病例），以及共變數欄
#   細胞組成 CSV（選用）：第一欄為樣本 ID，其餘為細胞比例（例如 EpiDISH 估計的 B、NK、CD4T、CD8T、Mono）
#
# 【輸出】OUT_DIR 下，檔名前綴為 OUT_PREFIX
#   <前綴>_summary.csv          總表（樣本數、λ、顯著位點數、區域數、富集條目數）
#   <前綴>_sites_full.csv       全部位點結果（很大）
#   <前綴>_annotation.csv       顯著位點與前 N 名的註解表
#   <前綴>_regions_FDR005.csv、<前綴>_regions_FDR001.csv   區域（含 CpG_ge3 欄：no.cpgs ≥ 3）
#   <前綴>_gometh_*.csv、<前綴>_goregion_*.csv            富集結果
#   <前綴>_pvalue_QQ.png
#   <前綴>_RUV_W.csv            RUV 雜訊因子（若 USE_RUV = TRUE）
#
# ============================================================

options(width = 200, stringsAsFactors = FALSE, warn = 1)
set.seed(42)

# ============================================================
# 設定區（只需要改這裡）
# ============================================================
ANALYSIS <- "differential"   # 預設 "differential"（平均值，limma）；改成 "diffVar" 即為變異度分析（varFit）

FILE_M      <- "path/to/M_values.csv"        # M 值矩陣（CpG × 樣本）
FILE_CLIN   <- "path/to/clinical_table.csv"  # 臨床大表
FILE_CELL   <- "path/to/cell_fraction.csv"   # 細胞組成；不用的話設為 NA
OUT_DIR     <- "path/to/results"
OUT_PREFIX  <- paste0("EWAS_", ANALYSIS)

M_ID_SUFFIX    <- "_M_value$"    # M 值欄名要去掉的字尾（正規表示式）；沒有就設為 ""
CELL_ID_SUFFIX <- "_AVG_Beta$"   # 細胞組成第一欄 ID 要去掉的字尾；沒有就設為 ""

ID_COL    <- "MET_ID"            # 臨床表中的樣本 ID 欄
GROUP_COL <- "DYSMENORRHEA"      # 分組欄：0 = 對照、1 = 病例

CELLS       <- c("B", "NK", "CD4T", "CD8T", "Mono")          # 細胞組成欄；不用細胞就設為 character(0)
COVARIATES  <- c("BMI", "DRK", "SMK_EXPERIENCE", "MARRIAGE", "PREGNANCY")   # 放入要校正的共變數
FACTOR_VARS <- c("DRK", "SMK_EXPERIENCE", "MARRIAGE", "PREGNANCY")         # 其中屬於類別型的（用 factor）

USE_RUV   <- TRUE                # 是否加入 RUV 雜訊因子
RUV_K     <- 2                   # RUV 因子數
RUV_CTL_P <- 0.5                 # 第一階段 adj.P.Val > 此值的位點當控制探針

FDR_CUT      <- 0.05             # 位點層級 FDR 門檻
P_CUT_GOMETH <- 0.05             # gometh 備用清單：原始 P < 此值
DMR_LAMBDA   <- 1000             # DMRcate 核平滑寬度（bp），預設 1000
DMR_C        <- 2                # DMRcate 縮放因子，預設 2
DMR_PCUTS    <- c(0.05, 0.01)    # smoothed FDR 門檻（DMRcate 參數 pcutoff）；第一個用於 goregion
ANNOT_TOP_N  <- 100              # 註解表除了 FDR 顯著，另外列出前幾名
ARRAY_GOMETH  <- "EPIC"          # gometh／goregion 的 array.type
ARRAY_DMRCATE <- "EPICv1"        # cpg.annotate 的 arraytype（EPIC v2 請改 "EPICv2"）
GENOME        <- "hg19"          # extractRanges 的基因組版本（EPIC v1 註解為 hg19）

# ============================================================
# 套件與小工具
# ============================================================
stopifnot(ANALYSIS %in% c("differential", "diffVar"))
suppressPackageStartupMessages({
  library(data.table)
  library(limma)
  library(missMethyl)
  library(DMRcate)
  library(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)
})
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
msg <- function(...) cat(format(Sys.time(), "[%m-%d %H:%M:%S] "), ..., "\n", sep = "")
out <- function(name) file.path(OUT_DIR, paste0(OUT_PREFIX, "_", name))
write_bom <- function(x, file) fwrite(x, file, bom = TRUE)
genomic_lambda <- function(p) { p <- p[!is.na(p)]; median(qchisq(p, 1, lower.tail = FALSE)) / qchisq(0.5, 1) }
save_gsa <- function(gst, file) {   # 存 GO／KEGG 結果，回傳 FDR < 0.05 的條目數
  gst <- as.data.frame(gst); gst <- cbind(ID = rownames(gst), gst)
  gst <- gst[order(gst$P.DE), ]; write_bom(gst, file); sum(gst$FDR < 0.05, na.rm = TRUE)
}
gene_unique <- function(x) vapply(strsplit(x, ";", fixed = TRUE), function(g) {
  g <- unique(g[g != ""]); if (length(g) == 0) "" else paste(g, collapse = ";") }, character(1))
gene_pairs <- function(gn, gr) mapply(function(g, r) {
  g <- strsplit(g, ";", fixed = TRUE)[[1]]; r <- strsplit(r, ";", fixed = TRUE)[[1]]
  if (length(g) == 0 || length(g) != length(r)) return(""); paste(unique(paste0(g, ":", r)), collapse = "; ")
}, gn, gr, USE.NAMES = FALSE)

msg("開始，分析類型：", ANALYSIS, "；輸出資料夾：", OUT_DIR)
st <- list(Analysis = ANALYSIS)

# ============================================================
# 步驟 1：讀資料、對齊樣本、移除缺值
# ============================================================
msg("[步驟 1] 讀取 M 值（大檔案需數分鐘）...")
dt <- fread(FILE_M, header = TRUE)
cg <- dt[[1]]; dt[, 1 := NULL]
M <- as.matrix(dt); rm(dt); invisible(gc())
rownames(M) <- cg
colnames(M) <- if (nzchar(M_ID_SUFFIX)) sub(M_ID_SUFFIX, "", colnames(M)) else colnames(M)
if (anyNA(M)) stop("M 值有缺值（NA），請先處理。")

clin <- fread(FILE_CLIN, colClasses = setNames("character", ID_COL))
need <- c(ID_COL, GROUP_COL, setdiff(COVARIATES, CELLS))
miss <- setdiff(need, names(clin)); if (length(miss)) stop("臨床表缺少欄位：", paste(miss, collapse = ", "))
pheno <- as.data.frame(clin[match(colnames(M), clin[[ID_COL]]), ..need])
if (anyNA(pheno[[ID_COL]])) stop("有 ", sum(is.na(pheno[[ID_COL]])), " 個樣本在臨床表找不到。")

if (length(CELLS) > 0 && !is.na(FILE_CELL)) {
  cell <- fread(FILE_CELL); setnames(cell, 1, "ID")
  cell[, ID := if (nzchar(CELL_ID_SUFFIX)) sub(CELL_ID_SUFFIX, "", as.character(ID)) else as.character(ID)]
  k <- match(colnames(M), cell$ID); if (anyNA(k)) stop("有 ", sum(is.na(k)), " 個樣本在細胞組成找不到。")
  pheno <- cbind(pheno, as.data.frame(cell[k, ..CELLS]))
} else CELLS <- character(0)

if (!all(pheno[[GROUP_COL]] %in% c(0, 1))) stop(GROUP_COL, " 必須是 0（對照）或 1（病例）。")
pheno$GROUP <- factor(pheno[[GROUP_COL]], levels = c(0, 1))
vars <- c(CELLS, COVARIATES)
for (v in vars) pheno[[v]] <- if (v %in% FACTOR_VARS) factor(pheno[[v]]) else as.numeric(pheno[[v]])

keep <- complete.cases(pheno[, c("GROUP", vars)])
pheno <- droplevels(pheno[keep, , drop = FALSE])   # droplevels：移除沒有人的類別
M <- M[, keep, drop = FALSE]
st$N <- nrow(pheno); st$N_case <- sum(pheno$GROUP == 1); st$N_control <- sum(pheno$GROUP == 0)
msg("[步驟 1] ", nrow(M), " 個位點 × ", st$N, " 人（病例 ", st$N_case, "、對照 ", st$N_control,
    "；因共變數缺值移除 ", sum(!keep), " 人）")

# ============================================================
# 步驟 2–3：設計矩陣與 RUV
# ============================================================
make_design <- function(extra = character(0)) {
  model.matrix(as.formula(paste("~ GROUP +", paste(c(vars, extra), collapse = " + "))), data = pheno)
}
if (USE_RUV) {
  msg("[步驟 3] RUV：第一階段挑控制探針...")
  fit0 <- eBayes(lmFit(M, model.matrix(~ GROUP, data = pheno)))
  tt0  <- limma::topTable(fit0, coef = 2, number = Inf, sort.by = "none")
  ctl  <- rownames(M) %in% rownames(tt0)[tt0$adj.P.Val > RUV_CTL_P]
  rm(fit0, tt0); invisible(gc())
  msg("[步驟 3] 控制探針 ", sum(ctl), " 個；RUVfit(ruv4, k = ", RUV_K, ")...")
  rfit <- RUVfit(Y = M, X = pheno$GROUP, ctl = ctl, method = "ruv4", k = RUV_K)
  W <- rfit$W; colnames(W) <- paste0("W", seq_len(ncol(W)))
  pheno <- cbind(pheno, W)
  write_bom(data.frame(SAMPLE_ID = pheno[[ID_COL]], W), out("RUV_W.csv"))
  design <- make_design(colnames(W))
} else design <- make_design()
if (qr(design)$rank < ncol(design)) stop("設計矩陣不是滿秩（有共變數完全共線）。")
if (colnames(design)[2] != "GROUP1") stop("設計矩陣第 2 欄不是 GROUP1，coef 設定會錯。")

# ============================================================
# 步驟 4：位點層級（兩種分析在這裡分開。選適用的其中之一方法。）
# ============================================================
if (ANALYSIS == "differential") {
  # ---- 平均值：limma ----
  msg("[步驟 4] limma（eBayes robust = TRUE）...")
  fit <- eBayes(lmFit(M, design), robust = TRUE)
  res <- limma::topTable(fit, coef = 2, number = Inf, sort.by = "P")   # 用 limma:: 避免被其他套件遮蔽
  res <- data.frame(CG = rownames(res), res, check.names = FALSE)
  res$FDR <- res$adj.P.Val; res$Effect <- res$logFC                     # 統一欄位名稱，方便下游
  rm(fit)
} else {
  # ---- 變異度：varFit ----
  # coef = c(1, 2)：只放「截距 + 分組」；細胞、共變數、W 仍在 design 中校正（依 missMethyl 手冊）
  # topVar 不接受 number = Inf，改用 nrow(M)
  msg("[步驟 4] varFit（coef = c(1, 2)）...")
  fv  <- varFit(M, design = design, coef = c(1, 2))
  res <- topVar(fv, coef = 2, number = nrow(M), sort = TRUE)
  res <- data.frame(CG = rownames(res), res, check.names = FALSE)
  res$FDR <- res$Adj.P.Value; res$Effect <- res$LogVarRatio
  rm(fv)
}
invisible(gc())
st$Lambda <- genomic_lambda(res$P.Value); st$Min_FDR <- min(res$FDR, na.rm = TRUE)
st$Sites_FDR005 <- sum(res$FDR < FDR_CUT, na.rm = TRUE); st$Sites_P005 <- sum(res$P.Value < P_CUT_GOMETH, na.rm = TRUE)
st$Sites_FDR005_up   <- sum(res$FDR < FDR_CUT & res$Effect > 0, na.rm = TRUE)   # 病例組較高／變異較大
st$Sites_FDR005_down <- sum(res$FDR < FDR_CUT & res$Effect < 0, na.rm = TRUE)
write_bom(res, out("sites_full.csv"))
msg("[步驟 4] FDR < ", FDR_CUT, "：", st$Sites_FDR005, " 個；最小 FDR ", signif(st$Min_FDR, 3),
    "；λ = ", round(st$Lambda, 3), "（0.95–1.05 良好；> 1.1 有膨脹；< 0.95 偏保守）")

# ============================================================
# 步驟 5：p 值分布圖 + QQ plot
# ============================================================
tryCatch({
  p <- res$P.Value[!is.na(res$P.Value)]; obs <- -log10(sort(p)); expd <- -log10(ppoints(length(p)))
  k <- !duplicated(cbind(round(expd, 3), round(obs, 3)))
  png(out("pvalue_QQ.png"), width = 2400, height = 1150, res = 150)
  par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
  hist(p, breaks = 50, col = "grey80", border = "white", main = "P-value distribution", xlab = "P-value")
  abline(h = length(p) / 50, lty = 2, col = "#C0392B")
  plot(expd[k], obs[k], pch = 20, cex = 0.5, col = "#2E5A8E", main = "QQ plot",
       xlab = expression(Expected~~-log[10](P)), ylab = expression(Observed~~-log[10](P)))
  abline(0, 1, col = "#C0392B", lty = 2); legend("topleft", bty = "n", legend = sprintf("lambda = %.3f", st$Lambda))
  dev.off()
}, error = function(e) { try(dev.off(), silent = TRUE); msg("  ⚠ QQ plot 出錯：", conditionMessage(e)) })

# ============================================================
# 步驟 6：gometh
# ============================================================
sets <- list(FDR005 = res$CG[res$FDR < FDR_CUT], P005 = res$CG[res$P.Value < P_CUT_GOMETH])
for (sn in names(sets)) for (coll in c("GO", "KEGG")) {
  key <- paste0("gometh_", sn, "_", coll)
  if (length(sets[[sn]]) == 0) { st[[key]] <- 0; next }
  st[[key]] <- tryCatch(save_gsa(gometh(sig.cpg = sets[[sn]], all.cpg = rownames(M), collection = coll,
                                        array.type = ARRAY_GOMETH, plot.bias = FALSE), out(paste0(key, ".csv"))),
                        error = function(e) { msg("  ⚠ ", key, " 出錯：", conditionMessage(e)); NA })
  msg("[步驟 6] ", key, "：FDR < 0.05 共 ", st[[key]], " 條")
}

# ============================================================
# 步驟 7：區域層級（DMRcate）
# ============================================================
regions_main <- NULL
tryCatch({
  if (ANALYSIS == "differential") {
    anno <- cpg.annotate(datatype = "array", object = M, what = "M", arraytype = ARRAY_DMRCATE,
                         analysis.type = "differential", design = design, coef = 2, fdr = 1)
  } else {
    anno <- cpg.annotate(datatype = "array", object = M, what = "M", arraytype = ARRAY_DMRCATE,
                         analysis.type = "diffVar", design = design, coef = 2,
                         varFitcoef = c(1, 2), topVarcoef = 2, fdr = 1)
  }
  for (pc in DMR_PCUTS) {
    tag <- sprintf("FDR%03d", round(pc * 100))
    gr <- tryCatch(extractRanges(dmrcate(anno, lambda = DMR_LAMBDA, C = DMR_C, pcutoff = pc), genome = GENOME),
                   error = function(e) if (grepl("no DMR|No DMR|significant", conditionMessage(e), ignore.case = TRUE)) NULL else stop(e))
    n <- if (is.null(gr)) 0 else length(gr); st[[paste0("Regions_", tag)]] <- n
    if (n > 0) {
      r <- as.data.frame(gr); r$CpG_ge3 <- r$no.cpgs >= 3; st[[paste0("Regions_", tag, "_cpg3")]] <- sum(r$CpG_ge3)
      write_bom(r, out(paste0("regions_", tag, ".csv")))
      if (pc == DMR_PCUTS[1]) regions_main <- gr
    }
    msg("[步驟 7] smoothed FDR < ", pc, "：", n, " 個區域")
  }
  rm(anno); invisible(gc())
}, error = function(e) msg("  ⚠ DMRcate 出錯：", conditionMessage(e)))

# ============================================================
# 步驟 8：goregion
# ============================================================
if (!is.null(regions_main)) for (coll in c("GO", "KEGG")) {
  key <- paste0("goregion_", coll)
  st[[key]] <- tryCatch(save_gsa(goregion(regions = regions_main, all.cpg = rownames(M), collection = coll,
                                          array.type = ARRAY_GOMETH, plot.bias = FALSE), out(paste0(key, ".csv"))),
                        error = function(e) { msg("  ⚠ ", key, " 出錯：", conditionMessage(e)); NA })
  msg("[步驟 8] ", key, "：FDR < 0.05 共 ", st[[key]], " 條")
}

# ============================================================
# 步驟 9：註解表
# ============================================================
tryCatch({
  ann <- as.data.frame(getAnnotation(IlluminaHumanMethylationEPICanno.ilm10b4.hg19))
  res$Rank <- seq_len(nrow(res))
  sel <- res[res$FDR < FDR_CUT | res$Rank <= ANNOT_TOP_N, ]
  a <- ann[match(sel$CG, rownames(ann)), ]
  b <- 2^M[sel$CG, , drop = FALSE] / (1 + 2^M[sel$CG, , drop = FALSE])     # M 值轉 Beta
  case <- pheno$GROUP == 1
  an <- data.frame(Rank = sel$Rank, CG = sel$CG, Effect = signif(sel$Effect, 4),
                   P.Value = signif(sel$P.Value, 4), FDR = signif(sel$FDR, 4), FDR_sig = sel$FDR < FDR_CUT,
                   Mean_Beta_case = round(rowMeans(b[, case, drop = FALSE]), 4),
                   Mean_Beta_control = round(rowMeans(b[, !case, drop = FALSE]), 4),
                   SD_Beta_case = round(apply(b[, case, drop = FALSE], 1, sd), 5),
                   SD_Beta_control = round(apply(b[, !case, drop = FALSE], 1, sd), 5),
                   chr = a$chr, pos = a$pos,
                   Genes_unique = gene_unique(a$UCSC_RefGene_Name),
                   Gene_Region_pairs = gene_pairs(a$UCSC_RefGene_Name, a$UCSC_RefGene_Group),
                   Relation_to_Island = a$Relation_to_Island)
  an$Delta_Beta <- an$Mean_Beta_case - an$Mean_Beta_control
  an$In_region <- ""
  if (!is.null(regions_main)) {
    rg <- as.data.frame(regions_main)
    for (i in seq_len(nrow(an))) {
      hit <- which(as.character(rg$seqnames) == an$chr[i] & rg$start <= an$pos[i] & rg$end >= an$pos[i])
      if (length(hit)) an$In_region[i] <- paste0(rg$seqnames[hit], ":", rg$start[hit], "-", rg$end[hit], collapse = "; ")
    }
  }
  write_bom(an, out("annotation.csv"))
  msg("[步驟 9] 註解表：", nrow(an), " 個位點")
}, error = function(e) msg("  ⚠ 註解表出錯：", conditionMessage(e)))

# ============================================================
# 總表
# ============================================================
summ <- as.data.table(st); write_bom(summ, out("summary.csv"))
cat("\n==================== 總表 ====================\n"); print(t(summ), quote = FALSE)
cat("\nEffect：differential = logFC（> 0 病例組甲基化較高）；diffVar = LogVarRatio（> 0 病例組變異較大）\n",
    "Regions_FDR005／FDR001 = smoothed FDR < 0.05／0.01 的區域數（_cpg3 = 其中 no.cpgs ≥ 3）\n", sep = "")
msg("全部完成")
