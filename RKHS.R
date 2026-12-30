#!/usr/bin/env Rscript

# ==============================================================================
# 1. 指定个人 R 包路径
# ==============================================================================
.libPaths(c("/hpc/home/hpc2025122006/ZHOULEI/GBLUP/R_libs", .libPaths()))

suppressMessages({
  library(data.table)
  library(BGLR)
  library(optparse)
})

# ==============================================================================
# 2. 解析命令行参数
# ==============================================================================
option_list = list(
  make_option(c("-v", "--vcf"), type="character", default=NULL, help="VCF文件路径"),
  make_option(c("-p", "--pheno"), type="character", default=NULL, help="表型文件路径"),
  make_option(c("-o", "--outdir"), type="character", default="GBLUP_result", help="输出文件夹路径"),
  make_option(c("-r", "--nrep"), type="integer", default=100, help="重复次数"),
  make_option(c("-k", "--kfold"), type="integer", default=5, help="折数")
)
opt_parser = OptionParser(option_list=option_list)
opt = parse_args(opt_parser)

if (is.null(opt$vcf) || is.null(opt$pheno)){
  print_help(opt_parser)
  stop("必须提供 VCF 文件和表型文件路径！", call.=FALSE)
}

set.seed(123)
n_rep <- opt$nrep
k     <- opt$kfold

if(!dir.exists(opt$outdir)) dir.create(opt$outdir, recursive = TRUE)

# ==============================================================================
# 3. 读取数据并计算 G 矩阵
# ==============================================================================
cat("[信息] 正在读取表型数据...\n")
pheno <- fread(opt$pheno, header = TRUE, data.table = FALSE)
colnames(pheno) <- c("ID", "Pheno")
pheno <- pheno[!is.na(pheno$Pheno) & pheno$Pheno != "", ]
cat(sprintf("  表型记录数: %d\n", nrow(pheno)))

cat("[信息] 正在解析 VCF 并计算 G 矩阵...\n")
vcf_data <- fread(opt$vcf, skip = "#CHROM", header = TRUE, data.table = FALSE)
sample_names <- colnames(vcf_data)[10:ncol(vcf_data)]

gt_matrix <- as.matrix(vcf_data[, 10:ncol(vcf_data)])
gt_str <- sub(":.*", "", gt_matrix)
allele1 <- as.numeric(substr(gt_str, 1, 1))
allele2 <- as.numeric(substr(gt_str, 3, 3))

M <- allele1 + allele2
dim(M) <- dim(gt_matrix)
M[is.na(M)] <- 1

p <- rowMeans(M) / 2
p_adj <- ifelse(p == 0 | p == 1, 0.5, p)
Z <- scale(t(M), center = 2*p_adj, scale = FALSE)
G <- (Z %*% t(Z)) / (2 * sum(p_adj * (1 - p_adj)))
rownames(G) <- sample_names
colnames(G) <- sample_names

# ==============================================================================
# 4. 对齐表型与基因型
# ==============================================================================
common_ids <- intersect(pheno$ID, sample_names)
if(length(common_ids) == 0) stop("错误: 表型文件中的 ID 与 VCF 文件中的样本名完全不匹配！")
cat(sprintf("  匹配到同时拥有表型和基因型的个体数: %d\n", length(common_ids)))

pheno_matched <- pheno[match(common_ids, pheno$ID), ]
G_matched <- G[common_ids, common_ids]
y <- pheno_matched$Pheno

# ==============================================================================
# 5. 预先生成 fold 划分
# ==============================================================================
cat(sprintf("\n[信息] 预先生成 %d 套 %d 折划分...\n", n_rep, k))
fold_list <- lapply(1:n_rep, function(i) sample(rep(1:k, length.out = length(y))))

# ==============================================================================
# 6. 定义单次 k 折 CV 函数
# ==============================================================================
run_one_cv <- function(G_mat, folds_vec, rep_id) {
  predictions <- rep(NA, length(y))
  for(i in 1:k) {
    test_idx <- which(folds_vec == i)
    y_train <- y
    y_train[test_idx] <- NA

    ETA <- list(list(X = matrix(1, nrow = length(y), ncol = 1), model = "FIXED"),
                list(K = G_mat, model = "RKHS"))

    fm <- BGLR(y = y_train, ETA = ETA, nIter = 5000, burnIn = 1000, verbose = FALSE)
    predictions[test_idx] <- fm$yHat[test_idx]
  }
  valid_idx <- !is.na(predictions)
  list(
    metrics = c(r = cor(y[valid_idx], predictions[valid_idx]),
                mse = mean((y[valid_idx] - predictions[valid_idx])^2)),
    preds = predictions 
  )
}

# ==============================================================================
# 7. 重复 n_rep 次 k 折 CV
# ==============================================================================
cat(sprintf("\n[信息] 开始 %d 次重复 %d 折交叉验证...\n", n_rep, k))

r_vec    <- numeric(n_rep)
mse_vec  <- numeric(n_rep)
pred_all <- matrix(NA, nrow = n_rep, ncol = length(y)) 

t_start <- Sys.time()
for(rep_i in 1:n_rep) {
  if(rep_i %% 10 == 0 || rep_i == 1) cat(sprintf("  第 %d / %d 次重复...\n", rep_i, n_rep))
  
  out <- run_one_cv(G_matched, fold_list[[rep_i]], rep_i)
  r_vec[rep_i]   <- out$metrics["r"]
  mse_vec[rep_i] <- out$metrics["mse"]
  pred_all[rep_i, ] <- out$preds 
}
t_end <- Sys.time()
cat(sprintf("  总耗时: %.1f 分钟\n", as.numeric(difftime(t_end, t_start, units = "mins"))))

# ==============================================================================
# 8. 汇总统计
# ==============================================================================
r_mean <- mean(r_vec); r_sd <- sd(r_vec)
r_ci   <- quantile(r_vec, c(0.025, 0.975)); r_med  <- median(r_vec)
mse_mean <- mean(mse_vec); mse_ci <- quantile(mse_vec, c(0.025, 0.975))

cat(sprintf("\n✅ [完成] %d 次重复 %d 折交叉验证结束！\n", n_rep, k))
cat(sprintf("  Pearson r   : 均值 = %.4f, SD = %.4f, 中位数 = %.4f\n", r_mean, r_sd, r_med))
cat(sprintf("  Pearson r   : 95%% 区间 = [%.4f, %.4f]\n", r_ci[1], r_ci[2]))
cat(sprintf("  MSE         : 均值 = %.4f, 95%% 区间 = [%.4f, %.4f]\n", mse_mean, mse_ci[1], mse_ci[2]))

# ==============================================================================
# 9. 保存结果
# ==============================================================================
res_rep <- data.frame(Repeat = 1:n_rep, Pearson_r = r_vec, MSE = mse_vec)
write.table(res_rep, file = file.path(opt$outdir, "GBLUP_repeatedCV_per_repeat.txt"), sep = "\t", quote = FALSE, row.names = FALSE)

pred_df <- data.frame(Repeat = 1:n_rep, pred_all)
write.table(pred_df, file = file.path(opt$outdir, "GBLUP_repeatedCV_all_predictions.txt"), sep = "\t", quote = FALSE, row.names = FALSE)

# 【新增部分】：输出品种真实值与预测值（100次平均）的对照表
mean_pred <- colMeans(pred_all, na.rm = TRUE) 
final_output <- data.frame(
  ID = common_ids,
  Observed = y,
  Predicted_Mean = mean_pred
)
write.table(final_output, file = file.path(opt$outdir, "GBLUP_Predicted_vs_Observed.txt"), 
            sep = "\t", quote = FALSE, row.names = FALSE)

# ==============================================================================
# 10. 绘图 (输出格式改为 TIFF)
# ==============================================================================
cat("[信息] 正在绘图...\n")

# --- 10.1 直方图 ---
draw_r_dist <- function() {
  par(mar = c(4, 4.5, 3, 1.5), family = "sans") 
  
  h <- hist(r_vec, breaks = 20, plot = FALSE)
  
  hist(r_vec, breaks = 20, col = "#4C72B0", border = "white",
       main = sprintf("Repeated %d-fold CV: Pearson r", k),
       xlab = "Pearson r", ylab = "Frequency",
       ylim = c(0, max(h$counts) * 1.25), 
       cex.main = 1.2, cex.lab = 1.2, cex.axis = 1.2)
  
  abline(v = r_mean, col = "red", lwd = 2)
  abline(v = r_ci, col = "blue", lwd = 2, lty = 2)
  
  legend("topleft", 
         legend = c(sprintf("Mean r = %.2f", r_mean), 
                    sprintf("95%% CI = [%.2f, %.2f]", r_ci[1], r_ci[2])),
         col = c("red", "blue"), lwd = 2, lty = c(1, 2), bty = "n",
         cex = 1.0, pt.cex = 1.2)
}

cairo_pdf(file.path(opt$outdir, "GBLUP_repeatedCV_r_distribution.pdf"), width = 5, height = 3.75)
draw_r_dist(); dev.off()

tiff(file.path(opt$outdir, "GBLUP_repeatedCV_r_distribution.tiff"), 
     width = 5, height = 3.75, units = "in", res = 300, 
     compression = "lzw", type = "cairo")
draw_r_dist(); dev.off()


# --- 10.2 散点拟合图 ---
acc_mean  <- cor(y, mean_pred, use = "complete.obs")

draw_scatter_mean <- function() {
  par(mar = c(4, 4.5, 3, 1.5), family = "sans")
  
  plot(y, mean_pred, pch = 19, col = rgb(0, 0, 1, 0.6), cex = 1.2,
       xlab = "Observed Phenotype",
       ylab = "Predicted Phenotype",
       main = sprintf("GBLUP Predictions (Avg of %d reps)", n_rep),
       xlim = range(c(y, mean_pred)), ylim = range(c(y, mean_pred)),
       cex.main = 1.2, cex.lab = 1.2, cex.axis = 1.2) 
  
  abline(0, 1, col = "red", lwd = 2, lty = 2) 
  fit <- lm(mean_pred ~ y); abline(fit, col = "blue", lwd = 2) 
  
  legend("topleft", 
         legend = c(paste("Mean r =", round(acc_mean, 2)),
                    paste("CV r =", round(r_mean, 2))),
         bty = "n", cex = 1.0)
}

cairo_pdf(file.path(opt$outdir, "GBLUP_repeatedCV_scatter_mean.pdf"), width = 5, height = 3.75)
draw_scatter_mean(); dev.off()

tiff(file.path(opt$outdir, "GBLUP_repeatedCV_scatter_mean.tiff"), 
     width = 5, height = 3.75, units = "in", res = 300, 
     compression = "lzw", type = "cairo")
draw_scatter_mean(); dev.off()

cat(sprintf("  直方图与散点图(TIFF & PDF)已保存至: %s\n", opt$outdir))
cat("\n[全部完成]\n")