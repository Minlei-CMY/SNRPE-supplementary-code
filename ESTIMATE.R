##获取和加载TCGA数据----
# 方法1：从TCGAbiolinks包获取
if (!require(TCGAbiolinks)) BiocManager::install("TCGAbiolinks")
library(TCGAbiolinks)

# 查询和下载表达数据（以BRCA为例）
query <- GDCquery(project = "TCGA-UCEC",
                  data.category = "Transcriptome Profiling",
                  data.type = "Gene Expression Quantification",
                  workflow.type = "STAR - Counts")

GDCdownload(query)
data <- GDCprepare(query)

##数据预处理----
# 提取表达矩阵（转换为TPM或FPKM）
expr_matrix <- assay(data)  # 原始counts

# 转换为TPM（如果需要）
library(EDASeq)
tpm_matrix <- countToTpm(expr_matrix, geneLength)

# 或者使用DESeq2进行标准化
library(DESeq2)
dds <- DESeqDataSetFromMatrix(countData = expr_matrix,
                              colData = colData(data),
                              design = ~1)
dds <- estimateSizeFactors(dds)
normalized_counts <- counts(dds, normalized = TRUE)

# 基因ID转换（Ensembl ID转Gene Symbol）
library(org.Hs.eg.db)
library(AnnotationDbi)
rownames(normalized_counts) <- mapIds(org.Hs.eg.db,
                                      keys = rownames(normalized_counts),
                                      column = "SYMBOL",
                                      keytype = "ENSEMBL")

##读取表达矩阵文件【已下载TCGA表达矩阵数据】----
# 安装并加载data.table包
if (!require(data.table)) install.packages("data.table")
library(data.table)

# 使用data.table读取
fpkm_dt <- fread("TCGA_FPKM_exp2.csv")
fpkm_matrix <- as.matrix(fpkm_dt[, -1])  # 去掉第一列（基因名）
rownames(fpkm_matrix) <- fpkm_dt[[1]]    # 设置行名为基因名

print(dim(fpkm_matrix))
print(fpkm_matrix[1:4, 1:4])

###数据预处理与清洗----
# 数据清理函数
clean_fpkm_matrix <- function(fpkm_matrix) {
  
  cat("正在进行数据清理...\n")
  
  # 1. 移除全为零或全为NA的行（基因）
  row_sums <- rowSums(fpkm_matrix, na.rm = TRUE)
  zero_rows <- row_sums == 0
  cat("移除全为零的基因:", sum(zero_rows), "\n")
  fpkm_clean <- fpkm_matrix[!zero_rows, ]
  
  # 2. 检查并处理缺失值
  na_count <- sum(is.na(fpkm_clean))
  if(na_count > 0) {
    cat("发现缺失值:", na_count, "\n")
    # 可以选择用0或行均值填充，或者直接移除
    # fpkm_clean[is.na(fpkm_clean)] <- 0
  }
  
  # 3. 检查SNRPE基因是否存在
  if("SNRPE" %in% rownames(fpkm_clean)) {
    cat("找到SNRPE基因\n")
  } else {
    cat("警告：未找到SNRPE基因，检查以下可能的基因名:\n")
    possible_names <- grep("SNRPE", rownames(fpkm_clean), value = TRUE, ignore.case = TRUE)
    if(length(possible_names) > 0) {
      print(possible_names)
    } else {
      cat("未找到任何包含SNRPE的基因名\n")
    }
  }
  
  # 4. 对数据取log2(FPKM + 1)转换（可选，用于某些分析）
  # fpkm_log <- log2(fpkm_clean + 1)
  
  cat("清理后维度:", dim(fpkm_clean), "\n")
  
  return(fpkm_clean)
}

# 清理数据
fpkm_clean <- clean_fpkm_matrix(fpkm_matrix)

##根据SNRPE表达量进行分组（仅肿瘤样本）----
#完整的肿瘤样本筛选和分析流程
# 1. 检查样本名称
sample_names <- colnames(fpkm_clean)
cat("样本总数:", length(sample_names), "\n")
## 识别和筛选肿瘤样本,定义identify_tumor_samples函数
identify_tumor_samples <- function(sample_names) {
  # 提取样本ID的第14-15位（TCGA样本命名规则）
  sample_type <- substr(sample_names, 14, 15)
  
  # 定义肿瘤样本代码
  # 01-09: 各种类型的肿瘤样本
  # 11-19: 正常组织样本
  tumor_codes <- c("01", "02", "03", "04", "05", "06", "07", "08", "09")
  normal_codes <- c("11", "12", "13", "14", "15", "16", "17", "18", "19")
  
  # 识别肿瘤样本
  is_tumor <- sample_type %in% tumor_codes
  is_normal <- sample_type %in% normal_codes
  
  cat("样本类型统计:\n")
  cat("肿瘤样本:", sum(is_tumor), "\n")
  cat("正常样本:", sum(is_normal), "\n")
  cat("其他样本:", sum(!is_tumor & !is_normal), "\n")
  
  # 打印样本类型分布
  cat("\n样本类型详细分布:\n")
  print(table(sample_type))
  
  # 返回肿瘤样本的索引
  return(is_tumor)
}

# 2. 如果样本名称是标准TCGA格式（长度>=15）
if(all(nchar(sample_names) >= 15)) {
  cat("检测到标准TCGA样本名称格式\n")
  
  # 运行肿瘤样本识别
  tumor_samples <- identify_tumor_samples(sample_names)
  
  # 筛选肿瘤样本
  fpkm_tumor <- fpkm_clean[, tumor_samples]
  
  cat("筛选后肿瘤样本表达矩阵维度:", dim(fpkm_tumor), "\n")
  
} else {
  cat("样本名称不是标准TCGA格式，需要使用其他方法识别肿瘤样本\n")
  
  # 方法1：通过关键词识别
  tumor_keywords <- c("tumor", "tumour", "cancer", "primary", "01A", "02A")
  normal_keywords <- c("normal", "control", "11A", "11B")
  
  is_tumor <- grepl(paste(tumor_keywords, collapse = "|"), sample_names, ignore.case = TRUE)
  is_normal <- grepl(paste(normal_keywords, collapse = "|"), sample_names, ignore.case = TRUE)
  
  cat("通过关键词识别:\n")
  cat("可能为肿瘤样本:", sum(is_tumor), "\n")
  cat("可能为正常样本:", sum(is_normal), "\n")
  cat("未知类型样本:", sum(!is_tumor & !is_normal), "\n")
  
  # 如果能够明确识别肿瘤样本，则进行筛选
  if(sum(is_tumor) > 0) {
    fpkm_tumor <- fpkm_clean[, is_tumor]
    cat("使用关键词筛选后的肿瘤样本表达矩阵维度:", dim(fpkm_tumor), "\n")
  } else {
    cat("无法明确识别肿瘤样本，将使用所有样本进行分析\n")
    fpkm_tumor <- fpkm_clean
  }
}

# 3. 确保至少有一定数量的肿瘤样本
if(ncol(fpkm_tumor) < 10) {
  cat("警告：肿瘤样本数量较少（", ncol(fpkm_tumor), "），建议检查样本标识\n")
  cat("将使用所有样本继续分析\n")
  fpkm_tumor <- fpkm_clean
}

## 使用筛选后的肿瘤样本进行ESTIMATE分析 ----
fpkm_tumor=t(fpkm_tumor)
# 根据SNRPE表达量分组（使用肿瘤样本） 行名为基因，列名为样本
if("SNRPE" %in% rownames(fpkm_tumor)) {
  snrpe_expression <- fpkm_tumor["SNRPE", ]
  
  snrpe_median <- median(snrpe_expression, na.rm = TRUE)
  group_list <- ifelse(snrpe_expression >= snrpe_median, "SNRPE_high", "SNRPE_low")
  group_list <- factor(group_list, levels = c("SNRPE_low", "SNRPE_high"))
  
  group_info <- data.frame(
    Sample = colnames(fpkm_tumor),
    Group = group_list,
    SNRPE_expression = snrpe_expression
  )
  
  cat("肿瘤样本分组完成:\n")
  print(table(group_list))
  
} else {
  stop("在肿瘤样本中未找到SNRPE基因")
}
# 安装并加载 IOBR 包
library(IOBR)

# ESTIMATE分析
estimate_results <- deconvo_estimate(eset = fpkm_tumor, platform = "affymetrix")

# 添加分组信息
estimate_results$Group <- group_info$Group[match(estimate_results$ID, group_info$Sample)]
estimate_results$SNRPE_expression <- group_info$SNRPE_expression[match(estimate_results$ID, group_info$Sample)]

# 计算肿瘤纯度
estimate_results$TumorPurity <- cos(0.6049872018 + 0.0001467884 * estimate_results$ESTIMATEScore)

# 保存结果，注明使用的样本类型
output_file <- ifelse(exists("tumor_samples") && sum(tumor_samples) > 0, 
                      "TCGA_SNRPE_ESTIMATE_results_TUMOR_ONLY.csv",
                      "TCGA_SNRPE_ESTIMATE_results_ALL_SAMPLES.csv")

write.csv(estimate_results, output_file, row.names = TRUE)
cat("ESTIMATE结果已保存为:", output_file, "\n")

##Violin plot----
library(ggstatsplot)
library(ggplot2)
library(patchwork) # 用于组合多个图形
res=estimate_results
#StromalScore
p1 <- ggbetweenstats(
  data = res,  
  x = Group,  
  y = StromalScore_estimate,
  title = "Stromal Score",
  xlab = "Group",
  ylab = "Stromal Score",
  package = "ggsci",
  palette = "category20_d3"
)

#ImmuneScore
p2 <- ggbetweenstats(
  data = res,  
  x = Group,  
  y = ImmuneScore_estimate,
  title = "Immune Score",
  xlab = "Group", 
  ylab = "Immune Score",
  package = "ggsci",
  palette = "category20_d3"
)

#ESTIMATEScore
p3 <- ggbetweenstats(
  data = res,  
  x = Group,  
  y = ESTIMATEScore_estimate,
  title = "ESTIMATE Score",
  xlab = "Group",
  ylab = "ESTIMATE Score", 
  package = "ggsci",
  palette = "category20_d3"
)

#TumorPurity
p4 <- ggbetweenstats(
  data = res,  
  x = Group,  
  y = TumorPurity_estimate,
  title = "Tumor Purity",
  xlab = "Group",
  ylab = "Tumor Purity",
  package = "ggsci", 
  palette = "category20_d3"
)
