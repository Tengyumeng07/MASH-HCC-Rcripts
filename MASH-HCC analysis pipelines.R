
################################11 第十一部分 机器学习输入
#lasso + SVM-RFE + RF+xGBoost+boruta五种机器学习方法联合筛选


#-------------------------------------------------------------------------------------------
# LASSO进行26个基因筛选
# 加载所需包
library(glmnet)  # 用于Lasso回归分析

# 读取输入数据
expression_data <- read.csv("机器学习所用数据1.csv")
expression_data$X.1 <- NULL
expression_data$group <- NULL
#转换为行名
rownames(expression_data) <- expression_data$X
expression_data <- expression_data[, -1]
# 准备模型输入
feature_matrix <- as.matrix(expression_data)[,1:13]  # 选择前50个基因作为特征

# 读取样本分类信息
sample_info <- read.csv("分组.csv")

# 创建样本标签
sample_labels <- sample_info$group  # 替换为实际的列名
sample_labels <- as.factor(sample_labels)
#sample_labels <- gsub("(.*)\\_(.*)", "\\2", rownames(expression_data))  # 从行名提取样本标签

# 构建Lasso回归模型
lasso_model <- glmnet(feature_matrix, sample_labels, 
                      family = "binomial", alpha=1)  # alpha=1 表示Lasso回归

#------------------------------------------------------------------------------------------
# 图1: Lasso系数路径图
pdf(file="lasso系数路径图L1 norm.pdf", width=6, height=5.5)
plot(lasso_model)  # 展示系数随log(lambda)变化路径
dev.off()

#-----------------------------------------------------------------------------------------
# 交叉验证确定最优模型
set.seed(123)  # 设置随机种子保证结果可重复
cv_model <- cv.glmnet(feature_matrix, sample_labels, 
                      family="binomial", alpha=1, nfolds=10)  # 10折交叉验证
# 图2: 交叉验证误差曲线
pdf("lasso交叉验证误差曲线log(lambda) .pdf", width=6, height=5)
plot(cv_model)  # 展示交叉验证误差随惩罚强度变化
dev.off()

#----------------------------------------------------------------------------------------
# 提取最优模型系数
optimal_lambda <- cv_model$lambda.min # 1个标准误规则下的lambda
model_coef <- coef(cv_model, s=optimal_lambda)  # 提取最优lambda下的系数
# 筛选重要生物标志物
selected_features <- rownames(model_coef)[which(model_coef != 0)]  # 非零系数基因
selected_features <- selected_features[-1]  # 移除截距项(第一个元素)
# 准备特征重要性数据
feature_importance <- as.matrix(model_coef)[selected_features, ]  # 提取基因系数
sorted_idx <- order(abs(feature_importance), decreasing = FALSE)  # 按绝对值升序排序
sorted_importance <- feature_importance[sorted_idx]  # 排序后的系数
# 图3: 带方向的特征重要性
pdf("lasso特征基因相关系数排序.pdf", width=7, height=5)
par(mar = c(5, 6, 4, 2) + 0.1)  # 左侧值从默认的4-5增加到6
barplot(sorted_importance, horiz=TRUE, las=1,
        col=ifelse(sorted_importance > 0, "tomato", "steelblue"),  # 正负系数不同颜色
        xlab="Coefficient Value", 
        main="Biomarker Impact Direction")
dev.off()

#---------------------------------------------------------------------------------------
#特征基因重要排序
# 图4: 特征绝对重要性
pdf("lasso特征基因重要排序.pdf", width=7, height=5)
par(mar = c(5, 6, 4, 2) + 0.1)  # 左侧值从默认的4-5增加到6
barplot(abs(sorted_importance), horiz=TRUE, las=1,
        col = "tomato",  # 统一颜色
        xlab="Absolute Coefficient Value", 
        main="Gene Importance Ranking")
dev.off()
# 保存结果
write.table(data.frame(Biomarker=selected_features, 
                       Coefficient=feature_importance),
            "lasso筛选6个.txt", sep="\t", 
            quote=FALSE, row.names=FALSE)



#---------------------------------------------------------------------------------------------
#-------------------------------------------------------------------------------------------
## SVM-RFE
# 设置工作目录
# 加载必要的R包
library(limma)    
library(e1071)    
library(caret)    
library(ggplot2)  
library(pROC)     

# 加载自定义SVM-RFE函数
source("msvmRFE.R")
### 数据准备阶段 ---------------------------------------------------
# 读取基因表达数据文件
#expression_data <- data[,-length(colnames(data))]
# 获取样本分组信息
sample_groups <- sample_info$group
# 创建分析数据集
analysis_data <- data.frame(
  Group = factor(sample_groups),  
  expression_data  
)
### SVM-RFE特征选择 -----------------------------------------------
# 执行初始SVM-RFE
svmRFE(analysis_data, k = 10, halve.above = 50)
# 设置10折交叉验证
n_folds <- 10
num_samples <- nrow(analysis_data) 
# 创建分层交叉验证折叠
set.seed(123)  
fold_index <- rep(1:n_folds, length.out = num_samples)  
fold_index <- sample(fold_index)  
fold_list <- lapply(1:n_folds, function(x) which(fold_index == x))  
# 执行交叉验证
cv_results <- lapply(fold_list, function(test_indices) {
  svmRFE.wrap(test.fold = test_indices, 
              X = analysis_data, 
              k = 10, 
              halve.above = 50)
})
### 特征排序与结果输出 --------------------------------------------
# 获取特征重要性排序
feature_ranking <- WriteFeatures(cv_results, analysis_data, save = FALSE)
# 保存特征排序结果
write.table(feature_ranking, file = "SVM_Feature_Ranking.txt", sep = "\t",
            quote = FALSE, row.names = FALSE)
cat("SVM-RFE selected", nrow(feature_ranking), "features\n")
### 交叉验证性能评估 ---------------------------------------------
# 确定评估的特征数量范围
max_features <- ifelse(ncol(analysis_data) - 1 > 30, 30, ncol(analysis_data) - 1)
# 每完成10%输出一次进度
performance_list <- lapply(1:max_features, function(n_features) {
  if(n_features %% round(max_features/10) == 0) {
    cat(sprintf(">> 进度: %.0f%% [%s]\n", 
                100*n_features/max_features, 
                Sys.time()))
  }
  FeatSweep.wrap(n_features, cv_results, analysis_data)
})
# 提取误差率
error_rates <- sapply(performance_list, function(x) {
  if (is.null(x)) return(NA) else x$error
})
# 计算准确率
accuracy_rates <- 1 - error_rates
# 计算随机基线
baseline_error <- min(prop.table(table(analysis_data$Group)))
baseline_accuracy <- 1 - baseline_error
### 性能可视化 ----------------------------------------------------
# 图1: 交叉验证误差曲线
pdf("SVM-RFE交叉验证误差曲线.pdf", width = 7, height = 5)
PlotErrors(error_rates, no.info = baseline_error, 
           xlab = "Number of Features", ylab = "Classification Error Rate")
dev.off()
# 图2: 交叉验证准确率曲线
pdf("SVM-RFE交叉验证准确率曲线.pdf", width = 7, height = 5)
Plotaccuracy(accuracy_rates, no.info = baseline_accuracy, 
             xlab = "Number of Features", ylab = "Classification Accuracy")
dev.off()
# 图3: 特征数量与性能关系图
pdf("SVM-RFE特征数量与性能关系图.pdf", width = 8, height = 6)
plot(1:max_features, accuracy_rates, type = "b", col = "dodgerblue", lwd = 2,
     xlab = "Number of Features", ylab = "Performance Metric", 
     main = "SVM-RFE Feature Optimization",
     ylim = c(0, 1))
lines(1:max_features, error_rates, type = "b", col = "firebrick", lwd = 2)
abline(h = baseline_accuracy, col = "gray50", lty = 2)
abline(h = baseline_error, col = "gray50", lty = 2)
legend("topright", legend = c("Accuracy", "Error Rate", "Random Baseline"),
       col = c("dodgerblue", "firebrick", "gray50"), lwd = 2, lty = c(1, 1, 2))
dev.off()
# 图4: 特征重要性条形图
top_features <- head(feature_ranking, 30)
pdf("SVM-RFE特征重要性条形图.pdf", width = 10, height = 6)
ggplot(top_features, aes(x = reorder(FeatureName, AvgRank), 
                         y = AvgRank, fill = AvgRank)) +
  geom_bar(stat = "identity") +
  scale_fill_gradient(low = "gray80", high = "darkred") +
  coord_flip() +
  labs(title = "Top Features Selected by SVM-RFE", 
       x = "Gene Name", y = "Average Rank (Lower = More Important)") +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
dev.off()
# 确定最佳特征数量
optimal_feature_count <- which.min(error_rates)
selected_genes <- feature_ranking[1:optimal_feature_count, "FeatureName", drop = FALSE]
# 保存筛选的特征基因
write.table(selected_genes, file = "SVM-RFE筛选的基因.txt", sep = "\t", 
            quote = FALSE, row.names = FALSE, col.names = FALSE)



#---------------------------------------------------------------------------------------
#---------------------------------------------------------------------------------------
### RF随机森林
# 设置工作目录
# 加载必要包
library(randomForest)  # 随机森林算法
library(pROC)         # ROC曲线分析
library(ggplot2)       # 高级绘图
library(caret)         # 机器学习工具

### 随机森林模型构建 ----------------------------------------------
# 设置随机种子保证结果可复现
set.seed(123)  
# 构建随机森林模型
rf_model <- randomForest(
  Group ~ .,
  data = analysis_data,
  ntree = 500,               # 树的数量
  importance = TRUE,         # 计算特征重要性
  proximity = TRUE           # 计算样本相似度
)
# 图1: 随机森林误差率随树数量变化
pdf("RF随机森林误差率随树数量变化.pdf", width=6, height=5)
plot(rf_model, main="Random Forest Error Rate", lwd=2)
# 展示不同类别和总体误差随树数量增加的变化趋势
# 黑线: 总体误差
# 其他颜色线: 各类别误差
dev.off()
### 特征重要性分析 ------------------------------------------------
# 提取特征重要性
feature_importance <- importance(rf_model, type=1)  # 使用MeanDecreaseAccuracy
feature_importance <- as.data.frame(feature_importance)
feature_importance$Gene <- rownames(feature_importance)
# 按重要性排序
feature_importance <- feature_importance[order(-feature_importance$MeanDecreaseAccuracy), ]
selected_features <- feature_importance$Gene[feature_importance$MeanDecreaseAccuracy > 0]  # 筛选正贡献特征
# 图2: 特征重要性条形图（前30个基因）
top_features <- head(feature_importance, 30)
#top_features <- top_features %>%
#dplyr::filter(MeanDecreaseAccuracy >5)
pdf("RF特征重要性条形图.pdf", width=10, height=8)
ggplot(top_features, aes(x=reorder(Gene, MeanDecreaseAccuracy), 
                         y=MeanDecreaseAccuracy,
                         fill=MeanDecreaseAccuracy)) +
  geom_bar(stat="identity") +
  scale_fill_gradient(low="skyblue", high="firebrick") +
  coord_flip() +
  labs(title="Top 30 Features by Random Forest", 
       x="Gene", 
       y="Mean Decrease in Accuracy") +
  theme_minimal() +
  theme(legend.position="none",
        plot.title=element_text(hjust=0.5, size=14, face="bold"))
dev.off()
# 保存重要特征
write.table(top_features, "RF筛选基因.txt", 
            sep="\t", quote=FALSE, row.names=FALSE)







######3#boruta#######
library(tidyverse)
library(Boruta)
library(caret)


# 读取数据
expression_data <- read.csv("机器学习所用数据1.csv")

# 将第一列设为行名
rownames(expression_data) <- expression_data[, 1]

# 删除第一列
expression_data <- expression_data[, -1, drop = FALSE]

# 获取第二列的列名
second_col_name <- colnames(expression_data)[1]

# 提取第二列
second_col <- expression_data[, second_col_name, drop = FALSE]

# 删除第二列
expression_data <- expression_data[, -1, drop = FALSE]

# 将第二列添加到最后
expression_data <- cbind(expression_data, second_col)

# 查看处理后的数据
print(expression_data)

dat=expression_data
dat <- dat %>% mutate(across(where(is.character), as.factor))

set.seed(123)
boruta.train <- Boruta(group~., data = dat, doTrace =2, maxRuns =500)

final.boruta <-TentativeRoughFix(boruta.train)
boruta_gene <-data.frame(symbol = getSelectedAttributes(final.boruta, withTentative = T))
write.csv(boruta_gene, file ='boruta_gene.csv')


# boruta结果简单可视化（内置函数）
{
  plot(final.boruta, xlab="", xaxt="n")
  lz<-lapply(1:ncol(final.boruta$ImpHistory),function(i)
    final.boruta$ImpHistory[is.finite(final.boruta$ImpHistory[,i]),i])
  names(lz)<-colnames(final.boruta$ImpHistory)
  Labels<-sort(sapply(lz,median))
  axis(side=1,las=2,labels=names(Labels),
       at=1:ncol(final.boruta$ImpHistory), cex.axis=0.8)
}



#########xgboost###########
library(tidyverse)
library(Matrix)
library(xgboost)
library(ggplot2)


dat=expression_data
dat <- dat %>% mutate(across(where(is.character), as.factor))
# 将trainset的1-26列（自变量）转换为矩阵
traindata1<- data.matrix(dat[, -27])
# 利用Matrix函数，将sparse参数设置为TRUE，转化为稀疏矩阵
traindata2<- Matrix(traindata1, sparse = T)

# 将因变量转换为numeric类型，-1是为了从0开始计数
train_y<- as.numeric(dat[,27])-1

# 将自变量和因变量拼接为list
traindata<- list(data = traindata2, label = train_y)
dtrain<- xgb.DMatrix(data = traindata$data, label = traindata$label)
res.xgb <- xgboost(data = dtrain, max_depth =5, eta=0.3, objective='binary:logistic', nround =25)
xgb_importance<- xgb.importance(traindata2@Dimnames[[2]], model = res.xgb) ##特征重要度
## 结果
hub_gene<- xgb_importance[c(1:10), ]
hub_gene$Feature<- gsub('.','-',hub_gene$Feature,fixed = T )
write.csv(hub_gene,'01.hub_gene.csv')
write.csv(xgb_importance,'02.xgb_importance.csv')


# xgboost结果简单可视化（ggplot2函数）

ggplot(xgb_importance, aes(x = reorder(Feature, Gain), y = Gain, fill = Gain)) +
  geom_bar(stat = "identity") +
  scale_fill_gradient(low = "skyblue", high = "firebrick") +  # 使用渐变色
  coord_flip() +
  theme_bw() +
  ggtitle('XGBoost Feature Importance') +
  labs(x = "Gene", y = "Importance (Gain)") +
  theme(
    plot.title = element_text(size = 20, face = "bold"),
    axis.text = element_text(size = 12),
    axis.title = element_text(size = 14, face = "bold"),
    panel.grid.minor = element_blank()
  )


