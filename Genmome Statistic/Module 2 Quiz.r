library(jsonlite)
library(rafalib)
library(sva)
library(limma)
con =url("http://bowtie-bio.sourceforge.net/recount/ExpressionSets/montpick_eset.RData")
load(file=con)
close(con)
mp = montpick.eset
pdata=pData(mp)
edata=as.data.frame(exprs(mp))
fdata = fData(mp)




set.seed(1235)
kmeans_result <- kmeans(t(log2_edata), centers = 2)  # Transpose to cluster samples
dist_matrix <- dist(t(edata))
dist_matrix <- dist(t(log2_edata))  # Transpose to calculate distances between samples
hclust_result <- hclust(dist_matrix)
cutree_clusters <- cutree(hclust_result, k = 2)




con =url("http://bowtie-bio.sourceforge.net/recount/ExpressionSets/montpick_eset.RData")
load(file=con)
close(con)
mp = montpick.eset
pdata=pData(mp)
edata=as.data.frame(exprs(mp))
fdata = fData(mp)

#What percentage of variation is explained by the 1st principal component in the data set?

# Perform PCA on the expression data
pca_result <- prcomp(edata, center =TRUE, scale. =FALSE)

#Calculate proportion of variance explained by each PC
variance_explained <- summary(pca_result)$importance[2, ] * 100

#Percentage of variation explained by the 1st PC
#DO no transformations
first_PC_variation <- variance_explained[1]
print(first_PC_variation)
#0.89


#now perform the same analysis but applying log2(data+1) transformation
#Apply transformation 
log_trans_data <- log2(edata+1)

#Perform PCA on transformed data
pca_result2 <- prcomp(log_trans_data, center =TRUE, scale. =FALSE)

#Calculate the porportion of variance explained by each PC 
variance_explained2 <- summary(pca_result2)$importance[2, ] *100

#percentage of variation explained by the 1st PC
first_PC_explained2 <- variance_explained2[1]
print(first_PC_explained2)
#0.97


#perform the analysis applying log2(data+1) and subtract row means
# subtract row means
row_means <- rowMeans(log_trans_data)
centered_data <- sweep(log_trans_data, 1, row_means, "-")

pca_result3 <-prcomp(centered_data, center = FALSE, scale. =FALSE)
variance_explained3 <- summary(pca_result3)$importance[2, ]*100
first_PC_explained3 <- variance_explained3[1]
print(first_PC_explained3)
#0.35

#Perform the log2(data + 1) transform and subtract row means from the samples. Set the seed to 333 and use k-means to cluster the samples into two clusters. 
#set seed and perform k-mean to cluster into two clusters
set.seed(333)
kmeans_result <- kmeans(t(centered_data), centers= 2)
cluster_indicator <- kmeans_result$cluster


#Perform SVD to calculate the singular vectors.
svd_result <- svd(centered_data)


#What is the correlation between the first singular vector and the sample clustering indicator?
#Calculate correlation 
first_singular_vector <- svd_result$v[, 1]
correlation <-cor(first_singular_vector, cluster_indicator)
print(correlation)



#Perform the log2(data + 1) transform. Then fit a regression model to each sample using population as the outcome.
#Using transformed data,fit lm to each sample using population as the outcome
population <- pdata$population
log_trans_data_t = t(log_trans_data) # transpose log2 transoformed data frame
X <- model.matrix(~ population) 
residual_matrix <- matrix(0, nrow = nrow(log_trans_data_t), ncol = ncol(log_trans_data_t))
effects_matrix <- matrix(0, nrow = nrow(log_trans_data_t), ncol = ncol(log_trans_data_t))
coefficients_matrix <- matrix(0, nrow = nrow(log_trans_data_t), ncol = ncol(X))

for (i in 1:nrow(log_trans_data_t)) {
    fit <- lm.fit(x = X, y = log_trans_data_t[ , i])
    residual_matrix[ ,i] <- fit$residuals
    effects_matrix[ ,i] <- fit$effects
    coefficients_matrix[i, 1:length(fit$coefficients)] <- fit$coefficients
}
#What is the dimension of the residual matrix, the effects matrix and the coefficients matrix?
#Check the dimensions of each matrice
dim(residual_matrix)
dim(effects_matrix)
dim(coefficients_matrix)
#Residual matrix:  129 x 52580 
#Effects matrix: 129 x 52580
#Coefficients matrix: 2 x 52580 









con =url("http://bowtie-bio.sourceforge.net/recount/ExpressionSets/bodymap_eset.RData")
load(file=con)
close(con)
bm = bodymap.eset
edata2 = exprs(bm)
pdata_bm=pData(bm)

#Fit a linear model relating the first gene’s counts to the number of technical replicates, treating the number of replicates as a factor.
#Analyze the relationship between the first gene expression counts and the number of technical replicates
# Extract the first gene exp counts
first_gene_counts <- edata2[1, ]
#Extract the number of techinical replicates 
tech_rep <- as.factor(pdata_bm$num.tech.reps)
# Fit and summary a linear model
linear_mod <- lm(first_gene_counts ~ tech_rep)
summary(linear_mod)

#plot the data for this gene versus the covariate. 
plot.new()
plot(tech_rep, first_gene_counts,xlab = "Number of technical replicates",ylab = "First Gene expression counts")
abline(linear_mod, col ='blue')
#Can you think of why this model might not fit well?
#There are very few samples with more than 2 replicates so the estimates for those values will not be very good. 



#Fit a linear model relating he first gene’s counts to the age of the person and the sex of the samples.
#Extract age and sex info
age <- pdata_bm$age
sex <- as.factor(pdata_bm$gender)

#Fit linear model
linear_mod2 <- lm(first_gene_counts ~age+sex)
summary(linear_mod2)
#coef = -23.91



pdata_bm1 <-pdata_bm[!is.na(pdata_bm$age),]
edata3 <- edata2[, !is.na(pdata_bm$age)]
design_matrix <- model.matrix(~ pdata_bm1$age)

#Fit many regression models to the expression data where age is the outcome variable using the lmFit function from the limma package 
fit <- lmFit(edata3, design_matrix)

#What is the coefficient for age for the 1,000th gene?
cof_age <- fit$coefficients[1000, 'pdata_bm1$age']
print(cof_age)
#-27.61

#Make a plot of the data and fitted values for this gene.
fitted_values <- fit$fitted.values[1000, ]
plot.new()
plot(pdata_bm1$age, edata3[1000, ], 
     xlab = "Age", 
     ylab = "Expression (1,000th gene)", 
     main = "Expression vs Age (1,000th gene)")
points(pdata_bm1$age, fitted_values, col = "red", pch = 16)


con =url("http://bowtie-bio.sourceforge.net/recount/ExpressionSets/bodymap_eset.RData")
load(file=con)
close(con)
bm = bodymap.eset
edata = exprs(bm)
pdata_bm=pData(bm)

#Fit many regression models to the expression data where age is the outcome variable and tissue.type is an adjustment variable using the lmFit function from the limma package 
pdata_bm_clean <- pdata_bm[!is.na(pdata_bm$age), ]
edata_clean <- edata[, rownames(pdata_bm_clean)]

tissue <- model.matrix(~ pdata_bm$age+ factor(pdata_bm$tissue.type))
fit_tissue <- lmFit(edata_clean, tissue)
fit <- eBayes(fit_tissue)
#What is wrong with this model?
#tissue.type has 18 levels but there are only 16 data points per gene, so this model can't fit a unique solution.



#Why is it difficult to distinguish the study effect from the population effect in the Montgomery Pickrell dataset from ReCount? 
#The effects are difficult to distinguish because the study variable and population variable are perfectly correlated. 



#Set the seed using the command set.seed(33353) then estimate a single surrogate variable using the sva
#function after log2(data + 1) transforming the expression data, removing rows with rowMeans less than 1, 
#and treating age as the outcome

#Analysis using sva with transformed log2 edata, removed rows with rowmean<1. 
set.seed(33353)
log_trans_data3 = log2(edata3+ 1)
filtered <- log_trans_data3[rowMeans(log_trans_data3) >= 1,]

#subset to remove missing age values
pdata_bm <- pdata_bm[!is.na(pdata_bm$age), ]
filtered<- filtered[ ,!is.na(pdata_bm$age)]

mod <- model.matrix(~pdata_bm$age)
mod1 <- model.matrix(~ 1, data = pdata_bm)

sva_result <- sva(filtered, mod, mod1)
surrogate_variable <- sva_result$sv[, 1]
#What is the correlation between the estimated surrogate for batch and age? 
cor_with_age <- cor(surrogate_variable, pdata_bm$age)
#Correlation with age: 0.20
#More highly correlated with gender. 

cat("Average Effect Size:", avg_effect, "\n")
cat("Maximum Effect Size:", max_effect, "\n")
cat("Minimum Effect Size:", min_effect, "\n")