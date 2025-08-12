library(snpStats)
library(broom)
data(for.exercise)
use <- seq(1, ncol(snps.10), 10)
sub.10 <- snps.10[,use]
snpdata = sub.10@.Data
status = subject.support$cc

#Fit a linear model
snpdata_numeric <- apply(snpdata, 2, as.numeric)
snpdata_numeric[is.na(snpdata_numeric)] <- 0
lm_fit <- lm(status ~ snpdata_numeric[,3])
summary(lm_fit)
#Fit a logistic regression model
glm_fit <- glm(status ~snpdata_numeric[,3], family =binomial)
summary(glm_fit)
#Linear Model = -0.04
#Logistic Model = -0.16
#Both models are fit on the additive scale. So in the linear model case, 
#the coefficient is the decrease in probability associated with each additional copy of the minor allele. 
#In the logistic regression case, it is the decrease in the log odds ratio associated with each additional copy of the minor allele. 


#In the previous question why might the choice of logistic regression be better than the choice of linear regression?
#If you included more variables it would be possible to get negative estimates for the probability of being a case from the linear model, but this would be prevented with the logistic regression model. 






#Fit a logistic regression model on a recessive and additive scale for the 10th SNP.
snp_recessive <- -ifelse(snpdata_numeric[ ,10] == 2, 1, 0)
snp_additive <- snpdata_numeric[,10]

glm_recessive <- glm(status ~ snp_recessive, family  = binomial)
glm_additive <- glm(status~ snp_additive, family = binomial)

summary(snp_recessive)
summary(snp_additive)

fit_rec <- fitted(glm_recessive)
fit_add <- fitted(glm_additive)

table_rec <- table(Fitted = round(fit_rec, 2), Status = status)
table_add <- table(Fitted = round(fit_add, 2), Status =status)

print(table_rec)
print(table_add)
AIC(glm_recessive, glm_additive)

#Does one model fit better than the other?
#No, in all cases, the fitted values are near 0.5 and there are about an equal number of cases and controls in each group. 
#This is true regardless of whether you fit a recessive or additive model. 



#Fit an additive logistic regression model to each SNP. 
#What is the average effect size? What is the max? What is the minimum?
results = rep(NA, dim(snpdata)[2])
for (i in 1:ncol(snpdata)){
  snpdata_i = as.numeric(snpdata[,i])
  snpdata_i[snpdata_i == 0] = NA
  glm_i = glm(status ~ snpdata_i, family = "binomial")
  results[i] = tidy(glm_i)$statistic[2]
}
mean(results)
max(results)
min(results)
#Average effect size =  0.007, minimum = -4.25, maximum = 3.90



#Fit an additive logistic regression model to each SNP and square the coefficients. 
result_coff_sqaure = results^2

#What is the correlation with the results from using snp.rhs.tests and chi.squared? 
chi_square_results <- snp.rhs.tests(status~1, snp.data =sub.10)
cor(result_coff_sqaure, chi.squared(chi_square_results))

# > 0.99.
#Why does this make sense?
#They are both testing for the same association using the same additive regression model on the logistic scale but using slightly different tests. 




con =url("http://bowtie-bio.sourceforge.net/recount/ExpressionSets/montpick_eset.RData")
load(file=con)
close(con)
mp = montpick.eset
pdata=pData(mp)
edata=as.data.frame(exprs(mp))
fdata = fData(mp)

library(devtools)
library(Biobase)
library(limma)
library(edge)
library(genefilter)

#Do the log2(data + 1) transform and fit calculate F-statistics for the difference 
#between studies/populations using genefilter:rowFtests and using genefilter:rowttests.
edata <- log2(as.matrix(edata)+1)
tstats_obj <-rowttests(edata, as.factor(pdata$population))
tidy(tstats_obj)

fstats_obj <- rowFtests(edata, as.factor(pdata$population))
tidy(fstats_obj)
#You get the same p-value but different statistics. This is because the F-statistic and t-statistic test the same thing when doing a two group test and one is a transform of the other. 




con =url("http://bowtie-bio.sourceforge.net/recount/ExpressionSets/montpick_eset.RData")
load(file=con)
close(con)
mp = montpick.eset
pdata=pData(mp)
edata=as.data.frame(exprs(mp))
edata = edata[rowMeans(edata) > 100,]
fdata = fData(mp)

library(DESeq2)

#First test for differences between the studies using the DESeq2 package using the DESeq function. 
deseq_test <-DESeqDataSetFromMatrix(edata, pdata, ~study)
glm_de <- DESeq(deseq_test)
result_de <- results(glm_de)

#do the log2(data + 1) transform and do the test for differences between studies using the 
#limma package and the lmFit, ebayes and topTable functions.
edata <- log2(as.matrix(edata)+1)
mod <-model.matrix(~as.factor(pdata$study))
fit_lim <- lmFit(edata, mod)
eb_lim <-eBayes(fit_lim)
top = topTable(eb_lim, number=dim(edata)[1], sort.by ='none')

#What is the correlation in the statistics between the two analyses?
cor(result_de$stat, top$t)
#0.93

#Are there more differences for the large statistics or the small statistics?
y= cbind(result_de$stat, top$t)
limma::plotMA(y)
#There are more differences for the small statisitics 

#Apply the Benjamni-Hochberg correction to the P-values from the two previous analyses. 
#How many results are statistically significant at an FDR of 0.05 in each analysis? 
fp_bh <- p.adjust(result_de$pvalue, method = "BH")
sum(fp_bh <0.05)
fp_bh2 <- p.adjust(top$P.Value, method ='BH')
sum(fp_bh2< 0.05)
#DESeq = 1995 significant; 
#limma = 2807 significant

#Is the number of significant differences surprising for the analysis comparing studies? Why or why not? 
#Yes and no. It is surprising because there is a large fraction of the genes that are significantly different, but it isn't that surprising because we would expect that when comparing measurements from very different batches. 






