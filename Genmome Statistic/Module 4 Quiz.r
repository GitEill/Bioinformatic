library(goseq)
supportedGenomes()
library(Biobase)
library(limma)
library(org.Mm.eg.db)
con =url("http://bowtie-bio.sourceforge.net/recount/ExpressionSets/bottomly_eset.RData")
load(file=con)
close(con)
bot = bottomly.eset
pdata_bot=pData(bot)
fdata_bot = featureData(bot)
edata = exprs(bot)
fdata_bot = fdata_bot[rowMeans(edata) > 5]
edata = edata[rowMeans(edata) > 5, ]
edata = log2(edata+1)

#perform a differential expression analysis using limma
#with only the strain variable as an outcome. 
mod <- model.matrix(~ pdata_bot$strain)
fit <-lmFit(edata, mod)
fit <- eBayes(fit)
result <- topTable(fit, number = dim(edata)[1], p.value = 0.05 , adjust.method ='BH', sort.by ='none')

#How many genes are differentially expressed at the 5% FDR level using Benjamini-Hochberg correction? 
#What is the gene identifier of the first gene differentially expressed at this level ?
result[1,]
dim(result)

#Use the nullp and goseq functions in the goseq package to perform a gene ontology analysis. 
gene <- topTable(fit, number = dim(edata)[1], adjust ='BH')
gene_list <- as.integer(gene$adj.P.Val<0.05)
names(gene_list) <- rownames(gene)
not_na <- !is.na(gene_list)
gene_list <-gene_list[not_na]
pwf <-nullp(gene_list, 'mm9', 'ensGene')
go_result <-goseq(pwf, 'mm9', 'ensGene')

# What is the top category that comes up as over represented? 
Go_top <- go_result[ordered(go_result$over_represented_pvalue),]
Go_top[1:10,1][1]

#Look up the GO category that was the top category from the previous question. 
#What is the name of the category? 
library(GO.db)
Term('GO:0004888')


#perform a differential expression analysis using 
#limm and treating strain as the outcome but adjusting for lane as a factor. 
mod2 <-model.matrix(~pdata_bot$strain+ as.factor(pdata_bot$lane.number))
fit2 <-lmFit(edata, mod2)
fit2 <- eBayes(fit2)

#find genes significant at the 5% FDR rate using the Benjamini Hochberg correction
gose
gene2 <-topTable(fit2, number = dim(edata)[1] , adjust.method ='BH', sort.by='none')
gene_list2 <- as.integer(gene2$adj.P.Val<0.05)
names(gene_list2) <- rownames(gene2)
not_na <- !is.na(gene_list2)
gene_list2 <-gene_list2[not_na]

# perform the gene set analysis with goseq
pwf2 <-nullp(gene_list2, 'mm9', 'ensGene')
go_result2 <-goseq(pwf2, 'mm9', 'ensGene')
Go_top2 <- go_result2[ordered(go_result2$over_represented_pvalue),]

#How many of the top 10 overrepresented categories are the same for the adjusted and unadjusted analysis?
top_GO1 <-head(Go_top)[1:10,]
top_GO2 <-head(Go_top2)[1:10,]
intersect(na.omit(top_GO1$category), na.omit(top_GO2$category))

