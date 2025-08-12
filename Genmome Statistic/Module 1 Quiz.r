library(jsonlite)
library(rafalib)
library(sva)
library(limma)
library(DESeq2)

#Susan asks Joe for his data shared according to the data sharing plan discussed in the lectures. Which of the following are reasons the study may be reproducible, but not replicable?
#The code and data were too expensive to collect a second time, but the analysis can be exactly reproduced.



```{r setup, eval=FALSE}
knitr::opts_chunk$set(cache=TRUE)

```{r }
x = rnorm(10)
plot(x,pch=19,col="dodgerblue")
```
```{r }
y = rbinom(20,size=1,prob=0.5)
table(y)
```
#The plot and table are random the first time you knit the document. 
#They are identical the second time you knit the document. After removing the folders test_cache and test_files they generate new random versions.



library(Biobase)
library(GenomicRanges)
data(sample.ExpressionSet, package = "Biobase")
se = makeSummarizedExperimentFromExpressionSet(sample.ExpressionSet)
#Look up the help files for summarizedExperiment with the code ?summarizedExperiment?
#How do you access the genomic data for this object? How do you access the phenotype table? 
#How do you access the feature data? What is the unique additional information provided by rowRanges(se)?

#Get the genomic table with assay(se), get the phenotype table with colData(se), get the feature data with 
#rowRanges(se). rowRanges(se) gives information on the genomic location and structure of the measured features.



#Suppose that you have measured ChIP-Seq data from 10 healthy individuals and 10 metastatic cancer patients. 
#For each individual you split the sample into two identical sub-samples and perform the ChIP-Seq experiment on each sub-sample. 
#How can you measure (a) biological variability, (b) technical variability and (c) phenotype variability.

#(a) By looking at variation across samples from 10 different individuals with cancer 
#(b) By looking at variability between the measurements on the two sub-samples from the same sample and 
#(c) by comparing the average measurements on the healthy individuals to the measurements on the individuals with cancer. 



con =url("http://bowtie-bio.sourceforge.net/recount/ExpressionSets/bodymap_eset.RData")
load(file=con)
close(con)
bm = bodymap.eset
edata = exprs(bm)

#make a heatmap of the 500 most highly expressed genes (as defined by total count), without re-ordering due to clustering
row_sums = rowSums(edata)
edata = edata[order(-row_sums),]
index = 1:500
heatmap(edata[index,],Rowv=NA,Colv=NA)
#Are the highly expressed samples next to each other in sample order?
# Yes

#Make an MA-plot of the first sample versus the second sample using the log2 transform 
#(hint: you may have to add 1 first) and the rlog from the DESeq2 package.

#How are the two MA-plots different? Which kind of genes appear most different in each plot?
#The plots look pretty similar, but there are two strong diagonal stripes 
#(corresponding to the zero count genes) in the log2. In both cases, 
#the genes in the middle of the expression distribution show the biggest differences, but the low abundance genes seem to show smaller differences with the rlog.



con =url("http://bowtie-bio.sourceforge.net/recount/ExpressionSets/montpick_eset.RData")
load(file=con)
close(con)
mp = montpick.eset
pdata=pData(mp)
edata=as.data.frame(exprs(mp))
fdata = fData(mp)

#Cluster the data with no changes to the data
dist_matrix <- dist(t(edata))  # Compute distance matrix
hc_original <- hclust(dist_matrix, method = "average")  
plot(hc_original, main = "Hierarchical Clustering (No Changes)")

#Cluster the filter genes with row means<100
edata_filtered <- edata[rowMeans(edata) >= 100, ]
dist_matrix_filtered <- dist(t(edata_filtered))
hc_filtered <- hclust(dist_matrix_filtered, method = "average")
plot(hc_filtered, main = "Hierarchical Clustering (Filtered Genes)")

#Apply Log2 transformation without filtering
edata_log2 <- log2(edata + 1)  # Apply log2 transform
dist_matrix_log2 <- dist(t(edata_log2))
hc_log2 <- hclust(dist_matrix_log2, method = "average")
plot(hc_log2, main = "Hierarchical Clustering (Log2 Transformed)")
#Clustering with or without filtering is about the same. 
#Clustering after the log2 transform shows better clustering with respect to the study variable. 
#The likely reason is that the highly skewed distribution doesn't match the Euclidean distance metric being used in the clustering example.



#Cluster the samples using k-means clustering after applying the log2 transform (be sure to add 1).
#Set a seed for reproducible results (use set.seed(1235).
set.seed(1235)

#if you choose two clusters, do you get the same two clusters as you get if you use the 
#cutree function to cluster the samples into two groups?
kmeans_result <- kmeans(t(log2_edata), centers = 2)  # Transpose to cluster samples
dist_matrix <- dist(t(edata))
dist_matrix <- dist(t(log2_edata))  # Transpose to calculate distances between samples
hclust_result <- hclust(dist_matrix)
cutree_clusters <- cutree(hclust_result, k = 2)
#Which cluster matches most closely to the study labels?

#They produce different answers, with hierarchical clustering giving a much more unbalanced clustering. The k-means clustering matches study better. 


