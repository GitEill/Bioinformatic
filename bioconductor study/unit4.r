#The yeastRNASeq experiment data package contains FASTQ files from an RNA seq experiment in yeast. 
if (!requireNamespace("yeastRNASeq", quietly = TRUE)) {
    BiocManager::install("yeastRNASeq")
}

library(yeastRNASeq)
library(ShortRead)
library(Biostrings)
fastqFilePath <- system.file("reads", "wt_1_f.fastq.gz", package = "yeastRNASeq")

#What fraction of reads in this file has an A nucleotide in the 5th base of the read?
read <- readFastq(fastqFilePath)
seq <- sread(read)
head(seq)

cm <-consensusMatrix(seq, as.prob=TRUE, baseOnly =TRUE)
cm["A", 5]
# 0.3638



# What is the average numeric quality value of the 5th base of these reads?
bq <- quality(read)
bq_matrix <- as(bq, "matrix")
mean(bq_matrix[ ,5])
#28.93346



#The leeBamViews experiment data package contains aligned BAM files from an RNA seq experiment in yeast.
if (!requireNamespace("leeBamViews", quietly = TRUE)) {
    BiocManager::install("leeBamViews")
}

library(leeBamViews)
library(Rsamtools)
library(GenomicAlignments)
bamFilePath <- system.file("bam", "isowt5_13e.bam", package="leeBamViews")
#These reads are short reads (36bp) and have been aligned to the genome using a standard aligner, ie. potential junctions have been ignored 
#(this makes some sense as yeast has very few junctions and the reads are very short).

#A read duplicated by position is a read where at least one more read shares the same position.

#We will focus on the interval from 800,000 to 801,000 on yeast chromosome 13.

#In this interval, how many reads are duplicated by position?
bamgr <- ScanBamParam(which=GRanges("Scchr13", IRanges(800000, 801000)), what=c("pos"))
bamread <-scanBam(bamFilePath, param =bamgr)
no_dup <-sum(table(bamread[[1]])<2)
tot_read <-sum(table(bamread[[1]]))
d_read <- tot_read -no_dup
d_read
# 129 
#Don't use sum(table(bamread[[1]]$pos)>1) because it gives the number of duplicated position instead.



#The package contains 8 BAM files in total, representing 8 different samples from 4 groups.
bpaths <- list.files(system.file("bam", package="leeBamViews"), pattern = "bam$", full=TRUE)

#An objective of the original paper was the discovery of novel transcribed regions in yeast. One such region is Scchr13:807762-808068.
#What is the average number of reads across the 8 samples falling in this interval?
gr <- GRanges("Scchr13", IRanges(start = c(807762), end =c(808068)))
count_function <- function(bamfile, region) {
    param <- ScanBamParam(which= region, what =c("pos"))
    aln <-scanBam(bamfile, param =param)
    length(aln[[1]]$pos)
}

count_8 <-sapply(bpaths, count_function, region = gr)
mean(count_8)
# 90.25



#An ExpressionSet with 18 samples is constructed, representing normalized data from an Affymetrix gene expression microarray. 
#The samples are divided into two groups given by the group variable.
#What is the average expression across samples in the control group for the “8149273” probeset
if (!requireNamespace("oligo", quietly = TRUE)) {
    BiocManager::install("oligo")
}
library(oligo)
library(GEOquery)
library(Biobase)

getGEOSuppFiles("GSE38792")  #It contains 18 samples introduced from the lecture
untar("GSE38792/GSE38792_RAW.tar", exdir ="GSE38792")
file.remove("GSE38792/GSE38792_RAW.tar")
cel <-list.files("GSE38792", full.names=TRUE)
eset <-read.celfiles(cel)

normData <-rma(eset) #without normalization, the expset is without rownames
pData(eset)
names <-sampleNames(eset)
name_id <-sub(".CEL.gz$", "", basename(names))
sampleNames(eset) <- name_id
pData(eset)$group <- ifelse(grepl("_OSA", name_id), "OSA", "Control")

expr_mat <- exprs(normData)
control_g <- which(pData(eset)$group =="Control")
exp_8149273 <- expr_mat["8149273", control_g]
mean(exp_8149273)
#7.02183


#Use the limma package to fit a two group comparison between the control group and the OSA group, 
#and borrow strength across the genes using eBayes(). Include all 18 samples in the model fit.
#What is the absolute value of the log foldchange (logFC) of the gene with the lowest P.value
if (!requireNamespace("limma", quietly = TRUE)) {
    BiocManager::install("limma")
}
library(limma)

expr_mat <- exprs(normData) #from question 5
gr <- pData(normData)$group

dm <- model.matrix(~0 +gr) #design matrix 
colnames(dm) <- levels(factor(gr)) 

fit <-lmFit(expr_mat, dm)

cm <- makeContrasts(OSACon = OSA-Control, levels = dm) #contrast matrix creation
fit <-contrasts.fit(fit, cm)
fit <-eBayes(fit)
lowest_p <-topTable(fit, number =1) #gene has the lowest p_value
abs(lowest_p)$logFC #absolute value of the log fold change of this gene
#0.7126484


#How many genes are differentially expressed between the two groups at an adj.P.Value cutoff of 0.05?
subset(topTable(fit), adj.P.Val <0.05)
# 0 


#An example 450k dataset is contained in the minfiData package. This dataset contains 6 samples; 3 cancer and 3 normals. 
#Cancer has been shown to be globally hypo-methylated (less methylated) compared to normal tissue of the same kind.
#Take the RGsetEx dataset in this package and preprocess it with the preprocessFunnorm function. For each sample, compute the average Beta value (percent methylation) across so-called OpenSea loci.
#What is the mean difference in beta values between the 3 normal samples and the 3 cancer samples, across OpenSea CpGs?
library(minfiData)
library(minfi)
data(RGsetEx)
normal_data <-preprocessFunnorm(RGsetEx)
Beta <- getBeta(normal_data)

anno <- getAnnotation(normal_data)
openSea<- which(anno$Relation_to_Island == "OpenSea")
beta_opensea <-Beta[openSea , ]
sample_group <-pData(normal_data)$Sample_Group #check the pData to define that groupA is normal while groupB is cancer.
beta_avg <- colMeans(beta_opensea)
normal_mean <- mean(beta_avg[sample_group == "GroupA"])
cancer_mean <- mean(beta_avg[sample_group == "GroupB"])
normal_mean-cancer_mean
#0.08863657


#The Caco2 cell line is a colon cancer cell line profiled by ENCODE.
#Obtain the narrowPeak DNase hyper sensitive sites computed by the analysis working group (AWG).
#How many of these DNase hypersensitive sites contain one or more CpGs on the 450k array?
library(AnnotationHub)
ah<-AnnotationHub()
ah<-subset(ah, species=="Homo sapiens")
ah<-ah[["AH22442"]]
gr_450k <-granges(normal_data) #normalied data from question 8
overlaps <-findOverlaps(ah,gr_450k) #match DNAse hypersensitive sites onto 450k array. 
length(unique(queryHits(overlaps)))
#40151



#The zebrafishRNASeq package contains summarized data from an RNA-seq experiment in zebrafish in the form of a data.frame called zfGenes. The experiment compared 3 control samples to 3 treatment samples.
#Each row is a transcript; the data.frame contains 92 rows with spikein transcripts; these have a rowname starting with “ERCC”. Exclude these rows from the analysis.
#Use DESeq2 to perform a differential expression analysis between control and treatment. Do not discard (filter) genes and use the padj results output as the p-value.
#How many features are differentially expressed between control and treatment (ie. padj <= 0.05?）
if (!requireNamespace("zebrafishRNASeq", quietly = TRUE)) {
    BiocManager::install("zebrafishRNASeq")
}
library(zebrafishRNASeq)
data(zfGenes)
head(zfGenes) #no assigned group
group <- factor(c("ctl", "ctl", "ctl", "trt", "trt", "trt"))

library(DESeq2)
colData <- data.frame(row.names=colnames(zfGenes), group)
DESeqdataset <- DESeqDataSetFromMatrix(countData=zfGenes, colData=colData, design = ~ group)
DESeqdataset <- DESeq(DESeqdataset)
result <-results(DESeqdataset)
sum(result$padj <= 0.05, na.rm=TRUE)
#117 It is not close to any of the options. It is possible that the current version of DESeq2 yields different results from older version. 
