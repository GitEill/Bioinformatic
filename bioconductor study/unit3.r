# Load the ALL package and dataset
if (!requireNamespace("ALL", quietly = TRUE)) {
    BiocManager::install("ALL")
}
library(ALL)
data(ALL)



#Question: What is the mean expression across all features for sample 5 in the ALL dataset (from the ALL package)?
# Extract the expression matrix
exprs_mat <- exprs(ALL)

# Calculate the mean expression for sample 5
mean_sample5 <- mean(exprs_mat[, 5], na.rm = TRUE)
mean_sample5
# 5.629627




#We will use the biomaRt package to annotate an Affymetrix microarray. 
#We want our results in the hg19 build of the human genome and we therefore need to connect to Ensembl 75 which is the latest release on this genome version. 
#How to connect to older versions of Ensembl is described in the biomaRt package vignette; it can be achived with the command 
#mart <- useMart(host='feb2014.archive.ensembl.org', biomart = "ENSEMBL_MART_ENSEMBL")

#Question: Using this version of Ensembl, annotate each feature of the ALL dataset with the Ensembl gene id. How many probesets (features) are annotated with more than one Ensembl gene id?
if (!requireNamespace("biomaRt", quietly = TRUE)) {
    BiocManager::install("biomaRt")
}
library(biomaRt)
# Connect to Ensembl 75
mart <- useMart(host='https://feb2014.archive.ensembl.org', biomart = "ENSEMBL_MART_ENSEMBL")
ensembl <- useDataset("hsapiens_gene_ensembl", mart = mart)
# Get the Ensembl gene IDs for the ALL dataset features
all_features <- rownames(exprs_mat)
ALL@annotations
# ALL dataset is base on Affymetrix HG-U95Av2 microarray, the attributes is "affy_hg_u95av2"
attributes <- c( "affy_hg_u95av2", "ensembl_gene_id", "description", "chromosome_name")
annotated_features <- getBM(attributes = attributes, 
                             filters = "affy_hg_u95av2", 
                             values = all_features, 
                             mart = ensembl)
# Count the number of probesets annotated with more than one Ensembl gene id
multi_ensembl <- table(annotated_features$affy_hg_u95av2)
sum(multi_ensembl > 1)
#1045




#Question: How many probesets (Affymetrix IDs) are annotated with one or more genes on the autosomes (chromosomes 1 to 22).
autosome_chromosomes <- as.character(1:22)
autosome <- subset(annotated_features, chromosome_name %in% autosome_chromosomes)
length(unique(autosome$affy_hg_u95av2))
# 11016






#Use the MsetEx dataset from the minfiData package. Part of this question is to use the help system to figure out how to address the question.
#Question: What is the mean value of the Methylation channel across the features for sample “5723646052_R04C01”?
if (!requireNamespace("minfiData", quietly = TRUE)) {
    BiocManager::install("minfiData")
}
library(minfiData)
data(MsetEx)
methylation <- getMeth(MsetEx)
# Get the sample name
sample_methylation <- methylation[, '5723646052_R04C01']
# Calculate the mean value of the Methylation channel
mean_methylation <- mean(sample_methylation, na.rm = TRUE)
mean_methylation
#7728.227




#Question: Access the processed data from NCBI GEO Accession number GSE788. What is the mean expression level of sample GSM9024?
if (!requireNamespace("GEOquery", quietly = TRUE)) {
    BiocManager::install("GEOquery")
}
library(GEOquery)
GEOq <- getGEO("GSE788")
GSEdata <- GEOq[[1]]
GSM9024 <- GSEdata[, "GSM9024"]
GSM9024_mean <- mean(exprs(GSM9024), na.rm = TRUE)
GSM9024_mean
# 756.432




#We are using the airway dataset from the airway package.

#Question: What is the average of the average length across the samples in the expriment?
if (!requireNamespace("airway", quietly = TRUE)) {
    BiocManager::install("airway")
}
library(airway)
data(airway)

avglength_airway <- mean(airway$avgLength, na.rm = TRUE)
avglength_airway
# 113.75




#We are using the airway dataset from the airway package. The features in this dataset are Ensembl genes.

#Question: What is the number of Ensembl genes which have a count of 1 read or more in sample SRR1039512?
data(airway)
airway_sample <- airway[ , "SRR1039512"]
count_genes <- sum(assay(airway_sample) > 0)
count_genes
#25699




#Question: The airway dataset contains more than 64k features. 
#How many of these features overlaps with transcripts on the autosomes (chromosomes 1-22) as represented by the TxDb.Hsapiens.UCSC.hg19.knownGene package?

#Clarification: A feature has to overlap the actual transcript, not the intron of a transcript.
#So you will need to make sure that the transcript representation does not contain introns.
library(TxDb.Hsapiens.UCSC.hg19.knownGene)
txdb <- TxDb.Hsapiens.UCSC.hg19.knownGene
transcripts_txdb <- transcripts(txdb)
exons <- exons(txdb)
autosome <- paste0("chr", 1:22)
df <- data.frame(seqnames = autosome)
exons <- keepSeqlevels(exons, autosome, pruning.mode="coarse")
ncbiStyleLevels <- mapSeqlevels(seqlevels(exons), "NCBI")
exons <- renameSeqlevels(exons, ncbiStyleLevels)
subset <- subsetByOverlaps(airway, exons)
subset
# dim 26276 8 




#The expression measures of the airway dataset are the number of reads mapping to each feature. 
#In the previous question we have established that many of these features do not overlap autosomal transcripts from the TxDb.Hsapiens.UCSC.hg19.knownGene. 
#But how many reads map to features which overlaps these transcripts?

#Question: For sample SRR1039508, how big a percentage (expressed as a number between 0 and 1) of the total reads in the airway dataset for that sample, 
#are part of a feature which overlaps an autosomal TxDb.Hsapiens.UCSC.hg19.knownGene transcript?
airway_sample <- airway[ , "SRR1039508"]
exons <- exons(txdb)
autosome <- paste0("chr", 1:22)
exons <- keepSeqlevels(exons, autosome, pruning.mode="coarse")
ncbiStyleLevels <- mapSeqlevels(seqlevels(exons), "NCBI")
exons <- renameSeqlevels(exons, ncbiStyleLevels)
sample_overlap <- subsetByOverlaps(airway_sample, exons)
total_reads <- sum(assay(airway_sample, "counts"))
sub_count <-sum(assay(sample_overlap, "counts"))
percentage <- sub_count / total_reads
percentage
# 0.9004193





#Consider sample SRR1039508 and only consider features which overlap autosomal transcripts from TxDb.Hsapiens.UCSC.hg19.knownGene. 
#We should be able to very roughly divide these transcripts into expressed and non expressed transcript. 
#Expressed transcripts should be marked by H3K4me3 at their promoter. The airway dataset have assayed “airway smooth muscle cells”. 
#In the Roadmap Epigenomics data set, the E096 is supposed to be “lung”. Obtain the H3K4me3 narrowPeaks from the E096 sample using the AnnotationHub package.

#Question: What is the median number of counts per feature (for sample SRR1039508) containing a H3K4me narrowPeak in their promoter (only features which overlap autosomal transcripts from TxDb.Hsapiens.UCSC.hg19.knownGene are considered)?
if (!requireNamespace("AnnotationHub", quietly = TRUE)) {
    BiocManager::install("AnnotationHub")
}
library(AnnotationHub)
ah <- AnnotationHub()
E096 <- query(ah, c("E096", "narrowPeak"))[["AH30596"]]
E096 <- keepSeqlevels(E096, autosome, pruning.mode = "coarse")
E096 <- renameSeqlevels(E096, ncbiStyleLevels) #narrowpeak data with NCBI labels

sample_overlap_gr <- range(rowRanges(sample_overlap)) #Grange list of exons in airway features
p <-promoters(sample_overlap_gr, upstream=2000, downstream=200) # promoters of exons

sample_counts <- assay(airway)[, "SRR1039508"] #features of targeted sample
ov <- findOverlaps(p, E096) #find the promoters marked by H3K4me3
f_w_p <- unique(queryHits(ov)) #filter out duplicate counts
f_c <-sample_counts[names(unlist(p))[f_w_p]] #get counts for these features
median(f_c)
#232