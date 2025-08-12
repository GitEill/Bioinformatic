library("AnnotationHub")
library("GenomicRanges")
#Use the AnnotationHub package to obtain data on "CpG Islands" in the human genome.

#Question: How many islands exists on the autosomes?
ah = AnnotationHub()
human_cpg <- query(ah, "CpG Islands")[["AH5086"]]
human_cpg_reduce <- reduce(human_cpg)
autosome <- paste0("chr", 1:22)
splitdata_chr <- split(human_cpg_reduce,seqnames(human_cpg_reduce))
autosome_cpg <- splitdata_chr[autosome] # look for only 1-22 chr
unlist(autosome_cpg) #unlist() converts the list into a single GRanges with all the genomic ranges combined. 
#GRanges object with 26641 ranges and 0 metadata columns

#Question: How many islands exists on chr4?
autosome_cpg[4]
#GRanges object with 1031 ranges and 0 metadata columns

#Obtain the data for the H3K4me3 histone modification for the H1 cell line from Epigenomics Roadmap, using AnnotationHub. Subset these regions to only keep regions mapped to the autosomes (chromosomes 1 to 22).

#Question: How many bases does these regions cover?
H3K4me3_histone_data <- query(ah, c('H3K4me3','H1 Cells'))[['AH29884']] #shows 6 record, use narrowPeak as instructed
autosome_H3K4me_data <- subset(H3K4me3_histone_data, seqnames(H3K4me3_histone_data) %in% autosome)
sum(width(autosome_H3K4me_data))
# 41135164

#Obtain the data for the H3K27me3 histone modification for the H1 cell line from Epigenomics Roadmap, using the AnnotationHub package. Subset these regions to only keep regions mapped to the autosomes. In the return data, each region has an associated "signalValue".

#Question: What is the mean signalValue across all regions on the standard chromosomes?
H3K27me3_histone_data <- query(ah, c('H3K27me3','H1 Cells'))[["AH29892"]]
autosome_H3K27me_data <- subset(H3K27me3_histone_data, seqnames(H3K27me3_histone_data) %in% autosome)
autosome_H3K27me_signalvalue <- mcols(autosome_H3K27me_data)$signalValue
mean_singal_H3K27me <- mean(autosome_H3K27me_signalvalue, na.rm=TRUE)
mean_singal_H3K27me
#4.770728

#Bivalent regions are bound by both H3K4me3 and H3K27me3.

#Question: Using the regions we have obtained above, how many bases on the standard chromosomes are bivalently marked?
bivalent_data_K4K27<- intersect(autosome_H3K4me_data, autosome_H3K27me_data)
sum(width(bivalent_data_K4K27))
#10289096


#We will examine the extent to which bivalent regions overlap CpG Islands.

#Question: how big a fraction (expressed as a number between 0 and 1) of the bivalent regions, overlap one or more CpG Islands?
bivalent_overlap_cpgisland<- findOverlaps(bivalent_data_K4K27, unlist(autosome_cpg))
fraction_overlap <- length(table(queryHits(bivalent_overlap_cpgisland)))/length(bivalent_data_K4K27)
fraction_overlap
# 0.5383644

#Question: How big a fraction (expressed as a number between 0 and 1) of the bases which are part of CpG Islands, are also bivalent marked
both_bivalent_cpg <- intersect(bivalent_data_K4K27, unlist(autosome_cpg))
fraction_both_cpg <- sum(width(reduce(both_bivalent_cpg)))/sum(width(unlist(autosome_cpg)))
fraction_both_cpg
#0.241688

#How many bases are bivalently marked within 10kb of CpG Islands?
cpg_10k <-resize(unlist(autosome_cpg), width = 20000+width(unlist(autosome_cpg)), fix ="center")# adjust the size of each cpg island
#width is the original size of each island+ 20K bp in order to expand each side of the corrsponding CpG island by 10k pb(10K right, 10K left)
bivalent_10kcpg_both <- intersect(bivalent_data_K4K27, cpg_10k)
sum(width(reduce(bivalent_10kcpg_both)))
# 9782086

#How big a fraction (expressed as a number between 0 and 1) of the human genome is contained in a CpG Island?
genome <- ah[["AH5018"]]
autosome_genome <- keepSeqlevels(genome, autosome, pruning.mode = "coarse")
autosome_size <- sum(as.numeric(seqlengths(autosome_genome)))
fraction_cpg <- sum(as.numeric(width(unlist(autosome_cpg))))/autosome_size
fraction_cpg
# 0.007047481

#Compute an odds-ratio for the overlap of bivalent marks with CpG islands
inOut =matrix(0, ncol = 2, nrow =2)
colnames(inOut) = c('in', 'out')
rownames(inOut) = c('in', 'out')

inOut[1,1] = sum(width(both_bivalent_cpg), ignore.strand=TRUE) #intersect of bivalent and cpg island
inOut[1,2] = sum(width(setdiff(bivalent_data_K4K27, unlist(autosome_cpg), ignore.strand=TRUE))) # cpg island not in the bivalent
inOut[2,1] = sum(width(setdiff(unlist(autosome_cpg), bivalent_data_K4K27, ignore.strand=TRUE))) # bivalent not in cpg island
inOut[2,2] = autosome_size - sum(inOut) #genome not part of either cpg island nor bivalent
inOut
#          in        out
#in   4907240    5381857
#out 15396787 2855347402
odd_ratios <- (inOut[1,1]*inOut[2,2])/(inOut[1,2]*inOut[2,1])
odd_ratios
#169.0963

