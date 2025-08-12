library(AnnotationHub)
library(BSgenome)
library(Biostrings)
library(rtracklayer)
BiocManager::install('BSgenome.Hsapiens.UCSC.hg19')
library('BSgenome.Hsapiens.UCSC.hg19')

#Question: What is the GC content of “chr22” in the “hg19” build of the human genome?
#Tip: The reference genome includes “N” bases; you will need to exclude those.
#letterFrequency(Hsapiens$chr22, "CG", as.prob=TRUE) can't exclued N bases.
GCcount <- letterFrequency(Hsapiens$chr22, "GC")
totalBases <- letterFrequency(Hsapiens$chr22, "A") +
              letterFrequency(Hsapiens$chr22, "C") +
              letterFrequency(Hsapiens$chr22, "G") +
              letterFrequency(Hsapiens$chr22, "T")
GCFreq<- GCcount/totalBases
GCFreq
#0.4798807


#Background: In the previous assessment we studied H3K27me3 “narrowPeak” regions from the H1 cell line (recall that the Roadmap ID for this cell line is “E003”). We want to examine whether the GC content of the regions influence the signal; in other words wether the reported results appear biased by GC content.
#Question: What is mean GC content of H3K27me3 “narrowPeak” regions from Epigenomics Roadmap from the H1 stem cell line on chr 22.
#Clarification: Compute the GC content for each peak region as a percentage and then average those percentages to compute a number between 0 and 1.
ah = AnnotationHub()
query(ah, c("H3K27me3", "E003", "narrowPeak")) #AH29892
AH29892 <- query(ah, c("H3K27me3", "E003", "narrowPeak"))[["AH29892"]]
AH29892_chr22<- subset(AH29892, seqnames== "chr22")
H3K27me3_human_chr22<-Views(Hsapiens, AH29892_chr22)
H3K27me3_human_chr22_gc_fra <- letterFrequency(H3K27me3_human_chr22, "GC", as.prob=TRUE)
mean(H3K27me3_human_chr22_gc_fra)
#0.528866


#The “narrowPeak” regions includes information on a value they call “signalValue”.
#Question: What is the correlation between GC content and “signalValue” of these regions (on chr22)?
SignalV <- mcols(AH29892_chr22)$signalValue
cor(SignalV, H3K27me3_human_chr22_gc_fra)
#0.004467924

#The “narrowPeak” regions are presumably reflective of a ChIP signal in these regions. To confirm this, we want to obtain the “fc.signal” data from AnnotationHub package on the same cell line and histone modification. This data represents a vector of fold-change enrichment of ChIP signal over input.
#Question: what is the correlation between the “signalValue” of the “narrowPeak” regions and the average “fc.signal” across the same regions?
#Clarification: First compute the average “fc.signal” for across each region, for example using “Views”; this yields a single number of each region. Next correlate these numbers with the “signalValue” of the “narrowPeaks”.
ChIP_H3K27me3 <-query(ah, c("H3K27me3", "E003","fc.signal")) 
H3k27me3_fc <- ChIP_H3K27me3[['AH32033']]#BigWig file
bw_data <-import(H3k27me3_fc, which =GRanges("chr22", IRanges(1, seqlengths(Hsapiens))), as="Rle") #retireve data from file as Rle
bw_data_chr22 <- bw_data$chr22
fc.signal_mean <- mean(Views(bw_data_chr22, start=start(AH29892_chr22), end=end(AH29892_chr22)))
cor(fc.signal_mean, SignalV)
#0.9149614


#Referring to the objects made and defined in the previous question.
#Question: How many bases on chr22 have an fc.signal greater than or equal to 1?
sum(bw_data_chr22 >= 1) # using sum(runValue()) would yield different numbers. it is because runvlue() extract each unique singal level instead of checking every single base.
#10914671 for this question, need to go over every single base in range, even though it is less effecient than runValue().


#The H1 stem cell line is an embryonic stem cell line, a so-called pluripotent cell. Many epigenetic marks change upon differentiation. We will examine this. We choose the cell type with Roadmap ID “E055” which is foreskin fibroblast primary cells.
#We will use the “fc.signal” for this cell type for the H3K27me3 mark, on chr22. We now have a signal track for E003 and a signal track for E055. 
#We want to identify regions of the genome which gain H3K27me3 upon differentiation. These are regions which have a higher signal in E055 than in E003. 
#To do this properly, we would need to standardize (normalize) the signal across the two samples; we will ignore this for now.
#Question: Identify the regions of the genome where the signal in E003 is 0.5 or lower and the signal in E055 is 2 or higher.
#Tip: If you end up with having to intersect two different Views, note that you will need to convert the Views to IRanges or GRanges first with ir <- as(vi, "IRanges")
ChIP_H3K27me3_2 <- query(ah, c("H3K27me3","E055")) #AH32470
H3k27me3_fc_2 <- ChIP_H3K27me3_2[["AH32470"]]
bw_data_055 <- import(H3k27me3_fc_2, which=GRanges("chr22", IRanges(1, seqlengths(Hsapiens))), as="Rle")
bw_data_055_chr22 <- bw_data_055$chr22
region003 <- slice(bw_data_chr22, upper = 0.5)
region055 <- slice(bw_data_055_chr22, lower = 2)
ir_003 <- as(region003, "IRanges")
ir_055 <- as(region055, "IRanges")
region_intersect <- intersect(ir_003, ir_055)
sum(width(region_intersect))
# 1869937

#CpG Islands are dense clusters of CpGs. The classic definition of a CpG Island compares the observed to the expected frequencies of CpG dinucleotides as well as the GC content.
#Specifically, the observed CpG frequency is just the number of “CG” dinucleotides in a region. The expected CpG frequency is defined as the frequency of C multiplied by the frequency of G divided by the length of the region.
#Question: What is the average observed-to-expected ratio of CpG dinucleotides for CpG Islands on chromosome 22?
cpg_data <- query(ah,'hg19')[["AH5086"]]
cpg_data_chr22 <- subset(cpg_data, seqnames=="chr22")
vi_cpg_chr22 <- Views(Hsapiens, cpg_data_chr22)
lengthofregion <-width(vi_cpg_chr22)
dinucleotideFrequency((vi_cpg_chr22)) #CG contents on 7th coloumn
ob_cg <- dinucleotideFrequency(vi_cpg_chr22)[,7]/lengthofregion

freq_C <- letterFrequency(vi_cpg_chr22, "C")/lengthofregion
freq_G <- letterFrequency(vi_cpg_chr22, "G")/lengthofregion
ex_cg <- freq_C * freq_G

mean(ob_cg/ex_cg)
#0.8340929


#A TATA box is a DNA element of the form “TATAAA”. Around 25% of genes should have a TATA box in their promoter. We will examine this statement.
#Question: How many TATA boxes are there on chr 22 of build hg19 of the human genome?
countPattern("TATAAA", Hsapiens$chr22) +countPattern("TATAAA", reverseComplement(Hsapiens$chr22))
#27263


#Question: How many promoters of transcripts on chromosome 22 containing a coding sequence, contains a TATA box on the same strand as the transcript?
#Clarification: Use the TxDb.Hsapiens.UCSC.hg19.knownGene package to define transcripts and coding sequence. Here, we defined a promoter to be 900bp upstream and 100bp downstream of the transcription start site.
BiocManager::install("TxDb.Hsapiens.UCSC.hg19.knownGene")
library(TxDb.Hsapiens.UCSC.hg19.knownGene)
txdb <- TxDb.Hsapiens.UCSC.hg19.knownGene
gr <- GRanges(seqnames= "chr22", ranges=IRanges(1, seqlengths(txdb)["chr22"]))
gr_chr22_trans <- subsetByOverlaps(transcripts(txdb), gr)
promoter_chr22 <- promoters(transcript_chr22, upstream = 900, downstream = 100)
cdsq <- subsetByOverlaps(genes(txdb), gr)

pro_cd <-findOverlaps(promoter_chr22, cdsq)
promoter_chr22_seq <- getSeq(Hsapiens, promoter_chr22[unique(queryHits(pro_cd))])
count_TATA <- vcountPattern("TATAAA", promoter_chr22_seq)>0   #ignore multiple TATA box on one sequence
sum(count_TATA)



#It is possible for two promoters from different transcripts to overlap, in which case the regulatory features inside the overlap might affect both transcripts. This happens frequently in bacteria.
#Question: How many bases on chr22 are part of more than one promoter of a coding sequence?
promoter_fil <- promoter_chr22[unique(queryHits(pro_cd))]
promoter_cov <- coverage(promoter_fil)
sum(promoter_cov[["chr22"]] >1)


transc <-transcripts(txdb)
promoter_h <- promoters(transc, upstream = 900, downstream = 100)
T_cou <- vmatchPattern("TATAAA", Hsapiens)
T_cou <- as(T_cou, "GRanges")
T_cou_22<-T_cou[seqnames(T_cou) =="chr22"]
promoter_22 <- promoter_h[seqnames(promoter_h)=="chr22"]
ov <-findOverlaps(T_cou_22, promoter_22)
length(unique(queryHits(ov)))
