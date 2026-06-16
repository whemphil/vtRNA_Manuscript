
rm(list=ls())
try(dev.off())

setwd('~/Documents/Research/Cech_Lab/DATA/2025-11-14_RNAseq/')

###

library(BSgenome.Hsapiens.UCSC.hg38)
#library(BSgenome.Dmelanogaster.UCSC.dm6)
library(org.Hs.eg.db)
#library(org.Dm.eg.db)
library(FastqCleaner)
library(Rsubread)
library(limma)
library(AnnotationDbi)
library(Rfastp)
library(edgeR)
library(DESeq2)
library(VennDiagram)
library(clusterProfiler)
library(enrichplot)

##########

##### Parameters

STEPS=c('ALIGN') # BUILD,ALIGN
plots.pdf=T

##### FASTQ to BAM

if('BUILD' %in% STEPS){

# Build reference genome
mainChromosomes <- paste0('chr',c(1:22, "X", "Y"))
mainChrSeq <- lapply(mainChromosomes, function(x) BSgenome.Hsapiens.UCSC.hg38[[x]])
names(mainChrSeq) <- mainChromosomes
writeXStringSet(DNAStringSet(mainChrSeq), "~/Documents/Research/RNAseq/Genomes/HumGen.fa")

# Build index
buildindex(basename = "~/Documents/Research/RNAseq/Indexes/HumGen_index",
           reference = "~/Documents/Research/RNAseq/Genomes/HumGen.fa",
           memory = 24000,
           indexSplit = TRUE)

}

if('ALIGN' %in% STEPS){
  
# File list
input.files=paste0('./04_FASTQ/','9QWSGL_',1:72,'_',rep(c('WT','CTRLc2','KO1','KO2','KO3','KO4c1','KO4c2','KO4c3'),each=9),rep(paste0('s',1:3),each=3,times=8),rep(paste0('r',1:3),times=24),'.fastq.gz')
pFASTQ.files=paste0('./05_pFASTQ/RFastP_',rep(c('WT','CTRLc2','KO1','KO2','KO3','KO4c1','KO4c2','KO4c3'),each=3),rep(paste0('s',1:3),times=8))
output.files=paste0('./06_BAM/',rep(c('WT','CTRLc2','KO1','KO2','KO3','KO4c1','KO4c2','KO4c3'),each=3),rep(paste0('s',1:3),times=8),'.bam')

# Raws' QC
for(i in seq(1,length(input.files),3)){
  rfastp(read1 = input.files[i:(i+2)],outputFastq = pFASTQ.files[(i-1)/3+1])
}

# Map reads
Rsubread::subjunc(index="~/Documents/Research/RNAseq/Indexes/HumGen_index",
                  readfile1=paste0(pFASTQ.files,'_R1.fastq.gz'),
                  input_format="gzFASTQ",
                  output_format="BAM",
                  output_file=output.files,
                  maxFragLength=1e3,
                  nthreads=16)

}










