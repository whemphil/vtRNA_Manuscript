
rm(list=ls())

setwd('~/Documents/Research/Cech_Lab/DATA/2025-11-04_RNAseq/')

###

library(FastqCleaner)
library(BSgenome.Hsapiens.UCSC.hg38)
#library(BSgenome.Dmelanogaster.UCSC.dm6)
library(Rsubread)
library(limma)
library(AnnotationDbi)
library(org.Hs.eg.db)
#library(org.Dm.eg.db)
library(Rfastp)
library(edgeR)
library(DESeq2)
library(VennDiagram)
library(clusterProfiler)
library(enrichplot)

##########

##### Parameters

STEPS=c('COUNTS') # BUILD,ALIGN,COUNTS

##### FASTQ to BAM

if('BUILD' %in% STEPS){

# Build reference genome
mainChromosomes <- paste0('chr',c(1:22, "X", "Y"))
mainChrSeq <- lapply(mainChromosomes, function(x) BSgenome.Hsapiens.UCSC.hg38[[x]])
names(mainChrSeq) <- mainChromosomes
writeXStringSet(DNAStringSet(mainChrSeq), "../../Genomes/HumGen.fa")

# Build index
buildindex(basename = "HumGen_index",
           reference = "../../Genomes/HumGen.fa",
           memory = 24000,
           indexSplit = TRUE)

}

if('ALIGN' %in% STEPS){
  
# File list
input.files=paste0('./FASTQ/',rep(c('WT','KO1','KO2','KO3'),each=6),rep(c('a','a','b','b','c','c'),times=4),rep(c('_R1','_R2'),times=12),'_001.fastq.gz')
pFASTQ.files=paste0('RFastP_',rep(c('WT','KO1','KO2','KO3'),each=6),rep(c('a','a','b','b','c','c'),times=4),rep(c('_R1','_R2'),times=12),'.fastq.gz')
output.files=paste0(rep(c('WT','KO1','KO2','KO3'),each=3),rep(c('a','b','c'),times=4),'.bam')

# Raws' QC
for(i in 1:(length(input.files)/2)){
  rfastp(read1 = input.files[2*i-1],read2 = input.files[2*i],outputFastq = paste0('RFastP_',rep(c('WT','KO1','KO2','KO3'),each=3),rep(c('a','b','c'),times=4))[i])
}

# Map reads
Rsubread::subjunc(index="HumGen_index",
                  readfile1=pFASTQ.files[seq(1,length(pFASTQ.files),2)],
                  readfile2=pFASTQ.files[seq(2,length(pFASTQ.files),2)],
                  input_format="gzFASTQ",
                  output_format="BAM",
                  output_file=output.files,
                  maxFragLength=1e3,
                  nthreads=16)

}

##### Differential Expression

if('COUNTS' %in% STEPS){

  if(!('ALIGN' %in% STEPS)){
  # BAM files
  output.files=paste0(rep(c('WT','KO1','KO2','KO3'),each=3),rep(c('a','b','c'),times=4),'.bam')
  }

# Feature count building
fc <- featureCounts(files=output.files,annot.ext = './Homo_sapiens.GRCh38.115.gtf.gz',isGTFAnnotationFile = T,isPairedEnd = T,nthreads = 16)
x <- DGEList(counts=fc$counts, genes=fc$annotation[,c("GeneID","Length")],);x$samples$group=factor(rep(c('WT','KO1','KO2','KO3'),each=3))
x.cpm <- cpm(y = x$counts,log = F)
  
# DESeq2, WTvKO1
geneCounts=x$counts[,c(1:6)]
#
metaData <- data.frame(Group = as.factor(rep(c('WT','KO1'),each=3)), row.names = colnames(geneCounts))
countMatrix <- as.matrix(geneCounts)
dds = DESeqDataSetFromMatrix(countMatrix, colData = metaData, design = ~ Group)
#
dds <- DESeq(dds)
#plotDispEsts(dds)
myRes.KO1 <- results(dds,name = 'Group_WT_vs_KO1')

# DESeq2, WTvKO2
geneCounts=x$counts[,c(1:3,7:9)]
#
metaData <- data.frame(Group = as.factor(rep(c('WT','KO2'),each=3)), row.names = colnames(geneCounts))
countMatrix <- as.matrix(geneCounts)
dds = DESeqDataSetFromMatrix(countMatrix, colData = metaData, design = ~ Group)
#
dds <- DESeq(dds)
#plotDispEsts(dds)
myRes.KO2 <- results(dds,name = 'Group_WT_vs_KO2')

# DESeq2, WTvKO3
geneCounts=x$counts[,c(1:3,10:12)]
#
metaData <- data.frame(Group = as.factor(rep(c('WT','KO3'),each=3)), row.names = colnames(geneCounts))
countMatrix <- as.matrix(geneCounts)
dds = DESeqDataSetFromMatrix(countMatrix, colData = metaData, design = ~ Group)
#
dds <- DESeq(dds)
#plotDispEsts(dds)
myRes.KO3 <- results(dds,name = 'Group_WT_vs_KO3')

# Data compilation and annotation
gene_symbols <- mapIds(org.Hs.eg.db,
                       keys = rownames(myRes.KO1),
                       column = "SYMBOL",
                       keytype = "ENSEMBL",
                       multiVals = "first")
data.KO1=data.frame('gene_id'=rownames(myRes.KO1),'gene_name'=gene_symbols,'logFC'=-1*myRes.KO1$log2FoldChange,'logP'=-log10(myRes.KO1$pvalue),'logFDR'=-log10(myRes.KO1$padj),'WTa'=x.cpm[,1],'WTb'=x.cpm[,2],'WTc'=x.cpm[,3],'KO1a'=x.cpm[,4],'KO1b'=x.cpm[,5],'KO1c'=x.cpm[,6],'KO2a'=x.cpm[,7],'KO2b'=x.cpm[,8],'KO2c'=x.cpm[,9],'KO3a'=x.cpm[,10],'KO3b'=x.cpm[,11],'KO3c'=x.cpm[,12])
data.KO2=data.frame('gene_id'=rownames(myRes.KO2),'gene_name'=gene_symbols,'logFC'=-1*myRes.KO2$log2FoldChange,'logP'=-log10(myRes.KO2$pvalue),'logFDR'=-log10(myRes.KO2$padj),'WTa'=x.cpm[,1],'WTb'=x.cpm[,2],'WTc'=x.cpm[,3],'KO1a'=x.cpm[,4],'KO1b'=x.cpm[,5],'KO1c'=x.cpm[,6],'KO2a'=x.cpm[,7],'KO2b'=x.cpm[,8],'KO2c'=x.cpm[,9],'KO3a'=x.cpm[,10],'KO3b'=x.cpm[,11],'KO3c'=x.cpm[,12])
data.KO3=data.frame('gene_id'=rownames(myRes.KO3),'gene_name'=gene_symbols,'logFC'=-1*myRes.KO3$log2FoldChange,'logP'=-log10(myRes.KO3$pvalue),'logFDR'=-log10(myRes.KO3$padj),'WTa'=x.cpm[,1],'WTb'=x.cpm[,2],'WTc'=x.cpm[,3],'KO1a'=x.cpm[,4],'KO1b'=x.cpm[,5],'KO1c'=x.cpm[,6],'KO2a'=x.cpm[,7],'KO2b'=x.cpm[,8],'KO2c'=x.cpm[,9],'KO3a'=x.cpm[,10],'KO3b'=x.cpm[,11],'KO3c'=x.cpm[,12])

# Data export
write.table(data.KO1,file = 'DiffEx_WTvKO1.txt',quote = F,sep = '\t',row.names = F,col.names = T)
write.table(data.KO2,file = 'DiffEx_WTvKO2.txt',quote = F,sep = '\t',row.names = F,col.names = T)
write.table(data.KO3,file = 'DiffEx_WTvKO3.txt',quote = F,sep = '\t',row.names = F,col.names = T)

# Gene exports WTvKO1
data=data.KO1
#
key.UPs=data[data$logFDR >= -log10(0.05) & data$logFC >= 1,]
key.DOWNs=data[data$logFDR >= -log10(0.05) & data$logFC <= -1,]
write.table(key.UPs[is.na(key.UPs$gene_id)==F,],file = './02_Genes/keyUP_WTvKO1.txt',quote = F,sep = '\t',row.names = F,col.names = T)
write.table(key.DOWNs[is.na(key.DOWNs$gene_id)==F,],file = './02_Genes/keyDOWN_WTvKO1.txt',quote = F,sep = '\t',row.names = F,col.names = T)
#
GO.setUP=data[data$logFDR >= -log10(0.05) & data$logFC >= 1 & data$logFC!=Inf,1:2]
write.table(GO.setUP[is.na(GO.setUP$gene_id)==F,],file = './02_Genes/GOsetUP_WTvKO1.txt',quote = F,sep = '\t',row.names = F,col.names = F)
#
GO.setDOWN=data[data$logFDR >= -log10(0.05) & data$logFC <= -1 & data$logFC!=-Inf,1:2]
write.table(GO.setDOWN[is.na(GO.setDOWN$gene_id)==F,],file = './02_Genes/GOsetDOWN_WTvKO1.txt',quote = F,sep = '\t',row.names = F,col.names = F)

# Gene exports WTvKO2
data=data.KO2
#
key.UPs=data[data$logFDR >= -log10(0.05) & data$logFC >= 1,]
key.DOWNs=data[data$logFDR >= -log10(0.05) & data$logFC <= -1,]
write.table(key.UPs[is.na(key.UPs$gene_id)==F,],file = './02_Genes/keyUP_WTvKO2.txt',quote = F,sep = '\t',row.names = F,col.names = T)
write.table(key.DOWNs[is.na(key.DOWNs$gene_id)==F,],file = './02_Genes/keyDOWN_WTvKO2.txt',quote = F,sep = '\t',row.names = F,col.names = T)
#
GO.setUP=data[data$logFDR >= -log10(0.05) & data$logFC >= 1 & data$logFC!=Inf,1:2]
write.table(GO.setUP[is.na(GO.setUP$gene_id)==F,],file = './02_Genes/GOsetUP_WTvKO2.txt',quote = F,sep = '\t',row.names = F,col.names = F)
#
GO.setDOWN=data[data$logFDR >= -log10(0.05) & data$logFC <= -1 & data$logFC!=-Inf,1:2]
write.table(GO.setDOWN[is.na(GO.setDOWN$gene_id)==F,],file = './02_Genes/GOsetDOWN_WTvKO2.txt',quote = F,sep = '\t',row.names = F,col.names = F)

# Gene exports WTvKO3
data=data.KO3
#
key.UPs=data[data$logFDR >= -log10(0.05) & data$logFC >= 1,]
key.DOWNs=data[data$logFDR >= -log10(0.05) & data$logFC <= -1,]
write.table(key.UPs[is.na(key.UPs$gene_id)==F,],file = './02_Genes/keyUP_WTvKO3.txt',quote = F,sep = '\t',row.names = F,col.names = T)
write.table(key.DOWNs[is.na(key.DOWNs$gene_id)==F,],file = './02_Genes/keyDOWN_WTvKO3.txt',quote = F,sep = '\t',row.names = F,col.names = T)
#
GO.setUP=data[data$logFDR >= -log10(0.05) & data$logFC >= 1 & data$logFC!=Inf,1:2]
write.table(GO.setUP[is.na(GO.setUP$gene_id)==F,],file = './02_Genes/GOsetUP_WTvKO3.txt',quote = F,sep = '\t',row.names = F,col.names = F)
#
GO.setDOWN=data[data$logFDR >= -log10(0.05) & data$logFC <= -1 & data$logFC!=-Inf,1:2]
write.table(GO.setDOWN[is.na(GO.setDOWN$gene_id)==F,],file = './02_Genes/GOsetDOWN_WTvKO3.txt',quote = F,sep = '\t',row.names = F,col.names = F)

# Gene exports, conserved
CONS.setUP=data[data.KO1$logFDR >= -log10(0.05) & data.KO2$logFDR >= -log10(0.05) & data.KO3$logFDR >= -log10(0.05) & data.KO1$logFC >= 1 & data.KO2$logFC >= 1 & data.KO3$logFC >= 1,]
write.table(CONS.setUP[is.na(CONS.setUP$gene_id)==F,],file = './02_Genes/CONSsetUP.txt',quote = F,sep = '\t',row.names = F,col.names = T)
#
CONS.setDOWN=data[data.KO1$logFDR >= -log10(0.05) & data.KO2$logFDR >= -log10(0.05) & data.KO3$logFDR >= -log10(0.05) & data.KO1$logFC <= -1 & data.KO2$logFC <= -1 & data.KO3$logFC <= -1,]
write.table(CONS.setDOWN[is.na(CONS.setDOWN$gene_id)==F,],file = './02_Genes/CONSsetDOWN.txt',quote = F,sep = '\t',row.names = F,col.names = T)


}



