
rm(list=ls())
try(dev.off())

bam.dir='~/Documents/Research/Cech_Lab/DATA/2025-11-14_RNAseq/'
setwd('~/Documents/Research/Cech_Lab/MANUSCRIPTS/2026_vtRNA-Paper/RNA_Submission/Initial/Figures/RNAseq/')

###

library(BSgenome.Hsapiens.UCSC.hg38)
library(org.Hs.eg.db)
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

STEPS=c('GRAPH') # COUNTS,GRAPH
plots.pdf=F

##### Differential Expression

if('COUNTS' %in% STEPS){

  if(!('ALIGN' %in% STEPS)){
  # BAM files
  output.files=paste0(bam.dir,'06_BAM/',rep(c('WT','CTRLc2','KO1','KO2','KO3','KO4c1','KO4c2','KO4c3'),each=3),rep(paste0('s',1:3),times=8),'.bam')
  }

# Feature count building
fc <- featureCounts(files=output.files,
                    annot.ext = '~/Documents/Research/RNAseq/Annotations/Homo_sapiens.GRCh38.115.gtf.gz',
                    isGTFAnnotationFile = T,
                    isPairedEnd = F,
                    nthreads = 16)
x <- DGEList(counts=fc$counts, genes=fc$annotation[,c("GeneID","Length")],)
x$samples$group=factor(rep(c('WT','CTRLc2','KO1','KO2','KO3','KO4c1','KO4c2','KO4c3'),each=3))
x.cpm <- cpm(y = x$counts,log = F)
x.rpkm <- rpkm(y = x$counts,gene.length=x$genes$Length,log = F)
  
# DESeq2, All comparisons
geneCounts=x$counts
#
metaData <- data.frame(Group = factor(rep(c('aWT','CTRLc2','KO1','KO2','KO3','KO4c1','KO4c2','KO4c3'),each=3)), row.names = colnames(geneCounts))
countMatrix <- as.matrix(geneCounts)
dds = DESeqDataSetFromMatrix(countMatrix, colData = metaData, design = ~ Group)
#
dds <- DESeq(dds)
plotDispEsts(dds)
myRes.KO1 <- results(dds,name = 'Group_KO1_vs_aWT')
myRes.KO2 <- results(dds,name = 'Group_KO2_vs_aWT')
myRes.KO3 <- results(dds,name = 'Group_KO3_vs_aWT')
myRes.KO4c1 <- results(dds,name = 'Group_KO4c1_vs_aWT')
myRes.KO4c2 <- results(dds,name = 'Group_KO4c2_vs_aWT')
myRes.KO4c3 <- results(dds,name = 'Group_KO4c3_vs_aWT')
myRes.CTRL <- results(dds,name = 'Group_CTRLc2_vs_aWT')

# Data compilation and annotation
gene_symbols <- mapIds(org.Hs.eg.db,
                       keys = rownames(myRes.KO1),
                       column = "SYMBOL",
                       keytype = "ENSEMBL",
                       multiVals = "first")
#
data.KO1=as.data.frame(cbind(rownames(myRes.KO1),gene_symbols,as.numeric(myRes.KO1$log2FoldChange),as.numeric(-log10(myRes.KO1$pvalue)),as.numeric(-log10(myRes.KO1$padj))))
colnames(data.KO1) <- c('gene_id','gene_name','logFC','logP','logFDR')
#
data.KO2=as.data.frame(cbind(rownames(myRes.KO2),gene_symbols,as.numeric(myRes.KO2$log2FoldChange),as.numeric(-log10(myRes.KO2$pvalue)),as.numeric(-log10(myRes.KO2$padj))))
colnames(data.KO2) <- c('gene_id','gene_name','logFC','logP','logFDR')
#
data.KO3=as.data.frame(cbind(rownames(myRes.KO3),gene_symbols,as.numeric(myRes.KO3$log2FoldChange),as.numeric(-log10(myRes.KO3$pvalue)),as.numeric(-log10(myRes.KO3$padj))))
colnames(data.KO3) <- c('gene_id','gene_name','logFC','logP','logFDR')
#
data.KO4c1=as.data.frame(cbind(rownames(myRes.KO4c1),gene_symbols,as.numeric(myRes.KO4c1$log2FoldChange),as.numeric(-log10(myRes.KO4c1$pvalue)),as.numeric(-log10(myRes.KO4c1$padj))))
colnames(data.KO4c1) <- c('gene_id','gene_name','logFC','logP','logFDR')
#
data.KO4c2=as.data.frame(cbind(rownames(myRes.KO4c2),gene_symbols,as.numeric(myRes.KO4c2$log2FoldChange),as.numeric(-log10(myRes.KO4c2$pvalue)),as.numeric(-log10(myRes.KO4c2$padj))))
colnames(data.KO4c2) <- c('gene_id','gene_name','logFC','logP','logFDR')
#
data.KO4c3=as.data.frame(cbind(rownames(myRes.KO4c3),gene_symbols,as.numeric(myRes.KO4c3$log2FoldChange),as.numeric(-log10(myRes.KO4c3$pvalue)),as.numeric(-log10(myRes.KO4c3$padj))))
colnames(data.KO4c3) <- c('gene_id','gene_name','logFC','logP','logFDR')
#
data.CTRL=as.data.frame(cbind(rownames(myRes.CTRL),gene_symbols,as.numeric(myRes.CTRL$log2FoldChange),as.numeric(-log10(myRes.CTRL$pvalue)),as.numeric(-log10(myRes.CTRL$padj))))
colnames(data.CTRL) <- c('gene_id','gene_name','logFC','logP','logFDR')
#
data.CPM=as.data.frame(cbind(rownames(myRes.CTRL),gene_symbols,apply(x.cpm,2,as.numeric)))
colnames(data.CPM) <- c('gene_id','gene_name',paste0(rep(c('WT','CTRLc2','KO1','KO2','KO3','KO4c1','KO4c2','KO4c3'),each=3),rep(paste0('s',1:3),times=8)))
#
data.RPKM=as.data.frame(cbind(rownames(myRes.CTRL),gene_symbols,apply(x.rpkm,2,as.numeric)))
colnames(data.RPKM) <- c('gene_id','gene_name',paste0(rep(c('WT','CTRLc2','KO1','KO2','KO3','KO4c1','KO4c2','KO4c3'),each=3),rep(paste0('s',1:3),times=8)))

# Data export
write.table(data.KO1,file = './03_RESULTS/DiffEx_WTvKO1.txt',quote = F,sep = '\t',row.names = F,col.names = T)
write.table(data.KO2,file = './03_RESULTS/DiffEx_WTvKO2.txt',quote = F,sep = '\t',row.names = F,col.names = T)
write.table(data.KO3,file = './03_RESULTS/DiffEx_WTvKO3.txt',quote = F,sep = '\t',row.names = F,col.names = T)
write.table(data.KO4c1,file = './03_RESULTS/DiffEx_WTvKO4c1.txt',quote = F,sep = '\t',row.names = F,col.names = T)
write.table(data.KO4c2,file = './03_RESULTS/DiffEx_WTvKO4c2.txt',quote = F,sep = '\t',row.names = F,col.names = T)
write.table(data.KO4c3,file = './03_RESULTS/DiffEx_WTvKO4c3.txt',quote = F,sep = '\t',row.names = F,col.names = T)
write.table(data.CTRL,file = './03_RESULTS/DiffEx_WTvCTRL.txt',quote = F,sep = '\t',row.names = F,col.names = T)
write.table(data.CPM,file = './03_RESULTS/DiffEx_CPM.txt',quote = F,sep = '\t',row.names = F,col.names = T)
write.table(data.RPKM,file = './03_RESULTS/DiffEx_RPKM.txt',quote = F,sep = '\t',row.names = F,col.names = T)

# Reload data
data.KO1=as.data.frame(read.csv('./03_RESULTS/DiffEx_WTvKO1.txt',header = T,sep = '\t',quote = ''))
data.KO2=as.data.frame(read.csv('./03_RESULTS/DiffEx_WTvKO2.txt',header = T,sep = '\t',quote = ''))
data.KO3=as.data.frame(read.csv('./03_RESULTS/DiffEx_WTvKO3.txt',header = T,sep = '\t',quote = ''))
data.KO4c1=as.data.frame(read.csv('./03_RESULTS/DiffEx_WTvKO4c1.txt',header = T,sep = '\t',quote = ''))
data.KO4c2=as.data.frame(read.csv('./03_RESULTS/DiffEx_WTvKO4c2.txt',header = T,sep = '\t',quote = ''))
data.KO4c3=as.data.frame(read.csv('./03_RESULTS/DiffEx_WTvKO4c3.txt',header = T,sep = '\t',quote = ''))
data.CTRL=as.data.frame(read.csv('./03_RESULTS/DiffEx_WTvCTRL.txt',header = T,sep = '\t',quote = ''))
data.CPM=as.data.frame(read.csv('./03_RESULTS/DiffEx_CPM.txt',header = T,sep = '\t',quote = ''))

# Gene exports WTvKO1
data=data.KO1
#
key.UPs=data[which(data$logFDR >= -log10(0.05) & data$logFC >= 1 & rowSums(is.na(data[,-c(1:2)]))==0),]
key.DOWNs=data[which(data$logFDR >= -log10(0.05) & data$logFC <= -1 & rowSums(is.na(data[,-c(1:2)]))==0),]
write.table(key.UPs[is.na(key.UPs$gene_id)==F,],file = './02_Genes/keyUP_WTvKO1.txt',quote = F,sep = '\t',row.names = F,col.names = T)
write.table(key.DOWNs[is.na(key.DOWNs$gene_id)==F,],file = './02_Genes/keyDOWN_WTvKO1.txt',quote = F,sep = '\t',row.names = F,col.names = T)

# Gene exports WTvKO2
data=data.KO2
#
key.UPs=data[which(data$logFDR >= -log10(0.05) & data$logFC >= 1 & rowSums(is.na(data[,-c(1:2)]))==0),]
key.DOWNs=data[which(data$logFDR >= -log10(0.05) & data$logFC <= -1 & rowSums(is.na(data[,-c(1:2)]))==0),]
write.table(key.UPs[is.na(key.UPs$gene_id)==F,],file = './02_Genes/keyUP_WTvKO2.txt',quote = F,sep = '\t',row.names = F,col.names = T)
write.table(key.DOWNs[is.na(key.DOWNs$gene_id)==F,],file = './02_Genes/keyDOWN_WTvKO2.txt',quote = F,sep = '\t',row.names = F,col.names = T)

# Gene exports WTvKO3
data=data.KO3
#
key.UPs=data[which(data$logFDR >= -log10(0.05) & data$logFC >= 1 & rowSums(is.na(data[,-c(1:2)]))==0),]
key.DOWNs=data[which(data$logFDR >= -log10(0.05) & data$logFC <= -1 & rowSums(is.na(data[,-c(1:2)]))==0),]
write.table(key.UPs[is.na(key.UPs$gene_id)==F,],file = './02_Genes/keyUP_WTvKO3.txt',quote = F,sep = '\t',row.names = F,col.names = T)
write.table(key.DOWNs[is.na(key.DOWNs$gene_id)==F,],file = './02_Genes/keyDOWN_WTvKO3.txt',quote = F,sep = '\t',row.names = F,col.names = T)

# Gene exports WTvKO4c1
data=data.KO4c1
#
key.UPs=data[which(data$logFDR >= -log10(0.05) & data$logFC >= 1 & rowSums(is.na(data[,-c(1:2)]))==0),]
key.DOWNs=data[which(data$logFDR >= -log10(0.05) & data$logFC <= -1 & rowSums(is.na(data[,-c(1:2)]))==0),]
write.table(key.UPs[is.na(key.UPs$gene_id)==F,],file = './02_Genes/keyUP_WTvKO4c1.txt',quote = F,sep = '\t',row.names = F,col.names = T)
write.table(key.DOWNs[is.na(key.DOWNs$gene_id)==F,],file = './02_Genes/keyDOWN_WTvKO4c1.txt',quote = F,sep = '\t',row.names = F,col.names = T)

# Gene exports WTvKO4c2
data=data.KO4c2
#
key.UPs=data[which(data$logFDR >= -log10(0.05) & data$logFC >= 1 & rowSums(is.na(data[,-c(1:2)]))==0),]
key.DOWNs=data[which(data$logFDR >= -log10(0.05) & data$logFC <= -1 & rowSums(is.na(data[,-c(1:2)]))==0),]
write.table(key.UPs[is.na(key.UPs$gene_id)==F,],file = './02_Genes/keyUP_WTvKO4c2.txt',quote = F,sep = '\t',row.names = F,col.names = T)
write.table(key.DOWNs[is.na(key.DOWNs$gene_id)==F,],file = './02_Genes/keyDOWN_WTvKO4c2.txt',quote = F,sep = '\t',row.names = F,col.names = T)

# Gene exports WTvKO4c3
data=data.KO4c3
#
key.UPs=data[which(data$logFDR >= -log10(0.05) & data$logFC >= 1 & rowSums(is.na(data[,-c(1:2)]))==0),]
key.DOWNs=data[which(data$logFDR >= -log10(0.05) & data$logFC <= -1 & rowSums(is.na(data[,-c(1:2)]))==0),]
write.table(key.UPs[is.na(key.UPs$gene_id)==F,],file = './02_Genes/keyUP_WTvKO4c3.txt',quote = F,sep = '\t',row.names = F,col.names = T)
write.table(key.DOWNs[is.na(key.DOWNs$gene_id)==F,],file = './02_Genes/keyDOWN_WTvKO4c3.txt',quote = F,sep = '\t',row.names = F,col.names = T)

# Gene exports, Triple KOs conserved
CONS.setUP=data.CPM[which(data.KO4c1$logFDR >= -log10(0.05) & data.KO4c2$logFDR >= -log10(0.05) & data.KO4c1$logFC >= 1 & data.KO4c2$logFC >= 1 & rowSums(is.na(data.KO4c1[,-c(1:2)]))==0 & rowSums(is.na(data.KO4c2[,-c(1:2)]))==0),]
CONS.setDOWN=data.CPM[which(data.KO4c1$logFDR >= -log10(0.05) & data.KO4c2$logFDR >= -log10(0.05) & data.KO4c1$logFC <= -1 & data.KO4c2$logFC <= -1 & rowSums(is.na(data.KO4c1[,-c(1:2)]))==0 & rowSums(is.na(data.KO4c2[,-c(1:2)]))==0),]
write.table(CONS.setUP[is.na(CONS.setUP$gene_id)==F,],file = './02_Genes/CONSsetUP_TKOs.txt',quote = F,sep = '\t',row.names = F,col.names = T)
write.table(CONS.setDOWN[is.na(CONS.setDOWN$gene_id)==F,],file = './02_Genes/CONSsetDOWN_TKOs.txt',quote = F,sep = '\t',row.names = F,col.names = T)

# Gene exports WTvCTRL
data=data.CTRL
#
key.UPs=data[which(data$logFDR >= -log10(0.05) & data$logFC >= 1 & rowSums(is.na(data[,-c(1:2)]))==0),]
key.DOWNs=data[which(data$logFDR >= -log10(0.05) & data$logFC <= -1 & rowSums(is.na(data[,-c(1:2)]))==0),]
perturbed=data[which(data$logFDR >= -log10(0.05) & (data$logFC <= -1 | data$logFC >= 1) & rowSums(is.na(data[,-c(1:2)]))==0),]
write.table(key.UPs[is.na(key.UPs$gene_id)==F,],file = './02_Genes/keyUP_WTvCTRL.txt',quote = F,sep = '\t',row.names = F,col.names = T)
write.table(key.DOWNs[is.na(key.DOWNs$gene_id)==F,],file = './02_Genes/keyDOWN_WTvCTRL.txt',quote = F,sep = '\t',row.names = F,col.names = T)
write.table(perturbed[is.na(perturbed$gene_id)==F,],file = './02_Genes/perturbed_WTvCTRL.txt',quote = F,sep = '\t',row.names = F,col.names = T)

# Gene exports, KO1 true
data=data.KO1
#
key.UPs=data[which(data$logFDR >= -log10(0.05) & data$logFC >= 1 & !(data$gene_id %in% perturbed$gene_id) & rowSums(is.na(data[,-c(1:2)]))==0),]
key.DOWNs=data[which(data$logFDR >= -log10(0.05) & data$logFC <= -1 & !(data$gene_id %in% perturbed$gene_id)),]
write.table(key.UPs[is.na(key.UPs$gene_id)==F,],file = './02_Genes/trueUP_WTvKO1.txt',quote = F,sep = '\t',row.names = F,col.names = T)
write.table(key.DOWNs[is.na(key.DOWNs$gene_id)==F,],file = './02_Genes/trueDOWN_WTvKO1.txt',quote = F,sep = '\t',row.names = F,col.names = T)

# Gene exports, KO2 true
data=data.KO2
#
key.UPs=data[which(data$logFDR >= -log10(0.05) & data$logFC >= 1 & !(data$gene_id %in% perturbed$gene_id) & rowSums(is.na(data[,-c(1:2)]))==0),]
key.DOWNs=data[which(data$logFDR >= -log10(0.05) & data$logFC <= -1 & !(data$gene_id %in% perturbed$gene_id) & rowSums(is.na(data[,-c(1:2)]))==0),]
write.table(key.UPs[is.na(key.UPs$gene_id)==F,],file = './02_Genes/trueUP_WTvKO2.txt',quote = F,sep = '\t',row.names = F,col.names = T)
write.table(key.DOWNs[is.na(key.DOWNs$gene_id)==F,],file = './02_Genes/trueDOWN_WTvKO2.txt',quote = F,sep = '\t',row.names = F,col.names = T)

# Gene exports, KO3 true
data=data.KO3
#
key.UPs=data[which(data$logFDR >= -log10(0.05) & data$logFC >= 1 & !(data$gene_id %in% perturbed$gene_id) & rowSums(is.na(data[,-c(1:2)]))==0),]
key.DOWNs=data[which(data$logFDR >= -log10(0.05) & data$logFC <= -1 & !(data$gene_id %in% perturbed$gene_id) & rowSums(is.na(data[,-c(1:2)]))==0),]
write.table(key.UPs[is.na(key.UPs$gene_id)==F,],file = './02_Genes/trueUP_WTvKO3.txt',quote = F,sep = '\t',row.names = F,col.names = T)
write.table(key.DOWNs[is.na(key.DOWNs$gene_id)==F,],file = './02_Genes/trueDOWN_WTvKO3.txt',quote = F,sep = '\t',row.names = F,col.names = T)

# Gene exports, KO4c1 true
data=data.KO4c1
#
key.UPs=data[which(data$logFDR >= -log10(0.05) & data$logFC >= 1 & !(data$gene_id %in% perturbed$gene_id) & rowSums(is.na(data[,-c(1:2)]))==0),]
key.DOWNs=data[which(data$logFDR >= -log10(0.05) & data$logFC <= -1 & !(data$gene_id %in% perturbed$gene_id) & rowSums(is.na(data[,-c(1:2)]))==0),]
write.table(key.UPs[is.na(key.UPs$gene_id)==F,],file = './02_Genes/trueUP_WTvKO4c1.txt',quote = F,sep = '\t',row.names = F,col.names = T)
write.table(key.DOWNs[is.na(key.DOWNs$gene_id)==F,],file = './02_Genes/trueDOWN_WTvKO4c1.txt',quote = F,sep = '\t',row.names = F,col.names = T)

# Gene exports, KO4c2 true
data=data.KO4c2
#
key.UPs=data[which(data$logFDR >= -log10(0.05) & data$logFC >= 1 & !(data$gene_id %in% perturbed$gene_id) & rowSums(is.na(data[,-c(1:2)]))==0),]
key.DOWNs=data[which(data$logFDR >= -log10(0.05) & data$logFC <= -1 & !(data$gene_id %in% perturbed$gene_id) & rowSums(is.na(data[,-c(1:2)]))==0),]
write.table(key.UPs[is.na(key.UPs$gene_id)==F,],file = './02_Genes/trueUP_WTvKO4c2.txt',quote = F,sep = '\t',row.names = F,col.names = T)
write.table(key.DOWNs[is.na(key.DOWNs$gene_id)==F,],file = './02_Genes/trueDOWN_WTvKO4c2.txt',quote = F,sep = '\t',row.names = F,col.names = T)

# Gene exports, KO4c3 true
data=data.KO4c3
#
key.UPs=data[which(data$logFDR >= -log10(0.05) & data$logFC >= 1 & !(data$gene_id %in% perturbed$gene_id) & rowSums(is.na(data[,-c(1:2)]))==0),]
key.DOWNs=data[which(data$logFDR >= -log10(0.05) & data$logFC <= -1 & !(data$gene_id %in% perturbed$gene_id) & rowSums(is.na(data[,-c(1:2)]))==0),]
write.table(key.UPs[is.na(key.UPs$gene_id)==F,],file = './02_Genes/trueUP_WTvKO4c3.txt',quote = F,sep = '\t',row.names = F,col.names = T)
write.table(key.DOWNs[is.na(key.DOWNs$gene_id)==F,],file = './02_Genes/trueDOWN_WTvKO4c3.txt',quote = F,sep = '\t',row.names = F,col.names = T)

# Gene exports, true Triple KOs conserved
CONS.setUP=data.CPM[which(data.KO4c1$logFDR >= -log10(0.05) & data.KO4c2$logFDR >= -log10(0.05) & data.KO4c1$logFC >= 1 & data.KO4c2$logFC >= 1 & !(data$gene_id %in% perturbed$gene_id) & rowSums(is.na(data.KO4c1[,-c(1:2)]))==0 & rowSums(is.na(data.KO4c2[,-c(1:2)]))==0),]
CONS.setDOWN=data.CPM[which(data.KO4c1$logFDR >= -log10(0.05) & data.KO4c2$logFDR >= -log10(0.05) & data.KO4c1$logFC <= -1 & data.KO4c2$logFC <= -1 & !(data$gene_id %in% perturbed$gene_id) & rowSums(is.na(data.KO4c1[,-c(1:2)]))==0 & rowSums(is.na(data.KO4c2[,-c(1:2)]))==0),]
write.table(CONS.setUP[is.na(CONS.setUP$gene_id)==F,],file = './02_Genes/CONStrueUP_TKOs.txt',quote = F,sep = '\t',row.names = F,col.names = T)
write.table(CONS.setDOWN[is.na(CONS.setDOWN$gene_id)==F,],file = './02_Genes/CONStrueDOWN_TKOs.txt',quote = F,sep = '\t',row.names = F,col.names = T)

}

##### Graphing

if('GRAPH' %in% STEPS){

if(plots.pdf){pdf(file = './01_GRAPHS/PLOTS.pdf')}

# Data loading
data.KO1=as.data.frame(read.csv('./03_RESULTS/DiffEx_WTvKO1.txt',header = T,sep = '\t',quote = ''))
data.KO2=as.data.frame(read.csv('./03_RESULTS/DiffEx_WTvKO2.txt',header = T,sep = '\t',quote = ''))
data.KO3=as.data.frame(read.csv('./03_RESULTS/DiffEx_WTvKO3.txt',header = T,sep = '\t',quote = ''))
data.KO4c1=as.data.frame(read.csv('./03_RESULTS/DiffEx_WTvKO4c1.txt',header = T,sep = '\t',quote = ''))
data.KO4c2=as.data.frame(read.csv('./03_RESULTS/DiffEx_WTvKO4c2.txt',header = T,sep = '\t',quote = ''))
data.KO4c3=as.data.frame(read.csv('./03_RESULTS/DiffEx_WTvKO4c3.txt',header = T,sep = '\t',quote = ''))
data.CTRL=as.data.frame(read.csv('./03_RESULTS/DiffEx_WTvCTRL.txt',header = T,sep = '\t',quote = ''))
data.CPM=as.data.frame(read.csv('./03_RESULTS/DiffEx_CPM.txt',header = T,sep = '\t',quote = ''))
vt.Int=read.csv('~/Documents/Research/RNAseq/GeneSets/vtRNA_Interactome.txt',header = F,sep = '\t',quote = '')[,1]
art.genes=read.csv('./02_Genes/perturbed_WTvCTRL.txt',header = T,sep = '\t',quote = '')$gene_id

### PCA

# data additions
data.pca=as.data.frame(scale(t(as.matrix(data.CPM[rowSums(data.CPM[,3:ncol(data.CPM)])>0,3:ncol(data.CPM)]))))
colnames(data.pca)=data.CPM$gene_id[rowSums(data.CPM[,-c(1:2)])>0]
rownames(data.pca)=paste0(rep(c('WT','CTRLc2','KO1','KO2','KO3','KO4c1','KO4c2','KO4c3'),each=3),rep(paste0('s',1:3),times=8))
data.pca.2=t(data.pca)
PCA=prcomp(data.pca)
PC.values=PCA[['x']]
PC.PVE=PCA[['sdev']]^2/sum(PCA[['sdev']]^2)

# plotting
par(mar=c(5,5,3,1),mfrow=c(2,2))
plot(PC.values[,1],PC.values[,2],xlim=range(PC.values[,1])*1.1,ylim=range(PC.values[,2])*1.1,type = 'p',cex=1.5,pch=16,main = 'Transcriptomic Similarities',xlab = paste0('PC1 (',round(100*PC.PVE[1]),'%)'),ylab = paste0('PC2 (',round(100*PC.PVE[2]),'%)'),cex.main=1.7,cex.axis=1.8,cex.lab=1.8,col = rep(1:8,each=3))
legend('bottomright',cex=1.1,legend = c('HEK293T','CTRLdel','vt1-1 KO','vt1-2 KO','vt1-3 KO','vt1-TKO c1','vt1-TKO c2','vt1-TKO c3'),col=1:8,fill=1:8,bty = 'n')
#text(x = PC.values[,1],y = PC.values[,2],labels = rownames(PC.values),pos = 1,col = rep(1:8,each=3),cex = 1.5)

### Volcano Plot, CTRL

data=data.CTRL
plot.title='HEK293T vs CTRLdel'
bounds=max(abs(data$logFC[is.finite(data$logFC) & is.na(data$logFDR)==F]),na.rm = T)
#
par(mar=c(5,5,3,1))
plot(NULL,NULL,xlim=1.3*c(-bounds,bounds),ylim=c(0,max(data$logFDR[is.finite(data$logFDR)],na.rm = T)),xlab=expression('log'[2]*'(CTRLdel/WT)'),ylab=expression('-log'[10]*'(FDR)'),main=plot.title,cex.lab=1.5,cex.axis=1.5,cex.main=1.5)
# Non-sigs
points(data$logFC[data$logFDR < -log10(0.05)],data$logFDR[data$logFDR < -log10(0.05)],cex=0.5,pch=1,col='grey')
# Low-up sigs
points(data$logFC[data$logFDR >= -log10(0.05) & data$logFC > 0 & data$logFC < 1],data$logFDR[data$logFDR >= -log10(0.05) & data$logFC > 0 & data$logFC < 1],cex=0.5,pch=1,col='grey')
# High-up sigs
points(data$logFC[data$logFDR >= -log10(0.05) & data$logFC >= 1],data$logFDR[data$logFDR >= -log10(0.05) & data$logFC >= 1],cex=1,pch=16,col='blue')
# Low-down sigs
points(data$logFC[data$logFDR >= -log10(0.05) & data$logFC < 0 & data$logFC > -1],data$logFDR[data$logFDR >= -log10(0.05) & data$logFC < 0 & data$logFC > -1],cex=0.5,pch=1,col='grey')
# High-down sigs
points(data$logFC[data$logFDR >= -log10(0.05) & data$logFC <= -1],data$logFDR[data$logFDR >= -log10(0.05) & data$logFC <= -1],cex=1,pch=16,col='red')
# vtRNA Interactome
id=which(data$gene_name %in% vt.Int)
for(i in 1:length(id)){
  if(!is.na(data$logFDR[id[i]]) & !is.na(data$logFC[id[i]])){
    if(abs(data$logFC[id[i]]) >= 1 & data$logFDR[id[i]] >= -log10(0.05)){
      points(data$logFC[id[i]],data$logFDR[id[i]],cex=1,pch=16,col='green')
    }else{
      points(data$logFC[id[i]],data$logFDR[id[i]],cex=1,pch=1,col='green')
    }
  }
}
# Boundaries
abline(h=-log10(0.05),lty='dashed',lwd=0.5)
abline(v=0,lty='solid',lwd=0.75)
abline(v=1,lty='dashed',lwd=0.5)
abline(v=-1,lty='dashed',lwd=0.5)
# Sig Gene Counts
text(x = 1.3*c(-bounds,bounds),y = 0.98*max(data$logFDR[is.finite(data$logFDR)],na.rm = T),labels = paste0('n = ',c(sum(data$logFDR >= -log10(0.05) & data$logFC <= -1,na.rm = T),sum(data$logFDR >= -log10(0.05) & data$logFC >= 1,na.rm = T))),pos = c(4,2),cex = 1.5,col = c('red','blue'))
#text(x=0,y=max(data$logFDR[is.finite(data$logFDR)],na.rm = T),labels=paste0('n = ',sum(data$logFDR >= -log10(0.05),na.rm = T)),pos=1,cex=1.3)
# Housekeeping genes
id=which(data$gene_name=='GAPDH')
points(data$logFC[id],data$logFDR[id],cex=1,pch=16,col='purple')
#text(x=data$logFC[id],y=data$logFDR[id],labels='GAPDH',pos=4,cex=1,col='purple')
id=which(data$gene_name=='UBC')
points(data$logFC[id],data$logFDR[id],cex=1,pch=16,col='purple')
#text(x=data$logFC[id],y=data$logFDR[id],labels='UBC',pos=4,cex=1,col='purple')
# Key genes
id='TBD'
#text(x=data$logFC[which(data$gene_name==id)],y=data$logFDR[which(data$gene_name==id)],labels=id,pos=4,cex=1,col='black')
#
#
id='TBD'
#text(x=data$logFC[which(data$gene_name==id)],y=data$logFDR[which(data$gene_name==id)],labels=id,pos=2,cex=1,col='black')
#
# Legend
legend('left',cex = 0.8,bty = 'n',legend=c('Upregulated','Downregulated','vtRNA Binders','Housekeeping'),fill = c('blue','red','green','purple'),col = c('blue','red','green','purple'))

### Volcano Plot, KO1

data=data.KO1
plot.title='HEK293T vs vt1-1 KO'
bounds=max(abs(data$logFC[is.finite(data$logFC) & is.na(data$logFDR)==F]),na.rm = T)
#
par(mar=c(5,5,3,1))
plot(NULL,NULL,xlim=1.3*c(-bounds,bounds),ylim=c(0,max(data$logFDR[is.finite(data$logFDR)],na.rm = T)),xlab=expression('log'[2]*'(KO/WT)'),ylab=expression('-log'[10]*'(FDR)'),main=plot.title,cex.lab=1.5,cex.axis=1.5,cex.main=1.5)
# Non-sigs
points(data$logFC[data$logFDR < -log10(0.05)],data$logFDR[data$logFDR < -log10(0.05)],cex=0.5,pch=1,col='grey')
# Low-up sigs
points(data$logFC[data$logFDR >= -log10(0.05) & data$logFC > 0 & data$logFC < 1],data$logFDR[data$logFDR >= -log10(0.05) & data$logFC > 0 & data$logFC < 1],cex=0.5,pch=1,col='grey')
# High-up sigs
points(data$logFC[data$logFDR >= -log10(0.05) & data$logFC >= 1],data$logFDR[data$logFDR >= -log10(0.05) & data$logFC >= 1],cex=1,pch=16,col='blue')
# Low-down sigs
points(data$logFC[data$logFDR >= -log10(0.05) & data$logFC < 0 & data$logFC > -1],data$logFDR[data$logFDR >= -log10(0.05) & data$logFC < 0 & data$logFC > -1],cex=0.5,pch=1,col='grey')
# High-down sigs
points(data$logFC[data$logFDR >= -log10(0.05) & data$logFC <= -1],data$logFDR[data$logFDR >= -log10(0.05) & data$logFC <= -1],cex=1,pch=16,col='red')
# vtRNA Interactome
id=which(data$gene_name %in% vt.Int)
for(i in 1:length(id)){
  if(!is.na(data$logFDR[id[i]]) & !is.na(data$logFC[id[i]])){
    if(abs(data$logFC[id[i]]) >= 1 & data$logFDR[id[i]] >= -log10(0.05)){
      points(data$logFC[id[i]],data$logFDR[id[i]],cex=1,pch=16,col='green')
    }else{
      points(data$logFC[id[i]],data$logFDR[id[i]],cex=1,pch=1,col='green')
    }
  }
}
# Boundaries
abline(h=-log10(0.05),lty='dashed',lwd=0.5)
abline(v=0,lty='solid',lwd=0.75)
abline(v=1,lty='dashed',lwd=0.5)
abline(v=-1,lty='dashed',lwd=0.5)
# Sig Gene Counts
text(x = 1.3*c(-bounds,bounds),y = 0.98*max(data$logFDR[is.finite(data$logFDR)],na.rm = T),labels = paste0('n = ',c(sum(data$logFDR >= -log10(0.05) & data$logFC <= -1,na.rm = T),sum(data$logFDR >= -log10(0.05) & data$logFC >= 1,na.rm = T))),pos = c(4,2),cex = 1.5,col = c('red','blue'))
#text(x=0,y=max(data$logFDR[is.finite(data$logFDR)],na.rm = T),labels=paste0('n = ',sum(data$logFDR >= -log10(0.05),na.rm = T)),pos=1,cex=1.3)
# Housekeeping genes
id=which(data$gene_name=='GAPDH')
points(data$logFC[id],data$logFDR[id],cex=1,pch=16,col='purple')
#text(x=data$logFC[id],y=data$logFDR[id],labels='GAPDH',pos=4,cex=1,col='purple')
id=which(data$gene_name=='UBC')
points(data$logFC[id],data$logFDR[id],cex=1,pch=16,col='purple')
#text(x=data$logFC[id],y=data$logFDR[id],labels='UBC',pos=4,cex=1,col='purple')
# Key genes
id='TBD'
#text(x=data$logFC[which(data$gene_name==id)],y=data$logFDR[which(data$gene_name==id)],labels=id,pos=4,cex=1,col='black')
#
#
id='TBD'
#text(x=data$logFC[which(data$gene_name==id)],y=data$logFDR[which(data$gene_name==id)],labels=id,pos=2,cex=1,col='black')
#
# Legend
legend('left',cex = 0.8,bty = 'n',legend=c('Upregulated','Downregulated','vtRNA Binders','Housekeeping'),fill = c('blue','red','green','purple'),col = c('blue','red','green','purple'))

### Volcano Plot, KO2

data=data.KO2
plot.title='HEK293T vs vt1-2 KO'
bounds=max(abs(data$logFC[is.finite(data$logFC) & is.na(data$logFDR)==F]),na.rm = T)
#
par(mar=c(5,5,3,1))
plot(NULL,NULL,xlim=1.3*c(-bounds,bounds),ylim=c(0,max(data$logFDR[is.finite(data$logFDR)],na.rm = T)),xlab=expression('log'[2]*'(KO/WT)'),ylab=expression('-log'[10]*'(FDR)'),main=plot.title,cex.lab=1.5,cex.axis=1.5,cex.main=1.5)
# Non-sigs
points(data$logFC[data$logFDR < -log10(0.05)],data$logFDR[data$logFDR < -log10(0.05)],cex=0.5,pch=1,col='grey')
# Low-up sigs
points(data$logFC[data$logFDR >= -log10(0.05) & data$logFC > 0 & data$logFC < 1],data$logFDR[data$logFDR >= -log10(0.05) & data$logFC > 0 & data$logFC < 1],cex=0.5,pch=1,col='grey')
# High-up sigs
points(data$logFC[data$logFDR >= -log10(0.05) & data$logFC >= 1],data$logFDR[data$logFDR >= -log10(0.05) & data$logFC >= 1],cex=1,pch=16,col='blue')
# Low-down sigs
points(data$logFC[data$logFDR >= -log10(0.05) & data$logFC < 0 & data$logFC > -1],data$logFDR[data$logFDR >= -log10(0.05) & data$logFC < 0 & data$logFC > -1],cex=0.5,pch=1,col='grey')
# High-down sigs
points(data$logFC[data$logFDR >= -log10(0.05) & data$logFC <= -1],data$logFDR[data$logFDR >= -log10(0.05) & data$logFC <= -1],cex=1,pch=16,col='red')
# vtRNA Interactome
id=which(data$gene_name %in% vt.Int)
for(i in 1:length(id)){
  if(!is.na(data$logFDR[id[i]]) & !is.na(data$logFC[id[i]])){
    if(abs(data$logFC[id[i]]) >= 1 & data$logFDR[id[i]] >= -log10(0.05)){
      points(data$logFC[id[i]],data$logFDR[id[i]],cex=1,pch=16,col='green')
    }else{
      points(data$logFC[id[i]],data$logFDR[id[i]],cex=1,pch=1,col='green')
    }
  }
}
# Boundaries
abline(h=-log10(0.05),lty='dashed',lwd=0.5)
abline(v=0,lty='solid',lwd=0.75)
abline(v=1,lty='dashed',lwd=0.5)
abline(v=-1,lty='dashed',lwd=0.5)
# Sig Gene Counts
text(x = 1.3*c(-bounds,bounds),y = 0.98*max(data$logFDR[is.finite(data$logFDR)],na.rm = T),labels = paste0('n = ',c(sum(data$logFDR >= -log10(0.05) & data$logFC <= -1,na.rm = T),sum(data$logFDR >= -log10(0.05) & data$logFC >= 1,na.rm = T))),pos = c(4,2),cex = 1.5,col = c('red','blue'))
#text(x=0,y=max(data$logFDR[is.finite(data$logFDR)],na.rm = T),labels=paste0('n = ',sum(data$logFDR >= -log10(0.05),na.rm = T)),pos=1,cex=1.3)
# Housekeeping genes
id=which(data$gene_name=='GAPDH')
points(data$logFC[id],data$logFDR[id],cex=1,pch=16,col='purple')
#text(x=data$logFC[id],y=data$logFDR[id],labels='GAPDH',pos=4,cex=1,col='purple')
id=which(data$gene_name=='UBC')
points(data$logFC[id],data$logFDR[id],cex=1,pch=16,col='purple')
#text(x=data$logFC[id],y=data$logFDR[id],labels='UBC',pos=4,cex=1,col='purple')
# Key genes
id='TBD'
#text(x=data$logFC[which(data$gene_name==id)],y=data$logFDR[which(data$gene_name==id)],labels=id,pos=4,cex=1,col='black')
#
#
id='TBD'
#text(x=data$logFC[which(data$gene_name==id)],y=data$logFDR[which(data$gene_name==id)],labels=id,pos=2,cex=1,col='black')
#
# Legend
legend('left',cex = 0.8,bty = 'n',legend=c('Upregulated','Downregulated','vtRNA Binders','Housekeeping'),fill = c('blue','red','green','purple'),col = c('blue','red','green','purple'))

### Volcano Plot, KO3

data=data.KO3
plot.title='HEK293T vs vt1-3 KO'
bounds=max(abs(data$logFC[is.finite(data$logFC) & is.na(data$logFDR)==F]),na.rm = T)
#
par(mar=c(5,5,3,1))
plot(NULL,NULL,xlim=1.3*c(-bounds,bounds),ylim=c(0,max(data$logFDR[is.finite(data$logFDR)],na.rm = T)),xlab=expression('log'[2]*'(KO/WT)'),ylab=expression('-log'[10]*'(FDR)'),main=plot.title,cex.lab=1.5,cex.axis=1.5,cex.main=1.5)
# Non-sigs
points(data$logFC[data$logFDR < -log10(0.05)],data$logFDR[data$logFDR < -log10(0.05)],cex=0.5,pch=1,col='grey')
# Low-up sigs
points(data$logFC[data$logFDR >= -log10(0.05) & data$logFC > 0 & data$logFC < 1],data$logFDR[data$logFDR >= -log10(0.05) & data$logFC > 0 & data$logFC < 1],cex=0.5,pch=1,col='grey')
# High-up sigs
points(data$logFC[data$logFDR >= -log10(0.05) & data$logFC >= 1],data$logFDR[data$logFDR >= -log10(0.05) & data$logFC >= 1],cex=1,pch=16,col='blue')
# Low-down sigs
points(data$logFC[data$logFDR >= -log10(0.05) & data$logFC < 0 & data$logFC > -1],data$logFDR[data$logFDR >= -log10(0.05) & data$logFC < 0 & data$logFC > -1],cex=0.5,pch=1,col='grey')
# High-down sigs
points(data$logFC[data$logFDR >= -log10(0.05) & data$logFC <= -1],data$logFDR[data$logFDR >= -log10(0.05) & data$logFC <= -1],cex=1,pch=16,col='red')
# vtRNA Interactome
id=which(data$gene_name %in% vt.Int)
for(i in 1:length(id)){
  if(!is.na(data$logFDR[id[i]]) & !is.na(data$logFC[id[i]])){
    if(abs(data$logFC[id[i]]) >= 1 & data$logFDR[id[i]] >= -log10(0.05)){
      points(data$logFC[id[i]],data$logFDR[id[i]],cex=1,pch=16,col='green')
    }else{
      points(data$logFC[id[i]],data$logFDR[id[i]],cex=1,pch=1,col='green')
    }
  }
}
# Boundaries
abline(h=-log10(0.05),lty='dashed',lwd=0.5)
abline(v=0,lty='solid',lwd=0.75)
abline(v=1,lty='dashed',lwd=0.5)
abline(v=-1,lty='dashed',lwd=0.5)
# Sig Gene Counts
text(x = 1.3*c(-bounds,bounds),y = 0.98*max(data$logFDR[is.finite(data$logFDR)],na.rm = T),labels = paste0('n = ',c(sum(data$logFDR >= -log10(0.05) & data$logFC <= -1,na.rm = T),sum(data$logFDR >= -log10(0.05) & data$logFC >= 1,na.rm = T))),pos = c(4,2),cex = 1.5,col = c('red','blue'))
#text(x=0,y=max(data$logFDR[is.finite(data$logFDR)],na.rm = T),labels=paste0('n = ',sum(data$logFDR >= -log10(0.05),na.rm = T)),pos=1,cex=1.3)
# Housekeeping genes
id=which(data$gene_name=='GAPDH')
points(data$logFC[id],data$logFDR[id],cex=1,pch=16,col='purple')
#text(x=data$logFC[id],y=data$logFDR[id],labels='GAPDH',pos=4,cex=1,col='purple')
id=which(data$gene_name=='UBC')
points(data$logFC[id],data$logFDR[id],cex=1,pch=16,col='purple')
#text(x=data$logFC[id],y=data$logFDR[id],labels='UBC',pos=4,cex=1,col='purple')
# Key genes
id='TBD'
#text(x=data$logFC[which(data$gene_name==id)],y=data$logFDR[which(data$gene_name==id)],labels=id,pos=4,cex=1,col='black')
#
#
id='TBD'
#text(x=data$logFC[which(data$gene_name==id)],y=data$logFDR[which(data$gene_name==id)],labels=id,pos=2,cex=1,col='black')
#
# Legend
legend('left',cex = 0.8,bty = 'n',legend=c('Upregulated','Downregulated','vtRNA Binders','Housekeeping'),fill = c('blue','red','green','purple'),col = c('blue','red','green','purple'))

### Volcano Plot, KO4c1

data=data.KO4c1
plot.title='HEK293T vs vt1-TKO c1'
bounds=max(abs(data$logFC[is.finite(data$logFC) & is.na(data$logFDR)==F]),na.rm = T)
#
par(mar=c(5,5,3,1))
plot(NULL,NULL,xlim=1.3*c(-bounds,bounds),ylim=c(0,max(data$logFDR[is.finite(data$logFDR)],na.rm = T)),xlab=expression('log'[2]*'(KO/WT)'),ylab=expression('-log'[10]*'(FDR)'),main=plot.title,cex.lab=1.5,cex.axis=1.5,cex.main=1.5)
# Non-sigs
points(data$logFC[data$logFDR < -log10(0.05)],data$logFDR[data$logFDR < -log10(0.05)],cex=0.5,pch=1,col='grey')
# Low-up sigs
points(data$logFC[data$logFDR >= -log10(0.05) & data$logFC > 0 & data$logFC < 1],data$logFDR[data$logFDR >= -log10(0.05) & data$logFC > 0 & data$logFC < 1],cex=0.5,pch=1,col='grey')
# High-up sigs
points(data$logFC[data$logFDR >= -log10(0.05) & data$logFC >= 1],data$logFDR[data$logFDR >= -log10(0.05) & data$logFC >= 1],cex=1,pch=16,col='blue')
# Low-down sigs
points(data$logFC[data$logFDR >= -log10(0.05) & data$logFC < 0 & data$logFC > -1],data$logFDR[data$logFDR >= -log10(0.05) & data$logFC < 0 & data$logFC > -1],cex=0.5,pch=1,col='grey')
# High-down sigs
points(data$logFC[data$logFDR >= -log10(0.05) & data$logFC <= -1],data$logFDR[data$logFDR >= -log10(0.05) & data$logFC <= -1],cex=1,pch=16,col='red')
# vtRNA Interactome
id=which(data$gene_name %in% vt.Int)
for(i in 1:length(id)){
  if(!is.na(data$logFDR[id[i]]) & !is.na(data$logFC[id[i]])){
    if(abs(data$logFC[id[i]]) >= 1 & data$logFDR[id[i]] >= -log10(0.05)){
      points(data$logFC[id[i]],data$logFDR[id[i]],cex=1,pch=16,col='green')
    }else{
      points(data$logFC[id[i]],data$logFDR[id[i]],cex=1,pch=1,col='green')
    }
  }
}
# Boundaries
abline(h=-log10(0.05),lty='dashed',lwd=0.5)
abline(v=0,lty='solid',lwd=0.75)
abline(v=1,lty='dashed',lwd=0.5)
abline(v=-1,lty='dashed',lwd=0.5)
# Sig Gene Counts
text(x = 1.3*c(-bounds,bounds),y = 0.98*max(data$logFDR[is.finite(data$logFDR)],na.rm = T),labels = paste0('n = ',c(sum(data$logFDR >= -log10(0.05) & data$logFC <= -1,na.rm = T),sum(data$logFDR >= -log10(0.05) & data$logFC >= 1,na.rm = T))),pos = c(4,2),cex = 1.5,col = c('red','blue'))
#text(x=0,y=max(data$logFDR[is.finite(data$logFDR)],na.rm = T),labels=paste0('n = ',sum(data$logFDR >= -log10(0.05),na.rm = T)),pos=1,cex=1.3)
# Housekeeping genes
id=which(data$gene_name=='GAPDH')
points(data$logFC[id],data$logFDR[id],cex=1,pch=16,col='purple')
#text(x=data$logFC[id],y=data$logFDR[id],labels='GAPDH',pos=4,cex=1,col='purple')
id=which(data$gene_name=='UBC')
points(data$logFC[id],data$logFDR[id],cex=1,pch=16,col='purple')
#text(x=data$logFC[id],y=data$logFDR[id],labels='UBC',pos=4,cex=1,col='purple')
# Key genes
id='TBD'
#text(x=data$logFC[which(data$gene_name==id)],y=data$logFDR[which(data$gene_name==id)],labels=id,pos=4,cex=1,col='black')
#
#
id='TBD'
#text(x=data$logFC[which(data$gene_name==id)],y=data$logFDR[which(data$gene_name==id)],labels=id,pos=2,cex=1,col='black')
#
# Legend
legend('left',cex = 0.8,bty = 'n',legend=c('Upregulated','Downregulated','vtRNA Binders','Housekeeping'),fill = c('blue','red','green','purple'),col = c('blue','red','green','purple'))

### Volcano Plot, KO4c2

data=data.KO4c2
plot.title='HEK293T vs vt1-TKO c2'
bounds=max(abs(data$logFC[is.finite(data$logFC) & is.na(data$logFDR)==F]),na.rm = T)
#
par(mar=c(5,5,3,1))
plot(NULL,NULL,xlim=1.3*c(-bounds,bounds),ylim=c(0,max(data$logFDR[is.finite(data$logFDR)],na.rm = T)),xlab=expression('log'[2]*'(KO/WT)'),ylab=expression('-log'[10]*'(FDR)'),main=plot.title,cex.lab=1.5,cex.axis=1.5,cex.main=1.5)
# Non-sigs
points(data$logFC[data$logFDR < -log10(0.05)],data$logFDR[data$logFDR < -log10(0.05)],cex=0.5,pch=1,col='grey')
# Low-up sigs
points(data$logFC[data$logFDR >= -log10(0.05) & data$logFC > 0 & data$logFC < 1],data$logFDR[data$logFDR >= -log10(0.05) & data$logFC > 0 & data$logFC < 1],cex=0.5,pch=1,col='grey')
# High-up sigs
points(data$logFC[data$logFDR >= -log10(0.05) & data$logFC >= 1],data$logFDR[data$logFDR >= -log10(0.05) & data$logFC >= 1],cex=1,pch=16,col='blue')
# Low-down sigs
points(data$logFC[data$logFDR >= -log10(0.05) & data$logFC < 0 & data$logFC > -1],data$logFDR[data$logFDR >= -log10(0.05) & data$logFC < 0 & data$logFC > -1],cex=0.5,pch=1,col='grey')
# High-down sigs
points(data$logFC[data$logFDR >= -log10(0.05) & data$logFC <= -1],data$logFDR[data$logFDR >= -log10(0.05) & data$logFC <= -1],cex=1,pch=16,col='red')
# vtRNA Interactome
id=which(data$gene_name %in% vt.Int)
for(i in 1:length(id)){
  if(!is.na(data$logFDR[id[i]]) & !is.na(data$logFC[id[i]])){
    if(abs(data$logFC[id[i]]) >= 1 & data$logFDR[id[i]] >= -log10(0.05)){
      points(data$logFC[id[i]],data$logFDR[id[i]],cex=1,pch=16,col='green')
    }else{
      points(data$logFC[id[i]],data$logFDR[id[i]],cex=1,pch=1,col='green')
    }
  }
}
# Boundaries
abline(h=-log10(0.05),lty='dashed',lwd=0.5)
abline(v=0,lty='solid',lwd=0.75)
abline(v=1,lty='dashed',lwd=0.5)
abline(v=-1,lty='dashed',lwd=0.5)
# Sig Gene Counts
text(x = 1.3*c(-bounds,bounds),y = 0.98*max(data$logFDR[is.finite(data$logFDR)],na.rm = T),labels = paste0('n = ',c(sum(data$logFDR >= -log10(0.05) & data$logFC <= -1,na.rm = T),sum(data$logFDR >= -log10(0.05) & data$logFC >= 1,na.rm = T))),pos = c(4,2),cex = 1.5,col = c('red','blue'))
#text(x=0,y=max(data$logFDR[is.finite(data$logFDR)],na.rm = T),labels=paste0('n = ',sum(data$logFDR >= -log10(0.05),na.rm = T)),pos=1,cex=1.3)
# Housekeeping genes
id=which(data$gene_name=='GAPDH')
points(data$logFC[id],data$logFDR[id],cex=1,pch=16,col='purple')
#text(x=data$logFC[id],y=data$logFDR[id],labels='GAPDH',pos=4,cex=1,col='purple')
id=which(data$gene_name=='UBC')
points(data$logFC[id],data$logFDR[id],cex=1,pch=16,col='purple')
#text(x=data$logFC[id],y=data$logFDR[id],labels='UBC',pos=4,cex=1,col='purple')
# Key genes
id='TBD'
#text(x=data$logFC[which(data$gene_name==id)],y=data$logFDR[which(data$gene_name==id)],labels=id,pos=4,cex=1,col='black')
#
#
id='TBD'
#text(x=data$logFC[which(data$gene_name==id)],y=data$logFDR[which(data$gene_name==id)],labels=id,pos=2,cex=1,col='black')
#
# Legend
legend('left',cex = 0.8,bty = 'n',legend=c('Upregulated','Downregulated','vtRNA Binders','Housekeeping'),fill = c('blue','red','green','purple'),col = c('blue','red','green','purple'))

### Volcano Plot, KO4c3

data=data.KO4c3
plot.title='HEK293T vs vt1-TKO c3'
bounds=max(abs(data$logFC[is.finite(data$logFC) & is.na(data$logFDR)==F]),na.rm = T)
#
par(mar=c(5,5,3,1))
plot(NULL,NULL,xlim=1.3*c(-bounds,bounds),ylim=c(0,max(data$logFDR[is.finite(data$logFDR)],na.rm = T)),xlab=expression('log'[2]*'(KO/WT)'),ylab=expression('-log'[10]*'(FDR)'),main=plot.title,cex.lab=1.5,cex.axis=1.5,cex.main=1.5)
# Non-sigs
points(data$logFC[data$logFDR < -log10(0.05)],data$logFDR[data$logFDR < -log10(0.05)],cex=0.5,pch=1,col='grey')
# Low-up sigs
points(data$logFC[data$logFDR >= -log10(0.05) & data$logFC > 0 & data$logFC < 1],data$logFDR[data$logFDR >= -log10(0.05) & data$logFC > 0 & data$logFC < 1],cex=0.5,pch=1,col='grey')
# High-up sigs
points(data$logFC[data$logFDR >= -log10(0.05) & data$logFC >= 1],data$logFDR[data$logFDR >= -log10(0.05) & data$logFC >= 1],cex=1,pch=16,col='blue')
# Low-down sigs
points(data$logFC[data$logFDR >= -log10(0.05) & data$logFC < 0 & data$logFC > -1],data$logFDR[data$logFDR >= -log10(0.05) & data$logFC < 0 & data$logFC > -1],cex=0.5,pch=1,col='grey')
# High-down sigs
points(data$logFC[data$logFDR >= -log10(0.05) & data$logFC <= -1],data$logFDR[data$logFDR >= -log10(0.05) & data$logFC <= -1],cex=1,pch=16,col='red')
# vtRNA Interactome
id=which(data$gene_name %in% vt.Int)
for(i in 1:length(id)){
  if(!is.na(data$logFDR[id[i]]) & !is.na(data$logFC[id[i]])){
    if(abs(data$logFC[id[i]]) >= 1 & data$logFDR[id[i]] >= -log10(0.05)){
      points(data$logFC[id[i]],data$logFDR[id[i]],cex=1,pch=16,col='green')
    }else{
      points(data$logFC[id[i]],data$logFDR[id[i]],cex=1,pch=1,col='green')
    }
  }
}
# Boundaries
abline(h=-log10(0.05),lty='dashed',lwd=0.5)
abline(v=0,lty='solid',lwd=0.75)
abline(v=1,lty='dashed',lwd=0.5)
abline(v=-1,lty='dashed',lwd=0.5)
# Sig Gene Counts
text(x = 1.3*c(-bounds,bounds),y = 0.98*max(data$logFDR[is.finite(data$logFDR)],na.rm = T),labels = paste0('n = ',c(sum(data$logFDR >= -log10(0.05) & data$logFC <= -1,na.rm = T),sum(data$logFDR >= -log10(0.05) & data$logFC >= 1,na.rm = T))),pos = c(4,2),cex = 1.5,col = c('red','blue'))
#text(x=0,y=max(data$logFDR[is.finite(data$logFDR)],na.rm = T),labels=paste0('n = ',sum(data$logFDR >= -log10(0.05),na.rm = T)),pos=1,cex=1.3)
# Housekeeping genes
id=which(data$gene_name=='GAPDH')
points(data$logFC[id],data$logFDR[id],cex=1,pch=16,col='purple')
#text(x=data$logFC[id],y=data$logFDR[id],labels='GAPDH',pos=4,cex=1,col='purple')
id=which(data$gene_name=='UBC')
points(data$logFC[id],data$logFDR[id],cex=1,pch=16,col='purple')
#text(x=data$logFC[id],y=data$logFDR[id],labels='UBC',pos=4,cex=1,col='purple')
# Key genes
id='TBD'
#text(x=data$logFC[which(data$gene_name==id)],y=data$logFDR[which(data$gene_name==id)],labels=id,pos=4,cex=1,col='black')
#
#
id='TBD'
#text(x=data$logFC[which(data$gene_name==id)],y=data$logFDR[which(data$gene_name==id)],labels=id,pos=2,cex=1,col='black')
#
# Legend
legend('left',cex = 0.8,bty = 'n',legend=c('Upregulated','Downregulated','vtRNA Binders','Housekeeping'),fill = c('blue','red','green','purple'),col = c('blue','red','green','purple'))

### vtRNA interactome map

# prepare data
CTRL.vti=which(abs(data.CTRL$logFC) >= 1 & data.CTRL$logFDR >= -log10(0.05) & data.CTRL$gene_name %in% vt.Int)
KO1.vti=which(abs(data.KO1$logFC) >= 1 & data.KO1$logFDR >= -log10(0.05) & data.KO1$gene_name %in% vt.Int)
KO2.vti=which(abs(data.KO2$logFC) >= 1 & data.KO2$logFDR >= -log10(0.05) & data.KO2$gene_name %in% vt.Int)
KO3.vti=which(abs(data.KO3$logFC) >= 1 & data.KO3$logFDR >= -log10(0.05) & data.KO3$gene_name %in% vt.Int)
KO4c1.vti=which(abs(data.KO4c1$logFC) >= 1 & data.KO4c1$logFDR >= -log10(0.05) & data.KO4c1$gene_name %in% vt.Int)
KO4c2.vti=which(abs(data.KO4c2$logFC) >= 1 & data.KO4c2$logFDR >= -log10(0.05) & data.KO4c2$gene_name %in% vt.Int)
KO4c3.vti=which(abs(data.KO4c3$logFC) >= 1 & data.KO4c3$logFDR >= -log10(0.05) & data.KO4c3$gene_name %in% vt.Int)
#
vti.mat=as.data.frame(matrix(NA,nrow=length(vt.Int),ncol = 8))
colnames(vti.mat)<-c('Prot','CTRL','KO1','KO2','KO3','KO4c1','KO4c2','KO4c3')
vti.mat$Prot=vt.Int
vti.mat$CTRL[vt.Int %in% data.CTRL$gene_name[CTRL.vti]]=data.CTRL$logFC[CTRL.vti[order(data.CTRL$gene_name[CTRL.vti])]]
vti.mat$KO1[vt.Int %in% data.KO1$gene_name[KO1.vti]]=data.KO1$logFC[KO1.vti[order(data.KO1$gene_name[KO1.vti])]]
vti.mat$KO2[vt.Int %in% data.KO2$gene_name[KO2.vti]]=data.KO2$logFC[KO2.vti[order(data.KO2$gene_name[KO2.vti])]]
vti.mat$KO3[vt.Int %in% data.KO3$gene_name[KO3.vti]]=data.KO3$logFC[KO3.vti[order(data.KO3$gene_name[KO3.vti])]]
vti.mat$KO4c1[vt.Int %in% data.KO4c1$gene_name[KO4c1.vti]]=data.KO4c1$logFC[KO4c1.vti[order(data.KO4c1$gene_name[KO4c1.vti])]]
vti.mat$KO4c2[vt.Int %in% data.KO4c2$gene_name[KO4c2.vti]]=data.KO4c2$logFC[KO4c2.vti[order(data.KO4c2$gene_name[KO4c2.vti])]]
vti.mat$KO4c3[vt.Int %in% data.KO4c3$gene_name[KO4c3.vti]]=data.KO4c3$logFC[KO4c3.vti[order(data.KO4c3$gene_name[KO4c3.vti])]]
#
vti.data=data.frame('x'=rep(1:7,each=nrow(vti.mat))-0.5,'y'=rep(nrow(vti.mat):1,times=7)-0.5,'col'=c(as.matrix(vti.mat[,-1])))
vti.data$col[vti.data$col>0]='blue';vti.data$col[vti.data$col<0]='red'

# graphing
par(mar=c(3,6,3,1),fig=c(0,1,0,1))
#
plot(NULL,NULL,main='vtRNA Protein Interactome',cex.main=1.5,xlim=c(0.3,ncol(vti.mat)-1.3),ylim=c(2,nrow(vti.mat)-2),xlab='',ylab='',xaxt='n',yaxt='n')
abline(v=1:6,h=1:(nrow(vti.mat)-1),col='grey',lwd=0.5)
points(vti.data$x,vti.data$y,col=vti.data$col,pch='-',cex=7)
axis(1,at = 1:7-0.5,labels = c('CTRLdel','vt1-1 KO','vt1-2 KO','vt1-3 KO','vt1-TKO c1','vt1-TKO c2','vt1-TKO c3'),las=1,cex.axis=1.1)
axis(2,at = nrow(vti.mat):1-0.5,labels = vt.Int,las=1,cex.axis=0.85)

### GSEA, biological processes

# ontology preparations
BP.annotations=msigdbr::msigdbr(db_species = 'HS',species = 'human',collection = 'C5',subcollection = 'BP')
All.annotations=msigdbr::msigdbr(db_species = 'HS',species = 'human',collection = 'C5')
GO.background=data.CPM$gene_id[rowSums(data.CPM[,3:ncol(data.CPM)]>0)>0]
write.table(GO.background,file = './02_Genes/GO_BACKGROUND.txt',quote = F,sep = '\t',row.names = F,col.names = F)
#
par(mar=c(5,5,3,1))

# CTRL
gene.list=data.CTRL$logFC; names(gene.list)<-data.CTRL$gene_id
GSEA.CTRL=GSEA(geneList = rev(na.omit(gene.list[order(gene.list)])),
               TERM2GENE = cbind(BP.annotations$gs_name,BP.annotations$ensembl_gene))
# KO1
gene.list=data.KO1$logFC; names(gene.list)<-data.KO1$gene_id
GSEA.KO1=GSEA(geneList = rev(na.omit(gene.list[order(gene.list)])),
              TERM2GENE = cbind(BP.annotations$gs_name,BP.annotations$ensembl_gene))
# KO2
gene.list=data.KO2$logFC; names(gene.list)<-data.KO2$gene_id
GSEA.KO2=GSEA(geneList = rev(na.omit(gene.list[order(gene.list)])),
              TERM2GENE = cbind(BP.annotations$gs_name,BP.annotations$ensembl_gene))
# KO3
gene.list=data.KO3$logFC; names(gene.list)<-data.KO3$gene_id
GSEA.KO3=GSEA(geneList = rev(na.omit(gene.list[order(gene.list)])),
              TERM2GENE = cbind(BP.annotations$gs_name,BP.annotations$ensembl_gene))
# KO4c1
gene.list=data.KO4c1$logFC; names(gene.list)<-data.KO4c1$gene_id
GSEA.KO4c1=GSEA(geneList = rev(na.omit(gene.list[order(gene.list)])),
                TERM2GENE = cbind(BP.annotations$gs_name,BP.annotations$ensembl_gene))
# KO4c2
gene.list=data.KO4c2$logFC; names(gene.list)<-data.KO4c2$gene_id
GSEA.KO4c2=GSEA(geneList = rev(na.omit(gene.list[order(gene.list)])),
                TERM2GENE = cbind(BP.annotations$gs_name,BP.annotations$ensembl_gene))
# KO4c3
gene.list=data.KO4c3$logFC; names(gene.list)<-data.KO4c3$gene_id
GSEA.KO4c3=GSEA(geneList = rev(na.omit(gene.list[order(gene.list)])),
                TERM2GENE = cbind(BP.annotations$gs_name,BP.annotations$ensembl_gene))

# Consolidate Data
GSEA.summary=as.data.frame(matrix(NA,nrow=length(GSEA.CTRL@geneSets),ncol = 8))
colnames(GSEA.summary)<-c('BioProc','CTRL','KO1','KO2','KO3','KO4c1','KO4c2','KO4c3')
GSEA.summary$BioProc=names(GSEA.CTRL@geneSets)
GSEA.summary$CTRL[GSEA.summary$BioProc %in% GSEA.CTRL@result$ID]=GSEA.CTRL@result$enrichmentScore
GSEA.summary$KO1[GSEA.summary$BioProc %in% GSEA.KO1@result$ID]=GSEA.KO1@result$enrichmentScore
GSEA.summary$KO2[GSEA.summary$BioProc %in% GSEA.KO2@result$ID]=GSEA.KO2@result$enrichmentScore
GSEA.summary$KO3[GSEA.summary$BioProc %in% GSEA.KO3@result$ID]=GSEA.KO3@result$enrichmentScore
GSEA.summary$KO4c1[GSEA.summary$BioProc %in% GSEA.KO4c1@result$ID]=GSEA.KO4c1@result$enrichmentScore
GSEA.summary$KO4c2[GSEA.summary$BioProc %in% GSEA.KO4c2@result$ID]=GSEA.KO4c2@result$enrichmentScore
GSEA.summary$KO4c3[GSEA.summary$BioProc %in% GSEA.KO4c3@result$ID]=GSEA.KO4c3@result$enrichmentScore
GSEA.summary=GSEA.summary[rowSums(!is.na(GSEA.summary[,-1]))>0,]
#
GSEA.bin=matrix(NA,nrow=nrow(GSEA.summary),ncol = ncol(GSEA.summary))
GSEA.bin[which(GSEA.summary>0)]='+'
GSEA.bin[which(GSEA.summary<0)]='-'
GSEA.bin[,1]=GSEA.summary$BioProc
colnames(GSEA.bin)<-colnames(GSEA.summary)
#
GSEA.bin2=GSEA.bin[rowSums(!is.na(GSEA.bin[,c(2,4:8)]))>0,]

# Plotting
plot.data=data.frame('y'=rep(7:1,each=nrow(GSEA.bin2))-0.5,'x'=rep(nrow(GSEA.bin2):1,times=7)-0.5,'p'=c(GSEA.bin2[,-1]),'col'=c(GSEA.bin2[,-1]))
plot.data$col[plot.data$col=='+']='blue';plot.data$col[plot.data$col=='-']='red'
par(mar=c(43,6,3,0.5),fig=c(0,1,0,1))
plot(NULL,NULL,main='Biological Process GSEA',cex.main=1.5,ylim=c(0,ncol(GSEA.bin2)-1),xlim=c(1.5,nrow(GSEA.bin2)-1.5),xlab='',ylab='',xaxt='n',yaxt='n')
abline(h=1:6,v=1:(nrow(GSEA.bin2)-1),col='grey',lwd=0.5)
points(plot.data$x,plot.data$y,col=plot.data$col,pch=15,cex=1.4)
axis(2,at = 7:1-0.5,labels = c('CTRLdel','*vt1-1 KO','vt1-2 KO','vt1-3 KO','vt1-TKO c1','vt1-TKO c2','vt1-TKO c3'),las=1,cex.axis=1.0)
axis(1,at = nrow(GSEA.bin2):1-0.5,labels = GSEA.bin2[,1],las=2,cex.axis=0.7)

### BP Ontology, rigorous vtRNA genes

# Load/tidy data
sig.find <- function(dat,sett='b'){
  if(sett=='b'){
    sigs=dat$gene_id[which(abs(dat$logFC)>=1 & dat$logFDR>= -log10(0.05))]
  }
  if(sett=='u'){
    sigs=dat$gene_id[which(dat$logFC>=1 & dat$logFDR>= -log10(0.05))]
  }
  if(sett=='d'){
    sigs=dat$gene_id[which(dat$logFC<=-1 & dat$logFDR>= -log10(0.05))]
  }
  return(sigs)
}
#
CTRL.sig=sig.find(data.CTRL,'b')
ko1.ups=sig.find(data.KO1,'u')
ko2.ups=sig.find(data.KO2,'u')
ko3.ups=sig.find(data.KO3,'u')
ko4c1.ups=sig.find(data.KO4c1,'u')
ko4c2.ups=sig.find(data.KO4c2,'u')
ko4c3.ups=sig.find(data.KO4c3,'u')
ko1.down=sig.find(data.KO1,'d')
ko2.down=sig.find(data.KO2,'d')
ko3.down=sig.find(data.KO3,'d')
ko4c1.down=sig.find(data.KO4c1,'d')
ko4c2.down=sig.find(data.KO4c2,'d')
ko4c3.down=sig.find(data.KO4c3,'d')
#
rigor.u=(ko4c1.ups[ko4c1.ups %in% ko4c2.ups & ko4c1.ups %in% ko4c3.ups & (ko4c1.ups %in% ko1.ups | ko4c1.ups %in% ko2.ups | ko4c1.ups %in% ko3.ups) & !(ko4c1.ups %in% CTRL.sig)])
rigor.d=(ko4c1.down[ko4c1.down %in% ko4c2.down & ko4c1.down %in% ko4c3.down & (ko4c1.down %in% ko1.down | ko4c1.down %in% ko2.down | ko4c1.down %in% ko3.down) & !(ko4c1.down %in% CTRL.sig)])
relaxed.u=(ko4c1.ups[ko4c1.ups %in% ko4c2.ups & ko4c1.ups %in% ko4c3.ups & (ko4c1.ups %in% ko1.ups | ko4c1.ups %in% ko2.ups | ko4c1.ups %in% ko3.ups)])
relaxed.d=(ko4c1.down[ko4c1.down %in% ko4c2.down & ko4c1.down %in% ko4c3.down & (ko4c1.down %in% ko1.down | ko4c1.down %in% ko2.down | ko4c1.down %in% ko3.down)])

# biological processes
GObp.rigU=enricher(gene=rigor.u,
                  universe = GO.background,
                  TERM2GENE = cbind(BP.annotations$gs_name,BP.annotations$ensembl_gene))
GObp.rigD=enricher(gene=rigor.d,
                  universe = GO.background,
                  TERM2GENE = cbind(BP.annotations$gs_name,BP.annotations$ensembl_gene))
GObp.relU=enricher(gene=relaxed.u,
                   universe = GO.background,
                   TERM2GENE = cbind(BP.annotations$gs_name,BP.annotations$ensembl_gene))
GObp.relD=enricher(gene=relaxed.d,
                   universe = GO.background,
                   TERM2GENE = cbind(BP.annotations$gs_name,BP.annotations$ensembl_gene))

### Venn Diagram

venn.diagram(list('vt1-TKO c1'=data.KO4c1$gene_id[which(data.KO4c1$logFDR >= -log10(0.05) & abs(data.KO4c1$logFC) >= 1)],'vt1-TKO c2'=data.KO4c2$gene_id[which(data.KO4c2$logFDR >= -log10(0.05) & abs(data.KO4c2$logFC) >= 1)],'vt1-TKO c3'=data.KO4c3$gene_id[which(data.KO4c3$logFDR >= -log10(0.05) & abs(data.KO4c3$logFC) >= 1)],'CTRLdel'=data.CTRL$gene_id[which(data.CTRL$logFDR >= -log10(0.05) & abs(data.CTRL$logFC) >= 1)]),'./01_Graphs/VennDiagram_CTRLvTKO.tiff',disable.logging = T)
venn.diagram(list('vt1-1 KO'=data.KO1$gene_id[which(data.KO1$logFDR >= -log10(0.05) & abs(data.KO1$logFC) >= 1)],'vt1-2 KO'=data.KO2$gene_id[which(data.KO2$logFDR >= -log10(0.05) & abs(data.KO2$logFC) >= 1)],'vt1-3 KO'=data.KO3$gene_id[which(data.KO3$logFDR >= -log10(0.05) & abs(data.KO3$logFC) >= 1)],'CTRLdel'=data.CTRL$gene_id[which(data.CTRL$logFDR >= -log10(0.05) & abs(data.CTRL$logFC) >= 1)]),'./01_Graphs/VennDiagram_CTRLvSKO.tiff',disable.logging = T)

### Genewiz Comparisons

# data loading
gw.KO1=as.data.frame(read.csv(paste0(bam.dir,'../2025-11-04_RNAseq/03_RESULTS/DiffEx_WTvKO1.txt'),header = T,sep = '\t',quote = ''))
gw.KO2=as.data.frame(read.csv(paste0(bam.dir,'../2025-11-04_RNAseq/03_RESULTS/DiffEx_WTvKO2.txt'),header = T,sep = '\t',quote = ''))
gw.KO3=as.data.frame(read.csv(paste0(bam.dir,'../2025-11-04_RNAseq/03_RESULTS/DiffEx_WTvKO3.txt'),header = T,sep = '\t',quote = ''))

# venn diagrams
venn.diagram(list('Illumina'=gw.KO1$gene_id[which(gw.KO1$logFDR >= -log10(0.05) & abs(gw.KO1$logFC) >= 1)],'Nanopore'=data.KO1$gene_id[which(data.KO1$logFDR >= -log10(0.05) & abs(data.KO1$logFC) >= 1)]),'./01_Graphs/VennDiagram_GWvP-KO1.tiff',disable.logging = T)
venn.diagram(list('Illumina'=gw.KO2$gene_id[which(gw.KO2$logFDR >= -log10(0.05) & abs(gw.KO2$logFC) >= 1)],'Nanopore'=data.KO2$gene_id[which(data.KO2$logFDR >= -log10(0.05) & abs(data.KO2$logFC) >= 1)]),'./01_Graphs/VennDiagram_GWvP-KO2.tiff',disable.logging = T)
venn.diagram(list('Illumina'=gw.KO3$gene_id[which(gw.KO3$logFDR >= -log10(0.05) & abs(gw.KO3$logFC) >= 1)],'Nanopore'=data.KO3$gene_id[which(data.KO3$logFDR >= -log10(0.05) & abs(data.KO3$logFC) >= 1)]),'./01_Graphs/VennDiagram_GWvP-KO3.tiff',disable.logging = T)


}










