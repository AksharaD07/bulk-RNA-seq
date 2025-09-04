library(edgeR)
library(gplots)
library(statmod)
setwd("C:/Users/User/Documents/Kushi_ran_seq/Gquadraplex_rna_seq/g_cov_s")
GenewiseCounts <- c()
Gene_coverage <- c()
X <- c()
index= 0
list_all = list.files("C:/Users/User/Documents/Kushi_ran_seq/Gquadraplex_rna_seq/g_S_cov/")
head(list_all)
for (filename in list_all) {  
  print(filename)
  index = index +1 
  A <- read.table(filename,header = F)
  A <- A[order(A$V5),]
  Genes <- A$V4
  gene_name <- A$V4
  GenewiseCounts <- cbind(GenewiseCounts,A$V7)
  colnames(GenewiseCounts)[index]= filename
}
head(GenewiseCounts)
head(Genes)
rownames(GenewiseCounts) <- Genes
colnames(GenewiseCounts) <- c(
  paste(rep("WT_UT",3),seq(1,3),sep = "_"),
  paste(rep("WT_N",3),seq(1,3),sep = "_"),
  paste(rep("WT_T4",2),seq(1,3),sep = "_"))

rrna <- c("Rvnr01","Rvnr02","Rvnr03")
mrna_mapped_reads <- (colSums(GenewiseCounts)-colSums(GenewiseCounts[which(rownames(GenewiseCounts)%in% rrna),]))/1000000
print(mrna_mapped_reads)
print(GenewiseCounts)
GenewiseCounts = GenewiseCounts[-which(rownames(GenewiseCounts) %in% rrna),]
print(GenewiseCounts)
group<- c(rep("WT_UT",3),rep("WT_N",3),rep("WT_T4",3))
print(group)

y<-DGEList(GenewiseCounts,group=group)
y$samples

plotMD(y,column=1)
abline(h=0,col="red",lty=2,lwd=2)

#keep <- rowSums(y$counts >= 10) >= ncol(GenewiseCounts)
#table(keep)
#y<-y[keep,keep.lib.sizes=FALSE]
y<-calcNormFactors(y)
y$samples

pch<- c(rep(25,3),rep(6,3),rep(10,3))
colors<- c(rep("red",3),rep("blue",3),rep("orange",3))
plotMDS(y,col=colors,pch = pch)
legend("top", legend=colnames(GenewiseCounts), pch=pch, col=colors,ncol = 1,cex = 0.8)

plotMD(y,column=1)
abline(h=0,col="red",lty=2,lwd=2)
design <- model.matrix(~0+group)

y<-estimateDisp(y,design,robust=TRUE)
plotBCV(y)
fit<-glmQLFit(y,design,robust=TRUE)
plotQLDisp(fit)

#heatmap
logCPM<-cpm(y,log=TRUE)
head(logCPM)
t_logCPM<-t(scale(t(logCPM)))
col.pan<-colorpanel(100,"green","yellow","red")
heatmap.2(t_logCPM, col=col.pan, Rowv=TRUE, scale="none", trace="none", dendrogram="column",  labRow = F,cexCol=1.4, symkey = F,key.par = list(cex=0.5), symm=F,symbreaks = FALSE,density.info="none", margin=c(10,9),lhei=c(2,10), lwid=c(2,6),key = TRUE, keysize = 2)

comparisons<-c("groupWT_N-groupWT_UT","groupWT_T4-groupWT_UT","groupWT_N-groupWT_T4")
x = comparisons[1] 			#for first comparative group
mvsw<-makeContrasts(x,levels=design)
res<-glmQLFTest(fit,contrast=mvsw)
W<- topTags(res,n = nrow(res$table))
W=as.data.frame(W)
head(W)

#anno=read.delim2("C:/Users/User/Documents/Kushi_ran_seq/ref_genome/annotation.bed", sep = "\t", header = F)
#gene_name=data.frame(anno$V4, anno$V5)
#colnames(gene_name)=c("RV_num", "name")
#rownames(gene_name)= gene_name$RV_num
#df_merge=merge(gene_name,W, by=0)
#df_merge$Row.names=NULL

#setwd("C:/Users/User/Documents/Kushi_ran_seq/Gquadraplex_rna_seq/dge_list/dge_nofilter_s")
#write.table(df_merge,file = "groupWT_N_groupWT_UT_s.csv", sep = "\t", col.names = T )

#GO ontology

goana(W)
