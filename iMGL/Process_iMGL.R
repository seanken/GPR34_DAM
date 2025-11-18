library(tximport)
library(tidyr)
library(dplyr)
library(DESeq2)
library(purrr)
library(qs)

print("Load data")
fils=qread("../Jul30/files.qs")

tx2gene=qread("../Jul30/tx2gene.qs")
txi <- tximport(fils, type = "salmon", tx2gene = tx2gene)

dat <- txi$counts
qsave(txi,"txi.qs")
meta=qread("../Jul30/meta.qs")
meta["Cond"]=factor(meta$Cond,levels=c("Control","KO"))
meta["Treatment"]=factor(meta$Treatment)
meta["Treatment"]=relevel(meta$Treatment,"DMSO")
print(levels(meta$Treatment))

print("Process with DESeq2")
dds <- DESeqDataSetFromTximport(txi, colData = meta, design = ~ Cond + batch)
##Filter out low count genes
keep <- rowSums(counts(dds)) >= 10
dds <- dds[keep, ]
qsave(dds,"dds.all.qs")

dds1=dds[,dds@colData$batch!="batch3"]
dds1=dds[,dds@colData$Treatment %in% c("DMSO","4B")]
dds1@colData["batch"]=factor(dds1@colData$batch)
dds1@colData["Treatment"]=factor(dds1@colData$Treatment)
dds1@colData["Treatment"]=relevel(dds1@colData$Treatment,"DMSO")

print("Get DE genes KO vs WT")
out1=map(c("DMSO","4B"),function(x){
    dds2=dds1[,dds1@colData$Treatment==x]
    dds2@design=~Cond+batch
    keep <- rowSums(counts(dds2)) >= 10
    dds2 <- dds2[keep, ]
    dds2 <- DESeq(dds2)
    res1 <- lfcShrink(dds2, coef="Cond_KO_vs_Control", type="normal")
    res1 <- res1[order(res1$padj), ]
    res1=data.frame(res1)
})
names(out1)=c("KO_vs_Control_DMSO","KO_vs_Control_4B")
map(out1,head)

#print(head(res1))

print("Get DE genes 4B vs DMSO")
out2=map(c("KO","Control"),function(x){
    print(paste("Running for",x))
    dds2=dds1[,dds1@colData$Cond==x]
    dds2@design=~Treatment+batch
    keep <- rowSums(counts(dds2)) >= 10
    dds2 <- dds2[keep, ]
    dds2 <- DESeq(dds2)
    res2 <- lfcShrink(dds2, coef="Treatment_4B_vs_DMSO", type="normal")
    res2 <- res2[order(res2$padj), ]
    res2=data.frame(res2)
    return(res2)
})
names(out2)=c("4B_vs_DMS0_in_KO","4B_vs_DMS0_in_Control")
map(out2,head)

print("Get DE genes for Myelin")
dds1=dds[,dds@colData$batch=="batch3"]
dds1@colData["batch"]=factor(dds1@colData$batch)
dds1@colData["Treatment"]=factor(dds1@colData$Treatment)
dds1@colData["Treatment"]=relevel(dds1@colData$Treatment,"NoMyelin")

print("KO vs Control")
out3=map(c("KO","Control"),function(x){
    print(paste("Running for",x))
    dds2=dds1[,dds1@colData$Cond==x]
    dds2@design=~Treatment
    keep <- rowSums(counts(dds2)) >= 10
    dds2 <- dds2[keep, ]
    dds2 <- DESeq(dds2)
    res2 <- lfcShrink(dds2, coef="Treatment_Myelin2hours_vs_NoMyelin", type="normal")
    res2 <- res2[order(res2$padj), ]
    res2=data.frame(res2)
    return(res2)
})
names(out3)=c("Myelin2hours_vs_NoMyelin_in_KO","Myelin2hours_vs_NoMyelin_in_Control")
map(out3,head)

out4=map(c("KO","Control"),function(x){
    print(paste("Running for",x))
    dds2=dds1[,dds1@colData$Cond==x]
    dds2@design=~Treatment
    keep <- rowSums(counts(dds2)) >= 10
    dds2 <- dds2[keep, ]
    dds2 <- DESeq(dds2)
    res2 <- lfcShrink(dds2, coef="Treatment_Myelin24hours_vs_NoMyelin", type="normal")
    res2 <- res2[order(res2$padj), ]
    res2=data.frame(res2)
    return(res2)
})
names(out4)=c("Myelin24hours_vs_NoMyelin_in_KO","Myelin24hours_vs_NoMyelin_in_Control")
map(out4,head)

out5=map(c("NoMyelin","Myelin2hours","Myelin24hours"),function(x){
    print(paste("Running for",x))
    dds2=dds1[,dds1@colData$Treatment==x]
    dds2@design=~Cond
    keep <- rowSums(counts(dds2)) >= 10
    dds2 <- dds2[keep, ]
    dds2 <- DESeq(dds2)
    res2 <- lfcShrink(dds2, coef="Cond_KO_vs_Control", type="normal")
    res2 <- res2[order(res2$padj), ]
    res2=data.frame(res2)
    return(res2)
})
names(out5)=c("KO_vs_Control_in_NoMyelin","KO_vs_Control_in_Myelin2hours","KO_vs_Control_in_Myelin24hours")
map(out5,head)



dds1=dds[,dds@colData$batch=="batch2"]
#dds1=dds[,dds@colData$Treatment %in% c("DMSO","4B")]
#ds1@colData["batch"]=factor(dds1@colData$batch)
dds1@colData["Treatment"]=factor(dds1@colData$Treatment)
dds1@colData["Treatment"]=relevel(dds1@colData$Treatment,"DMSO")
print("Get DE genes 1063 vs DMSO")
out6=map(c("KO","Control"),function(x){
    print(paste("Running for",x))
    dds2=dds1[,dds1@colData$Cond==x]
    dds2@design=~Treatment
    keep <- rowSums(counts(dds2)) >= 10
    dds2 <- dds2[keep, ]
    dds2 <- DESeq(dds2)
    res2 <- lfcShrink(dds2, coef="Treatment_1063_vs_DMSO", type="normal")
    res2 <- res2[order(res2$padj), ]
    res2=data.frame(res2)
    return(res2)
})
names(out6)=c("1063_vs_DMS0_in_KO","1063_vs_DMS0_in_Control")
map(out6,head)

print("Get DE genes Antagonist vs DMSO")
out7=map(c("KO","Control"),function(x){
    print(paste("Running for",x))
    dds2=dds1[,dds1@colData$Cond==x]
    dds2@design=~Treatment
    keep <- rowSums(counts(dds2)) >= 10
    dds2 <- dds2[keep, ]
    dds2 <- DESeq(dds2)
    res2 <- lfcShrink(dds2, coef="Treatment_Antagonist_vs_DMSO", type="normal")
    res2 <- res2[order(res2$padj), ]
    res2=data.frame(res2)
    return(res2)
})
names(out7)=c("Antagonist_vs_DMS0_in_KO","Antagonist_vs_DMS0_in_Control")
map(out7,head)

print("Get DE genes 4B vs DMSO batch2")
out8=map(c("KO","Control"),function(x){
    print(paste("Running for",x))
    dds2=dds1[,dds1@colData$Cond==x]
    dds2@design=~Treatment
    keep <- rowSums(counts(dds2)) >= 10
    dds2 <- dds2[keep, ]
    dds2 <- DESeq(dds2)
    res2 <- lfcShrink(dds2, coef="Treatment_4B_vs_DMSO", type="normal")
    res2 <- res2[order(res2$padj), ]
    res2=data.frame(res2)
    return(res2)
})
names(out8)=c("4B_vs_DMS0_in_KO_batch2","4B_vs_DMS0_in_Control_batch2")
map(out8,head)

print("Get DE genes 4B vs DMSO batch1")
dds1=dds[,dds@colData$batch=="batch1"]
#dds1=dds[,dds@colData$Treatment %in% c("DMSO","4B")]
#ds1@colData["batch"]=factor(dds1@colData$batch)
dds1@colData["Treatment"]=factor(dds1@colData$Treatment)
dds1@colData["Treatment"]=relevel(dds1@colData$Treatment,"DMSO")
out9=map(c("KO","Control"),function(x){
    print(paste("Running for",x))
    dds2=dds1[,dds1@colData$Cond==x]
    dds2@design=~Treatment
    keep <- rowSums(counts(dds2)) >= 10
    dds2 <- dds2[keep, ]
    dds2 <- DESeq(dds2)
    res2 <- lfcShrink(dds2, coef="Treatment_4B_vs_DMSO", type="normal")
    res2 <- res2[order(res2$padj), ]
    res2=data.frame(res2)
    return(res2)
})
names(out9)=c("4B_vs_DMS0_in_KO_batch1","4B_vs_DMS0_in_Control_batch1")
map(out9,head)







dds1=dds[,dds@colData$batch=="batch2"]
#dds1=dds[,dds@colData$Treatment %in% c("DMSO","4B")]
#ds1@colData["batch"]=factor(dds1@colData$batch)
dds1@colData["Treatment"]=factor(dds1@colData$Treatment)
dds1@colData["Treatment"]=relevel(dds1@colData$Treatment,"DMSO")
print("Get DE genes 1063 vs DMSO")
print("Get DE genes KO vs Control batch2")
out10=map(c("DMSO","4B"),function(x){
    print(paste("Running for",x))
    dds2=dds1[,dds1@colData$Treatment==x]
    dds2@design=~Cond
    keep <- rowSums(counts(dds2)) >= 10
    dds2 <- dds2[keep, ]
    dds2 <- DESeq(dds2)
    res2 <- lfcShrink(dds2, coef="Cond_KO_vs_Control", type="normal")
    res2 <- res2[order(res2$padj), ]
    res2=data.frame(res2)
    return(res2)
})
names(out10)=c("KO_vs_WT_in_DMSO_batch2","KO_vs_WT_in_4B_batch2")
map(out10,head)

print("Get DE genes KO vs Control batch1")
dds1=dds[,dds@colData$batch=="batch1"]
#dds1=dds[,dds@colData$Treatment %in% c("DMSO","4B")]
#ds1@colData["batch"]=factor(dds1@colData$batch)
dds1@colData["Treatment"]=factor(dds1@colData$Treatment)
dds1@colData["Treatment"]=relevel(dds1@colData$Treatment,"DMSO")
out11=map(c("DMSO","4B"),function(x){
    print(paste("Running for",x))
    dds2=dds1[,dds1@colData$Treatment==x]
    dds2@design=~Cond
    keep <- rowSums(counts(dds2)) >= 10
    dds2 <- dds2[keep, ]
    dds2 <- DESeq(dds2)
    res2 <- lfcShrink(dds2, coef="Cond_KO_vs_Control", type="normal")
    res2 <- res2[order(res2$padj), ]
    res2=data.frame(res2)
    return(res2)
})
names(out11)=c("KO_vs_WT_in_DMSO_batch1","KO_vs_WT_in_4B_batch1")
map(out11,head)


print("Combine DE")
DE=c(out1,out2,out3,out4,out5,out6,out7,out8,out9,out10,out11)
map(DE,head)


qsave(DE,"DE.all.qs")
qsave(dds,"dds.qs")

source("../Scripts/Enrich_FGSEA.R")
DE=map(DE,function(mrk){mrk["Gene"]=rownames(mrk); return(mrk)})
out=map(DE,function(df) RunEnrichment_GO_new(df=df,genes="Gene",Score="stat",organism="hsa"))

qsave(out,"GO.results.qs")

genes=qread("genes.CT.iMGL.padj.05.pctIn50.AUC.7.except.homeo.65.qs")
out=map(DE,function(df) RunEnrichment(df=df,genes="Gene",Score="stat",CleanTerms=genes,minSize=1))
qsave(out,"enrich.CT.qs")

source("../Scripts/LoadKegg.R")
out=map(DE,function(df) RunEnrichment_KEGG_human(df=df,genes="Gene",Score="stat"))
qsave(out,"Kegg.results.qs")

