library(Seurat)
source("../Scripts/load_Seurat.R")
source("../Scripts/RemoveDoublet.R")
library(dplyr);library(tidyr)
library(qs)

print("Basic Processing")
dat=readRDS("dat.droputils.200UMI.RDS")
seur=dir10X(dat=dat,minGenes=200,regress=c())
seur@assays$RNA@var.features=setdiff(seur@assays$RNA@var.features,c("Gpr34"))
source("../Scripts/Run_scGBM.R")
seur=Run_scGBM(seur,25,50000)
qsave(seur,"GBM/seur.qs")

print("Remove outlier samples (different cell type composition than others)")
seur=subset(seur,orig.ident!="s16" & orig.ident!="s1")

print("Get Mito")
mito=grep("^mt-",rownames(seur@assays$RNA@counts))
top=Matrix::colSums(seur@assays$RNA@counts[mito,])
bot=colSums(seur@assays$RNA@counts)
mn=top/bot
seur@meta.data["mito"]=mn[names(seur@active.ident)]

print("Get ribo")
mito=grep("^Rp[s,l]",rownames(seur@assays$RNA@counts))
top=Matrix::colSums(seur@assays$RNA@counts[mito,])
mn=top/bot
seur@meta.data["ribo"]=mn[names(seur@active.ident)]


print("Get doublet score")
source("../Scripts/RemoveDoublet.R")
seur=DoubletScores(seur)
qsave(seur,"GBM/seur.qs")

source("/stanley/levin_diamond/UpdatedTerra/Results/Azimuth.R")
print("Annotated with known reference")
ref=readRDS("/stanley/levin_diamond/UpdatedTerra/Results/Azimuth.ref.RDS")
meta=RunAzimuth(seur,ref)
seur@meta.data["predicted.subclass"]=meta[,"predicted.subclass"]
seur@meta.data["predicted.subclass.score"]=meta[,"predicted.subclass.score"]
qsave(seur,"GBM/seur.qs")


tab<-seur@meta.data %>% group_by(seurat_clusters) %>% summarise(Mean=mean(predicted.subclass=="Micro-PVM")) %>% as.data.frame()
seur@meta.data["CellType"]="NotMicro"
seur@meta.data[seur@meta.data$seurat_clusters %in% tab[tab[,2]>.8,1],"CellType"]="Micro"
qsave(seur,"GBM/seur.qs")


seur=subset(seur,CellType=="Micro")
seur<-FindVariableFeatures(seur)
seur@assays$RNA@var.features=setdiff(seur@assays$RNA@var.features,c("Gpr34"))
seur=Run_scGBM(seur,10,nCells=30000)
qsave(seur,"GBM/seur.micro.qs")

seur = FindClusters(seur,resolution=1.5)
seur@meta.data["Cst7"]=seur@assays$RNA@counts["Cst7",]
tab=seur@meta.data %>% group_by(seurat_clusters) %>% summarise(Mean=mean(Cst7>0)) %>% as.data.frame()
seur@meta.data["CellType"]="Homeostatic"
seur@meta.data[seur@meta.data$seurat_clusters %in% tab[tab[,2]>.15,1],"CellType"]="DAMs"
seur@meta.data[seur@meta.data$seurat_clusters==25,"CellType"]="Ms4a7"
seur@meta.data[seur@meta.data$seurat_clusters==22,"CellType"]="Interferon"
seur@meta.data[seur@meta.data$seurat_clusters==21,"CellType"]="Cycling"
seur=subset(seur,seurat_clusters!=18 & seurat_clusters!=24 & seurat_clusters!=27) #remove possible doublets

print("Add condition")
tab=qread("condition.to.sample.qs")
rownames(tab)=tab[,1]
for(i in colnames(tab)[2:4]){seur@meta.data[i]=tab[as.character(seur@meta.data$orig.ident),i]}
qsave(seur,"GBM/seur.micro.clean.qs")

print("Add batch")
tab=qread("GBM/cond.info.qs")
seur@meta.data["batch"]=tab[as.character(seur@meta.data[,"orig.ident"]),"batch"]

system("mkdir GBM/BasicOutput")
system("mkdir GBM/BasicOutput/CellComp")
system("mkdir GBM/BasicOutput/DE")
system("mkdir GBM/BasicOutput/Enrich")
system("mkdir GBM/BasicOutput/IdoScore")

source("../Scripts/RunPropel.R")
source("../Scripts/EdgeR_pb_new_agg.R")
source("../Scripts/Enrich_FGSEA.R")

print("Test for changes in cell type composition")
seur@meta.data["orig.ident"]=as.character(seur@meta.data[,"orig.ident"])
mrk2=runPropel(subset(seur,AD=="5xFAD"),~0+GPR34+batch,"GPR34KO-GPR34WT","orig.ident","CellType")
mrk1=runPropel(subset(seur,AD=="WT"),~0+GPR34+batch,"GPR34KO-GPR34WT","orig.ident","CellType")
mrk1["Type"]="WT"
mrk2["Type"]="5xFAD"
mrk1["CellType"]=rownames(mrk1)
mrk2["CellType"]=rownames(mrk2)
mrk=rbind(mrk1,mrk2)
mrk=mrk[order(mrk$FDR),]
mrk["FDR_joint"]=p.adjust(mrk$P.Value,"fdr")
write.table(mrk,"GBM/BasicOutput/CellComp/CellComp.txt",row.names=F,quote=F,sep="\t")



print("Run DE")

DE=lapply(c("WT","5xFAD"),function(x){
    seur2=subset(seur,AD==x)
    seur2@meta.data["GPR34"]=factor(seur2@meta.data[,"GPR34"],c("WT","KO"))
    mrk=combDE_edgeR(seur2,kowt="GPR34",useFilt=F,form = ~condition+batch)
    mrk["Type"]=x
    mrk["Gene"]=rownames(mrk)
    return(mrk)
})

names(DE)=c("WT","5xFAD")

saveRDS(DE,"GBM/BasicOutput/DE/DE.RDS")
library(openxlsx)
write.xlsx(DE,"GBM/BasicOutput/DE/DE.xlsx")



print("Run DE between 5xFAD and WT")
DE2=lapply(c("WT","KO"),function(x){
    seur2=subset(seur,GPR34==x)
    seur2@meta.data["AD"]=factor(seur2@meta.data[,"AD"],c("WT","5xFAD"))
    mrk=combDE_edgeR(seur2,kowt="AD",useFilt=F,form = ~condition+batch)
    mrk["Type"]=x
    mrk["Gene"]=rownames(mrk)
    return(mrk)
})

names(DE2)=c("WT","KO")

saveRDS(DE2,"GBM/BasicOutput/DE/DE.5xFAD.RDS")
library(openxlsx)
write.xlsx(DE2,"GBM/BasicOutput/DE/DE.5xFAD.xlsx")


print("Test for enrichment with GSEA for Kegg and GO")
#Kegg=lapply(DE,function(x){
#    x["Score"]=-sign(x$logFC)*log(x$pval_fdrtools)
#    out=RunEnrichment_KEGG(df=x,genes="Gene",Score="Score")
#})
#names(Kegg)=names(DE)

#saveRDS(Kegg,"GBM/BasicOutput/Enrich/Kegg.RDS")
#write.xlsx(Kegg,"GBM/BasicOutput/Enrich/Kegg.xlsx")


Go=lapply(DE,function(x){
    x["Score"]=-sign(x$logFC)*log(x$pval_fdrtools)
    out=RunEnrichment_GO_new(df=x,genes="Gene",Score="Score")
})
names(Go)=names(DE)

saveRDS(Go,"GBM/BasicOutput/Enrich/Go.RDS")
write.xlsx(Go,"GBM/BasicOutput/Enrich/Go.xlsx")


Go2=lapply(DE2,function(x){
    x["Score"]=-sign(x$logFC)*log(x$pval_fdrtools)
    out=RunEnrichment_GO_new(df=x,genes="Gene",Score="Score")
})
names(Go2)=names(DE2)
saveRDS(Go2,"GBM/BasicOutput/Enrich/Go.5xFAD.RDS")
write.xlsx(Go2,"GBM/BasicOutput/Enrich/Go.5xFAD.xlsx")


print("Score with Ido Amit gene list")
genes=readRDS("/stanley/levin_dr/ssimmons/GPR34/SingleCell/NewData_May10/InitLook/data/UpdatedAnalysis/genes.Ido.no.Gpr34.RDS")
seur=AddModuleScore(seur,genes)
seur@meta.data["Score_ido"]=seur@meta.data$Cluster1-seur@meta.data$Cluster2
source("/stanley/levin_dr/ssimmons/GPR34/SingleCell/NewData_May10/InitLook/data/UpdatedAnalysis/KNN.test.R")
meta=seur@meta.data
out=lapply(names(DE),function(x){
    TestScore_perm(meta[meta$AD==x,],"Score_ido","GPR34")
})
names(out)=names(DE)
library(purrr)
out=map(out,function(x) data.frame(stat=names(x),quant=as.numeric(x)))
out=map(out,function(x){val=200*pnorm(-x[2,2]);rbind(x,c("pvalMHC",val))})
saveRDS(out,"GBM/BasicOutput/IdoScore/score.RDS")
write.xlsx(out,"GBM/BasicOutput/IdoScore/score.xlsx")






meta["GBM1"]=seur@reductions$gbm@cell.embeddings[,1]
out=lapply(names(DE),function(x){
    TestScore_perm(meta[meta$AD==x,],"GBM1","GPR34")
})
names(out)=names(DE)
library(purrr)
out=map(out,function(x) data.frame(stat=names(x),quant=as.numeric(x)))
out=map(out,function(x){val=200*pnorm(-x[2,2]);rbind(x,c("pvalMHC",val))})
saveRDS(out,"GBM/BasicOutput/IdoScore/GBMscore.RDS")
write.xlsx(out,"GBM/BasicOutput/IdoScore/GBM.score.xlsx")



out=lapply(DE,function(x){
    x["Score"]=-sign(x$logFC)*log(x$pval_fdrtools)
    out=RunEnrichment(df=x,genes="Gene",Score="Score",CleanTerms=genes)
})
names(out)=names(DE)
saveRDS(out,"GBM/BasicOutput/IdoScore/enrich.Ido.RDS")
write.xlsx(out,"GBM/BasicOutput/IdoScore/enrich.Ido.xlsx")

out=lapply(DE2,function(x){
    x["Score"]=-sign(x$logFC)*log(x$pval_fdrtools)
    out=RunEnrichment(df=x,genes="Gene",Score="Score",CleanTerms=genes)
})
names(out)=names(DE2)
saveRDS(out,"GBM/BasicOutput/IdoScore/enrich.Ido.AD.RDS")
write.xlsx(out,"GBM/BasicOutput/IdoScore/enrich.Ido.AD.xlsx")

genes=readRDS("/stanley/sheng-lab/ssimmons/GPR34/ForPaper/outside/genes.genesets.RDS")
out=lapply(DE,function(x){
    x["Score"]=-sign(x$logFC)*log(x$pval_fdrtools)
    out=RunEnrichment(df=x,genes="Gene",Score="Score",CleanTerms=genes)
})
names(out)=names(DE)
saveRDS(out,"GBM/BasicOutput/Enrich/Boris.genes.RDS")
write.xlsx(out,"GBM/BasicOutput/Enrich/Boris.genes.xlsx")

out=lapply(DE2,function(x){
    x["Score"]=-sign(x$logFC)*log(x$pval_fdrtools)
    out=RunEnrichment(df=x,genes="Gene",Score="Score",CleanTerms=genes)
})
names(out)=names(DE2)
saveRDS(out,"GBM/BasicOutput/Enrich/Boris.genes.5xFAD.RDS")
write.xlsx(out,"GBM/BasicOutput/Enrich/Boris.genes.5xFAD.xlsx")


genes=readRDS("/stanley/sheng-lab/ssimmons/GPR34/ForPaper/SingleCell/Feb28/GBM/Images/DiseaseSets_Zohreh.rds")

out=lapply(DE,function(x){
    x["Score"]=-sign(x$logFC)*log(x$pval_fdrtools)
    out=RunEnrichment(df=x,genes="Gene",Score="Score",CleanTerms=genes)
})
names(out)=names(DE)
saveRDS(out,"GBM/BasicOutput/IdoScore/enrich.Disease.RDS")
write.xlsx(out,"GBM/BasicOutput/IdoScore/enrich.Disease.xlsx")

out2=lapply(DE2,function(x){
    x["Score"]=-sign(x$logFC)*log(x$pval_fdrtools)
    out=RunEnrichment(df=x,genes="Gene",Score="Score",CleanTerms=genes)
})
names(out2)=names(DE2)
saveRDS(out2,"GBM/BasicOutput/IdoScore/enrich.Disease.AD.RDS")
write.xlsx(out2,"GBM/BasicOutput/IdoScore/enrich.Ido.Disease.AD.xlsx")

source("../Scripts/LoadKegg.R")
out=lapply(DE,function(x){RunEnrichment_KEGG_mouse(df=x,useScore=T)})
names(out)=names(DE)
saveRDS(out,"GBM/BasicOutput/Enrich/Kegg.RDS")
write.xlsx(out,"GBM/BasicOutput/Enrich/Kegg.xlsx")

out2=lapply(DE2,function(x){RunEnrichment_KEGG_mouse(df=x,useScore=T)})
names(out2)=names(DE2)
saveRDS(out2,"GBM/BasicOutput/Enrich/Kegg.5xFAD.RDS")
write.xlsx(out2,"GBM/BasicOutput/Enrich/Kegg.5xFAD.xlsx")



combinePval<-function(pval1,pval2,effectSize1,effectSize2,useLog=F)
{
    if(useLog){
        effectSize1=log(effectSize1)
        effectSize2=log(effectSize2)
    }
    Z1=-sign(effectSize1)*qnorm(pval1)
    Z2=-sign(effectSize2)*qnorm(pval2)
    Z=Z1+Z2
    pval=2*pnorm(-abs(Z),sd=sqrt(2))
    return(pval)

}

library(ggplot2);library(cowplot);theme_set(theme_cowplot());library(purrr)
plotGeneSets<-function(out,out2=NULL,pathways=NULL,pathwayCol="pathway",maxPath=-1,sigOnly=T)
{
    if(!is.null(out2))
    {
        out=c(out,out2)
    }

    names(out)=c("GPR34 KO vs WT","GPR34 KO 5xFAD vs 5xFAD","5xFAD vs WT","GPR34 KO 5xFAD vs GPR34 KO")
    for(i in names(out)){out[[i]]["Name"]=i}
    dat=do.call(rbind,out)
    if("ont" %in% colnames(dat))
    {
        dat=dat[dat$ont!="CC",]
    }
    dat["Name"]=factor(dat[,"Name"],c("GPR34 KO vs WT","GPR34 KO 5xFAD vs 5xFAD","5xFAD vs WT","GPR34 KO 5xFAD vs GPR34 KO"))
    dat["pathway"]=dat[,pathwayCol]
    dat["pathway"]=map_chr(dat[,"pathway"],function(x) strsplit(x," - Mus musculus")[[1]][1])
    if(maxPath>1)
    {

        dat1=dat[dat$Name=="GPR34 KO vs WT",]
        dat2=dat[dat$Name=="GPR34 KO 5xFAD vs 5xFAD",]
        pathways=unique(c(dat1[1:maxPath,"pathway"],dat2[1:maxPath,"pathway"]))

    }
    if(maxPath>1 & sigOnly)
    {

        dat1=dat[dat$Name=="GPR34 KO vs WT" & dat$padj<.05 & !is.na(dat$padj),]
        dat2=dat[dat$Name=="GPR34 KO 5xFAD vs 5xFAD" & dat$padj<.05 & !is.na(dat$padj),]
        pathways=unique(c(dat1[1:maxPath,"pathway"],dat2[1:maxPath,"pathway"]))

    }
    print(pathways)
    if(!is.null(pathways)){dat=dat[dat$pathway %in% pathways,]}

    p=ggplot(dat,aes(x=Name,y=pathway,fill=NES,color=padj<.05,size=-log(pval,10)))+geom_point(shape=21)+xlab("")+ylab("")+theme(axis.text.x = element_text(angle = 45, hjust = 1))+scale_color_manual(values=c("white","black"))+scale_fill_gradient2(low="blue",high="red")+geom_vline(xintercept=2.5,linetype="dotted")
    return(p)
}

plotByCellType<-function(Kegg)
{
    cells=unique(map_chr(names(Kegg),function(x) strsplit(x,"_")[[1]][1]))
    for(cell in cells)
    {
        print(cell)
        filename=paste0("Images/Kegg.",sub("/","_",sub("-","_",cell)),".pdf")
        print(filename)
        out=Kegg[sub("^",paste0(cell,"_"),c("KOWT_WTWT","KOHET_WTHET","WTHET_WTWT","KOHET_KOWT"))]
        if(min(map_dbl(out,function(x) dim(x)[1]))>0)
        {
            p=plotGeneSets(out,maxPath=10,pathwayCol="description",sigOnly=F)
            ggsave(filename,p,width=10,height=10)
        }
        
    }
}

plotByCellTypeGO<-function(Kegg)
{
    cells=unique(map_chr(names(Kegg),function(x) strsplit(x,"_")[[1]][1]))
    for(cell in cells)
    {
        print(cell)
        filename=paste0("Images/GO.",sub("/","_",sub("-","_",cell)),".pdf")
        print(filename)
        out=Kegg[sub("^",paste0(cell,"_"),c("KOWT_WTWT","KOHET_WTHET","WTHET_WTWT","KOHET_KOWT"))]
        if(min(map_dbl(out,function(x) dim(x)[1]))>0)
        {
            p=plotGeneSets(out,maxPath=15,pathwayCol="desc",sigOnly=F)
            ggsave(filename,p,width=10,height=10)
        }
        
    }
}
