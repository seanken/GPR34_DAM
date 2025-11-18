print("Set up")
library(qs);
library(Seurat)
library(purrr)
library(dplyr);library(tidyr)

dat=readRDS("counts.CellRanger.DS.RDS")

source("../Scripts/load_Seurat.R")


print("Initial Processing")
seur=dir10X(dat=dat,regress=c(),minGenes=150)

source("../Scripts/Run_scGBM.R")
seur=Run_scGBM(seur,25,30000)
#seur=FindClusters(seur,resolution=1.5)

source("../Scripts/RemoveDoublet.R")
seur=DoubletScores(seur)

qsave(seur,"seur.init.qs")



print("Get QC")
lst=system("ls RunQC/o*txt",intern=T)
out=map(lst,function(x){
    dat=read.table(x,header=T)
    samp=sub(".txt","",strsplit(x,"out.",fixed=T)[[1]][2],fixed=T)
    rownames(dat)=sub("^",paste0(samp,"_"),dat[,1])
    dat["Name"]=rownames(dat)
    print(head(dat))
    dat=dat[intersect(rownames(dat),names(seur@active.ident)),]
    for(i in 2:10){dat[i]=100*dat[,i]/dat[,"total"]}
    print(dim(dat))
    return(dat)
})
dat=do.call(rbind,out)
for(i in colnames(dat)){seur@meta.data[i]=dat[names(seur@active.ident),i]}

mito=grep("^mt",rownames(seur@assays$RNA@counts),value=T)
seur@meta.data["mito"]=100*colSums(seur@assays$RNA@counts[mito,])/colSums(seur@assays$RNA@counts)

qsave(seur,"seur.withQC.qs")

print("Remove doublets and cell type annotation")
source("../Scripts/Azimuth.R")
ref=readRDS("Azimuth.ref.RDS")
meta=RunAzimuth(seur,ref)
qsave(meta,"meta.azi.qs")
print("Up to here!")

seur=subset(seur,seurat_clusters!=0)
seur=RunUMAP(seur,dims=1:25,reduction="gbm")
seur=FindNeighbors(seur,dims=1:25,reduction="gbm");seur=FindClusters(seur,resolution=1.5)
qsave(seur,"seur.nocentralblod.qs")

tab=qread("mapClustsToTypes.qs")
colnames(tab)[1]="CellType"
seur@meta.data["Name"]=rownames(seur@meta.data)
meta=inner_join(seur@meta.data,tab)
rownames(meta)=meta[,"Name"]
meta=meta[names(seur@active.ident),]
seur@meta.data["CellType"]=meta[,"CellType"]


qsave(seur,"seur.init.CTlabels.qs")

print("Got up to here!")

seur=subset(seur,cells=names(seur@active.ident)[!(seur@meta.data$CellType %in% c("Inhibitory--Meis2+","Lower Layer Cortex","Doublet","NP SUB","L2/3"))] )

tab=qread("cond.info.qs")
for(i in colnames(tab)[1:4]){seur@meta.data[i]=tab[as.character(seur@meta.data[,"orig.ident"]),i]}

qsave(seur,"seur.almostcur.qs")


print("Improve ODC/OPC clustering")
seur@meta.data["orig.ident"]=as.character(seur@meta.data[,"orig.ident"])
seur=subset(seur,CellType %in% c("Oligo","OPC"))
seur=FindVariableFeatures(seur)
seur=Run_scGBM(seur,15)
seur = FindClusters(seur,resolution=1.2)
seur@meta.data["CellType"]="ODC"
seur@meta.data[seur@meta.data[,"seurat_clusters"] %in% c(8,10,11),"CellType"]="Doublet"
seur@meta.data[seur@meta.data[,"seurat_clusters"] %in% c(3),"CellType"]="OPC"
qsave(seur,"seur.oligo.only.with.doublets.qs")
oligo=seur 
seur=qread("seur.almostcur.qs")
seur@meta.data[names(oligo@active.ident),"CellType"]=oligo@meta.data["CellType"]
seur=subset(seur,CellType!="Doublet")
qsave(seur,"seur.cur.qs")

print("Remove CA3 doublets")
seur=subset(seur,CellType=="CA3")
seur=FindVariableFeatures(seur)
seur=Run_scGBM(seur,15)
qsave(seur,"seur.ca3.only.with.doublets.qs")
ca3=seur
seur=qread("seur.cur.qs")
seur@meta.data[names(ca3@active.ident)[ca3@meta.data$seurat_clusters %in% c(6,9,10,11)],"CellType"]="Doublet"
seur=subset(seur,CellType!="Doublet")
qsave(seur,"seur.cur.qs")




source("RunDE_new.R")
#seur@meta.data["CellType"]=seur@meta.data[,"CellType_New"]
DE=RunDE(seur,1000,form=~condition+batch)

qsave(DE,"DE.EdgeR.results.qs")

source("../Scripts/Enrich_FGSEA.R")
out=map(DE[map_dbl(DE,function(x) dim(x)[1])>500],function(x){x["Score"]=-sign(x[,"logFC"])*log(x[,"pval_fdrtools"]);print(head(x));RunEnrichment_GO_new(df=x,genes="Gene",Score="Score")})
qsave(out,"GO.enrich.qs")

load("/stanley/sheng-lab/ssimmons/GPR34/ForPaper/SingleCell/Feb28/UpdatedJan2023/GBM/DiseaseSets_Zohreh.rda")
source("../Scripts/Enrich_FGSEA.R")
out=map(DE,function(x){x["Score"]=-sign(x[,"logFC"])*log(x[,"pval_fdrtools"]);print(head(x));RunEnrichment(df=x,CleanTerms=Terms,genes="Gene",Score="Score")})
qsave(out,"Disease.enrich.qs")

source("../Scripts/RunPropel.R")
seur@meta.data["orig.ident"]=as.character(seur@meta.data[,"orig.ident"])
mrk1=runPropel(subset(seur,AD=="WT"),~0+GPR34+batch,"GPR34KO-GPR34WT","orig.ident","CellType")
mrk2=runPropel(subset(seur,AD!="WT"),~0+GPR34+batch,"GPR34KO-GPR34WT","orig.ident","CellType")
ret=list("WT"=mrk1,"AD"=mrk2)
qsave(ret,"CellComp.qs")

print("Subcluster Microglia")
seur=subset(seur,CellType=="Microglia")
seur=FindVariableFeatures(seur)
seur@assays$RNA@var.features=setdiff(seur@assays$RNA@var.features,c("Gpr34"))
seur=Run_scGBM(seur,15)  

seur = FindClusters(seur,resolution=.3) 
seur@meta.data["CellType"]="DAM"
seur@meta.data[seur@meta.data$seurat_clusters==3,"CellType"]="Macrophages"
seur@meta.data[seur@meta.data$seurat_clusters==0,"CellType"]="Homeostatic"
qsave(seur,"seur.micro.only.qs")
seur@meta.data["orig.ident"]=as.character(seur@meta.data[,"orig.ident"])
mrk1=runPropel(subset(seur,AD=="WT"),~0+GPR34+batch,"GPR34KO-GPR34WT","orig.ident","CellType")
mrk2=runPropel(subset(seur,AD!="WT"),~0+GPR34+batch,"GPR34KO-GPR34WT","orig.ident","CellType")
ret=list("WT"=mrk1,"AD"=mrk2)
qsave(ret,"Microglia.subtype.propel.qs")

print("Subcluster Oligo's")
seur=qread("seur.cur.qs")
seur@meta.data["orig.ident"]=as.character(seur@meta.data[,"orig.ident"])
seur=subset(seur,CellType %in% c("ODC"))
seur=FindVariableFeatures(seur)
seur=Run_scGBM(seur,15)
#seur = FindClusters(seur,resolution=1.2)

qsave(seur,"seur.oligo.qs")
oligo=seur 
seur=qread("seur.cur.qs")


seur=subset(seur,CellType!="Doublet")
qsave(seur,"seur.oligo.only.qs")
mrk1=runPropel(subset(seur,AD=="WT"),~0+GPR34+batch,"GPR34KO-GPR34WT","orig.ident","CellType")
mrk2=runPropel(subset(seur,AD!="WT"),~0+GPR34+batch,"GPR34KO-GPR34WT","orig.ident","CellType")
ret=list("WT"=mrk1,"AD"=mrk2)
qsave(ret,"Oligo.subtype.propel.qs")

print("Subcluster Astrocytes")
seur=qread("seur.cur.qs")
seur@meta.data["orig.ident"]=as.character(seur@meta.data[,"orig.ident"])
seur=subset(seur,CellType=="Astro")
seur=FindVariableFeatures(seur)
seur=Run_scGBM(seur,15) 
seur@meta.data["CellType"]="GFAP-"
seur@meta.data[seur@meta.data$seurat_clusters %in% c(6,11),"CellType"]="GFAP+"
seur@meta.data[seur@meta.data$seurat_clusters %in% c(5),"CellType"]="DAA"
qsave(seur,"seur.astro.only.qs")
mrk1=runPropel(subset(seur,AD=="WT"),~0+GPR34+batch,"GPR34KO-GPR34WT","orig.ident","CellType")
mrk2=runPropel(subset(seur,AD!="WT"),~0+GPR34+batch,"GPR34KO-GPR34WT","orig.ident","CellType")
ret=list("WT"=mrk1,"AD"=mrk2)
qsave(ret,"Astro.subtype.propel.qs")

source("../Scripts/LoadKegg.R")
out=map(DE,function(x){RunEnrichment_KEGG_mouse(df=x,useScore=T)})
qsave(out,"Kegg.enrich.qs")
