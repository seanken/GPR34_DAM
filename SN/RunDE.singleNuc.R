source("../Scripts/EdgeR_pb_new_agg.R")

RunDE<-function(seur,cutoff=1200,assay="RNA",form=~condition+batch)
{
seur@meta.data["condition"]=seur@meta.data[,"Cond"]
seur=subset(seur,nCount_RNA<10000 & seur@meta.data$mito<1)
types=table(seur@meta.data$CellType)
cells=names(types)[types>cutoff]
print(cells)
kos=c("KOWT","KOHET","WTHET","KOHET")
wts=c("WTWT","WTHET","WTWT","KOWT")
DE=list()

for(i in 1:length(kos))
{
for(cell in cells)
{
ko=kos[i]
wt=wts[i]

nam=paste(cell,ko,wt,sep="_")
print(nam)
seur2=subset(seur,cells=names(seur@active.ident)[seur@meta.data$CellType==cell])
#seur2=subset(seur,cells=names(seur@active.ident)[seur@meta.data$condition %in% c(ko,wt) & seur@meta.data$CellType==cell])
seur2=subset(seur2,cells=names(seur@active.ident)[seur@meta.data$condition %in% c(ko,wt)])
#seur2@meta.data["condition"]=factor(seur2@meta.data[,"condition"],c(wt,ko,setdiff(unique(seur@meta.data[,"condition"]),c(ko,wt))))
seur2@meta.data["condition"]=factor(seur2@meta.data[,"condition"],c(wt,ko))
print(levels(seur2@meta.data[,"condition"]))
numReadsCutoff=10
mrk=combDE_edgeR(seur2,kowt="condition",minReads=numReadsCutoff,assay=assay,form=form,useFilt=F,useSVA=F,smartDisp=F)
DE[[nam]]=mrk
print(dim(mrk))
print(head(mrk))
print(sum(mrk$padj_fdrtools<.05))
}
}
return(DE)

}
