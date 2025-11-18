library(limma)
library(dplyr);
library(tidyr)
library(org.Mm.eg.db)
library(org.Hs.eg.db)
source("Enrich_FGSEA.R")

getKeggMouse<-function()
{
    tab <- getGeneKEGGLinks(species="mmu")
    tab$Symbol <- mapIds(org.Mm.eg.db, tab$GeneID,column="SYMBOL", keytype="ENTREZID")
    nams=getKEGGPathwayNames(species="mmu")
    tab["PathwayID"]=sub("path:","",tab[,"PathwayID"])
    tab=inner_join(tab,nams)
    colnames(tab)=c("GeneID","pathway","Gene","description")
    tab["description"]=sub(" - Mus musculus (house mouse)","",tab[,"description"],fixed=T)
    tab["ont"]="KEGG"
    return(tab)
}

RunEnrichment_KEGG_mouse<-function(scores = c(), df = NULL, genes = "Gene", Score = "score",useScore=F)
{
    tab=getKeggMouse()
    if(useScore)
    {
        df["score"]=-log(df$PValue)*sign(df$logFC)
    }
    out<-RunEnrichment(scores=scores,df=df,genes=genes,Score=Score,Terms=tab)
    tab2<-tab  %>% group_by(pathway,description) %>% summarise() %>% as.data.frame()
    out=inner_join(out,tab2)
    return(out)
}


getKeggHuman<-function()
{
    tab <- getGeneKEGGLinks(species="hsa")
    tab$Symbol <- mapIds(org.Hs.eg.db, tab$GeneID,column="SYMBOL", keytype="ENTREZID")
    nams=getKEGGPathwayNames(species="hsa")
    tab["PathwayID"]=sub("path:","",tab[,"PathwayID"])
    tab=inner_join(tab,nams)
    colnames(tab)=c("GeneID","pathway","Gene","description")
    tab["description"]=sub(" - Homo sapiens (human)","",tab[,"description"],fixed=T)
    tab["ont"]="KEGG"
    return(tab)
}

RunEnrichment_KEGG_human<-function(scores = c(), df = NULL, genes = "Gene", Score = "score",useScore=F)
{
    tab=getKeggHuman()
    if(useScore)
    {
        df["score"]=-log(df$PValue)*sign(df$logFC)
    }
    out<-RunEnrichment(scores=scores,df=df,genes=genes,Score=Score,Terms=tab)
    tab2<-tab  %>% group_by(pathway,description) %>% summarise() %>% as.data.frame()
    out=inner_join(out,tab2)
    return(out)
}
