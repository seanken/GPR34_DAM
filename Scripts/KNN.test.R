library(Seurat)
library(lmerTest)
library(dplyr)
library(tidyr)
#library(MASS)
library(aod)
library(class)


RunKNN<-function(seur,dims=1:15)
{
    print("Prep Seurat Object")
    seur=DownsampleSeurat(seur)
    dat=seur@reductions$pca@cell.embeddings[,dims]

    print("Run KNN")
    prob=RunKNNStep(dat,seur@meta.data$AD)

    print("Return meta")
    meta=seur@meta.data
    meta["prob"]=prob
    meta["UMAP1"]=seur@reductions$umap@cell.embeddings[,1]
    meta["UMAP2"]=seur@reductions$umap@cell.embeddings[,2]
    return(meta)

}

DownsampleSeurat<-function(seur)
{
    seur=SetIdent(seur,value="orig.ident")
    minDS=min(table(seur@meta.data$orig.ident))
    seur=subset(seur,downsample=minDS)
}

RunKNNStep<-function(dat,lab)
{
    out=knn(dat,dat,lab,k=100,prob=T);
    prob=attributes(out)$prob;
    prob[out=="WT"]=1-prob[out=="WT"]
    return(prob)
}

TestKNNLmer<-function(seur=NULL,meta=NULL,dims=1:15,AD="WT")
{
    if(is.null(meta))
    {
        print("Make meta data")
        meta=RunKNN(seur,dims)
    }

    print("Test")
    meta=meta[meta$AD==AD,]
    meta["GPR34"]=factor(meta[,"GPR34"],c("WT","KO"))
    fit=lmer(prob~GPR34+(1|orig.ident),meta)
    coef=data.frame(t(as.matrix(summary(fit)$coefficient[2,])))
    coef["AD"]=AD
    colnames(coef)[5]="pval"
    return(coef)
}



TestScore<-function(meta,scoreCol="Score",cond_col="Cond",numSteps=100,getWhich=F)
{
    options(dplyr.summarise.inform = FALSE)
    meta["Score"]=meta[,scoreCol]
    meta=meta[sample(1:dim(meta)[1]),] ##Randomness to avoid issues with meta ordered by sample
    #meta=seur@meta.data
    #meta=meta[meta$AD==AD,]
    meta=meta[order(meta$Score,decreasing=T),]
    #numSteps=floor((dim(meta)[1]-1)/step_size)
    step_size=1/(numSteps+1)
    #print(numSteps)
    #print("Run!")
    out=lapply(1:numSteps,function(step){
         #print(step)
         meta["Top"]=0
         score_cur=meta[round(step_size*dim(meta)[1]*step),"Score"]
         meta[meta$Score<=score_cur,"Top"]=1
         #if(step_size*step>.5)
         #{
         #   meta["Top"]=1-meta[,"Top"]
         #}
         if(mean(meta$Top)<.01 | mean(meta$Top)>.99){return(0)}
         tab<-meta %>% group_by(orig.ident,Cond) %>% summarise(Top=sum(Top),Tot=length(Cond)) %>% as.data.frame()
         #fit=glm(Top~Cond+offset(log(Tot)),tab,family="poisson")
         #fit=glm.nb(Top~Cond+offset(log(Tot)),tab)
         #print(summary(fit)$coefficients)
         #abs(summary(fit)$coefficients[2,3])
         fit=betabin(cbind(Top,Tot-Top)~Cond,~1,data=tab)
         abs(summary(fit)@Coef[2,3])

    })
    MaxZ=max(as.numeric(out))
    WhichMax=(which.max(as.numeric(out))*step_size)
    ScoreMax=meta[round(WhichMax*dim(meta)[1]),"Score"]
    if(getWhich){
        print(which.max(as.numeric(out)))
        print(dim(meta)[1])
        return(c(MaxZ,WhichMax,ScoreMax))
    }
    return(MaxZ)
}

TestScore_perm<-function(meta,scoreCol="Score",cond_col="Cond",numSteps=100,numRep=100)
{
    print("Get Real")
    meta["Cond"]=meta[,cond_col]
    val=TestScore(meta,scoreCol,cond_col,numSteps,getWhich=T)
    maxZ=val[1]
    whichMax=val[2]
    scoreMax=val[3]
    print(maxZ)
    print(whichMax)
    print(scoreMax)
    print("Get background")
    forPerms=meta %>% group_by(orig.ident,Cond) %>% summarise() %>% as.data.frame()
    
    rownames(forPerms)=forPerms[,"orig.ident"]
    back=lapply(1:numRep,function(x){
        rownames(forPerms)=sample(forPerms[,"orig.ident"])
        meta["Cond"]=forPerms[meta$orig.ident,"Cond"]
        maxZ_perm=TestScore(meta,scoreCol,cond_col,numSteps)
        print(maxZ_perm)
        return(maxZ_perm)
    })
    back=as.numeric(back)
    pval=1-(sum(back<maxZ)/(numRep+1))
    ret=c(pval,maxZ,whichMax,scoreMax)
    names(ret)=c("pval_perm","maxZ","whichMax","scoreMax")
    return(ret)
}
