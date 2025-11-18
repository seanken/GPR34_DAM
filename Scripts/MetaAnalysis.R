library(metafor)
library(purrr)


getMetaAnalysis<-function(DE,method="REML")
{
    genes=Reduce(intersect,map(map(DE,function(x) x[!is.na(x$pvalue) & !is.na(x$log2FoldChange) & !is.na(x$lfcSE),]),rownames))
    print(length(genes))
    pvals=map(1:length(genes),function(x){
        gene=genes[x];
        #print(gene)
        if(x %% 1000==0){print(x);print(gene)}
        pval=tryCatch({
            res <- rma(yi = map_dbl(DE,function(x) x[gene,"log2FoldChange"]), vi = map_dbl(DE,function(x) x[gene,"lfcSE"])^2, method = method);
            coef(summary(res))
        },error=function(cond){
            print(cond)
            print(gene)
            return(NULL)
        })
        if(is.null(pval)){return(NULL)}
        #res <- rma(yi = map_dbl(DE,function(x) x[gene,"log2FoldChange"]), vi = map_dbl(DE,function(x) x[gene,"lfcSE"])^2, method = "REML");
        #pval=coef(summary(res));
        pval["Gene"]=gene
        #print(class(pval))
        return(pval)
    })
    dat=do.call(rbind,pvals)
    #dat["Gene"]=genes
    dat=dat[order(dat$pval),]
    dat["padj"]=p.adjust(dat$pval,"fdr")
    rownames(dat)=NULL
    return(dat)

}