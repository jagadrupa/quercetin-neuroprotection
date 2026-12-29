library(limma);library(edgeR);library(data.table)
readx=function(n){d=fread(n,data.table=FALSE,check.names=FALSE);x=as.matrix(d[,-1]);rownames(x)=d[[1]];x}
tg=unique(fread('targets.csv')[included==TRUE,human])
hm=strsplit(readLines('../../hm.gmt',warn=FALSE),'\t')
hm=setNames(lapply(hm,function(x)x[-(1:2)]),sapply(hm,'[',1))
sets=list(NRF2=tg,ROS=hm[['Reactive Oxygen Species Pathway']],Respiration=hm[['Oxidative Phosphorylation']],Apoptosis=hm[['Apoptosis']],Biogenesis=c('PPARGC1A','PPARGC1B','NRF1','GABPA','TFAM','TFB1M','TFB2M','POLG','TWNK','POLRMT'),ProDeath=c('BAX','BAK1','BID','BBC3','BCL2L11','PMAIP1','APAF1','CYCS','CASP9','CASP3','CASP7'),Survival=c('BCL2','BCL2L1','MCL1','BCL2L2','XIAP','BIRC2','BIRC3'),NRF2Reduced=setdiff(tg,c('HMOX1','NQO1','GCLC')))
fwrite(rbindlist(lapply(names(sets),function(k)data.frame(set=k,gene=sets[[k]]))),'modules.csv')
m=fread('../cortex_meta.csv');raw=readx('../cortex.tsv');stopifnot(all(colnames(raw)==m$key))
veh=startsWith(m$drug,'Vehicle-');q=m$drug=='Quercetin'
raw=raw[rowSums(cpm(raw[,veh|q])>=1)>=5,]
allx=cpm(calcNormFactors(DGEList(raw)),log=T,prior.count=2)
xs=list(Cortex=allx,Differentiating=readx('../Differentiating.tsv'),Proliferating=readx('../Proliferating.tsv'),Hippocampus=readx('ko.tsv'),Prefrontal=readx('pfc.tsv'))
a=b=cc=ss=dd=list()
for(k in names(xs)){
 x=xs[[k]]
 if(k=='Cortex'){
  fc=rowMeans(x[,q,drop=FALSE])-rowMeans(x[,veh])
  tab=data.frame(logFC=fc,adj.P.Val=NA_real_,t=NA_real_,CI.L=NA_real_,CI.R=NA_real_)
 }else{
  g=if(k%in%c('Hippocampus','Prefrontal')) c(0,0,0,1,1,1) else c(0,0,1,0,1,1)
  fit=eBayes(lmFit(x,model.matrix(~g)),trend=T)
  tab=topTable(fit,coef=2,n=Inf,confint=TRUE,sort.by='none')
  fwrite(data.frame(gene=rownames(tab),tab),paste0(k,'_results.csv'))
  for(r in c(.01,.05)){
   ix=ids2indices(sets,rownames(tab)); p=cameraPR(tab$t,ix[lengths(ix)>=4],use.ranks=TRUE,inter.gene.cor=r)
   cc[[length(cc)+1]]=data.frame(model=k,r,set=rownames(p),p)
  }
 }
 a[[k]]=data.frame(model=k,gene=rownames(tab),tab[,c('logFC','adj.P.Val','t','CI.L','CI.R')])
 z=t(scale(t(x)));z[!is.finite(z)]=0
 for(n in names(sets)){
  j=intersect(sets[[n]],rownames(x));if(length(j)<4)next
  y=colMeans(z[j,,drop=F])
  if(k=='Cortex'){
   v=y-mean(y[veh]);sc=v[q];pv=NA;rk=rank(-v[!veh])[q[!veh]]
   dd[[n]]=data.frame(set=n,drug=m$drug[!veh],sample=m$geo_accession[!veh],score=v[!veh],rank=rank(-v[!veh]))
  }else{
   sc=mean(y[g==1])-mean(y[g==0]);rk=NA
   perm=combn(6,3,function(i)mean(y[i])-mean(y[-i]));pv=mean(abs(perm)>=abs(sc)-1e-9)
   ss[[length(ss)+1]]=data.frame(model=k,set=n,sample=colnames(x),g,y)
  }
  b[[length(b)+1]]=data.frame(model=k,set=n,N=length(j),up=sum(tab[j,'logFC']>0),median=median(tab[j,'logFC']),score=sc,p=pv,rank=rk)
 }
}
b=rbindlist(b);b[,q:=p.adjust(p,'BH'),by=model]
fwrite(b,'scores.csv');fwrite(rbindlist(cc),'camera.csv');fwrite(rbindlist(a),'genes.csv');fwrite(rbindlist(dd),'ranks.csv');fwrite(rbindlist(ss),'samples.csv')
