library(limma);library(edgeR);library(data.table)
readx=function(n){
 d=fread(paste0(n,'.tsv'),data.table=F,check.names=FALSE);x=as.matrix(d[,-1]);rownames(x)=d[[1]];x
}
hip=fread('../results/hippocampus.csv');s=list(Shared=with(hip[agree==TRUE],setNames(mean_t,gene)))
for(k in c('Bulk_hip','LCM_HIP','Age_HIP','Bulk_ent','LCM_EC','Bulk_sup','LCM_SFG','astro','neuron','mg','OPC','oligo','Mouse')){
 d=fread(paste0('../results/',k,'.csv'));s[[k]]=setNames(d$t,d$gene)
}
out=null=genes=samp=paths=list()
sets=strsplit(readLines('../hm.gmt',warn=FALSE),'\t')
sets=setNames(lapply(sets,function(x)x[-(1:2)]),sapply(sets,'[',1))
for(k in c('Cortex','Run3083','Differentiating','Proliferating','DifferentiatingAll','ProliferatingAll')){
 cortical=k%in%c('Cortex','Run3083')
 if(k=='Cortex'){
 m=fread('cortex_meta.csv');raw=readx('cortex')
 stopifnot(all(colnames(raw)==m$key))
 veh=startsWith(m$drug,'Vehicle-');q=m$drug=='Quercetin'
 stopifnot(sum(q)==1,sum(veh)==9)
 raw=raw[rowSums(cpm(raw[,veh|q])>=1)>=5,]
 allx=cpm(calcNormFactors(DGEList(raw)),log=T,prior.count=2)
 }
 if(cortical){
 j=(veh|q)&(k=='Cortex'|startsWith(m$key,'HI.3083.'))
 x=allx[,j];g=as.numeric(q[j])
 }else{
 x=readx(k);m2=fread('precursor_meta.csv');g=as.numeric(grepl('quercetin-treated',m2$title[match(colnames(x),m2$description)]))
 stopifnot(sum(g)==3)
 }
 w=g/sum(g)-(1-g)/sum(1-g)
 fc=as.vector(x%*%w);names(fc)=rownames(x)
 if(!cortical){
  fit=eBayes(lmFit(x,model.matrix(~g)),trend=T)
  tab=topTable(fit,coef=2,confint=TRUE,n=Inf,sort.by='none')
  fwrite(data.frame(gene=rownames(tab),tab),paste0(k,'_limma.csv'))
  cat(k,sum(tab$adj.P.Val<.05),'\n')
  for(cor0 in c(.01,.05)){
   idx=ids2indices(sets,rownames(tab));p=cameraPR(tab$t,idx[lengths(idx)>=5],use.ranks=T,inter.gene.cor=cor0)
   paths[[length(paths)+1]]=data.frame(study=k,r=cor0,set=rownames(p),p)
  }
 }else fwrite(data.frame(gene=names(fc),logFC=fc),paste0(k,'_difference.csv'))
 z=t(scale(t(x)));z[!is.finite(z)]=0
 P=t(combn(seq_along(g),sum(g),function(ix)ifelse(seq_along(g)%in%ix,1/sum(g),-1/sum(1-g))))
 for(d in names(s))for(n in c(50,100,200)){
  v=s[[d]];u=intersect(head(names(sort(v,decreasing=T)),n),names(fc));l=intersect(head(names(sort(v)),n),names(fc))
  if(min(length(u),length(l))<5)next
  projection=function(y)colMeans(y[u,,drop=F])-colMeans(y[l,,drop=F])
  y=projection(z);sc=sum(y*w);perm=as.vector(P%*%y);pv=mean(perm<=sc+1e-9)
  out[[length(out)+1]]=data.frame(k,d,n,up=length(u),down=length(l),opp=sum(fc[u]<0)+sum(fc[l]>0),score=sc,p=pv)
  if(d=='Shared'&&n==100){
   genes[[k]]=data.frame(k,gene=c(u,l),ad=c(v[u],v[l]),logFC=fc[c(u,l)])
   samp[[k]]=data.frame(k,sample=colnames(x),g,y)
   null[[k]]=data.frame(k,perm)
   if(k=='Cortex'){
    zz=t(scale(t(allx)));yy=projection(zz);m$score=yy-mean(yy[veh])
    fwrite(m[!veh][order(score)],'drug_order.csv')
   }
  }
 }
}
res=rbindlist(out);res[k%in%c('Differentiating','Proliferating')&d=='Shared'&n==100,adj:=p.adjust(p,'BH')]
fwrite(res,'reversal.csv');fwrite(rbindlist(null),'permutations.csv');fwrite(rbindlist(genes),'genes.csv');fwrite(rbindlist(samp),'samples.csv');fwrite(rbindlist(paths),'hallmark.csv')
print(res[d=='Shared'&n==100])
ros=sets[['Reactive Oxygen Species Pathway']]
common=Reduce(intersect,list(ros,rownames(allx),rownames(readx('Differentiating')),rownames(readx('Proliferating'))))
ss=t(scale(t(allx)));ss[!is.finite(ss)]=0
rs=colMeans(ss[common,]);m$ROS=rs-mean(rs[veh])
fwrite(m[!veh][order(-ROS)],'ROS_order.csv')
r=list()
for(k in c('Cortex','Differentiating','Proliferating')){
 if(k=='Cortex'){x=allx[,q|veh];g=as.numeric(q[q|veh])}else{x=readx(k);g=c(0,0,1,0,1,1)}
 x=x[common,,drop=FALSE]
 fc=rowMeans(x[,g==1,drop=FALSE])-rowMeans(x[,g==0,drop=FALSE])
 r[[k]]=data.frame(k,gene=common,fc,ad=hip$mean_t[match(common,hip$gene)],agree=hip$agree[match(common,hip$gene)])
}
df=rbindlist(r);fwrite(df,'ROS_genes.csv')
print(df[,.(n=.N,up=sum(fc>0),opposite=sum(fc*ad<0&agree,na.rm=T),agree=sum(agree,na.rm=T)),by=k])
qc=list()
for(nm in c('common','full','centred','median','noNQO1','rawFC','rank')){
 I=switch(nm,full=intersect(ros,rownames(ss)),noNQO1=setdiff(common,'NQO1'),common)
 zz=switch(nm,centred=sweep(ss,2,colMeans(ss)),rawFC=allx,rank=apply(allx,2,rank),ss)
 v=if(nm=='median')apply(zz[I,],2,median) else colMeans(zz[I,])
 qc[[nm]]=data.frame(method=nm,genes=length(I),rank=rank(-v[!veh])[q[!veh]],treated=v[q],control=mean(v[veh]))
}
fwrite(rbindlist(qc),'rank_checks.csv');print(rbindlist(qc))
