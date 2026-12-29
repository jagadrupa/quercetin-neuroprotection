library(limma);library(data.table)
a=readRDS('models.rds');F=a$F;Q=c('Monocyte','Endothelial','MSC')
put=function(d,n)fwrite(d,paste0('results/',n,'.csv'))
st=lapply(F,function(x)setNames(x$t,rownames(x)))
A=st$Bulk_hip;B=st$LCM_HIP[names(A)]
keep=which(A*B>0)
cons=(A+B)/2;cons=cons[keep];st$Shared=cons
put(data.frame(gene=names(A),bulk=A,neurons=B,agree=A*B>0,mean_t=(A+B)/2),'hippocampus')
cat('agreement',length(keep),cor(A,B,method='spearman'),'\n')
results=nulls=obs=genes=list()
for(q in Q){
 x=a$X[[q]]; g=a$samples[[q]]$g
 if(q=='Monocyte'){
 x=x[,4:6]-x[,1:3];z=x/sqrt(rowMeans(x^2));P=as.matrix(expand.grid(rep(list(c(-1,1)),3)))/3;w=rep(1/3,3)
 }else{
 z=t(scale(t(x)));P=t(combn(seq_along(g),sum(g),function(ix)ifelse(seq_along(g)%in%ix,1,-1)/sum(g)));w=ifelse(g==1,1,-1)/sum(g)
 }
 z[!is.finite(z)]=0
 for(d in setdiff(names(st),Q)){
  v=st[[d]];shared=intersect(names(v),names(st[[q]]))
  rho=cor(v[shared],st[[q]][shared],method='spearman')
  for(n in c(50,100,200)){
   up=head(names(sort(v[v>0],decreasing=TRUE)),n);dn=head(names(sort(v[v<0])),n)
   u=intersect(up,shared);l=intersect(dn,shared)
   if(min(length(u),length(l))<5)next
   y=colMeans(z[u,,drop=FALSE])-colMeans(z[l,,drop=FALSE])
   sc=sum(w*y);null=as.vector(P%*%y);pv=mean(null<=sc+1e-9)
   opposite=mean(c(st[[q]][u]<0,st[[q]][l]>0))
   results[[length(results)+1]]=data.frame(d,q,n,overlap=length(shared),up=length(u),down=length(l),rho,score=sc,p=pv,opposite)
   if(d=='Shared'&&n==100){
    nulls[[q]]=data.frame(q,score=null,observed=abs(null-sc)<1e-9)
    obs[[q]]=data.frame(q,sample=colnames(z),projection=y,group=if(q=='Monocyte')'paired' else ifelse(g,'Quercetin','Control'))
    genes[[q]]=data.frame(q,gene=c(u,l),set=c(rep('up',length(u)),rep('down',length(l))),F[[q]][c(u,l),])
   }
  }
 }
}
r=rbindlist(results);r[,FDR:=p.adjust(p,'BH'),by=.(n,primary=d=='Shared')]
put(r,'reversal');put(rbindlist(nulls),'null');put(rbindlist(obs),'projections');put(rbindlist(genes),'signature_genes')
print(r[d=='Shared'])
sets=strsplit(readLines('hm.gmt',warn=FALSE),'\t')
sets=setNames(lapply(sets,function(x)x[-(1:2)]),sapply(sets,'[',1))
sets$Cholinergic=strsplit('ACHE BCHE CHAT SLC5A7 SLC18A3 CHRNA4 CHRNA7 CHRNB2 CHRM1 CHRM2 CHRM3 CHRM4 CHRM5',' ')[[1]]
sets$Synaptic=strsplit('SYP SNAP25 STX1A STX1B VAMP2 SYN1 SYN2 DLG4 GRIN1 GRIA1 GRIA2 CAMK2A SYT1 CPLX1 CPLX2 RIMS1 BSN NRXN1',' ')[[1]]
sets$Amyloid=strsplit('APP BACE1 BACE2 PSEN1 PSEN2 NCSTN ADAM10 ADAM17 SORL1 APOE ABCA7 CLU PICALM IDE MME',' ')[[1]]
pw=lapply(names(F),function(k){
 s=st[[k]];idx=ids2indices(sets,names(s));idx=idx[lengths(idx)>=5]
 p=cameraPR(s,idx,use.ranks=TRUE,inter.gene.cor=.01)
 data.frame(model=k,path=rownames(p),p)
})
pw=rbindlist(pw);pw[,global:=p.adjust(PValue,'BH')];put(pw,'pathways')
put(rbindlist(lapply(names(F),function(k){x=F[[k]];data.frame(model=k,n=nrow(x),positive=sum(x$adj.P.Val<.05&x$t>0),negative=sum(x$adj.P.Val<.05&x$t<0),n0=sum(a$samples[[k]]$g==0),n1=sum(a$samples[[k]]$g==1))})),'models')
print(pw[model%in%c('Bulk_hip','LCM_HIP',Q)&FDR<.05,.(path,model,Direction,FDR)][1:12])
