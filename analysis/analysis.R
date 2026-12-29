library(limma);library(edgeR);library(data.table)
dir.create("results",showWarnings=FALSE)
getx=function(k){
 d=fread(paste0(k,'.tsv'),data.table=FALSE,na.strings="",check.names=FALSE)
 keep=!is.na(d[[1]])&!duplicated(d[[1]])&grepl('^[A-Za-z0-9_.-]+$',d[[1]])
 x=as.matrix(d[keep,-1]);rownames(x)=d[[1]][keep];x
}
put=function(d,n)fwrite(d,paste0('results/',n,'.csv'))
allfits=list();X=list();samples=list()
fit=function(label,x,g,b=NULL,count=FALSE){
 g=as.numeric(g); design=if(is.null(b))model.matrix(~g) else model.matrix(~g+.,data=data.frame(g=g,b))
 if(count){
 d=DGEList(x);d=calcNormFactors(d[filterByExpr(d,group=g),,keep.lib.sizes=FALSE])
 v=voom(d,design,plot=FALSE);x=v$E
 }else{ x=x[apply(x,1,sd)>1e-7,,drop=FALSE];v=x }
 m=eBayes(lmFit(v,design),trend=!count)
 tab=topTable(m,coef=2,number=Inf,sort.by='none')
 stopifnot(identical(rownames(tab),rownames(x)))
 allfits[[label]]<<-tab;X[[label]]<<-x
 samples[[label]]<<-data.frame(sample=colnames(x),design)
 put(data.frame(gene=rownames(tab),tab),label);put(samples[[label]],paste0(label,'_design'))
 cat(label,dim(x),sum(g==0),sum(g),sum(tab$adj.P.Val<.05),'\n')
}
x=getx(48350);d=read.csv('48350meta.csv');stopifnot(all(d$id==colnames(x)))
age=as.numeric(sub('.*_(female|male)_([0-9]+).*','\\2',d$title));sex=grepl('_female_',d$title)
for(k in c(HIP='hippocampus',EC='entorhinal',SFG='superior')){
 j=grepl(paste0('^',k),d$title,ignore.case=TRUE)&age>=60
 fit(paste0('Bulk_',substr(k,1,3)),x[,j],grepl('_AD_',d$title[j]),data.frame(age=age[j],female=sex[j]))
}
x=getx(5281);d=readxl::read_excel('donors.xls');d=d[match(colnames(x),d[[1]]),];stopifnot(all(!is.na(d[[1]])))
for(k in c('HIP','EC','SFG')){
 j=startsWith(d[[2]],k);g=grepl('affected',d[[2]])
 fit(paste0('LCM_',k),x[,j],g[j],data.frame(female=grepl('female',d[[14]][j])))
 a=as.numeric(sub(' .*','',d[[16]]));j=j&a>50&grepl('years',d[[16]])
 fit(paste0('Age_',k),x[,j],g[j],data.frame(female=grepl('female',d[[14]][j]),age=a[j]))
}
fit('Monocyte',getx(13899),rep(0:1,each=3),data.frame(pair=factor(rep(1:3,2))))
fit('Endothelial',getx(139288),rep(1:0,each=3))
fit('MSC',getx(116166),rep(0:1,each=2),count=TRUE)
x=getx('human')
for(k in c('astro','mg','neuron','oligo','OPC')){
 j=endsWith(colnames(x),paste0('_',k));fit(k,x[,j],startsWith(colnames(x)[j],'AD'),count=TRUE)
}
x=getx('mouse')
h=fread('hom.tsv',select=c(1,3,4),data.table=FALSE);names(h)=c('key','tax','gene')
a=merge(subset(h,tax==10090),subset(h,tax==9606),by='key');a=a[!duplicated(a$key)&!duplicated(a$key,fromLast=TRUE),]
n=a$gene.y[match(rownames(x),a$gene.x)];j=!is.na(n)&!duplicated(n);put(data.frame(mouse=rownames(x)[j],human=n[j]),'orthologs')
x=x[j,];rownames(x)=n[j]
fit('Mouse',x,endsWith(colnames(x),'AD'),data.frame(month=factor(substr(colnames(x),1,2))),TRUE)
saveRDS(list(F=allfits,X=X,samples=samples),'models.rds')
