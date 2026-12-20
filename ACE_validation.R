# ACE independent expression follow-up. Exploratory and post hoc.
# Run Rscript --vanilla <this file> [input_data_folder] [output_folder]
invisible(Sys.setlocale("LC_CTYPE","Chinese (Simplified)_China.utf8"))
suppressPackageStartupMessages(library(coloc))
args=commandArgs(trailingOnly=TRUE)
base=if(length(args))args[1] else file.path("02_\u539f\u59cb\u6570\u636e","\u5206\u6790\u7ed3\u679c_\u5171\u5b9a\u4f4d\u4e0eMR","data")
working=dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
out=if(length(args)>1)args[2] else file.path(working,'tables')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
set.seed(20261216)
saveT=function(df,name)write.csv(df,file.path(out,paste0(name,".csv")),row.names=FALSE)
src=function(name)read.csv(file.path(base,name),stringsAsFactors=FALSE,check.names=FALSE)
altmap=function(r,a,x,y)ifelse(r==x&a==y,1,ifelse(r==y & a==x,-1,0))
snp=function(r,a)nchar(r)==1 & nchar(a)==1 & r %in% c('A','C','G','T') & a %in% c('A','C','G','T') & r!=a
pal=function(r,a)paste0(r,a) %in% c('AT','TA','CG','GC')
Pz=function(z)2*pnorm(-abs(z))
NS=c(Colon_Transverse=368,Colon_Sigmoid=318,Small_Intestine_Terminal_Ileum=174,Kidney_Cortex=73,Adrenal_Gland=233,Artery_Aorta=387,BarcUVa=445)
e=lapply(setNames(names(NS)[1:6],names(NS)[1:6]),function(t)src(paste0("gtex_full/ACE_",t,".csv")))
bar=read.delim(file.path(working,"public","BarcUVa_ACE.tsv"),stringsAsFactors=FALSE,check.names=FALSE)
stopifnot(all(sub("\\..*$","",bar$gene_id)=="ENSG00000159640"),all(bar$chr==17))
e$BarcUVa=with(bar,data.frame(rsid=variant_id,pos=pos,ref=REF,alt=ALT,p=pval_nominal,beta=slope,se=slope_se,maf=maf))
B=src("1kg_ace_variants.csv")
G=as.matrix(read.csv(file.path(base,"1kg_ace_genotypes.csv"),row.names=1,check.names=FALSE))
G=G[B$rsid,]
stopifnot(ncol(G)==503,all(abs(pmin(rowMeans(G)/2,1-rowMeans(G)/2)-B$maf_eur)<1e-5))
B$af=rowMeans(G)/2
f=src("region_scan_ACE.csv")
ids=strsplit(f$rsid,",",fixed=TRUE)
f=f[rep(seq_len(nrow(f)),lengths(ids)),]
f$rsid=trimws(unlist(ids))
f=f[!duplicated(f$rsid)&grepl("^rs[0-9]+$",f$rsid)&snp(f$ref,f$alt),]
f=f[f$pos>=63400000 & f$pos<=63550000 & f$se>0,]
B=merge(B,f[c("rsid","pos","ref","alt","beta","se","p","af")],by="rsid",suffixes=c("",".f"))
B$df=with(B,altmap(ref,alt,ref.f,alt.f))
B=B[B$df!=0,]
B$af.f=with(B,ifelse(df==1,af.f,1-af.f))
B$beta.f=B$beta*B$df
B$pal=pal(B$ref,B$alt)
B=B[order(B$pos),]
stopifnot(!anyDuplicated(B$rsid),all(B$pos-B$pos37==1922639))
O=list(FinnGen=data.frame(rsid=B$rsid,beta=B$beta.f,se=B$se,p=B$p,af=B$af.f))
for(n in c('HTN','SBP','DBP')){
 u=src(paste0("panukb_",n,"_ACE.csv"))
 u=u[tolower(u$lowconf)=="false" & u$se>0,]
 x=merge(B[c('rsid','pos37','ref','alt')],u,by.x="pos37",by.y="pos",suffixes=c(".k",""))
 x$dr=with(x,altmap(ref.k,alt.k,ref,alt))
 x=x[x$dr!=0,]
 stopifnot(!anyDuplicated(x$rsid))
 O[[paste0("UKB_",n)]]=with(x,data.frame(rsid=rsid,beta=beta*dr,se=se,p=10^(-nlp),af=ifelse(dr==1,af_eur,1-af_eur)))
}

# Keep only same ID, coordinate and matched alleles. No strand complements.
E=list()
for(t in names(e)){
 y=e[[t]]
 x=merge(B[c("rsid","pos37","pos","ref","alt")],y,by="rsid",suffixes=c(".k",""))
 x$dr=with(x,altmap(ref.k,alt.k,ref,alt))
 x=x[x$dr!=0 & x$se>0 & x$pos==(if(t=="BarcUVa")x$pos37 else x$pos.k),]
 stopifnot(!anyDuplicated(x$rsid))
 E[[t]]=with(x,data.frame(rsid=rsid,beta=beta*dr,se=se,p=p,maf=maf))
}
for(g in c(E,O))stopifnot("rs4292"%in%g$rsid)
# fix a common SNP panel across tissues and outcomes for the cross-tissue comparison
cc=Reduce(intersect,c(list(B$rsid),lapply(c(E,O),function(g)g$rsid)))
ct=Reduce(intersect,c(list(B$rsid),lapply(c(E[c('Colon_Transverse','BarcUVa')],O),function(g)g$rsid)))
nonpal=B$rsid[!B$pal]
prune=Reduce(intersect,c(list(cc,nonpal),lapply(O,function(g) g$rsid[abs(g$af-B$af[match(g$rsid,B$rsid)])<.10])))
stopifnot('rs4292'%in%prune,length(prune)>100)
cat("variants",length(cc),length(ct),length(prune),"\n")
nam=function(g,keys)g[match(keys,g$rsid),]
primary=B[match(cc,B$rsid),c('rsid','pos','pos37','ref','alt','pal','af')]
for(t in names(c(O,E))){
 df=nam(c(O,E)[[t]],cc)
 for(k in intersect(c("beta","se","p","af","maf"),names(df))) primary[[paste0(t,'_',k)]]=df[[k]]
}
saveT(primary,"matched_variants")
anchor=do.call(rbind,lapply(names(c(E,O)),function(t){
 g=c(E,O)[[t]]
 z=nam(g,'rs4292')
 k=g[which.min(g$p),]
 data.frame(source=t,n_variants=nrow(g),top=k$rsid,p_top=k$p,rs4292_beta_T=z$beta,SE=z$se,P=z$p)
}))
print(anchor,digits=5,row.names=FALSE)
saveT(anchor,"rs4292")
dset=function(d,t,keys,rawP=FALSE,loc=B){
 v=nam(d,keys)
 w=nam(loc,keys)
 stopifnot(identical(v$rsid,keys),identical(w$rsid,keys))
 ss=v$se
 if(rawP) {
    orig=abs(v$beta)/qnorm(pmax(v$p,1e-300)/2,lower.tail=FALSE)
    ss[is.finite(orig)&orig>0]=orig[is.finite(orig)&orig>0]
 }
 r=list(snp=keys,beta=v$beta,varbeta=ss^2,position=w$pos)
 n=c(NS,FinnGen=500264,UKB_HTN=419550,UKB_SBP=396663,UKB_DBP=396667)
 r$N=unname(n[t])
 if(t %in% c('FinnGen','UKB_HTN')){
   r$type="cc"
   r$s=if(t=='FinnGen')154630/500264 else 94062/419550
 }else{r$type="quant";r$sdY=1}
 r
}
abf=function(x,y,t,n,panel){
 calc=function(pr){
   invisible(capture.output(a<-suppressWarnings(coloc.abf(x,y,p1=1e-4,p2=1e-4,p12=pr))))
   a
 }
 a=calc(1e-5);s=unname(a$summary[2:6])
 j=which.max(a$results$SNP.PP.H4)
 stopifnot(is.finite(sum(s)),abs(sum(s)-1)<1e-6)
 data.frame(tissue=t,outcome=n,panel=panel,n=length(x$snp),PP0=s[1],PP1=s[2],PP2=s[3],PP3=s[4],PP4=s[5],PP4_strict=unname(calc(1e-6)$summary[6]),PP4_high=unname(calc(1e-4)$summary[6]),top_if_shared=a$results$snp[j],weight_if_shared=a$results$SNP.PP.H4[j])
}
rows=list()
for(t in names(E)) for(n in names(O)){
 sets=list(common=cc,overlap=intersect(intersect(B$rsid,E[[t]]$rsid),O[[n]]$rsid),nonpal_freqQC=prune,
  raw_eQTL_p_sensitivity=cc,omit_rs4292=setdiff(cc,'rs4292'),
  narrow=intersect(cc,B$rsid[B$pos>=63450000 & B$pos<=63500000]))
 for(k in names(sets)){
   id=sets[[k]]
   rows[[length(rows)+1]]=abf(dset(E[[t]],t,id,k=="raw_eQTL_p_sensitivity"),dset(O[[n]],n,id),t,n,k)
 }
}
# Separate expression-expression comparison between distinct cohorts, avoiding overlap among GTEx tissues.
for(t in setdiff(names(E),'BarcUVa')){
 rows[[length(rows)+1]]=abf(dset(E[[t]],t,cc),dset(E[['BarcUVa']],'BarcUVa',cc),t,"BarcUVa_expression","common_cross_eQTL")
}
# More inclusive two-way comparisons of BarcUVa with UKB on the native GRCh37 scale.
# No FinnGen, GTEx or 1KG membership required here. Use biallelic single-nucleotide variants.
for(n in c('HTN','SBP','DBP')){
 u=src(paste0("panukb_",n,"_ACE.csv"))
 u=u[tolower(u$lowconf)=="false" & u$se>0 & snp(u$ref,u$alt),]
 v=merge(e$BarcUVa,u,by="pos",suffixes=c("","_o"))
 v$dr=with(v,altmap(ref,alt,ref_o,alt_o))
 v=v[v$dr!=0 & snp(v$ref,v$alt),]
 v=v[order(v$pos),]
 stopifnot(!anyDuplicated(v$rsid))
 nn=paste0("UKB_",n)
 vo=with(v,data.frame(rsid=rsid,beta=beta_o*dr,se=se_o))
 for(m in c('direct150','direct300')){
   use=if(m=='direct150')v$rsid[v$pos>=61477361 & v$pos<=61627361] else v$rsid
   rows[[length(rows)+1]]=abf(dset(v,"BarcUVa",use,loc=v),dset(vo,nn,use,loc=v),'BarcUVa',nn,m)
 }
}

# Use every matchable biallelic BarcUVa/FinnGen SNP in the broad local file as a sensitivity check.
# On GRCh37 and GRCh38 use the SAME rsID and matching alleles, no extrapolation outside the smaller shared region.
ff=src("region_scan_ACE.csv")
sids=strsplit(ff$rsid,",",fixed=TRUE)
ff=ff[rep(seq_len(nrow(ff)),lengths(sids)),]
ff$rsid=trimws(unlist(sids))
ff=ff[!duplicated(ff$rsid)&grepl("^rs[0-9]+$",ff$rsid)&snp(ff$ref,ff$alt)&ff$se>0,]
v=merge(e$BarcUVa,ff,by="rsid",suffixes=c("","_o"))
v$dr=with(v,altmap(ref,alt,ref_o,alt_o))
v=v[v$dr!=0 & snp(v$ref,v$alt),]
v=v[order(v$pos),]
stopifnot(!anyDuplicated(v$rsid))
vo=with(v,data.frame(rsid=rsid,beta=beta_o*dr,se=se_o))
for(m in c('direct150','broader_local')){
 use=if(m=='direct150')v$rsid[v$pos_o>=63400000 & v$pos_o<=63550000] else v$rsid
 rows[[length(rows)+1]]=abf(dset(v,"BarcUVa",use,loc=v),dset(vo,"FinnGen",use,loc=v),'BarcUVa','FinnGen',m)
 cat("FinnGen direct bounds (GRCh38)",m,range(v$pos_o[v$rsid%in%use]),"\n")
}

tab=do.call(rbind,rows)
saveT(tab,"ACE_ABF")

# Audit low-frequency blood-pressure markers missing from the additional eQTL study.
other=list()
for(n in names(O)){
 k0=Reduce(intersect,list(B$rsid,E$Colon_Transverse$rsid,O[[n]]$rsid))
 m=nam(O[[n]],k0)
 mm=m[order(m$p),]
 mm=mm[1:12,]; rs=mm$rsid
 other[[n]]=data.frame(outcome=n,rsid=rs,position37=nam(B,rs)$pos37,AF=mm$af,reported_p=mm$p,in_BarcUVa_ACE=rs%in%bar$variant_id,in_panel=rs%in%cc)
}
saveT(do.call(rbind,other),"GWAS_coverage")
miss=c('rs77003065')
mref=nam(B,as.character(other$UKB_DBP$rsid[1:5]))
missall=as.character(mref$rsid)
audit=list()
for(n in names(O)){
 k0=Reduce(intersect,list(B$rsid,E$Colon_Transverse$rsid,O[[n]]$rsid))
 alt=list(full=k0,remove_top=setdiff(k0,miss),remove_top5=setdiff(k0,missall),core=cc,
          core_plus_top=union(cc,intersect(k0,miss)),core_plus_top5=union(cc,intersect(k0,missall)))
 for(name in names(alt)){
  key=alt[[name]]
  audit[[length(audit)+1]]=abf(dset(E$Colon_Transverse,'Colon_Transverse',key),dset(O[[n]],n,key),'Colon_Transverse',n,name)
 }
}
au=do.call(rbind,audit)
saveT(au,'variant_coverage_audit')
LD=cor(t(G[B$rsid,]))
keep=unique(c("rs4292","rs4298","rs4295","rs4308","rs6504163",missall))
saveT(data.frame(rsid=keep,LD[keep,keep]^2),"marker_r2")
# Fine-mapping is exploratory. Run trait-specific signals on available panels and common panels.
# Run unmodified external EUR LD, record the consistency diagnostic. No fake blood-pressure genotypes are introduced.
logs=list()
runs=list()
fits=new.env(parent=emptyenv())
getfit=function(dataset,id){
 k=paste(id,paste(dataset$snp,collapse='.'),sep=':')
 if(exists(k,envir=fits,inherits=FALSE))return(get(k,envir=fits))
 dataset$LD=LD[dataset$snp,dataset$snp]
 warn=character()
 record=function(w){warn<<-c(warn,conditionMessage(w));invokeRestart('muffleWarning')}
 invisible(capture.output(ss<-withCallingHandlers(runsusie(dataset,L=10,maxit=500),warning=record)))
 lam=tryCatch(withCallingHandlers(susieR::estimate_s_rss(z=dataset$beta/sqrt(dataset$varbeta),R=dataset$LD,n=dataset$N),warning=record),error=function(e) NA_real_)
 labs=length(ss$sets$cs)
 logs[[length(logs)+1]]<<-data.frame(trait=id,n=length(dataset$snp),rss_s=lam,converged=ss$converged,nsets=labs,warnings=paste(unique(warn),collapse=' | '))
 assign(k,ss,envir=fits)
 ss
}
runpair=function(t,n,k1,k2,panel){
 x=dset(E[[t]],t,k1)
 y=dset(if(n=="BarcUVa") E[[n]] else O[[n]],n,k2)
 s=getfit(x,t)
 v=getfit(y,n)
 empty=function(status)data.frame(tissue=t,outcome=n,panel=panel,n_e=length(k1),n_o=length(k2),hit1=NA,hit2=NA,PP3=NA,PP4=NA,status=status)
 if(!s$converged||!v$converged)return(empty("no convergence"))
 if(!length(s$sets$cs)||!length(v$sets$cs))return(empty("no paired credible sets"))
 invisible(capture.output(obj<-coloc.susie(s,v,p1=1e-4,p2=1e-4,p12=5e-6)))
 if(is.null(obj$summary)||!nrow(obj$summary)||!("PP.H4.abf"%in%names(obj$summary)))return(empty("insufficient shared credible set support"))
 h=as.data.frame(obj$summary)
 data.frame(tissue=t,outcome=n,panel=panel,n_e=length(k1),n_o=length(k2),hit1=h$hit1,hit2=h$hit2,PP3=h$PP.H3.abf,PP4=h$PP.H4.abf,status=ifelse(is.finite(h$PP.H4.abf),"paired","not estimable - missing credible set coverage"))
}
for(t in c("Colon_Transverse","BarcUVa"))for(n in names(O)){
 k1=intersect(B$rsid,E[[t]]$rsid)
 k2=intersect(B$rsid,O[[n]]$rsid)
 keys=intersect(k1,k2)
 runs[[length(runs)+1]]=runpair(t,n,keys,keys,"overlap")
 runs[[length(runs)+1]]=runpair(t,n,k1,k2,"retain_outcome_leads")
}
runs[[length(runs)+1]]=runpair("Colon_Transverse","BarcUVa",ct,ct,"cross_eQTL")
ss=do.call(rbind,runs)
saveT(ss,"ACE_SuSiE")
logtable=do.call(rbind,logs)
saveT(logtable,"SuSiE_diagnostics")
print(ss,digits=4,row.names=FALSE)
print(logtable[,1:5],digits=4,row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
