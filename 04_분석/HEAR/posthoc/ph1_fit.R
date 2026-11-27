# ph1_fit.R - Post-hoc refit: principal model (PH1_base) and principal model + age-66 screening participation rate (z, PH1_part).
#  Usage: cd 04_분석/HEAR/posthoc && TAG=HEAR ST_SHP=<boundary> ST_GRAPH=<graph> Rscript ph1_fit.R. Output: ph1_fit_IRR.csv
suppressPackageStartupMessages({library(INLA);library(sf);library(jsonlite)})
inla.setOption(num.threads="1:1")
L<-normalizePath("..");S<-fromJSON(file.path(L,"config_HEAR_std3.json"),simplifyVector=TRUE)
DD<-read.csv(file.path(L,"panel_HEAR_std3.csv"),fileEncoding="UTF-8-BOM",stringsAsFactors=FALSE);DD$fbd_region<-enc2utf8(DD$fbd_region)
PP<-read.csv("ph1_participation_panel.csv",fileEncoding="UTF-8-BOM",stringsAsFactors=FALSE);PP$fbd_region<-enc2utf8(PP$fbd_region)
k<-match(paste(DD$year,DD$fbd_region),paste(PP$year,PP$fbd_region));stopifnot(!anyNA(k));DD$part66<-PP$part66[k]
G<-st_read(Sys.getenv("ST_SHP"),quiet=TRUE);G$region<-enc2utf8(G$region);g<-inla.read.graph(Sys.getenv("ST_GRAPH"));stopifnot(g$n==nrow(G))
DD$area<-match(DD$fbd_region,G$region);DD$time<-DD$year-min(DD$year)+1;DD$yiid<-DD$time
MAINV<-c(S$forced,S$sets_after_vif$S1_narrative_full);stopifnot(all(MAINV%in%names(DD)))
pc<-list(prec=list(prior="pc.prec",param=c(0.5,0.01)),phi=list(prior="pc",param=c(0.5,2/3)));pcp<-list(prec=list(prior="pc.prec",param=c(0.5,0.01)))
fit<-function(v){f<-as.formula(paste("cases ~ 1 +",paste(sprintf("`%s`",v),collapse="+"),"+ f(area,model='bym2',graph=g,scale.model=TRUE,constr=TRUE,hyper=pc) + f(time,model='rw1',scale.model=TRUE,hyper=pcp) + f(yiid,model='iid',hyper=pcp)"))
  inla(f,family="nbinomial",data=DD,E=DD$E,control.fixed=list(mean=0,prec=4,mean.intercept=0,prec.intercept=0.001),control.compute=list(waic=TRUE),control.inla=list(control.vb=list(emergency=50)))}
out<-NULL
for(an in c("PH1_base","PH1_part")){v<-if(an=="PH1_base")MAINV else c(MAINV,"part66");m<-fit(v);r<-m$summary.fixed[v,]
  out<-rbind(out,data.frame(analysis=an,cov=v,IRR=round(exp(r$mean),3),lo=round(exp(r$`0.025quant`),3),hi=round(exp(r$`0.975quant`),3),cred=(r$`0.025quant`>0|r$`0.975quant`<0),WAIC=round(m$waic$waic,1)))}
write.csv(out,"ph1_fit_IRR.csv",row.names=FALSE);print(out[out$cov%in%c("basic_livelihood_rate","part66","urban_population_share","physicians_per_1000"),])
