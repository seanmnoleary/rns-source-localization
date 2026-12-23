# Rebuilds the component time courses of one seizure from the recording and the saved mixing matrix, compares the
# amplitudes, gains and weights with the saved run, and measures the share of each component's onset power below 1 Hz.
# Writes <output folder>/cmp_<patient>_<seizure>.csv.
# Usage, from method_stages/: Rscript checks/weight_inputs.R PTRNS01 sz1 checks/components
source(file.path("..","R","maps.R")); MAPS<-maps_setup(".."); source(file.path("R","config.R"))
suppressMessages(library(raveio)); RD<-RAVE_DATA
src<-parse(PIPELINE_R); for(x in src) if(is.call(x)&&identical(x[[1]],as.name("<-"))&&deparse(x[[2]])[1]%in%c("fft_highpass","welch_band_power","ic_features")) eval(x)
a<-commandArgs(TRUE); p<-a[1]; z<-a[2]
r<-readRDS(Sys.glob(file.path(MAPS$dir(p),z,"FULL_VOLUME/*.rds"))); fs<-r$fs; el<-r$source$electrode_ids
ep<-read.csv(file.path(RD,p,"rave/meta",paste0("epoch_",r$inputs$epoch_name,".csv"))); e<-ep[ep$Condition==z,]
rf<-file.path(RD,p,"rave/meta/reference_car.csv"); car<-file.exists(rf)  # no table: the recording is used without a reference
if(car){ref<-read.csv(rf); rn<-unique(ref$Reference[match(el,ref$Electrode)])}
rd<-function(f,nm,i) as.numeric(load_h5(f,nm,ram=FALSE)[i])
idx<-round((e$Time-12)*fs)+seq_len(24*fs+1)-1
R0<-if(!car) 0 else rd(file.path(RD,p,"rave/data/reference",paste0(rn,".h5")),paste0("voltage/",e$Block),idx)
vf<-function(k) file.path(RD,p,"rave/data/voltage",paste0(k,".h5"))
raw<-all(file.exists(vapply(el,vf,"")))  # otherwise read the notch-filtered copy in preprocess/
X<-t(sapply(el,function(k) if(raw) rd(vf(k),paste0("raw/voltage/",e$Block),idx) else rd(file.path(RD,p,"rave/preprocess/voltage",paste0("electrode_",k,".h5")),paste0("notch/",e$Block),idx)))
X<-sweep(X,2,R0)
tt<-seq(-12,12,length.out=ncol(X)); W<-MASS::ginv(r$ica_M)
hp<-fft_highpass(X,fs,1); f<-r$features
cmp<-function(X,lab){S<-t(W%*%X); g<-ic_features(list(M=r$ica_M),S[tt>=-2,],S[tt<= -2,],S[abs(tt)<=2,],fs)
 q<-g$rms_onset^2*pmax(1-10^(-g$ictal_gain_db/10),0); q[f$artifact]<-0; u<-q*(1+f$h2_leader); u<-u/sum(u)
 cat(p,z,lab,"rms max rel err",signif(max(abs(g$rms_onset/f$rms_onset-1)),3),"gain max abs err dB",signif(max(abs(g$ictal_gain_db-f$ictal_gain_db)),3),"| weight cor",round(cor(u,f$weight),4),"spearman",round(cor(u,f$weight,method="spearman"),3),"top saved",which.max(f$weight),"top here",which.max(u),"\n"); g}
g1<-cmp(X,"as pipeline (unfiltered, uncentred)")
L<-X-hp; Sx<-t(W%*%X)[abs(tt)<=2,]; Sl<-t(W%*%L)[abs(tt)<=2,]
slow<-colMeans(Sl^2)/colMeans(Sx^2); j<-which.max(f$weight)
write.csv(data.frame(patient=p,seizure=z,component=f$component,weight_saved=f$weight,gain_saved=f$ictal_gain_db,rms_saved=f$rms_onset,rms_rebuilt=g1$rms_onset,gain_rebuilt=g1$ictal_gain_db,slow_share=slow,artifact=f$artifact,leader=f$h2_leader),file.path(commandArgs(TRUE)[3],paste0("cmp_",p,"_",z,".csv")),row.names=FALSE)
cat("top IC slow (<1 Hz) share of onset power",round(slow[j],2),"\n")
