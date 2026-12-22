#!/usr/bin/env Rscript
# MACS sensitivity: change the direct Cox features while keeping DReg's
# original registration fixed. No participant-level output is written.
# Rscript --vanilla 03_covariate_sensitivity.R <path-to-SILK/git> <fresh-output-directory>
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L)
repo <- normalizePath(args[1], mustWork=TRUE)
out <- args[2]
macs <- file.path(repo, "examples","real_datasets","MACS")
analysis <- file.path(macs, "analysis")
res <- file.path(analysis,"results")
if (!requireNamespace("survival",quietly=TRUE)) stop("Install survival.")
if (dir.exists(out) && length(list.files(out, all.files=TRUE,no..=TRUE))) {
  stop("Use an empty output directory.")
}
if (!dir.exists(out)) stopifnot(dir.create(out,recursive=TRUE))
options(stringsAsFactors=FALSE, digits=17)
# Source only local package utilities. Extract named helper functions from
# the published analysis without running its file-writing or plotting steps.
for (file in c("utils-common.R","utils-survival.R")) {
  source(file.path(repo,"R",file))
}
helpers <- function(file, take) {
  src <- parse(file.path(analysis,file), encoding="UTF-8")
  for (expr in src) {
    if (is.call(expr) && identical(expr[[1]],as.name("<-")) &&
        is.symbol(expr[[2]]) && as.character(expr[[2]]) %in% take &&
        is.call(expr[[3]]) && identical(expr[[3]][[1]],as.name("function"))) {
      eval(expr, envir=.GlobalEnv)
    }
  }
  stopifnot(all(take %in% ls(.GlobalEnv)))
}
helpers("00_setup.R",c("macs_to_silk_subjects","macs_to_silk_visits","macs_fixed_landmark_data"))
helpers("01_analysis.R","make_stratified_folds")
helpers("02_results.R",c("make_censor_survival","ipcw_horizon","weighted_auc"))
subjects <- macs_to_silk_subjects(read.csv(file.path(macs,"data","macs_subjects.csv")))
visits <- macs_to_silk_visits(read.csv(file.path(macs,"data","macs_visits.csv")))
diag <- read.csv(file.path(res,"macs_profile_diagnostics.csv"))
pred <- read.csv(file.path(res,"macs_predictions.csv"))
metrics <- read.csv(file.path(res,"macs_metrics_per_horizon.csv"))
spec <- read.csv(file.path(res,"macs_analysis_specification.csv"))
settings <- setNames(spec$value,spec$item)
stopifnot(settings[["outer_folds"]]=="5",settings[["fold_seed"]]=="2024",
          settings[["profile_search_radius"]]=="Inf",settings[["primary_biomarkers"]]=="B1,B2,B3",
          nrow(subjects)==573L, nrow(visits)==10602L, sum(subjects$delta)==228L,
          !anyDuplicated(subjects$id), all(complete.cases(subjects)),
          sum(diag$split=="test")==1974L,sum(diag$split=="train_crossfit")==7896L,
          nrow(pred)==1974L*4L*4L,nrow(metrics)==16L*4L)
folds <- make_stratified_folds(subjects,5L,seed=2024L)
horizons <- landmarks <- c(1,2,3,5)
fields <- c("X1","X2","B1","B2","B3")
# The labels name only direct non-clock inputs. Calibrated time always
# uses the originally registered B1:B3 histories, including original X1,X2.
key <- function(features) {
  z <- fields[fields %in% features]
  if (!length(z)) "none" else paste(z,collapse="+")
}
subsets <- lapply(0:31, function(i) fields[as.logical(intToBits(i)[1:5])])
names(subsets) <- vapply(subsets,key,character(1))
stopifnot(length(unique(names(subsets)))==32L)
anchors <- data.frame(
  subset=c("X1+X2","X1+X2+B1+B2+B3","X1+X2+B1+B2+B3"),
  clock=c("recorded","recorded","calibrated"),
  method=c("Cox-Recorded","Cox-Recorded-SameFeature","SILK-Cox"))
scores <- rankings <- checks <- counts <- list()
bind <- function(x) {z <- do.call(rbind,x);row.names(z)<-NULL;z}
# Weighted AUC and normalized Brier are within-fold. The same marginal
# censoring curve for the entire landmark risk set is used for both arms.
evaluate <- function(idx,risk,outcomes) {
  z <- lapply(seq_along(horizons),function(i){
    hw <- outcomes[[i]][idx,,drop=FALSE]
    p <- risk[,i]
    use <- hw$usable
    auc <- weighted_auc(hw$y,p,hw$w)
    bs <- weighted.mean((hw$y[use]-p[use])^2,hw$w[use])
    stopifnot(any(use),is.finite(bs))
    c(auc=auc,brier=bs)
  })
  do.call(rbind,z)
}
max_pred_error <- 0
for (j in seq_along(landmarks)) {
  t <- landmarks[j]
  cohort <- macs_fixed_landmark_data(subjects,visits,t)
  s <- cohort$subjects
  v <- cohort$visits
  stopifnot(nrow(s)==c(524L,516L,500L,434L)[j], all(v$A_obs_il<=t+1e-8),
            all(is.finite(as.matrix(v[,fields[3:5]]))), all(s$id %in% v$id))
  # No marker is missing. Current values are extracted without imputation.
  current <- current_biomarker_matrix(s,v,fields[3:5],impute=c(0,0,0))
  x <- cbind(as.matrix(s[,fields[1:2]]),current)
  colnames(x) <- fields
  stopifnot(all(is.finite(x)))
  f <- unname(folds[as.character(s$id)])
  stopifnot(all(f %in% 1:5))
  g <- make_censor_survival(data.frame(residual_time=s$U,event_status=s$delta))
  outcomes <- lapply(horizons,function(h)ipcw_horizon(s$U,s$delta,h,g))
  for (i in seq_along(horizons)) {
    h <- horizons[i]
    hw <- outcomes[[i]]
    ref <- metrics[metrics$landmark_time==t & metrics$horizon==h,]
    stopifnot(nrow(ref)==4L,all(sum(hw$usable)==ref$n),
              all(sum(hw$y==1,na.rm=TRUE)==ref$n_events),
              all(sum(hw$y==0,na.rm=TRUE)==ref$n_controls),
              all(sum(!hw$usable)==ref$n_censored_before_horizon))
    events <- vapply(1:5,function(k)sum(hw$y[f==k]==1,na.rm=TRUE),numeric(1))
    if(t==1 && h==1) stopifnot(all(events==c(2,0,4,2,0)))
    counts[[length(counts)+1L]] <- data.frame(landmark=t,horizon=h,risk_set=nrow(s),
         eligible=ref$n[1],events=ref$n_events[1],controls=ref$n_controls[1],
         censored=ref$n_censored_before_horizon[1],max_ipcw=max(hw$w),
         events_by_fold=paste(events,collapse="/"))
  }
  for (k in 1:5) {
    tr <- f!=k
    te <- !tr
    z <- diag[diag$landmark_time==t & diag$fold_id==k,]
    stopifnot(nrow(z)==nrow(s), !anyDuplicated(z$id),setequal(z$id,s$id))
    z <- z[match(s$id,z$id),]
    stopifnot(all(z$split[tr]=="train_crossfit"),all(z$split[te]=="test"),
              setequal(z$fold[tr],1:5), all(is.finite(z$S_hat)),
              max(abs(t-z$e_hat-z$S_hat))<1e-10)
    # Weakness is defined only in the outer training data at this landmark:
    # rank absolute log hazard ratios per training SD from five separate
    # univariate Cox fits. The two clocks then share the same selected set.
    magnitudes <- vapply(fields,function(field){
      model <- fit_residual_cox(s$U[tr],s$delta[tr],x[tr,field,drop=FALSE])
      stopifnot(identical(model$type,"cox_residual"))
      abs(unname(stats::coef(model$fit))[1])
    },numeric(1))
    ranks <- order(magnitudes,seq_along(fields))
    weak <- fields[ranks]
    weakX <- weak[weak %in% c("X1","X2")][1]
    rules <- c(weak2=key(weak[1:2]), weak3=key(weak[1:3]),
               strong2=key(weak[4:5]), strong3=key(weak[3:5]),
               weakX=key(weakX), weakX_markers=key(c(weakX,fields[3:5])))
    rankings[[length(rankings)+1L]] <- data.frame(
      landmark=t, fold=k, n_train=sum(tr),rank_weak_to_strong=paste(weak,collapse="/"),
      as.list(magnitudes), as.list(rules),check.names=FALSE)
    clocks <- list(recorded=s$A_obs,calibrated=z$S_hat)
    for (name in names(subsets)) {
      chosen <- subsets[[name]]
      val <- list()
      for (clock in names(clocks)) {
        xi <- cbind(stage=clocks[[clock]],x[,chosen,drop=FALSE])
        model <- fit_residual_cox(s$U[tr],s$delta[tr],xi[tr,,drop=FALSE])
        # Recorded time is constant. The empty recorded model is marginal KM.
        stopifnot(sum(model$keep)==length(chosen)+(clock=="calibrated"),
                  (model$type=="km")==(!length(chosen) && clock=="recorded"))
        pr <- clip_probability(predict_residual_cox_risk(model,xi[te,,drop=FALSE],horizons))
        stopifnot(all(is.finite(pr)),nrow(pr)==sum(te),ncol(pr)==length(horizons))
        val[[clock]] <- evaluate(te,pr,outcomes)
        method <- anchors$method[anchors$subset==name & anchors$clock==clock]
        if(length(method)){
          for(i in seq_along(horizons)){
            p <- pred[pred$method==method & pred$landmark_time==t &
                      pred$horizon==horizons[i] & pred$fold_id==k,]
            stopifnot(nrow(p)==sum(te),!anyDuplicated(p$subject_id),setequal(p$subject_id,s$id[te]))
            p <- p[match(s$id[te],p$subject_id),]
            gap <- max(abs(p$risk_pred-pr[,i]))
            stopifnot(all(p$residual_time==s$U[te]),all(p$event_status==s$delta[te]),
                      max(abs(p$landmark-clocks[[clock]][te])) < 1e-10,
                      all(as.logical(p$at_risk)==outcomes[[i]]$usable[te]),gap < 1e-7)
            max_pred_error <- max(max_pred_error,gap)
          }
        }
      }
      piece <- data.frame(landmark=t,horizon=horizons,fold=k,feature_set=name,
               retained=length(chosen),auc_recorded=val$recorded[,"auc"],
               auc_calibrated=val$calibrated[,"auc"],brier_recorded=val$recorded[,"brier"],
               brier_calibrated=val$calibrated[,"brier"],check.names=FALSE)
      # Give each training-only selection rule exactly the held-out result for
      # its selected fixed set. No choice depends on held-out performance.
      for (label in c(name,names(rules)[rules==name])) {
        scores[[length(scores)+1L]] <- data.frame(policy=label,piece)
      }
    }
  }
  cat("Validated landmark",t,"with",nrow(s),"eligible subjects.\n")
}
scores <- bind(scores)
rankings <- bind(rankings)
counts <- bind(counts)
stopifnot(nrow(scores)==38L*16L*5L, nrow(rankings)==20L, nrow(counts)==16L,
          all(is.na(scores$auc_recorded)==is.na(scores$auc_calibrated)))
aggregate_by <- function(dat,cols,func) {
  parts <- split(dat,do.call(interaction,c(dat[,cols,drop=FALSE],list(drop=TRUE))))
  bind(lapply(parts,function(x)data.frame(x[1,cols,drop=FALSE],func(x))))
}
metrics_4 <- c("auc_recorded","auc_calibrated","brier_recorded","brier_calibrated")
cells <- aggregate_by(scores,c("policy","retained","landmark","horizon"),function(sub){
  stopifnot(nrow(sub)==5L, setequal(sub$fold,1:5))
  n <- colSums(is.finite(as.matrix(sub[,metrics_4])))
  stopifnot(all(n>=2L))
  se <- vapply(sub[,metrics_4],sd,numeric(1),na.rm=TRUE)/sqrt(n)
  names(se) <- paste0("fold_variation_",metrics_4)
  data.frame(n_auc_folds=unname(n[1]), n_brier_folds=unname(n[3]),
             as.list(colMeans(sub[,metrics_4],na.rm=TRUE)),as.list(se))
})
cells$delta_auc <- cells$auc_calibrated-cells$auc_recorded
cells$delta_brier <- cells$brier_calibrated-cells$brier_recorded
summarise <- function(sub) {
  cols <- c(metrics_4,paste0("fold_variation_",metrics_4),"delta_auc","delta_brier")
  data.frame(n_cells=nrow(sub),as.list(colMeans(sub[,cols])),
             wins_auc=sum(sub$delta_auc>0),wins_brier=sum(sub$delta_brier<0),
             min_delta_auc=min(sub$delta_auc),max_delta_auc=max(sub$delta_auc),
             min_delta_brier=min(sub$delta_brier),max_delta_brier=max(sub$delta_brier))
}
by_landmark <- aggregate_by(cells,c("policy","retained","landmark"),summarise)
overall <- aggregate_by(cells,c("policy","retained"),summarise)
stopifnot(nrow(overall)==38L,all(overall$n_cells==16),all(by_landmark$n_cells==4))
for (i in seq_len(nrow(anchors))) {
  p <- anchors[i,]
  m <- metrics[metrics$method==p$method,]
  c1 <- cells[cells$policy==p$subset,]
  c1 <- c1[match(paste(m$landmark_time,m$horizon),paste(c1$landmark,c1$horizon)),]
  columns <- c("auc","brier","fold_variation_auc","fold_variation_brier")
  gap <- abs(as.matrix(m[,c("auc_mean","brier_mean","auc_se","brier_se")]) -
             as.matrix(c1[,paste(columns,p$clock,sep="_")]))
  checks[[i]] <- data.frame(method=p$method,subset=p$subset,clock=p$clock,
                 max_auc_abs_error=max(gap[,1]),max_brier_abs_error=max(gap[,2]),
                 max_fold_variation_abs_error=max(gap[,3:4]))
  stopifnot(max(gap)<1e-7)
}
checks <- bind(checks)
stability <- bind(lapply(names(rules),function(rule){
  z <- as.data.frame(table(rankings[[rule]]),stringsAsFactors=FALSE)
  data.frame(policy=rule,feature_set=as.character(z[[1]]),outer_training_sets=z[[2]])
}))
outputs <- list(overall=overall,by_landmark=by_landmark,cells=cells,fold_metrics=scores,
                training_ranks=rankings,selection_counts=stability,cohort_counts=counts,
                archive_checks=checks)
for(nm in names(outputs)) {
  write.csv(outputs[[nm]],file.path(out,paste0("macs_",nm,".csv")),row.names=FALSE)
}
writeLines(c(R.version.string,paste("survival",packageVersion("survival")),
   paste("Maximum absolute error reproducing the three reference arms' held-out predictions",max_pred_error),
   paste("Cox refits for the two clocks",20*32*2-20),
   "20 empty recorded models used marginal KM as specified. 100 additional training-only Cox fits ranked covariates.",
   "No registration refits. Identical input histories and registered ages across reduced survival models."),
   file.path(out,"macs_validation.txt"))
print(checks)
print(stability)
print(overall[overall$policy%in%c("weakX","weak2","weak3","strong2","strong3","weakX_markers","X1+X2","X1+X2+B1+B2+B3"),c("policy",metrics_4,"delta_auc","delta_brier")],digits=6)
