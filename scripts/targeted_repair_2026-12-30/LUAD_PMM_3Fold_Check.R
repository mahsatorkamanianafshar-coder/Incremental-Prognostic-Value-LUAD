# LUAD | Check Stage 4 Cox warnings and enforce the S25 outer gene cap.
# Run from the included Google Colab notebook.
# This script does not install packages or modify archived inputs.
# The two original inputs are read from LUAD_ROOT.
# Reports are written to LUAD_ROOT/handoff.
# Eligibility and penalty choice never use the outcomes of held-out cases.
#
# Archive checks already completed from S25:
# All 50 ordered Top-20 lists and the final input list were unchanged in a
# diagnostic that excluded invalid estimates and the high-SE cluster.
# The diagnostic considered nonfinite estimates, nonpositive standard errors,
# or standard errors above 1 in either S25 screen. The largest lower-cluster
# standard error was 0.5302. The smallest high-cluster value was 110.55.
# The rule flagged 1,309 gene-by-fold records. No flagged record was in a
# corresponding Top 20. The Stage 4 gene-level checks below are separate.
# The reduced S25 refit is post hoc. It keeps the original penalty when the
# actual fit passes. A failed fit is checked against the nearest archived
# training-path values. Ties favor the higher penalty. No outcome in a held-out
# fold is used in this decision.
local({
root <- Sys.getenv("LUAD_ROOT", "/content/luad")
task <- "cap"
stopifnot(task %in% c("cap","warnings","both"))
if (!dir.exists(root)) stop("Project folder not found. Check the LUAD_ROOT setting.")
dest <- file.path(root,"handoff")
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
report <- file.path(dest,paste0("LUAD_PMM_Check_",format(Sys.time(),"%Y%m%d_%H%M%S"),".txt"))
if (file.exists(report)) stop("The output name is already in use.")
say <- function(...) {
  m <- paste0(...)
  cat(m,"\n",file=report,append=TRUE,sep="")
  message(m)
}
put <- function(label,d) {
  cat("\n[",label,"]\n",sep="",file=report,append=TRUE)
  suppressWarnings(write.table(d,report,append=TRUE,row.names=FALSE,quote=FALSE,sep="\t",na="NA"))
}
run <- function() {
  prev <- options(digits=16)
  rng <- RNGkind()
  had_seed <- exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
  if(had_seed) old_seed <- get(".Random.seed",envir=.GlobalEnv)
  on.exit({
    do.call(RNGkind,as.list(rng))
    if(had_seed) assign(".Random.seed",old_seed,envir=.GlobalEnv) else if(exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)) rm(".Random.seed",envir=.GlobalEnv)
  },add=TRUE)
  RNGkind("Mersenne-Twister","Inversion","Rejection")
  env0 <- Sys.getenv(c("REDESIGN_GENE_POOLING_METHOD","REDESIGN_PACK_PMM_RULE"),unset=NA)
  on.exit({
    options(prev)
    for (i in names(env0)) {
      if (is.na(env0[[i]])) Sys.unsetenv(i) else do.call(Sys.setenv,setNames(list(env0[[i]]),i))
    }
  },add=TRUE)
  Sys.setenv(REDESIGN_GENE_POOLING_METHOD="custom_normal",REDESIGN_PACK_PMM_RULE="smoking_constrained")
  say("LUAD | 3 remaining fold PMM replay and cap diagnostic")
  pkgs <- c("SummarizedExperiment","survival","glmnet","digest","Matrix")
  for(pkg in pkgs) {
    if(!requireNamespace(pkg,quietly=TRUE)) stop("Missing original package ",pkg)
    say(pkg," ",as.character(packageVersion(pkg)))
  }
  suppressPackageStartupMessages({
    library(survival)
    library(glmnet)
  })
  say(R.version.string)
  input <- function(path,sha,n) {
    locations <- file.path(c(root,file.path(root,"sensitivity_runs","M20_inner_crossfit_corrective_2026-10-15_v1")),path)
    for(x in locations[file.exists(locations)]) {
      if(file.size(x)!=n) next
      if(requireNamespace("digest",quietly=TRUE)) {
        if(!identical(digest::digest(object=x,file=TRUE,algo="sha256",serialize=FALSE),sha)) next
        say(basename(path)," SHA-256 matched")
      } else say(basename(path)," byte count matched. SHA-256 unavailable.")
      return(x)
    }
    stop("The original input is missing or different: ",path)
  }
  RDS <- input("data_raw/TCGA_LUAD_STAR_counts_SE.rds",
    "82982ad3b33681cda549791b2f71f850dce9e2b01696241907a36a8e521b96b5",370197893)
  clinical <- input("results/model/risk_scores_training.tsv",
    "0e9139756344d3636fe8314716a6b0bf8dcb266322a8e7388e330d8f56c75b63",276069)
  records <- read.delim(clinical,check.names=FALSE)
  dev <- prepare_raw_clinical_redesign(records)
  stopifnot(nrow(dev)==352L, sum(dev$OS_event)==127L, !anyDuplicated(dev$patient_id))
  # Audit the original smoking parser before changing anything downstream.
  txt <- tolower(trimws(dev$raw_smoking_status))
  suspect <- which(grepl("lifelong non|never",txt) & dev$ever_smoking==1)
  say("Potential never/ever coding conflicts in original inputs = ",length(suspect))
  if(length(suspect)) say("REVIEW: the source parser misclassified a never-smoker. Original coding is preserved only to reproduce the historical analysis.")
  cut <- function(s) strsplit(as.character(s),"|",fixed=TRUE)[[1L]]
  spec <- settings()
  stopifnot(nrow(spec)==50L)
  fold_id <- lapply(1:10,function(r) make_stratified_folds_redesign(dev$OS_event,5L,10000L+r))
  for(i in seq_len(nrow(spec))) {
    s <- spec[i,]
    ix <- which(fold_id[[s$r]]==s$k)
    stopifnot(identical(ix,as.integer(cut(s$validation_indices))),
              length(ix)==s$n_test,sum(dev$OS_event[ix])==s$n_event)
  }
  # The S-score compares genes with 15 references within each patient.
  # Dividing by that patient's library size and taking log2 preserves order.
  # Raw count comparisons give the same within-patient ordering.
  obj <- readRDS(RDS)
  mat <- if("unstranded" %in% SummarizedExperiment::assayNames(obj))
    SummarizedExperiment::assay(obj,"unstranded") else SummarizedExperiment::assay(obj,1)
  samples <- as.data.frame(SummarizedExperiment::colData(obj))
  annot <- as.data.frame(SummarizedExperiment::rowData(obj))
  bar <- sort(rownames(samples)[which(samples$sample_type=="Primary Tumor")])
  bar <- bar[match(dev$patient_id,substr(bar,1,12))]
  stopifnot(!anyNA(bar),!anyDuplicated(bar))
  refs <- c("ACTB","B2M","GAPDH","GUSB","HMBS","HPRT1","PGK1","PPIA",
            "RPL13A","RPLP0","SDHA","TBP","TFRC","UBC","YWHAZ")
  g <- unique(unlist(lapply(spec$genes,cut),use.names=FALSE))
  use <- unique(c(refs,g))
  idx <- match(use,toupper(trimws(as.character(annot$gene_name))))
  stopifnot(!anyNA(idx),identical(rownames(mat),rownames(annot)))
  raw <- as.matrix(mat[idx,bar,drop=FALSE])
  raw <- round(raw)
  rownames(raw) <- use
  stopifnot(all(is.finite(raw)),all(raw>=0))
  x <- vapply(g,function(gene) (1+colSums(sweep(raw[refs,,drop=FALSE],2,raw[gene,],FUN="<=")))/16,
       numeric(nrow(dev)))
  rownames(x) <- dev$patient_id
  stopifnot(identical(colnames(x),g))
  rm(mat,raw,obj,annot,samples)
  invisible(gc())
  say("Original patient splits verified. Outer candidate genes = ",length(g))
  # Label each warning during screening. Fit only the outer screens.
  check_screen <- function(i) {
    s <- spec[i,]
    tr <- which(fold_id[[s$r]]!=s$k)
    d <- dev[tr,,drop=FALSE]
    gs <- cut(s$genes)
    xx <- x[tr,gs,drop=FALSE]
    design <- clinical_design_redesign(d,d,"none_linear",2900000L+s$r*10000L+s$k)$train
    trace <- new.env(parent=emptyenv())
    trace$entries <- list()
    trace$kind <- "univariate"
    record <- function(gene,w,kind) {
      trace$entries[[length(trace$entries)+1L]] <- data.frame(
        repeat_id=s$r, outer_fold=s$k, screen=trace$kind, gene=gene,
        type=kind,message=gsub("[\r\n\t]+"," ",conditionMessage(w)),stringsAsFactors=FALSE)
    }
    u <- linked_screen(xx,d,record=record)
    trace$kind <- "adjusted"
    a <- linked_screen(xx,d,list(design),record=record)
    e <- if(length(trace$entries)) do.call(rbind,trace$entries) else
      data.frame(repeat_id=integer(),outer_fold=integer(),screen=character(),gene=character(),type=character(),message=character())
    infinite <- e$type=="warning" & grepl("coefficient may be infinite",e$message,fixed=TRUE)
    n1 <- sum(infinite & e$screen=="univariate")
    n2 <- sum(infinite & e$screen=="adjusted")
    wgenes <- unique(e$gene[e$type=="warning"])
    cand <- u$gene_name[is.finite(u$pvalue) & u$pvalue<.05]
    ranked <- a$gene_name[is.finite(a$pvalue) & a$gene_name %in% cand]
    top <- head(ranked,20)
    active <- setdiff(cut(s$active),"-")
    drop <- head(setdiff(ranked,wgenes),20)
    ok <- n1==s$u_warn && n2==s$a_warn && sum(!is.finite(u$pvalue))==s$n_u &&
      sum(!is.finite(a$pvalue))==s$n_a && identical(as.character(top),cut(s$s4))
    line <- data.frame(repeat_id=s$r,outer_fold=s$k,
       archived_match=ok,univariate_warnings=n1,adjusted_warnings=n2,
       other_warnings=sum(e$type=="warning" & !infinite),screen_errors=sum(e$type=="error"),
       unique_warned=length(wgenes),warned_in_top20=sum(top %in% wgenes),
       warned_active=sum(active %in% wgenes),top20_changed=!identical(top,drop),
       warned_top20_names=paste(intersect(top,wgenes),collapse="|"),
       warned_active_names=paste(intersect(active,wgenes),collapse="|"),
       replacements=paste(setdiff(drop,top),collapse="|"))
    list(record=line,detail=e)
  }
  run_screens <- function() {
    todo <- which(spec$active == "-")
    stopifnot(length(todo)==42L)
    rows <- vector("list",length(todo))
    for(j in seq_along(todo)) {
      if(j==1 || j%%5==0) message("Checking previously untraced Stage 4 zero-gene screens ",j,"/42")
      rows[[j]] <- check_screen(todo[j])
    }
    stat <- do.call(rbind,lapply(rows,function(z) z$record))
    detail <- do.call(rbind,lapply(rows,function(z) z$detail))
    put("Stage4_warning_summary",stat)
    put("Stage4_gene_linked_warnings_and_errors",detail)
    say("Stage 4 matches = ",sum(stat$archived_match),"/42. Folds with a warned Top-20 gene = ",
      sum(stat$warned_in_top20>0),". Folds with a warned active gene = ",sum(stat$warned_active>0))
    if(any(stat$top20_changed)) say("REVIEW: removing warned genes changed at least one candidate list.")
    if(!all(stat$archived_match)) stop("One or more Stage4 screens did not match the archive.")
    if(sum(stat$univariate_warnings + stat$adjusted_warnings)!=1511L)
      stop("Stage4 warning count did not match the 1,511 archived messages.")
  }
  # Refit only the observed cap exception and the three folds in which
  # stochastic imputation can alter the active set after imputation one.
  run_cap <- function() {
    affected <- which(startsWith(spec$spec,"pack_"))
    stopifnot(length(affected)==3L)
    grid <- sort(unique(c(seq(30,1825,length.out=100L),365,1095,1825)))
    summary <- list()
    for(ii in affected) {
      s <- spec[ii,]
      key <- sprintf("r%02d_o%02d",s$r,s$k)
      say("Checking only remaining PMM fold ",key)
      te <- which(fold_id[[s$r]]==s$k)
      tr <- setdiff(seq_len(nrow(dev)),te)
      a <- dev[tr,,drop=FALSE]; b <- dev[te,,drop=FALSE]
      genes <- cut(s$s25)
      K <- make_stratified_folds_redesign(a$OS_event,5L,20000L+s$r*100L+s$k)
      nm <- 20L
      old <- new <- raw_old <- raw_new <- cli <- cli_raw <- numeric(length(te))
      So <- Sn <- Sc <- matrix(0,nrow=length(te),ncol=length(grid))
      records <- list()
      for(m in seq_len(nm)) {
        design <- clinical_design_redesign(a,b,s$spec,60000L+s$r*1000L+s$k*10L+m)
        X <- cbind(design$train,x[tr,genes,drop=FALSE])
        Z <- cbind(design$test,x[te,genes,drop=FALSE])
        Y <- survival::Surv(a$OS_time,a$OS_event)
        penalty <- c(rep(0,ncol(design$train)),rep(1,length(genes)))
        # Same archived joint-model refit.
        cv <- glmnet::cv.glmnet(X,Y,family="cox",alpha=s$alpha,foldid=K,
                 type.measure="C",penalty.factor=penalty,standardize=TRUE,cox.ties="breslow")
        L <- cv[[s$rule]]
        nz <- function(beta) {
          stopifnot(all(genes %in% names(beta)),all(is.finite(beta)))
          sum(beta[genes]!=0)
        }
        path_count <- function(value) nz(as.matrix(coef(cv,s=value))[,1])
        if(path_count(L)>15L) {
          eligible <- which(vapply(cv$lambda,path_count,integer(1))<=15L)
          if(!length(eligible)) stop(key," no eligible original path penalty")
          L <- cv$lambda[eligible[which.min(abs(cv$lambda[eligible]-L))]]
        }
        single <- function(v) {
          f <- glmnet::glmnet(X,Y,family="cox",alpha=s$alpha,lambda=v,
                   penalty.factor=penalty,standardize=TRUE,cox.ties="breslow")
          stopifnot(length(f$lambda)==1L,f$jerr==0L)
          co <- as.matrix(coef(f))[,1]
          list(n=nz(co),beta=co[genes],lambda=v,
               train=as.numeric(predict(f,newx=X,type="link")),
               test=as.numeric(predict(f,newx=Z,type="link")))
        }
        original <- single(L)
        fixed <- original
        if(original$n>15L) {
          for(v in sort(cv$lambda[cv$lambda>L])) {
            fixed <- single(v)
            if(fixed$n<=15L) break
          }
          if(fixed$n>15L) stop(key," no cap-compliant refit")
        }
        # Always preserve result of each of the 60 imputations, even when
        # original Windows coefficient parity is not obtained under Linux.
        archive_match <- if(m==1L) original$n==s$n25 &&
            abs(sum(abs(original$beta))-s$top_check)<=1e-5 else NA
        records[[m]] <- data.frame(fold=key,imputation=m,
          archived_first_n=if(m==1L)s$n25 else NA,original_n=original$n,
          corrected_n=fixed$n,original_lambda=L,applied_lambda=fixed$lambda,
          archived_first_abs_sum=if(m==1L)s$top_check else NA,
          actual_abs_sum=sum(abs(original$beta)),first_coefficient_check=archive_match,
          active=paste(names(fixed$beta)[fixed$beta!=0],collapse="|"))
        if(m==1L || original$n>15L) put(paste0("Coefficients_",key,"_m",m),
          data.frame(gene=genes,original=as.numeric(original$beta),corrected=as.numeric(fixed$beta)))
        # Refit the matched clinical comparator on exactly the same imputation,
        # as in the archived code, for a separate reproducibility diagnostic.
        d <- data.frame(time=a$OS_time,event=a$OS_event,design$train,check.names=FALSE)
        ff <- as.formula(paste("Surv(time,event) ~",paste(colnames(design$train),collapse="+")))
        cf <- survival::coxph(ff,data=d,x=TRUE,ties="breslow")
        cltrain <- as.numeric(predict(cf,type="lp"))
        cltest <- as.numeric(predict(cf,newdata=data.frame(design$test,check.names=FALSE),type="lp"))
        old <- old+standardize_lp_redesign(original$train,original$test)/nm
        new <- new+standardize_lp_redesign(fixed$train,fixed$test)/nm
        cli <- cli+standardize_lp_redesign(cltrain,cltest)/nm
        raw_old <- raw_old+original$test/nm
        raw_new <- raw_new+fixed$test/nm
        cli_raw <- cli_raw+cltest/nm
        So <- So+survival_from_lp_redesign(a$OS_time,a$OS_event,original$train,original$test,grid)/nm
        Sn <- Sn+survival_from_lp_redesign(a$OS_time,a$OS_event,fixed$train,fixed$test,grid)/nm
        Sc <- Sc+survival_from_lp_redesign(a$OS_time,a$OS_event,cltrain,cltest,grid)/nm
        if(m%%5L==0L) message(key," imputation ",m,"/",nm)
      }
      log <- do.call(rbind,records)
      stopifnot(nrow(log)==20L,all(log$corrected_n<=15L),
                all(is.finite(c(old,new,cli,raw_old,raw_new,cli_raw,So,Sn,Sc))))
      put(paste0("Imputation_check_",key),log)
      # Rank agreement is checked independently of the archived fold C.
      # The new estimates are diagnostics unless archived original parity holds.
      oc <- cindex_redesign(b$OS_time,b$OS_event,old)
      nc <- cindex_redesign(b$OS_time,b$OS_event,new)
      cc <- cindex_redesign(b$OS_time,b$OS_event,cli)
      co <- as.numeric(cut(s$combined_ranks)); cr <- as.numeric(cut(s$clinical_ranks))
      ij <- which((outer(b$OS_time,b$OS_time,"<") |
               (outer(b$OS_time,b$OS_time,"==") & outer(b$OS_event,b$OS_event,">"))) &
                b$OS_event==1L,arr.ind=TRUE)
      credit <- function(v) as.numeric(v[ij[,1]]>v[ij[,2]])+.5*(v[ij[,1]]==v[ij[,2]])
      stopifnot(nrow(ij)==s$pairs)
      parity <- data.frame(fold=key,imputations=nm,
        first_coef_check=log$first_coefficient_check[1],
        archived_clinical_C=s$clinical_C,replayed_clinical_C=cc,
        archived_combined_C=s$old_C,replayed_combined_C=oc,fixed_combined_C=nc,
        original_clinical_pair_mismatches=sum(credit(cli)!=credit(cr)),
        original_combined_pair_mismatches=sum(credit(old)!=credit(co)),
        cap_violations=sum(log$original_n>15L),max_original_n=max(log$original_n),
        max_corrected_n=max(log$corrected_n))
      summary[[key]] <- parity
      put(paste0("Fold_check_",key),parity)
      put(paste0("Predictions_",key),data.frame(position=seq_along(old),
          clinical_lp=cli,clinical_raw=cli_raw,original_lp=old,original_raw=raw_old,
          corrected_lp=new,corrected_raw=raw_new))
      for(z in c("clinical","original","corrected")) {
        mat <- switch(z,clinical=Sc,original=So,corrected=Sn)
        put(paste0("Survival_",z,"_",key),data.frame(day=grid,t(mat),check.names=FALSE))
      }
    }
    final <- do.call(rbind,summary)
    put("PMM_summary",final)
    if(any(!final$first_coef_check | final$original_clinical_pair_mismatches>0 |
           final$original_combined_pair_mismatches>0))
      say("REVIEW: cross-platform replay differs from archived Windows fit. Keep all new outputs diagnostic; no replacement of primary results without review.")
    say("PMM_DIAGNOSTIC_COMPLETED")
  }
  attempt <- function(label,fn) {
    captured <- character()
    ok <- tryCatch(withCallingHandlers({
      fn()
      TRUE
    },warning=function(w) {
      captured <<- c(captured,conditionMessage(w))
      invokeRestart("muffleWarning")
    }),error=function(e) {say("REVIEW ",label," | ",conditionMessage(e)," | ",paste(deparse(conditionCall(e)),collapse=" "));FALSE})
    if(length(captured)) put(paste0(label,"_additional_messages"),as.data.frame(table(captured)))
    ok
  }
  cap_ok <- if(task %in% c("cap","both")) attempt("S25",run_cap) else NA
  warning_ok <- if(task %in% c("warnings","both")) attempt("Stage4",run_screens) else NA
  say("Execution status. S25 = ",cap_ok,", Stage 4 = ",warning_ok)
  say("Check archive matches and messages before using any estimates.")
  if(any(c(cap_ok,warning_ok)==FALSE,na.rm=TRUE)) stop("One or more requested archive checks failed.")
  say("REQUESTED_DIAGNOSTIC_COMPLETED")
}

# Shared functions from the archived analysis, with a warning hook for each screen.
make_stratified_folds_redesign <- function(event, k, seed) {
  set.seed(seed)
  fold <- integer(length(event))
  for (value in sort(unique(event))) {
    idx <- sample(which(event == value), replace = FALSE)
    fold[idx] <- rep(seq_len(k), length.out = length(idx))
  }
  fold
}
stage_numeric_redesign <- function(x) {
  x <- toupper(trimws(as.character(x)))
  x <- gsub("^STAGE\\s*", "", x)
  out <- rep(NA_real_, length(x))
  out[grepl("^1([A-D]|$)", x)] <- 1
  out[grepl("^2([A-D]|$)", x)] <- 2
  out[grepl("^3([A-D]|$)", x)] <- 3
  out[grepl("^4([A-D]|$)", x)] <- 4
  out[grepl("^I", x)] <- 1
  out[grepl("^II", x)] <- 2
  out[grepl("^III", x)] <- 3
  out[grepl("^IV", x)] <- 4
  out
}

ever_smoking_redesign <- function(x) {
  x <- tolower(trimws(as.character(x)))
  out <- rep(NA_real_, length(x))
  out[grepl("lifelong non|never", x)] <- 0
  out[grepl("current smoker|reformed smoker|former|ever", x)] <- 1
  out
}

mode_numeric_redesign <- function(x, fallback = 0) {
  x <- x[is.finite(x)]
  if (!length(x)) return(fallback)
  as.numeric(names(sort(table(x), decreasing = TRUE)[1]))
}

prepare_raw_clinical_redesign <- function(z) {
  age_index <- suppressWarnings(as.numeric(z$age_at_index))
  age_diagnosis <- suppressWarnings(as.numeric(z$age_at_diagnosis)) / 365.25
  age <- ifelse(is.finite(age_index), age_index, age_diagnosis)
  stage <- stage_numeric_redesign(z$ajcc_pathologic_stage)
  sex_text <- if ("sex_at_birth" %in% names(z)) z$sex_at_birth else z$gender
  male <- ifelse(tolower(trimws(as.character(sex_text))) == "male", 1,
                 ifelse(tolower(trimws(as.character(sex_text))) == "female", 0, NA))
  data.frame(
    patient_id = z$patient_id,
    OS_time = as.numeric(z$OS_time),
    OS_event = as.numeric(z$OS_event),
    age = age,
    stage = stage,
    male = male,
    pack_years = suppressWarnings(as.numeric(z$pack_years_smoked)),
    ever_smoking = ever_smoking_redesign(z$tobacco_smoking_status),
    raw_smoking_status = as.character(z$tobacco_smoking_status),
    stringsAsFactors = FALSE
  )
}

basic_impute_redesign <- function(train, test) {
  age_value <- median(train$age, na.rm = TRUE)
  stage_value <- mode_numeric_redesign(train$stage, 1)
  male_value <- mode_numeric_redesign(train$male, 0)
  ever_smoking_value <- mode_numeric_redesign(train$ever_smoking, 1)
  for (nm in c("age", "stage", "male", "ever_smoking")) {
    value <- get(paste0(nm, "_value"))
    train[[nm]][!is.finite(train[[nm]])] <- value
    test[[nm]][!is.finite(test[[nm]])] <- value
  }
  list(train = train, test = test)
}

pmm_pack_years_redesign <- function(train, test, seed, donors = 5L) {
  pmm_rule <- Sys.getenv("REDESIGN_PACK_PMM_RULE", "legacy_unconstrained")
  if (!pmm_rule %in% c("legacy_unconstrained", "smoking_constrained")) {
    stop("Unknown REDESIGN_PACK_PMM_RULE: ", pmm_rule)
  }
  raw_train_ever <- train$ever_smoking
  raw_test_ever <- test$ever_smoking
  train$smoking_unknown <- as.numeric(!is.finite(raw_train_ever))
  test$smoking_unknown <- as.numeric(!is.finite(raw_test_ever))
  prepared <- basic_impute_redesign(train, test)
  train <- prepared$train; test <- prepared$test
  observed_all <- which(is.finite(train$pack_years) & train$pack_years >= 0)
  observed <- if (pmm_rule == "smoking_constrained") {
    which(raw_train_ever == 1 & is.finite(train$pack_years) & train$pack_years >= 0)
  } else observed_all
  if (length(observed) < 20L) stop("Too few observed pack-year donors.")
  predictor_frame <- function(z) data.frame(
    age = z$age, stage = z$stage,
    male = z$male
  )
  fit <- lm(log1p(train$pack_years[observed]) ~ ., data = predictor_frame(train[observed, ]))
  pred_observed <- as.numeric(predict(fit, newdata = predictor_frame(train[observed, ])))
  impute_one <- function(target, prediction, offset, raw_ever) {
    missing <- which(!is.finite(target$pack_years) | target$pack_years < 0)
    if (!length(missing)) return(target)
    if (pmm_rule == "smoking_constrained") {
      never_missing <- missing[is.finite(raw_ever[missing]) & raw_ever[missing] == 0]
      if (length(never_missing)) target$pack_years[never_missing] <- 0
      missing <- setdiff(missing, never_missing)
    }
    set.seed(seed + offset)
    for (i in missing) {
      donor_index <- observed
      donor_prediction <- pred_observed
      if (pmm_rule == "smoking_constrained" && !is.finite(raw_ever[i])) {
        donor_index <- observed_all
        donor_prediction <- as.numeric(predict(
          fit, newdata = predictor_frame(train[observed_all, ])
        ))
      }
      distance <- abs(donor_prediction - prediction[i])
      nearest <- donor_index[order(distance)[seq_len(min(donors, length(donor_index)))]]
      target$pack_years[i] <- sample(train$pack_years[nearest], 1L)
    }
    target
  }
  train_prediction <- as.numeric(predict(fit, newdata = predictor_frame(train)))
  test_prediction <- as.numeric(predict(fit, newdata = predictor_frame(test)))
  list(
    train = impute_one(train, train_prediction, 1L, raw_train_ever),
    test = impute_one(test, test_prediction, 2L, raw_test_ever)
  )
}

clinical_design_redesign <- function(train, test, specification, seed) {
  constrained <- identical(
    Sys.getenv("REDESIGN_PACK_PMM_RULE", "legacy_unconstrained"),
    "smoking_constrained"
  )
  if (constrained) {
    train$smoking_unknown <- as.numeric(!is.finite(train$ever_smoking))
    test$smoking_unknown <- as.numeric(!is.finite(test$ever_smoking))
  }
  if (grepl("pack", specification)) {
    prepared <- pmm_pack_years_redesign(train, test, seed)
  } else {
    prepared <- basic_impute_redesign(train, test)
  }
  train <- prepared$train; test <- prepared$test
  stage_matrix <- function(x) cbind(
    stage_II = as.numeric(x == 2), stage_III = as.numeric(x == 3),
    stage_IV = as.numeric(x == 4)
  )
  train_stage <- stage_matrix(train$stage); test_stage <- stage_matrix(test$stage)
  nonlinear_age <- grepl("nonlinear", specification)
  if (nonlinear_age) {
    age_basis <- splines::ns(train$age, df = 3)
    age_train <- as.matrix(age_basis)
    age_test <- as.matrix(predict(age_basis, test$age))
    colnames(age_train) <- colnames(age_test) <- paste0("age_ns", 1:3)
  } else {
    age_train <- cbind(age_per_10y = train$age / 10)
    age_test <- cbind(age_per_10y = test$age / 10)
  }
  smoke_train <- matrix(numeric(0), nrow = nrow(train), ncol = 0)
  smoke_test <- matrix(numeric(0), nrow = nrow(test), ncol = 0)
  if (specification %in% c("pack_linear", "pack_nonlinear")) {
    lp_train <- log1p(train$pack_years); lp_test <- log1p(test$pack_years)
    if (specification == "pack_nonlinear") {
      pack_basis <- splines::ns(lp_train, df = 3)
      smoke_train <- as.matrix(pack_basis)
      smoke_test <- as.matrix(predict(pack_basis, lp_test))
      colnames(smoke_train) <- colnames(smoke_test) <- paste0("pack_ns", 1:3)
    } else {
      smoke_train <- cbind(log1p_pack_years = lp_train)
      smoke_test <- cbind(log1p_pack_years = lp_test)
    }
  } else if (specification == "ever_linear") {
    smoke_train <- cbind(ever_smoking = train$ever_smoking)
    smoke_test <- cbind(ever_smoking = test$ever_smoking)
  }
  if (constrained && specification %in% c(
    "pack_linear", "pack_nonlinear", "ever_linear"
  )) {
    smoke_train <- cbind(smoke_train, smoking_unknown = train$smoking_unknown)
    smoke_test <- cbind(smoke_test, smoking_unknown = test$smoking_unknown)
  }
  x_train <- cbind(age_train, train_stage, male = train$male, smoke_train)
  x_test <- cbind(age_test, test_stage, male = test$male, smoke_test)
  keep <- apply(x_train, 2, function(x) is.finite(sd(x)) && sd(x) > 0)
  list(train = x_train[, keep, drop = FALSE], test = x_test[, keep, drop = FALSE])
}

cindex_redesign <- function(time, event, score) {
  if (!is.finite(sd(score)) || sd(score) == 0) return(NA_real_)
  tryCatch(unname(concordance(Surv(time, event) ~ score, reverse = TRUE)$concordance),
           error = function(e) NA_real_)
}

standardize_lp_redesign <- function(train_lp, test_lp) {
  center <- mean(train_lp, na.rm = TRUE)
  scale <- sd(train_lp, na.rm = TRUE)
  if (!is.finite(scale) || scale <= 0) return(rep(0, length(test_lp)))
  (test_lp - center) / scale
}

survival_from_lp_redesign <- function(time, event, train_lp, test_lp, horizons) {
  fit <- coxph(Surv(time, event) ~ train_lp, ties = "breslow")
  slope <- unname(coef(fit)[1])
  bh <- basehaz(fit, centered = FALSE)
  h0 <- vapply(horizons, function(tt) {
    value <- bh$hazard[bh$time <= tt]
    if (length(value)) max(value) else 0
  }, numeric(1))
  exp(-outer(exp(slope * test_lp), h0))
}


linked_screen <- function(x, raw, clinical_designs = NULL, record) {
  pooling_method <- Sys.getenv("REDESIGN_GENE_POOLING_METHOD", "custom_normal")
  if (!pooling_method %in% c("custom_normal", "rubin_barnard_rubin")) {
    stop("Unknown REDESIGN_GENE_POOLING_METHOD: ", pooling_method)
  }
  rows <- lapply(seq_len(ncol(x)), function(j) {
    value <- as.numeric(scale(x[, j]))
    estimates <- variances <- df_complete <- numeric(0)
    designs <- if (is.null(clinical_designs)) list(NULL) else clinical_designs
    for (clinical in designs) {
      d <- data.frame(time = raw$OS_time, event = raw$OS_event, gene_z = value)
      if (!is.null(clinical)) d <- cbind(d, as.data.frame(clinical, check.names = FALSE))
      rhs <- setdiff(names(d), c("time", "event"))
      fit <- tryCatch(withCallingHandlers(coxph(
        as.formula(paste("Surv(time,event) ~", paste(rhs, collapse = "+"))),
        data = d, ties = "breslow"
      ),
        warning = function(w) {
          record(colnames(x)[j],w,"warning")
          invokeRestart("muffleWarning")
        }), error = function(e) {
          record(colnames(x)[j],e,"error")
          NULL
        })
      if (!is.null(fit) && "gene_z" %in% names(coef(fit))) {
        estimates <- c(estimates, unname(coef(fit)["gene_z"]))
        variances <- c(variances, unname(vcov(fit)["gene_z", "gene_z"]))
        df_complete <- c(df_complete, max(1, fit$nevent - length(coef(fit))))
      }
    }
    if (!length(estimates)) return(data.frame(
      gene_name = colnames(x)[j], coefficient = NA, SE = NA, HR = NA,
      pvalue = NA, degrees_of_freedom = NA, within_variance = NA,
      between_variance = NA, imputations_pooled = 0L,
      pooling_method = pooling_method
    ))
    qbar <- mean(estimates); ubar <- mean(variances)
    between <- if (length(estimates) > 1L) var(estimates) else 0
    total <- ubar + (1 + 1 / length(estimates)) * between
    se <- sqrt(total)
    use_small_sample <- pooling_method == "rubin_barnard_rubin" &&
      length(estimates) > 1L
    if (use_small_sample) {
      m <- length(estimates)
      dfcom <- min(df_complete)
      lambda <- if (is.finite(total) && total > 0) {
        (1 + 1 / m) * between / total
      } else 0
      lambda <- min(max(lambda, 0), 1)
      df_old <- if (lambda > 0) (m - 1) / lambda^2 else Inf
      df_obs <- ((dfcom + 1) / (dfcom + 3)) * dfcom * (1 - lambda)
      df <- if (is.finite(df_old)) 1 / (1 / df_old + 1 / df_obs) else df_obs
      p <- 2 * pt(-abs(qbar / se), df = df)
    } else {
      df <- Inf
      p <- 2 * pnorm(-abs(qbar / se))
    }
    data.frame(gene_name = colnames(x)[j], coefficient = qbar, SE = se,
               HR = exp(qbar), pvalue = p, degrees_of_freedom = df,
               within_variance = ubar, between_variance = between,
               imputations_pooled = length(estimates),
               pooling_method = if (use_small_sample) pooling_method else
                 "custom_normal")
  })
  result <- do.call(rbind, rows)
  result$FDR <- p.adjust(result$pvalue, method = "BH")
  result[order(result$pvalue, -abs(result$coefficient)), ]
}

# Archived fold-level reference. It contains no names or patient IDs.
settings <- function() {
  rows <- c(
    "r\tk\tu_warn\ta_warn\tn_u\tn_a\tgenes\ts4\tactive\ts25\tspec\talpha\trule\tn25\tn_test\tn_event\told_C\tclinical_C\tpairs\ttop_check\tvalidation_indices\tclinical_ranks\tcombined_ranks",
    paste0(
      "1\t1\t20\t20\t6\t6\tFABP4|PYCR1|FHL1|RTKN2|SERTM1|RGCC|SLC6A4|LIMS2|EMP2|CES1|UPK3B|TNNC1|PLAC9|FAM107A|TAL1|FAM83A|ST8SIA6|STXBP6|TCF21|INMT|GREM1|NECAB1|RAMP2|CD300LG|CAV1|EFNA4|MMP11|ACTN2|PTPRQ|ACADL|FMO2|ITLN2|NCKAP5|CAT|KANK3|COL10A1|KIF26B|JAM2|CLIC5|PTPN21|GPM6A|C10ORF67|SGCG|ETV4|ADRB2|CA4|CLEC3B|STX11|GYPE|CRABP2|ALKAL2|EDNRB|EFCC1|RSPO1|TEK|GP",
      "RIN1|SPOCK2|MEX3A|SCUBE1|SH3GL3|WNT3A|ARHGAP6|PRX|LIN7A|TAMALIN|LDB2|MGAT3|FAM189A2|PECAM1|KL|JPH4|IQSEC3|SBSPON|MDK|CTXND1|THBS2|KLB|S1PR1|MCEMP1|GRK5|CNTN6|AGER|KCNT2|SLC19A3|SASH1|ANGPTL1|WWC2|CTHRC1|SIRPB1|GDF10|HIGD1B|PITX2|KRT4|ARHGEF26|UBE2C|AOC3|RASIP1|IGSF9|MYOC|ALDH18A1|COL11A1|CCM2L|ABCA8|RAMP3|CD36|HSPA12B|ZYG11A|TOP2A|THBD|LGI3|FCN3|RS",
      "1|IQGAP3|CAVIN2|TMEM88|GPD1|EPAS1|ACVRL1|IGSF10|OTUD1|KIF4A|WIF1|PTPRB|MYBL2|DAPK2|SFTPC|INKA2|SOSTDC1|UBE2T|PTPRH|LRRC36|ADRB1|TGM1|ANGPT4|SAPCD2|TEDC2|GKN2|CLDN18|GRIA1|STRA6|ERCC6L|BTNL9|CDC25C|PHACTR1|HMGB3|ARHGEF15|MYZAP|RASAL1|ADM2|B3GNT3|EMCN|HTR3C|RCC1|TPX2|LRRN3|ASPM|USHBP1|KIF20A|ZBTB16|FGR|SPAG4|FOLR3|SPAAR|PSAT1|NPR1|TFR2|ADCY8|NMUR1|PP",
      "AT|PRKCE|BIRC5|FEZ1|CYP24A1|PALMD|CDCA8|AFF3|SRPK1|GOLM1|CDC20|MAMDC2|RBP2|CAV2|FREM3|LPL|SPP1|CBLC|CENPF|PEBP4|ABI3BP|NUF2|EEF1A2|SLC16A11|KIF17|DLGAP5|DEPDC1B|HBA2|KIF2C|PAICS|PLK1|KIF14|CDO1|DACH1|GPIHBP1|HJURP|GSTM5|ASPA|EXO1|ANLN|NHSL1|DPEP2|SULT1A1|PGM2L1|SLIT2|DUOX1|UHRF1|KCNA4|XDH|CILP2|CYP1A2|ERG|SEMA3G|PLA2G1B|ROBO4|TENT5B|METTL7A|PRKG2|P",
      "HKA1|ATP10B|PKNOX2|LTBP4|GPT2|STIL|MYCT1|SNX22|HMMR|DEPDC1|TK1|SPAG5|DPP6|FO681492.1|SULT1C4|CENPI|SH3GL2|GJB2|XAGE2|GPA33|TRHDE|HSD17B6|COL6A6|SYNJ2|HBB|GINS2|AHNAK|CYYR1|CDH5|CD5L|PRAM1|CYP4B1|HSPB8|NEK2|CRYAB|GLIPR2|VEPH1|ANGPTL7|BUB1B|CLIC3|SEC14L6|ANKRD22|BMX|FHL2|CBX7|E2F8|DES|CCNE1|CCN4|LAMP3|STARD9|CEP55|RXFP1|LEPR|MELK|PPP1R14B|OVCH1|CCNB1",
      "|NOVA2|TSPAN7|CCDC141|SH2D3C|ANOS1|CELSR3|GRIK4|EFNA3|MFAP4|FGF10|CPB2|WASF3|CDC6|CGNL1|SEMA6A|PITX1|MKI67|CRTAC1|LGR4|FERMT1|ACKR4|PCDH15|ADGRF4|AGBL1|CHRM1|P2RY6|SCN4B|PDLIM2|TGFBR3|CORO2B|KIF18B|RAPGEF4|CLDN5|ARRB1|CKAP2L|SLC5A9|SECISBP2L|CST1|ZNF385B|BCHE|CD52|CENPA|MARCO|GIMAP8|TMEM100|CLEC14A|SLC35F2|FGD5|FOXF1|ADRA1A|BUB1|FANCA|SGO1|CALCRL|C",
      "OL1A1|C14ORF132|ARHGAP31|RRM2|CCNB2|ORC1|SLIT3|NPNT|BMP8A|NCAPH|OCIAD2|TPPP3|SEMA6D|DENND3|PALM2AKAP2|NLRC4|SLC2A1|EPHA10|SLCO1A2|VEGFD|NEIL3|STX1A|RETN|STARD13|NDC80|ADAMTS8|AATK|PLA2G4F|SYT15|LRP2BP|FRMD3|GHR|COX4I2|AK1|GPX3|KIF11|NME1|PI16|KDELR3|TOM1L2|FAM83D|PAFAH1B3|CLEC1A|TACC1|TMPRSS4|SLC11A1|COL5A2|CHEK1|PLEKHN1|PDZD2|SPTBN1|ACACB|AURKB|LM",
      "O2|AURKA|MAPK4|ADAM12|FGFBP2|CCDC85A|PTTG1|TROAP|EZH2|ANKRD1|PEAR1|RECQL4|GINS1|NECTIN4|HSPB6|NCAPG|RADIL|SLC7A5|RASGRP4|ITGA11|CGREF1|TFAP2A|CENPU|ANGPT1|CHAF1B|ABCA12|C13ORF46|DLC1|IL3RA|AMOTL1|MMRN2|PDK4|TNS2|TMEM184A|GPR17|AQP4|ASF1B|HELLS|ESAM|RGS17|AVPR2|CHRM2|FOXM1|HEG1|CDH19|SESN1|ADAMTSL4|FBXO32|CA9|AGTR1|MTARC2|ITGA8|LYVE1|STARD8|TNS1|CFD",
      "|CCNA2|ZWINT|SPC24|ECRG4|GTSE1|THSD1|FGF2|FAT3|IQCN|TNXB|SKA3|SULF1|STEAP1|BRIP1|SLCO5A1|TNFRSF21|FAM110D|TBX4|C1QTNF6|GPBAR1|SLC39A8|HBA1|SLC14A1|MS4A7|SALL4|C1QTNF7|F11|CDKN3|TUBB1|ADH1B|SLC24A4|TIE1|ARHGEF39|ANKRD29|TTK|PKMYT1|EPN3|PAQR5|CAMP|SPN|CDCA3|PLPP2|FRMD5|LYPD1|AGRP|GCOM1|ANO2|DNAJC22|CDCA5|MAD2L1|HYAL1|XRCC2|PDIA4\tCENPF|SLC2A1|KIF14|CC",
      "NB1|TPX2|ANLN|GTSE1|KIF20A|TRHDE|RRM2|PLK1|NEK2|FAM83A|CCNA2|IQGAP3|CHEK1|DLGAP5|ASPM|MKI67|KIF11\tCENPF|SLC2A1|KIF14|CCNB1|TPX2|ANLN\tCENPF|KIF14|SLC2A1|TPX2|CCNB1|ANLN|GTSE1|KIF20A|TRHDE|FAM83A|PLK1|RRM2|IQGAP3|NEK2|CCNA2|CHEK1|DLGAP5|ASPM|MKI67|KIF11\tnone_linear\t0.25\tlambda.1se\t10\t71\t26\t0.591375770021\t0.630390143737\t974\t5.4948403062\t1|3|4|9|13|20|",
      "26|31|33|36|39|43|47|54|55|56|62|64|65|67|69|75|79|84|86|91|95|98|106|115|118|139|143|147|155|164|165|169|172|177|179|183|187|189|191|195|200|202|222|224|230|235|242|255|267|269|290|291|295|300|316|318|320|334|336|337|339|342|345|346|350\t136|32|44|28|142|8|110|20|4|74|51|56|66|14|82|18|62|68|122|106|140|86|94|32|138|104|132|64|118|97|47|115|47|120|",
      "125|71|108|38|40|125|58|115|88|10|134|12|76|32|42|90|23|130|112|36|2|6|71|54|97|92|51|23|60|16|78|84|128|80|101|26|101\t134|36|62|28|138|6|82|58|4|44|60|56|72|52|98|34|30|70|96|74|140|110|100|12|142|66|136|40|118|114|42|116|14|126|128|54|108|80|16|124|78|104|120|10|130|20|46|18|22|102|84|122|92|48|2|38|50|76|94|106|24|8|64|32|68|90|132|86|112|26|88"
    ),
    paste0(
      "1\t2\t17\t17\t6\t6\tPYCR1|FABP4|SLC6A4|FHL1|GREM1|SERTM1|COL10A1|NECAB1|MMP11|RTKN2|AGER|FAM83A|COL11A1|LIMS2|UPK3B|CRABP2|EMP2|KIF26B|ACTN2|LIN7A|SGCG|RAMP2|RGCC|FMO2|PTPN21|JAM2|ETV4|EFNA4|TAL1|GPRIN1|TCF21|TNNC1|CD300LG|CAV1|INMT|PRX|STXBP6|KANK3|ST8SIA6|MDK|PTPRQ|ARHGAP6|CTHRC1|GYPE|KCNT2|FAM189A2|ACADL|THBS2|NCKAP5|PLAC9|EPHA10|ITLN2|EDNRB|FAM107A|I",
      "QSEC3|GRIA1|EPAS1|CA4|DUOX1|ABCA8|AOC3|WNT3A|CLEC3B|GPM6A|TEK|EFCC1|STX11|LDB2|B3GNT3|SASH1|UBE2C|TEDC2|HSPA12B|C10ORF67|GRK5|SFXN1|RSPO1|IQGAP3|ACVRL1|GPIHBP1|SPOCK2|CNTN6|SLC19A3|EEF1A2|SOSTDC1|CLIC5|MEX3A|UBE2T|ADRB2|SAPCD2|MYOC|SH3GL3|WWC2|CAVIN2|ANGPTL1|LRRC36|SLIT2|ZYG11A|SEMA6A|PSAT1|CDC25C|GPD1|NMUR1|PECAM1|GDF10|ANGPT4|JPH4|BTNL9|CES1|SBSP",
      "ON|KL|KRT4|MYZAP|CAT|CILP2|PITX2|ARHGEF26|RASIP1|SLCO1A2|CDO1|NPR1|CTXND1|HSD17B6|LGI3|INKA2|STRA6|RASAL1|CCM2L|GJB2|FCN3|MCEMP1|ALDH18A1|TAMALIN|ADM2|ALKAL2|XDH|KIF4A|WASF3|RS1|IGSF10|KIF20A|SIRPB1|PLA2G4F|TOP2A|DUOXA1|SH3GL2|TK1|KCNA4|ARHGEF15|CD36|MGAT3|ABCA12|KLB|PDIA4|SFTPC|MYBL2|USHBP1|GKN2|GSTM5|THBD|COL1A1|GPA33|S1PR1|ADRB1|SPP1|PTPRH|SCUBE",
      "1|BIRC5|PGM2L1|GINS2|NUF2|ZBTB16|PRKCE|CLDN18|P2RY6|LRRN3|PHACTR1|SPAG4|HMGB3|WIF1|FEZ1|PEBP4|GOLM1|C14ORF132|TFR2|TGM1|FO681492.1|PLEKHN1|PPP1R14B|FOLR3|CCN4|DEPDC1|SEC14L6|SPAAR|EXO1|PRKG2|TPPP3|DACH1|RAMP3|EFNA3|CDCA8|PITX1|CST1|NME1|ARRB1|TENT5B|BCHE|CGNL1|ATP10B|CLEC1A|VEPH1|RXFP1|DLGAP5|CALCRL|HJURP|CDC20|ANKRD22|IGSF9|PTPRB|GPT2|SLC16A11|CEN",
      "PI|SECISBP2L|NHSL1|CHRM1|COL5A2|OTUD1|HIGD1B|CDH5|KIF17|SULT1A1|KIF2C|KIF18B|C1QTNF6|CCDC141|CDC6|ANLN|PKNOX2|SRPK1|PLK1|PPAT|EMCN|SEMA3G|HMMR|HBA2|TMEM88|FGF10|ROBO4|PDLIM2|CBX7|FREM3|PLA2G1B|DPP6|ERG|SYNJ2|SLC2A1|ASPA|RCC1|CRYAB|TPX2|MELK|CLDN5|FGD5|DPEP2|SLC51B|ERCC6L|METTL7A|PAICS|AFF3|KIF14|ACSS3|SLC5A9|SNX22|ANGPTL7|BMP8A|PDE5A|CRTAC1|GRIK4|A",
      "DAM12|LEPR|RADIL|CYP4B1|CENPF|CYP24A1|RRM2|DEPDC1B|ARHGAP31|FGR|STARD13|LTBP4|BUB1B|MMP13|RECQL4|AMOTL1|ASPM|TMEM177|DAPK2|AGBL1|TMEM100|SCN4B|SGO1|STIL|CENPU|TACC1|TGFBR3|PDK4|FOXF1|BMX|CEP55|ADH1B|SPC24|GHR|NOVA2|NCAPH|PDZD2|ORC1|NEK2|PALMD|CFD|FXYD6|SULT1C4|MYCT1|AHNAK|MAMDC2|SPAG5|RBP2|ABI3BP|CENPA|LYPD1|B4GALNT4|ARHGEF39|CAV2|CDCA7|ANOS1|SLC35",
      "F2|PAFAH1B3|CD5L|CCNB2|NHS|FHL2|TRHDE|RAPGEF4|CORO2B|LAMP3|ANKRD1|CKAP2L|PCDH15|ADAMTS8|OCIAD2|PALM2AKAP2|PI16|ADAMTS14|FANCA|LRP2BP|TFAP2A|C1QTNF7|LGR4|CCDC85A|NPNT|ASF1B|HBB|CBLC|OVCH1|MARCKSL1|CYYR1|AQP4|LYVE1|MKI67|SLC24A4|SLC12A8|EZH2|SYT12|MYO7B|ZWINT|SCARA5|CCNB1|ADGRF4|CAVIN1|CCNE1|TROAP|ADCY8|CLEC14A|PTTG1|FGFBP2|ANO2|STX1A|ADRA1A|PKMYT1|C",
      "PB2|P3H4|TNS1|GLIPR2|COL5A1|HYAL1|SH2D3C|TENM4|MAPK4|STK39|PEAR1|UHRF1|NOS1|XRCC2|TMPRSS4|COL3A1|CAB39L|NETO1|FERMT1|ECRG4|LPL|ALDH2|KDELR3|FGFR4|GTSE1|MTARC2|HSPB6|ITGA8|GINS1|CACNB4|TSPAN7|E2F8|PPP1R14D|HROB|MMRN2|NEIL3|PDCD2L|CELSR3|ANGPT1|CDH19|CA9|RASGRP4|PTPRM|VIPR1|SKA3|STARD9|NDC80|SALL4|SEMA5A|TRIM71|HTR3A|FRMD5|DENND3|FAM111B|TMEM184A|SPN",
      "|GPR17|GYPC|SULF1|PHKA1|ITGA11|SLIT3|AURKB|SEMA6D|DES|LMCD1|RETN|CDT1|KIF11|ZC3HAV1L|CHRM2|SYT15|RGS17|FRMD3|BUB1|HBA1|LGI2|ADAMTS12|CACNA2D2|BRIP1|TIE1|SPTBN1|MFAP4|FAM83D|HNF4G|CGREF1|DLC1|CYBRD1|HEG1|MANEAL|KCNN4|TNFRSF21|CLIC3|NXPH3|CDKN3|RHOJ|HS6ST2|FAP|PREX2|PLPP4|CDH3|SEZ6L2|FAT3|VEGFD|TOM1L2|NCAPG|PRAM1|HELLS|PLCL1|ESAM|HSPB8|SFTPD\tPLK1|PRK",
      "CE|CCNB1|TFAP2A|KIF20A|KIF14|FAM83A|GTSE1|DLGAP5|CDKN3|EXO1|SH2D3C|UBE2T|SKA3|LIMS2|CKAP2L|ABCA8|CBX7|DEPDC1|RRM2\t-\tPLK1|PRKCE|CCNB1|TFAP2A|KIF20A|KIF14|FAM83A|DLGAP5|GTSE1|CDKN3|EXO1|SH2D3C|UBE2T|SKA3|LIMS2|DEPDC1|ABCA8|CKAP2L|TRHDE|CBX7\tever_linear\t0.25\tlambda.min\t11\t71\t26\t0.740336967294\t0.689791873142\t1009\t17.6089892365\t6|11|18|25|35|37|41|42|72",
      "|78|87|88|89|93|105|113|116|129|130|132|136|138|142|146|148|151|156|159|171|173|174|176|181|186|190|192|193|196|197|198|201|203|206|215|216|227|233|241|244|247|248|250|251|258|259|263|288|299|307|308|309|312|313|322|327|331|333|335|338|347|352\t116|30|140|114|138|18|42|56|94|21|4|106|112|88|120|12|2|77|63|69|100|56|21|98|66|128|110|73|50|60|118|104|",
      "44|46|73|56|15|102|48|96|80|32|40|36|86|26|136|108|15|122|126|8|91|84|124|134|91|6|77|132|82|34|130|38|52|63|10|28|142|24|69\t126|32|136|94|134|70|64|2|122|28|6|110|82|74|140|40|18|12|46|60|112|92|52|106|26|130|120|66|90|24|128|98|50|58|72|4|56|88|86|108|44|76|16|54|84|8|142|114|42|132|104|100|96|80|116|78|102|22|36|118|14|38|124|20|10|62|48|68|138|",
      "34|30"
    ),
    paste0(
      "1\t3\t24\t22\t10\t10\tKLB|ARHGEF26|FABP4|UPK3B|EMP2|PYCR1|FHL1|RTKN2|SERTM1|TCF21|JAM2|PTPRQ|SPOCK2|CAV1|CRABP2|FAM83A|CLIC5|FAM189A2|SLC6A4|C10ORF67|GPM6A|WNT3A|PTPN21|STX11|COL10A1|TAL1|IGSF10|NECAB1|TNNC1|GYPE|STXBP6|PHACTR1|MMP11|EFNA4|KRT4|GDF10|SGCG|INMT|GREM1|NCKAP5|NPR1|ACTN2|ITLN2|WWC2|ST8SIA6|ADRB2|FAM107A|LIMS2|KL|ARHGAP6|CD300LG|RS1|LGI3|C14O",
      "RF132|THBD|ABCA8|GRK5|FREM3|EDNRB|AGER|SH3GL3|PRX|MYOC|GPD1|SCUBE1|RGCC|ANKRD22|LDB2|IQSEC3|GJB2|RSPO1|ANOS1|EPAS1|SOSTDC1|TGM1|CA4|TEK|ETV4|ACADL|NHSL1|KIF26B|PDE8B|FMO2|PRKCE|SYNJ2|SBSPON|COL11A1|SLC19A3|GPRIN1|SPP1|BTNL9|GPIHBP1|GKN2|CNTN6|PTPRM|B3GNT3|MCEMP1|KANK3|EFCC1|CLEC3B|DUOX1|HSD17B6|MYZAP|STRA6|CAVIN2|KCNT2|ALKAL2|JPH4|RASAL1|SASH1|SFTP",
      "C|PLAC9|FO681492.1|MGAT3|RASIP1|PITX2|FHL2|PECAM1|LRRC36|CAT|FAT3|S1PR1|OTUD1|CTHRC1|PEBP4|PDLIM2|ANGPT4|TAMALIN|PALM2AKAP2|AOC3|CCDC141|GRIA1|CCM2L|MDK|CLDN18|PTPRH|TNFRSF21|ADRB1|SPAG4|SALL4|CTXND1|GOLM1|OVCH1|ARHGEF15|CD36|ZYG11A|RAMP2|EMCN|AGBL1|LIN7A|HNF4G|ANKRD1|FCN3|MEX3A|PNPLA6|SIRPB1|ASPA|ADM2|VEPH1|ANGPTL1|PKNOX2|PGM2L1|TPPP3|USHBP1|LAMP3",
      "|SLC16A11|CGNL1|ZBTB16|SPAAR|CRTAC1|TRIM71|AARD|ACVRL1|KCNA4|ANGPTL7|INKA2|PLA2G1B|TOP2A|HMGB3|DACH1|SH3GL2|UBE2C|CYP4B1|STEAP1|CDC25C|METTL7A|DPP6|KIF20A|FGD5|IQGAP3|AQP4|RAMP1|SLIT2|TENT5B|KIF4A|HIGD1B|TRHDE|SLC39A8|ADAM8|SEMA6D|CRYAB|CES1|ROBO4|DENND3|SAPCD2|ARRB1|HSPA12B|SCAI|CYYR1|FOLR3|LIMCH1|TFR2|AMOTL1|ANKRD29|ADRA1A|CPB2|THBS2|DLC1|TEDC2|S",
      "TIL|AK1|XDH|BIRC5|CDH5|ARHGAP31|CAV2|GINS2|ABCA3|FGR|TMEM100|PTPRB|RADIL|SECISBP2L|AATK|P2RY6|DPEP2|LTBP4|SULT1A1|SRPK1|RNF182|MYCT1|CDCA8|CCDC85A|MAPK4|PEAR1|RBP2|KDELR3|DNAJC22|UBE2T|DAPK2|STX1A|CCN4|NMUR1|TMPRSS4|ATP10B|BCHE|CEACAM1|CORO2B|RAMP3|GFOD1|ECRG4|RRM2|PRKG2|FOXF1|KIF18B|ABI3BP|MYBL2|DEPDC1B|SYT15|CYP24A1|PLA2G4F|HJURP|GPA33|TMEM88|HSP",
      "B6|GAD1|CD5L|CILP2|CENPA|NEBL|SGO1|TGFBR3|TK1|MMP1|TRIM58|CLDN5|CLIC3|PSAT1|OCIAD2|EXO1|AFF3|NUF2|DLGAP5|SOX5|C1QTNF6|GRIK4|P3H4|MAMDC2|PLEKHN1|NPNT|DEPDC1|HMMR|CYP27A1|MS4A15|FGFBP2|LRRN3|ADAMTS8|ERCC6L|GLIPR2|LRP2BP|SEC14L6|ABCA12|C13ORF46|ZFP69B|WIF1|E2F8|ZNF385B|ERO1A|RAPGEF4|LGR4|SNX22|STARD13|CDC20|TOM1L2|GPT2|MMP12|IGSF9|RCC1|WASF3|TNS1|TFAP",
      "2A|CLEC14A|GPC3|PDK4|SLIT3|NRG1|SLC1A1|PITX1|COL5A2|PALMD|ANO2|SCN4B|KIF2C|PHKA1|SKA3|ERG|RUNX2|ACSS3|SPTBN1|MELK|EPHA10|SEC14L3|KCNN4|SLC2A1|MASP1|RETN|SULT1C4|CDO1|TSPAN7|SLC46A2|TPX2|CA9|BUB1B|PI16|CGREF1|PPP1R14B|LRRK2|COL6A6|KIF17|CENPI|NOVA2|FGFR2|CBLC|FGF10|REEP1|PCDH9|SLCO1A2|CAVIN1|WFDC3|TACC1|ALDH18A1|ANLN|ERBB4|COL22A1|UHRF1|HHIP|COL1A1|",
      "MARCO|ITGA11|ADH1B|FANCA|CHRM1|SEMA3G|SPARCL1|BMX|CENPF|FGFR4|SEMA5A|GSTM5|LPL|WFS1|SH2D3C|PID1|SPAG5|ARHGEF39|GIMAP8|ESAM|CCNB2|ADCY8|CELSR3|SLC35F2|FERMT1|CBX7|TCEAL2|PAICS|HBA2|NCAPH|STARD9|KHDRBS2|PPP1R14D|FAM111B|TROAP|CDC6|ORC1|ID4|RXFP1|SESN1|PLK1|AVPR2|NDC80|PDZD2|KIF14|VEGFD|XAGE2|MYEOV|ASPM|CDCA3|FILIP1|RXRG|TNXB|F11|SOX7|SELENBP1|F8|SFTP",
      "A1|SYT12|EEF1A2|KIF11|C8B|HYAL1|DNASE1L3|ASF1B|GTSE1|AHNAK|ITPKA|PTH1R|SFTPD|EFNA3|PCDH15|DES|ADAM12|SLC5A9|FAM110D|PGM5|FUT2|CHAF1B|CKAP2L|NME1|PLEK2|ADGRF4|TMPRSS11E|IL3RA|PTPN5|SMTNL2|PAFAH1B3|LHFPL3|CCNB1|MMRN2|SEMA6A|HSPB8|CST1|THSD1|PKHD1L1|TRPM8|DPYSL2|MKI67|ADAMTS12|NCAPG|HEG1|LRRC15|IHH|NEDD4L|BMPER|SHROOM4|PCSK2|PXMP4|PIMREG|CNTFR|BMP8A|F",
      "AP\tFAM83A|KIF14|CCNB1|PTPN5|CENPF|PRKCE|TFAP2A|C1QTNF6|GTSE1|CBX7|PLK1|ANLN|KIF11|EPHA10|TSPAN7|TRHDE|MKI67|MAPK4|PRX|ABCA8\t-\tFAM83A|KIF14|CCNB1|PRKCE|CENPF|PTPN5|TFAP2A|C1QTNF6|TRHDE|GTSE1|PLK1|ANLN|KIF11|EPHA10|CBX7|MAPK4|PRX|ABCA3|MKI67|TSPAN7\tnone_linear\t0.25\tlambda.1se\t11\t70\t25\t0.792972459639\t0.737891737892\t1053\t8.5973131815\t5|7|10|21|24|27|28",
      "|38|45|49|53|57|63|66|80|92|94|96|100|103|107|108|110|114|117|122|125|126|127|150|152|154|167|170|199|205|211|212|217|220|221|225|226|228|234|237|243|254|257|261|264|268|270|276|278|281|289|294|296|301|303|305|311|314|317|319|324|326|330|343\t92|136|116|2|36|67|118|44|58|10|61|31|67|122|87|120|70|80|138|78|124|90|114|12|132|126|112|38|28|82|24|7|99|",
      "46|76|18|104|22|51|140|84|15|55|108|110|51|26|95|41|130|7|102|4|74|128|15|99|48|87|134|72|20|41|34|31|61|106|55|95|64\t98|126|124|20|10|38|110|62|44|16|84|52|94|118|128|132|102|64|136|100|130|88|116|54|138|122|120|56|58|106|14|34|104|68|50|32|90|28|22|140|78|12|48|74|114|60|8|86|70|112|6|80|82|36|92|46|76|66|96|134|42|18|26|2|4|30|108|24|72|40"
    ),
    paste0(
      "1\t4\t14\t13\t8\t9\tCOL10A1|GREM1|FHL1|PYCR1|FABP4|KIF26B|SLC6A4|RTKN2|LIMS2|UPK3B|GPRIN1|SERTM1|FMO2|JAM2|RGCC|EFNA4|CAV1|MMP11|ARHGAP6|EMP2|PTPRQ|STXBP6|ST8SIA6|PTPN21|MEX3A|SGCG|RAMP2|FAM83A|TNNC1|EDNRB|CD300LG|NCKAP5|TCF21|CTHRC1|CRABP2|WWC2|TAL1|PRX|INMT|ITLN2|MDK|KANK3|SFXN1|EFCC1|NPR1|PLAC9|NECAB1|CLDN18|TEDC2|PECAM1|IQSEC3|GRK5|HSPA12B|INKA2|JPH4",
      "|CA4|GYPE|SIRPB1|STRA6|MGAT3|TEK|KL|ACTN2|CAT|THBS2|MYZAP|AOC3|C10ORF67|RASAL1|COL11A1|GPD1|CLEC3B|FAM189A2|STX11|UBE2C|ADRB2|CES1|MYOC|SPOCK2|KCNT2|SASH1|ETV4|ACVRL1|PGM2L1|ACADL|MYBL2|RASIP1|THBD|ABCA8|AGER|ARHGEF26|KIF20A|CD36|SBSPON|ADM2|BTNL9|SH3GL3|FAM107A|LIN7A|CTXND1|CAVIN2|LGI3|LDB2|ARHGEF15|UBE2T|TOP2A|WNT3A|PPP1R14B|DLGAP5|CCN4|CNTN6|ANG",
      "PT4|BIRC5|GRIA1|TGM1|GPM6A|LRRC36|PRKCE|RSPO1|CILP2|KIF4A|PSAT1|RCC1|SOSTDC1|SAPCD2|TMEM100|CDC25C|PITX2|ZYG11A|GDF10|SPP1|EMCN|GKN2|SFTPC|MCEMP1|RAMP3|IQGAP3|P2RY6|USHBP1|EPAS1|SEMA3G|GPA33|TAMALIN|GSTM5|ERCC6L|B3GNT3|OTUD1|SPAAR|ALKAL2|LPL|PLK1|FCN3|ARRB1|S1PR1|TK1|CLIC5|NUF2|GOLM1|FERMT1|CCM2L|SLC19A3|ANGPTL1|ROBO4|HMGB3|ALDH18A1|RS1|KLB|TPX2|EX",
      "O1|TENT5B|SLIT2|NMUR1|IGSF10|KIF18B|CDC20|FOLR3|CDH5|CST1|CRTAC1|CCDC141|FGR|SPAG4|FOXF1|KRT4|FEZ1|KCNA4|GJB2|BCHE|TRHDE|SCUBE1|SEC14L6|PLA2G1B|DPEP2|GPT2|GPIHBP1|ASPA|GLIPR2|SLC24A4|CDC6|ABI3BP|CBX7|TFR2|NCAPH|CPB2|ANLN|MELK|CRYAB|PTPRH|DUOX1|HIGD1B|PHACTR1|CAV2|ADCY8|TACC1|SULT1A1|HSD17B6|GINS2|ADAM12|CDCA8|PALM2AKAP2|ZBTB16|ERG|CHRM1|HJURP|VIPR1",
      "|KIF2C|FREM3|HMMR|FGD5|GINS1|NHSL1|TGFBR3|SLC14A1|CCNB1|KIF14|METTL7A|SPAG5|EFNA3|SCN4B|CGNL1|MAMDC2|OVCH1|FGF10|STIL|PRAM1|P3H2|ANKRD22|SGO1|DACH1|FGFBP2|CDO1|DEPDC1|ATP10B|RRM2|FRMD3|PTPRB|PDK4|CENPF|CENPA|DEPDC1B|PRKG2|COL1A1|CD5L|DAPK2|MYCT1|C1QTNF7|E2F8|HBB|PKNOX2|STARD13|PLA2G4F|COL5A2|DPP6|RASGRP4|MARCO|TMEM88|ANKRD1|IGSF9|SYNJ2|AMOTL1|EZH2|",
      "LTBP4|CEP55|ARHGAP31|ACKR4|TROAP|SRPK1|ANOS1|C14ORF132|CORO2B|BUB1B|PTTG1|SLC2A1|ASPM|SPC24|CGREF1|AHNAK|LRRN3|UHRF1|LMO2|FUT2|AFF3|RECQL4|CLDN5|CBLC|SALL4|PDLIM2|AGBL1|CCNB2|TMPRSS4|CYYR1|BMP8A|CAMP|DENND2A|CENPI|ABCA12|NDC80|SH2D3C|RXFP1|ADRB1|ASF1B|FO681492.1|PLEKHN1|SULT1C4|LAMP3|DENND3|XAGE2|AURKB|EEF1A2|CALCRL|GHR|CYP4B1|HYAL1|CENPU|CLIC3|SEM",
      "A6A|MARCKSL1|GTSE1|GIMAP8|SLC35F2|CKAP2L|PAFAH1B3|ANGPTL7|ALDH2|IL3RA|SECISBP2L|EPHA10|HBA2|CCDC85A|TUBB1|RMI2|STX1A|KDELR3|EPHB2|HELLS|CYP24A1|NEK2|SLC16A11|AURKA|COL6A6|STARD9|ARHGEF39|RETN|CELSR3|KIF11|WASF3|SLC27A3|PALMD|RBP2|FRY|SLCO1A2|MKI67|PKMYT1|ADRA1A|ITGA8|MMP13|GUCY1A2|PPAT|ORC1|IHH|NOVA2|SEMA6D|XDH|FAP|HNF4G|TRPV2|STEAP1|CCNA2|BMX|PEBP",
      "4|SPN|ESAM|PEAR1|BUB1|SLIT3|MASP1|PAICS|GRHL3|ADGRF4|SH3GL2|CHEK1|TPPP3|TIE1|LIMCH1|SKA3|EPN3|PPP1R14D|KIF17|SOX4|RAPGEF4|RXRG|WIF1|LYPD1|GPR17|NME1|FHL2|ZWINT|GPBAR1|PHKA1|ADAMTS14|BRIP1|CAVIN1|CHAF1B|TMEM184A|ONECUT2|CLEC14A|LGR4|ANGPT1|SHCBP1|SNX22|THSD1|ADAMTSL4|PITX1|CA2|SPTBN1|XRCC2|NCAPG|SLC5A9|TTK|PCDH15|ECRG4|MCM10|FANCA|GRIK4|C13ORF46|SRR",
      "M3|NEIL3|FOXM1|MFAP4|PREX2|LRRK2|DES|CDKN3|ORC6|MMRN2|CLSPN|ALPK2|ADTRP|NEBL|COL5A1|KIFC1|PKHD1L1|HBA1|HROB|VEPH1|CDC45|AATK|VEGFD|AQP4|KIF23|SCN7A|TSPAN7|CYBRD1|FAT3|PTH1R|TNR|LRP2BP|SOX7|SULF1|GALNT7|KPNA2|SPTBN2|RADIL|CDCA5|CA9|PODNL1|STARD8|NPNT|PCOLCE2|RAI2|LEPR|OCIAD2|AGRP|MT1M|HEG1|ESPL1|GATA6|CCNE1|FUT9|GYPC\tFAM83A|KIF14|CCNB1|GTSE1|CCNA2|K",
      "IF20A|CDKN3|NEK2|CENPF|PLK1|DLGAP5|GIMAP8|ANLN|DEPDC1|CKAP2L|UBE2T|KIF11|SKA3|TRHDE|HJURP\t-\tFAM83A|KIF14|CCNB1|GTSE1|CCNA2|CDKN3|KIF20A|NEK2|CENPF|PLK1|TRHDE|DLGAP5|ANLN|DEPDC1|KIF11|GIMAP8|CEP55|HJURP|TPX2|SKA3\tnone_linear\t1.0\tlambda.min\t7\t70\t25\t0.673015873016\t0.703174603175\t945\t19.4847876588\t2|12|14|15|22|23|32|44|48|50|52|58|59|60|61|74|83|85|97",
      "|102|104|109|111|112|120|121|131|133|135|137|140|141|144|145|157|163|175|184|185|207|208|209|214|223|229|231|232|236|239|240|246|249|252|253|256|262|265|266|271|275|279|283|284|285|286|310|315|340|341|344\t136|98|22|41|100|57|110|96|88|106|24|34|104|8|85|126|16|32|62|132|29|14|74|90|116|5|2|68|12|66|112|71|36|29|71|134|130|85|128|5|18|120|26|82|124|",
      "49|140|92|122|44|138|57|114|80|57|64|118|57|46|10|20|41|94|52|77|102|38|77|108|49\t132|86|58|34|62|92|98|28|50|120|52|46|134|8|80|130|24|68|16|138|14|22|76|78|96|2|18|106|56|104|114|66|48|6|128|90|112|72|94|10|54|124|30|122|140|60|136|100|116|88|126|26|42|64|84|82|110|70|4|74|32|20|40|38|12|108|36|118|102|44"
    ),
    paste0(
      "1\t5\t18\t18\t12\t12\tFABP4|PYCR1|RTKN2|SLC6A4|FHL1|FAM83A|AGER|CD300LG|EMP2|COL10A1|LIMS2|PLAC9|TCF21|MMP11|TAL1|SERTM1|CAV1|PTPN21|RGCC|KIF26B|RAMP2|JAM2|NCKAP5|UPK3B|TNNC1|IQSEC3|ST8SIA6|ITLN2|NMUR1|INMT|CLEC3B|STXBP6|SIRPB1|KANK3|FAM107A|ARHGAP6|GRIA1|GREM1|ACTN2|ANGPT4|GPM6A|SPOCK2|JPH4|EDNRB|EFNA4|STX11|CLIC5|SGCG|PRX|GRK5|SFXN1|EFCC1|TAMALIN|C10OR",
      "F67|ADM2|GYPE|RSPO1|FMO2|GPD1|SOSTDC1|HSPA12B|DPEP2|GPRIN1|TEK|ANGPTL1|CA4|EPAS1|WNT3A|PTPRQ|CTHRC1|BTNL9|AOC3|WWC2|ADRB2|KL|NECAB1|THBS2|PITX2|LIN7A|PECAM1|SLC19A3|ALDH18A1|ARHGEF15|CRABP2|THBD|CCM2L|ACVRL1|COL11A1|RASAL1|SASH1|KCNT2|S1PR1|MYOC|TOP2A|ATP10B|XDH|ADRB1|MEX3A|CST1|GDF10|USHBP1|LDB2|CYP24A1|TEDC2|ABCA12|SAPCD2|FAM189A2|GJB2|LGI3|ARHGA",
      "P31|SPAAR|UBE2C|FGR|EMCN|MDK|MCEMP1|UBE2T|ABCA8|HTR3C|LRRC36|PKNOX2|SH2D3C|CAT|FERMT1|LRRN3|TFR2|RASIP1|SH3GL3|SPAG4|CES1|KRT4|PRKG2|CDC25C|STRA6|ALKAL2|B3GNT3|PITX1|IGSF10|MYBL2|RAMP3|GOLM1|ARHGEF26|HIGD1B|AFF3|ACADL|RS1|INKA2|CAVIN2|CNTN6|FOLR3|PRAM1|SBSPON|SEMA3G|PRKCE|TGM1|TFAP2A|KIF20A|MYZAP|CTXND1|KLB|VEPH1|KIF4A|FCN3|GSTM5|GPT2|ZYG11A|BIRC5|",
      "EXO1|SGO1|SLIT2|ETV4|MGAT3|NPR1|DLGAP5|WIF1|NOVA2|SEMA6A|DEPDC1|CILP2|SCUBE1|DACH1|GPIHBP1|DENND3|IQGAP3|STARD9|RCC1|GKN2|PLA2G4F|LPL|SFTPC|SLC2A1|BUB1B|NEK2|PTPRH|PLK1|KANK2|CLDN18|GPA33|EFNA3|NUF2|SPN|GINS2|TK1|HMMR|PHACTR1|CDC20|OTUD1|WASF3|CAV2|SRPK1|ERG|SYT12|MELK|SULT1C4|PSAT1|CYP4B1|SLC14A1|CDCA8|PPP1R14B|ABI3BP|GLIPR2|STIL|HSD17B6|MYCT1|SUL",
      "T1A1|ORC1|PTPRB|ZBTB16|TUBB1|ANKRD22|HJURP|RASGRP4|TENT5B|RRM2|CYP1A2|CCNB2|LTBP4|SLC35F2|KIF14|SYNM|PGM2L1|TPX2|BCHE|CD36|SPP1|DEPDC1B|CLDN5|TMPRSS4|KCNA4|DLC1|PDLIM2|ANLN|CDC6|KIF2C|DUOX1|PAICS|MFAP4|CDO1|ASPA|RXFP1|E2F8|S1PR4|TNR|TPPP3|ERCC6L|CEP55|ADGRF4|PALM2AKAP2|TMEM88|ROBO4|DPP6|ADRA1A|RALGPS2|ASPM|FOXF1|CCDC141|IL11RA|TRHDE|FRMD3|HMGB3|CYY",
      "R1|ANGPTL7|NCAPH|GHR|CD52|CRYAB|HSPB6|SLC16A11|CDH5|GRIK4|KDELR3|PCDH15|KIF18B|SYNJ2|HBA2|CCNB1|CALCRL|TSPAN7|CENPI|CENPF|PAFAH1B3|PEBP4|CHRM1|PALMD|CBX7|GPM6B|OVCH1|SLC24A4|EZH2|SLC39A8|CAMP|TMEM100|MAMDC2|ADAMTS14|BRIP1|CLIC3|SPAG5|CA9|ADAMTS8|ANOS1|TRPV2|KIF11|UHRF1|SOX17|CPB2|C1QTNF7|FREM3|IL3RA|PLA2G1B|PTCRA|ZNF385B|IGSF9|DES|SCN4B|GPR17|TNS2|",
      "MS4A15|STEAP1|FGD5|TTK|LEPR|CENPA|P2RY6|BUB1|CHEK1|GINS1|STARD13|GIMAP8|FO681492.1|OSCAR|DNAJC22|FGF10|NME1|VIPR1|ESAM|PPP1R14D|ADH1B|PTH1R|FGFBP2|RMI2|NPNT|COL1A1|EPHA10|ITGA8|ASF1B|MYEOV|RADIL|FANCA|AGBL1|NHSL1|PTTG1|HSPB8|SEC14L6|COL5A2|HELLS|RBP2|DAPK2|PTPN5|RETN|FEZ1|EEF1A2|SNX22|METTL7A|ANKRD1|SLCO1A2|HBB|MKI67|SH3GL2|PPAT|BMX|CKAP2L|CCN4|TGF",
      "BR3|CENPU|AGRP|MMP13|SPTBN2|CGNL1|KHDRBS2|HTR3A|RHBDL1|CORO2B|KIF17|NDC80|PDZD2|CLEC14A|NEIL3|SLIT3|C14ORF132|MARCKSL1|MARCO|CCNA2|CDCA3|MCM10|COL6A6|ARRB1|HEG1|RGS17|ADAM12|ARHGEF39|SKA3|TIE1|ADAMTSL4|RHOJ|ZWINT|ADCY8|CAVIN1|HNF4G|SPC24|MMP12|KIF23|SECISBP2L|FAT3|SLC46A2|CLEC1A|CBLC|ANO2|CASKIN2|FOXP3|FHL2|TMEM177|VEGFD|LAMP3|CCDC85A|PEAR1|CCNE1|C",
      "RTAC1|XRCC2|COX4I2|AQP4|TROAP|GYPC|TIMP1|POLQ|SEMA6D|SHCBP1|ECRG4|TACC1|GPBAR1|SEC14L3|TOM1L2|ADARB1|MS4A7|FAM83D|GTSE1|ALDH2|SULF1|LRP2BP|SALL4|PIMREG|SLC5A9|PKMYT1|THSD1|AURKA|CD5L|ERO1A|FUT2|MCM4|PDIA4|AURKB|RECQL4|PCLAF|CDT1|ITGA11|PCDH9|SPTBN1|ARC|TBX4|STARD8|RAPGEF4|GRHL3|ADAMTSL3|PDK4|SLC11A1|GAD1|TNS1|F10|LMO2|MFNG|WFS1\tCCNB1|CCNA2|GTSE1|KI",
      "F14|RRM2|PLK1|CDCA3|HJURP|CENPF|KIF20A|BIRC5|PIMREG|TPX2|DLGAP5|SLC2A1|CKAP2L|ANLN|PRKCE|KIF4A|KIF11\t-\tCCNA2|CCNB1|GTSE1|KIF14|PLK1|RRM2|CDCA3|HJURP|CENPF|TPX2|BIRC5|KIF20A|DLGAP5|SLC2A1|PRKCE|PIMREG|ANLN|KIF11|CKAP2L|CEP55\tnone_linear\t0.25\tlambda.min\t8\t70\t25\t0.611891891892\t0.575135135135\t925\t8.7262743583\t8|16|17|19|29|30|34|40|46|51|68|70|71|73|76",
      "|77|81|82|90|99|101|119|123|124|128|134|149|153|158|160|161|162|166|168|178|180|182|188|194|204|210|213|218|219|238|245|260|272|273|274|277|280|282|287|292|293|297|298|302|304|306|321|323|325|328|329|332|348|349|351\t54|78|30|72|54|109|2|82|124|15|116|132|64|106|104|4|34|26|18|50|112|91|128|91|6|23|42|37|126|23|94|119|80|46|136|10|20|85|98|88|46|100",
      "|138|114|122|96|85|8|119|74|69|109|66|60|130|15|12|28|102|40|60|32|46|37|134|69|76|140|60|54\t36|74|38|62|50|72|46|110|112|2|130|98|102|86|116|16|52|22|40|68|90|122|136|84|58|42|64|48|76|34|96|82|80|24|138|6|12|70|124|88|54|114|140|100|66|132|94|8|108|106|78|118|56|104|134|14|26|4|128|10|28|18|20|44|126|60|92|120|30|32"
    ),
    paste0(
      "2\t1\t19\t19\t9\t9\tGREM1|FABP4|SLC6A4|COL10A1|PYCR1|UPK3B|CD300LG|FAM83A|MMP11|CRABP2|RTKN2|KIF26B|SERTM1|RGCC|ITLN2|FHL1|PRX|ST8SIA6|EMP2|STXBP6|THBS2|CA4|EDNRB|TCF21|CTHRC1|SIRPB1|GYPE|BTNL9|FAM107A|PTPN21|FCN3|GPD1|TNNC1|JAM2|CES1|LIMS2|SGCG|NCKAP5|ALDH18A1|KLB|RAMP2|CLIC5|EPAS1|WNT3A|MYZAP|PSAT1|TEK|STRA6|ACTN2|KANK3|COL11A1|PTPRQ|SFXN1|C10ORF67|AGE",
      "R|NMUR1|INMT|CCN4|CTXND1|EFCC1|GPRIN1|TAL1|KL|NECAB1|GDF10|SPOCK2|EFNA4|CLEC3B|GPM6A|ANGPT4|JPH4|MEX3A|B3GNT3|LGI3|ARHGAP6|HMGB3|CAV1|SOSTDC1|MGAT3|PLAC9|SFTPC|NPR1|HTR3C|CHRM1|LPL|CILP2|SLC19A3|ALKAL2|STX11|TAMALIN|PITX2|SBSPON|GRIA1|SEMA6A|IQSEC3|SASH1|ACADL|ETV4|LIN7A|GPIHBP1|PECAM1|CLDN18|FMO2|ADRB2|GRK5|ADAMTS14|S1PR1|MCEMP1|THBD|ADM2|SH3GL3|R",
      "ASAL1|CYP24A1|FAM189A2|RS1|GKN2|LDB2|SULT1A1|CAT|CCM2L|GJB2|ACVRL1|RAMP3|CNTN6|P2RY6|TMEM100|INKA2|WIF1|DPEP2|ADRB1|KCNT2|COL1A1|PRKCE|RASIP1|LRRC36|CST1|SPAG4|HSPA12B|TEDC2|ABCA8|WWC2|COL5A2|HSD17B6|TGM1|CDO1|AOC3|CRTAC1|SPP1|SLC5A9|DPP6|LRRN3|CPB2|GPT2|SH3GL2|XDH|MYOC|PTPRB|PTPRH|GPA33|ARRB1|CAVIN2|TFR2|RADIL|SCUBE1|SLCO1A2|RSPO1|GOLM1|PGM2L1|FOL",
      "R3|ZYG11A|MDK|SULF1|TMEM220|HIGD1B|SPAAR|ANGPTL1|SAPCD2|KRT4|ARHGEF26|EMCN|FOXF1|PEBP4|CAMP|MMP13|COL6A6|FGR|CCDC141|ARHGEF15|IGSF10|HYAL1|USHBP1|RXFP1|FREM3|PKNOX2|HBA2|PITX1|GLIPR2|DUOX1|SLC27A3|SLC2A1|CD36|ASPA|SEMA3G|KIF20A|UBE2C|OTUD1|FAP|ANGPTL7|ADAM12|TMEM88|FERMT1|DACH1|VEPH1|VIPR1|AGBL1|FO681492.1|DLC1|KDELR3|SPN|SPRED3|SLC35F2|E2F8|PHACTR",
      "1|TOP2A|ACKR4|FGFBP2|ABI3BP|LAMP3|KIF4A|ZBTB16|SLC16A11|CALCRL|PLA2G4F|PLA2G1B|CDH5|CDC25C|ANKRD22|UBE2T|AFF3|ABCA12|KCNA4|STX1A|RBP2|GCOM1|CYP4B1|ANKRD1|TENT5B|VEGFD|PDZD2|KHDRBS2|ANOS1|RCC1|LGR4|KIF17|HS6ST2|PPP1R14B|PCDH15|MMP1|AATK|B4GALNT4|CDC20|EFNA3|ITGA11|CA9|SYNJ2|SULT1C4|DEPDC1|TSPAN7|CLIC3|TMPRSS4|TFAP2A|CLDN5|DLGAP5|TNR|FUT2|ARHGAP31|EP",
      "HA10|SEC14L6|COL3A1|BCHE|SLIT2|COL5A1|BMP8A|GINS2|CFD|CDH19|MYBL2|ADRA1A|SYT12|ERCC6L|ADH1B|LYPD1|NETO1|CELSR3|OCIAD2|SLC24A4|SLC51B|FGFR4|ECRG4|PRKG2|SH2D3C|MTURN|FRMD5|RXRG|ADAMTS8|SALL4|MS4A15|IQGAP3|TRHDE|HBB|FXYD6|IGSF9|BIRC5|PTCRA|GPBAR1|FEZ1|SFTPD|SNX22|NOVA2|SECISBP2L|AGRP|PALMD|EXO1|GAD1|FAT3|RAPGEF4|RASGRP4|SLC14A1|OVCH1|ESAM|PLEKHN1|CGNL",
      "1|SRRM3|ROBO4|AQP4|CDCA8|CORO2B|RGS17|S1PR4|PCSK9|NUF2|C14ORF132|MAPK4|DNAJC22|HMMR|CYP27A1|ALDH2|TUBB1|PDLIM2|WASF3|STEAP1|PRAM1|STIL|XAGE2|PHKA1|FILIP1|METTL7A|CYYR1|HJURP|SYT15|DEPDC1B|NPNT|RETN|RECQL4|NME1|PDE8B|MELK|LTBP4|PAICS|SFTPA1|SSTR1|TGFBR3|RBP4|ATP10B|GSTM5|CCDC85A|PPAT|MYCT1|FHL2|GIMAP8|SPTBN2|CAV2|CCNB1|AK1|C8B|BUB1B|NHSL1|CHEK1|TPPP",
      "3|AMOTL1|PDIA4|CD5L|SLC39A8|PDK4|LRRC2|MARCO|HNF4G|ABCA3|KIF2C|ADCY8|BMPER|CD52|ERG|LGI2|NEK2|HSPB8|ANLN|TPX2|ADGRF4|CLEC14A|RHBDL2|PALM2AKAP2|IHH|DAPK2|P4HA3|MYO7B|CENPA|UHRF1|MTARC2|GPR17|MYEOV|CDC6|ANKRD29|NOS1|MAMDC2|ZMYND15|CGREF1|GRIK4|CENPI|OSCAR|DUOXA1|ORC1|CENPF|KIF18B|CBX7|SFTPA2|ZC3HAV1L|NCAPH|CRYAB|FAM83D|XRCC2|FNDC1|SPTBN1|PLK1|EEF1A2|",
      "CBLC|NHS|COX4I2|SRPK1|ADAMTS12|PCDH9|TK1|AGTR2|PTPN5|ZNF385B|F11|PIP5K1B|CHRM2|TMEM184A|RHBDL1|DIO2|FOXP3|DENND3|SGO1|TRPV2|TOM1L2|PAFAH1B3|NKX1-2|HHIP|RRM2|EZH2|CACNA2D2|KIF14|FGD5|LRRK2|CHAF1B|SCN4B|ARHGEF39|AVPR2|FRMD3|PODNL1|TENM4|EPN3|SEC14L3|BTNL8|SKA3|ODF3L1|GINS1|ABCG2|PEAR1|HSPB6|ADAMTSL4|CCNB2|DES|AHNAK|C1QTNF6|TNFRSF21|ASPM|CDT1|KCNQ5\tKI",
      "F14|CCNB1|KIF20A|FAM83A|PLK1|MTURN|TFAP2A|RRM2|CENPF|ABCA3|UBE2T|HJURP|TPX2|DLGAP5|CBX7|EXO1|PRKCE|CHEK1|ANLN|CDH19\t-\tKIF14|CCNB1|KIF20A|PLK1|FAM83A|MTURN|TFAP2A|TPX2|CENPF|RRM2|ABCA3|CHEK1|ANLN|DLGAP5|HJURP|PRKCE|SLC2A1|UBE2T|CBX7|EXO1\tpack_nonlinear\t0.25\tlambda.min\t12\t71\t26\t0.627100840336\t0.595588235294\t952\t9.1040273716\t2|3|19|37|38|41|43|44|50|5",
      "6|61|67|72|73|78|81|87|89|93|96|103|106|123|126|128|137|138|143|148|152|156|157|160|166|177|180|185|194|198|199|210|212|220|222|228|231|244|246|249|259|262|264|270|277|279|280|281|282|286|289|291|293|298|307|313|314|318|321|323|325|344\t140|8|106|82|74|76|18|114|128|34|68|98|126|124|32|78|2|118|92|88|90|130|134|40|38|26|58|44|12|36|110|62|66|96|102|",
      "24|122|104|116|86|30|48|142|64|108|46|16|136|52|112|56|20|10|94|28|132|14|100|70|120|84|22|54|80|138|42|4|50|60|6|72\t140|24|70|76|82|56|52|86|136|34|80|78|134|114|22|108|2|92|100|68|128|118|138|44|58|72|64|18|26|12|120|96|62|88|54|8|124|126|122|94|40|48|142|16|84|66|20|106|50|102|104|14|98|112|36|130|42|110|38|90|116|32|28|46|132|6|4|30|10|74|60"
    ),
    paste0(
      "2\t2\t15\t15\t10\t10\tFABP4|RTKN2|SERTM1|FHL1|PYCR1|SLC6A4|AGER|UPK3B|COL10A1|FAM83A|EMP2|GREM1|CAV1|MMP11|PTPRQ|LIMS2|ITLN2|KIF26B|PTPN21|INMT|CD300LG|SGCG|ACTN2|TCF21|NECAB1|STXBP6|ARHGEF26|RGCC|ST8SIA6|FMO2|TNNC1|CRABP2|GPM6A|TAL1|NCKAP5|CAT|KRT4|RAMP2|PLAC9|GYPE|IQSEC3|JAM2|EFNA4|SPOCK2|STX11|CA4|GRIA1|COL11A1|EDNRB|ARHGAP6|FAM107A|PRX|ETV4|KANK3|LIN",
      "7A|JPH4|WNT3A|C10ORF67|KCNT2|MGAT3|WWC2|SH3GL3|GDF10|MYOC|CLIC5|SLC19A3|ACADL|GPRIN1|ABCA8|CLEC3B|GRK5|SPP1|GPD1|TEK|KL|ANGPTL1|KLB|SFXN1|PGM2L1|THBD|SOSTDC1|HSPA12B|FAM189A2|MDK|ADRB2|RS1|EFCC1|CTHRC1|LGI3|AOC3|RSPO1|SIRPB1|SCUBE1|USHBP1|MCEMP1|SBSPON|PECAM1|BTNL9|GJB2|CES1|ACVRL1|PITX2|MEX3A|CNTN6|SPAAR|PRKG2|CD36|MYZAP|TFR2|SASH1|ADM2|RASAL1|ANG",
      "PT4|LDB2|INKA2|FHL2|TGM1|OVCH1|ADRB1|THBS2|NMUR1|B3GNT3|TAMALIN|GPA33|EPAS1|IGSF10|RASIP1|CYP24A1|ALKAL2|HTR3C|CTXND1|CCM2L|LRRN3|ARHGEF15|UBE2C|NPR1|FCN3|PHACTR1|PRKCE|KCNA4|GKN2|S1PR1|UBE2T|EEF1A2|STRA6|TOP2A|TEDC2|GPIHBP1|CAVIN2|ALDH18A1|SFTPC|CDC25C|DUOX1|TENT5B|ZYG11A|CLDN18|CYP4B1|IQGAP3|DAPK2|CILP2|OTUD1|EMCN|MYBL2|RAMP3|SLC16A11|FOLR3|SAPCD",
      "2|TMEM100|RBP2|LRRC36|PSAT1|FREM3|NUF2|SPAG4|RCC1|KIF4A|HIGD1B|GOLM1|PTPRH|DPEP2|CAV2|SLIT2|BIRC5|SYNJ2|EPHA10|PKNOX2|EXO1|ANKRD22|DACH1|PDLIM2|ZBTB16|DPP6|XDH|KIF20A|ERCC6L|PPAT|FGR|ANGPTL7|ASPM|SYT12|SEMA3G|DLGAP5|C14ORF132|TPX2|PEBP4|TRHDE|WIF1|PLA2G1B|PALM2AKAP2|KIF14|SLCO1A2|PLA2G4F|BCHE|GINS2|DEPDC1B|ARHGAP31|SH3GL2|NHSL1|LTBP4|PRAM1|C1QTNF6|",
      "MMP12|ROBO4|ANOS1|CDC20|MAMDC2|PAFAH1B3|PITX1|CENPF|ATP10B|HNF4G|TK1|SRPK1|HMGB3|DENND3|NOVA2|DEPDC1|WASF3|ADRA1A|STARD9|FO681492.1|HJURP|PLEKHN1|CHRM1|VEPH1|ASPA|HSD17B6|ARRB1|CRYAB|PLK1|MYCT1|CDH5|HBA2|FEZ1|ABI3BP|CDCA8|FOXF1|PPP1R14D|CA9|SLC24A4|LPL|P2RY6|PKHD1L1|AGBL1|CST1|SEMA6A|ADCY8|CENPI|LGR4|KDELR3|SULT1A1|GPT2|ZFP69B|KIF18B|CDC6|CPB2|HMMR",
      "|PAICS|PTPRB|ADAM12|CCDC141|HBB|MASP1|C13ORF46|TMEM88|GSTM5|GLIPR2|BUB1B|CCN4|CDO1|GRHL3|CCDC85A|SGO1|AFF3|MELK|ADAMTS8|ERG|STIL|KIF2C|CENPA|NEK2|CD5L|ANLN|GRIK4|GHR|METTL7A|ADAM8|TSPAN7|COL1A1|SCN4B|CCNB1|ANKRD1|CRTAC1|CGNL1|ORC1|GINS1|SH2D3C|EFNA3|SLC2A1|SULT1C4|NEBL|RXFP1|UHRF1|SPAG5|CYYR1|FGFBP2|CGREF1|CEP55|CLIC3|PALMD|TFAP2A|CKAP2L|CLDN5|FERM",
      "T1|PPP1R14B|SECISBP2L|ABCA12|XAGE2|SNX22|TGFBR3|KIF17|AHNAK|CBX7|TMPRSS4|COL5A2|SALL4|DES|PCDH15|STARD13|ARHGEF39|CALCRL|LEPR|CCNB2|ADH1B|E2F8|GIMAP8|MKI67|RRM2|RETN|RADIL|AMOTL1|LAMP3|PHKA1|IGSF9|SEMA6D|BUB1|AQP4|NDC80|TOM1L2|PI16|SPTBN1|C1QTNF7|NEIL3|NCAPH|HSPB6|RAPGEF4|MS4A15|FRMD3|FGD5|CBLC|MMP13|CORO2B|RAMP1|SEC14L6|COL6A6|ACKR4|TROAP|MARCO|AU",
      "RKA|TPPP3|SEZ6L2|RASGRP4|STEAP1|SLC35F2|LRP2BP|FGF10|SPN|SLC46A2|WFS1|LMO2|FUT9|FANCA|TNFRSF21|SLC5A9|AURKB|BRIP1|IL3RA|CLEC14A|ADGRF4|KIF11|BMX|HBA1|CELSR3|SYNM|NME1|CYP27A1|SYT15|ABCG2|THSD1|VEGFD|TMEM184A|OCIAD2|ASF1B|TACC1|SLC39A8|TNS1|VIPR1|CD52|PDK4|TUBB1|CCNA2|ITGA11|EZH2|CHEK1|MMP1|NCAPG|BMP8A|ADAMTS14|GTSE1|CDH19|C8B|CENPU|GYG2|CHRM2|TRIM7",
      "1|PREX2|PTTG1|SKA3|FAT3|PDZD2|STX1A|CFD|ONECUT2|PEAR1|AATK|MAPK4|GYPC|GPM6B|ANO2|SLC14A1|RBP4|MFAP4|SLIT3|NPNT|HTR3A|DUOXA1|ITGA8|MCM10|MANEAL|CDC45|CDCA3|ANGPT1|FAM83D|DNAJC22|ANKRD29|PODNL1|CAVIN1|HYAL1|CDKN3|P3H4|F11|ALPK2|RECQL4|XRCC2|HELLS|PRDX4|ADAMTS12|ZWINT|HSPB8|POLQ|COX4I2|HEG1|FOXM1|SPC24|FPR2|RNF182|SLC1A1|GAD1|TIE1|HRCT1\tCCNB1|KIF14|UB",
      "E2T|CBX7|CENPF|GTSE1|RRM2|KIF20A|PDLIM2|TPX2|CCNA2|FAM83A|PRKCE|TRHDE|EXO1|ANLN|PLK1|BIRC5|SLIT3|CDH19\t-\tCCNB1|KIF14|UBE2T|CENPF|CBX7|GTSE1|CCNA2|RRM2|TPX2|KIF20A|TRHDE|FAM83A|PDLIM2|PRKCE|ANLN|EXO1|PLK1|BIRC5|SLIT3|EPHA10\tnone_nonlinear\t0.25\tlambda.min\t9\t71\t26\t0.66541705717\t0.623242736645\t1067\t17.5471147377\t10|11|14|16|20|26|33|34|35|40|46|49|54|6",
      "0|63|65|68|88|107|113|115|120|121|127|130|136|141|145|150|158|161|163|164|171|178|183|189|190|193|195|201|204|206|208|209|215|216|221|224|226|233|235|239|254|261|268|269|274|275|287|290|295|302|303|316|317|331|334|336|347|352\t114|32|34|77|10|104|2|6|142|106|132|18|25|14|62|124|108|120|128|14|87|100|8|44|51|94|65|38|122|126|112|118|71|98|140|110|14|",
      "58|21|21|65|90|40|36|130|47|92|60|77|54|138|116|134|84|136|96|4|74|25|81|71|87|102|81|47|42|51|28|68|30|56\t106|12|22|76|10|92|2|62|130|110|100|30|40|6|96|90|132|112|138|26|80|122|4|68|50|128|78|18|142|74|116|108|60|136|140|102|24|94|64|46|48|114|34|70|124|38|86|54|72|58|134|52|120|84|104|56|28|98|32|126|44|88|118|66|36|8|82|14|42|16|20"
    ),
    paste0(
      "2\t3\t17\t17\t8\t8\tFABP4|FHL1|PLAC9|GPRIN1|PYCR1|SLC6A4|SERTM1|FMO2|FAM83A|TAL1|JAM2|LIMS2|UBE2C|INMT|CLEC3B|RTKN2|ARHGAP6|RSPO1|RAMP2|IQGAP3|RGCC|CAV1|UPK3B|TNNC1|EMP2|KIF20A|EFCC1|KCNT2|TCF21|NECAB1|C10ORF67|STXBP6|TK1|MMP11|CDC25C|KRT4|ACTN2|ST8SIA6|COL10A1|CD300LG|LIN7A|SPAG5|PTPRQ|CRABP2|KIF26B|TOP2A|NCKAP5|PTPN21|EFNA4|AOC3|KANK3|KIF4A|GPM6A|WWC2|",
      "MDK|ANGPTL1|MYBL2|CBX7|SGO1|HMMR|SLIT2|DLGAP5|GREM1|MYOC|FAM189A2|SGCG|BIRC5|FAM107A|PLK1|GYPE|CES1|UBE2T|CCM2L|ABCA8|EPHA10|KIF18B|CCNE1|CEP55|ANLN|ZBTB16|LDB2|ACADL|KIF2C|ITLN2|TEDC2|SBSPON|CA4|WNT3A|IQSEC3|CLIC5|HJURP|KIF14|CDCA8|NMUR1|EDNRB|SOSTDC1|TPPP3|RRM2|MKI67|NUF2|PECAM1|PRX|BUB1B|ADRB2|TEK|PTPRH|TPX2|DEPDC1B|SH3GL3|CLEC1A|LRRC36|GRK5|MEX",
      "3A|PITX2|LGI3|GSTM5|GPM6B|SAPCD2|GDF10|ETV4|CCNB2|CENPF|COL11A1|SPOCK2|IGSF10|CENPA|ASPM|EMCN|FANCA|ARHGEF15|CAVIN2|SASH1|EXO1|DES|KL|SRPK1|GRIA1|CAT|STX11|METTL7A|HIGD1B|NCAPH|RASIP1|GJB2|JPH4|CDC6|AGER|HSPA12B|FGF10|RAMP3|MAMDC2|ALDH18A1|EZH2|CENPI|TGM1|ARHGEF26|BMX|RASAL1|GINS2|CDC20|ADCY8|DEPDC1|SYNJ2|ECRG4|CTHRC1|CLDN18|PKMYT1|SCUBE1|BTNL9|SFT",
      "PC|MCEMP1|ADM2|BCHE|ZYG11A|CKAP2L|USHBP1|PPP1R14B|GHR|THBS2|TRHDE|C14ORF132|MELK|SPC24|SCARA5|ERCC6L|LEPR|EPAS1|UHRF1|KCNA4|AFF3|ASF1B|GKN2|GPD1|STIL|ERG|PEBP4|SLC19A3|ATP10B|S1PR1|PTTG1|CTXND1|SMAD9|SPAAR|B3GNT3|INKA2|TAMALIN|KLB|PAICS|THBD|RS1|ZWINT|ALKAL2|PI16|CCNB1|ID4|XDH|PALMD|E2F8|NPR1|GRIK4|FEZ1|IGSF9|NCAPG|ADGRF4|MGAT3|CD36|SIRPB1|FO681492",
      ".1|GTSE1|GOLM1|LRRN3|SHCBP1|REEP1|KIF11|ACVRL1|NDC80|CAV2|SCN4B|HSD17B6|ROBO4|HSPB6|DACH1|CDCA3|KIF17|MYCT1|SULT1C4|WASF3|RCC1|SPAG4|ORC1|GPIHBP1|ASPA|KIF23|CYP4B1|NEK2|CYYR1|EEF1A2|CNTN6|HELLS|ABCA12|TROAP|ADH1B|ANGPT4|ABI3BP|TTK|FOXM1|SKA3|DPEP2|NME1|PHACTR1|CALCRL|FAM111B|ANKRD22|BRIP1|ITGA8|C1QTNF7|TGFBR3|STRA6|CYP24A1|CDO1|DUOX1|OTUD1|CLSPN|TM",
      "EM88|CDKN3|ADRB1|SPP1|LMNB1|SEC14L3|WIF1|PGM2L1|PRKCE|AURKB|MYZAP|STARD13|NXPH3|SLIT3|KNL1|ANKRD1|FCN3|ESPL1|SULT1A1|PTPRB|FOLR3|CRYAB|HROB|MFAP4|TSPAN7|BUB1|DAPK2|ANGPT1|LTBP4|VEPH1|TENT5B|NEIL3|SLC35F2|TFR2|CORO2B|SLC2A1|PCLAF|FREM3|CCNA2|SLC14A1|CLDN5|PKNOX2|EFNA3|HMGB3|GLIPR2|CCDC141|P2RY6|GPT2|SNX22|PSAT1|ESCO2|CGNL1|PIMREG|NHSL1|RMI2|AHNAK|KI",
      "FC1|PITX1|FRMD3|CILP2|RAD54L|DPP6|SH2D3C|PRKG2|TMEM100|FERMT1|ADAMTSL3|PLEKHN1|CDT1|CDH5|AQP4|AURKA|CAB39L|CDCA5|CRTAC1|SLC16A11|CDC45|KPNA2|ARHGEF39|CENPU|RXFP1|F10|PDE5A|STARD9|SEMA6D|PDLIM2|COL1A1|SLCO5A1|CLIC3|PLA2G1B|TFAP2A|ADAMTS8|GPR17|PPP1R14D|FGR|PPAT|PLA2G4F|PDK4|PALM2AKAP2|C1QTNF2|SPARCL1|MCM10|GPA33|LRP2BP|CAVIN1|TNXB|OGN|CD5L|ADRA1A|RA",
      "PGEF4|CYBRD1|PEAR1|LMO2|CHEK1|RHOJ|XRCC2|SEMA3G|CENPE|ANGPTL7|INSYN1|LHFPL6|POLQ|CCNF|SEMA6A|CELSR3|OVCH1|RBP2|CST1|CPB2|HBA2|ANOS1|SECISBP2L|CCN4|CCDC85A|CHAF1B|LGI4|ARRB1|RECQL4|SESN1|PGM5|FGD5|COL5A2|TMPRSS4|SEC14L6|ANO2|VIPR1|TBX4|SYT15|PKHD1L1|NOVA2|SYNM|MMP12|SH3GL2|EPHB2|TCEAL2|PHKA1|TIE1|PAFAH1B3|ECSCR|MMRN2|IL3RA|PBK|TMEM177|FOXF1|GYPC|KIF",
      "15|NPNT|RADIL|CD52|PCDH15|CAMP|HSPB8|AARD|CLEC14A|CHRM1|RAD51|NCAPG2|RALGPS2|LPL|AVPR2|MARCKSL1|CACNA2D2|ORC6|PDE8B|HBB|ZNF385B|FGFBP2|TACC1|KCNN4|VEGFD|ADGRD1|CDCA2|ARHGAP31|PRSS35|ZFP69B|CASQ2|CBLC|AMOTL1|FHL2|MCM4|FAM189A1|ADAM12|TMEM184A|SALL4|TNS2|OCIAD2|SLCO1A2|HEG1|XAGE2|COX7A1|PTH1R|GINS1|FAM110D|RAI2|ACSS3|CGREF1|TNS1\tCCNB1|GTSE1|FAM83A|CE",
      "NPF|KIF14|TFAP2A|CCNA2|PLK1|PRKCE|PBK|UBE2T|KIF20A|RRM2|DLGAP5|HJURP|CENPE|ANLN|NEK2|SLC2A1|CHEK1\tCCNB1|GTSE1|FAM83A|CENPF|TFAP2A\tCCNB1|GTSE1|FAM83A|CENPF|KIF14|CCNA2|TFAP2A|PLK1|PRKCE|CENPE|UBE2T|PBK|RRM2|ANLN|DLGAP5|KIF20A|HJURP|SLC2A1|CHEK1|CDKN3\tnone_linear\t0.25\tlambda.min\t8\t70\t25\t0.69918699187\t0.646849593496\t984\t10.9803241789\t1|5|6|7|12|21|25|",
      "29|30|31|36|39|45|47|53|62|69|74|75|76|82|83|84|91|99|102|108|109|116|124|129|131|132|133|135|144|146|173|186|187|188|196|205|227|230|232|237|238|241|248|255|256|258|260|263|265|266|283|292|294|301|304|308|315|324|327|329|342|343|348\t112|84|120|140|88|2|106|68|109|11|70|37|50|63|56|50|130|128|96|104|28|30|18|100|63|133|80|11|4|94|63|6|54|63|8|22|92",
      "|72|26|82|88|98|20|15|15|136|42|118|116|114|32|45|74|88|126|102|45|34|122|40|133|50|124|24|109|37|77|77|58|138\t90|100|122|114|84|14|80|34|78|38|30|76|20|64|108|44|138|134|132|124|40|50|2|62|68|136|104|16|22|102|8|32|24|112|42|58|106|10|46|140|88|74|26|4|72|126|54|56|118|92|48|70|86|116|60|120|82|28|128|52|130|18|94|36|96|12|66|98|6|110"
    ),
    paste0(
      "2\t4\t18\t18\t8\t8\tPYCR1|FHL1|EFNA4|UPK3B|FABP4|AGER|RTKN2|EMP2|SLC6A4|LIMS2|MMP11|COL10A1|CAV1|NECAB1|SERTM1|TAL1|FAM83A|TMEM177|TCF21|CNTN6|ITLN2|NHSL1|COL11A1|TNNC1|GREM1|ACADL|JAM2|PTPN21|FAM107A|MDK|RGCC|KANK3|PTPRQ|FMO2|ARHGEF26|ARHGAP6|NCKAP5|KL|IQSEC3|ST8SIA6|KIF26B|TACC1|SEC14L6|INMT|ETV4|STXBP6|CD300LG|CLIC5|PHACTR1|ACTN2|CTHRC1|STRA6|GRK5|SAP",
      "CD2|SGCG|EDNRB|GPRIN1|GYPE|FAM189A2|GRIA1|IGSF10|RSPO1|CA4|WWC2|JPH4|ALKAL2|ATP10B|WNT3A|LRRC36|DUOX1|NPR1|SPAG4|CRABP2|ABCA8|ADRB2|RAMP2|PLA2G4F|GKN2|LGI3|CAT|TEDC2|SASH1|STX11|C10ORF67|LDB2|INKA2|EFCC1|GPM6A|HSPA12B|CAVIN2|AOC3|MYOC|CCDC141|RASAL1|KCNT2|PECAM1|ACVRL1|GSTM5|SCUBE1|KLB|TEK|PRX|ZYG11A|CD36|TAMALIN|GPIHBP1|THBD|CTXND1|LAMP3|ARHGEF15|",
      "THBS2|SLC19A3|PRKG2|PLAC9|PLA2G1B|SPOCK2|ANGPT4|SOSTDC1|LIN7A|RS1|MYBL2|MEX3A|UBE2C|SH3GL3|WIF1|CLEC3B|UBE2T|GPD1|ARHGAP31|BTNL9|PITX1|ABCA12|STARD9|SIRPB1|BIRC5|CDC25C|SFTPC|HSD17B6|ADM2|AGBL1|S1PR1|PRKCE|TOP2A|TMPRSS4|GDF10|KANK2|ADRB1|B3GNT3|CBLC|KIF4A|EPAS1|ASPA|PEBP4|SBSPON|CGNL1|VEPH1|PITX2|TGM1|EFNA3|KRT4|PKNOX2|ANGPTL1|PPP1R14B|DACH1|STIL|E",
      "XO1|IQGAP3|ERCC6L|RASIP1|FREM3|FCN3|MARCKSL1|CLDN18|CDH5|TFR2|TENT5B|CDCA8|TK1|STARD13|GJB2|MCEMP1|CCM2L|RASGRP4|RCC1|EEF1A2|CST1|GPT2|GOLM1|LRRK2|SEMA3G|SRPK1|SECISBP2L|NUF2|TMEM182|GINS2|ANKRD22|FGF10|BMP8A|SPP1|PGM2L1|ZNF385B|FO681492.1|CILP2|CDC20|CES1|MELK|DEPDC1|ERG|PLK1|AFF3|FOLR3|USHBP1|LRP2BP|WASF3|ROBO4|TMEM88|AQP4|SCN4B|SLIT2|CPB2|PTPRB|",
      "FGR|SLIT3|EMCN|KIF20A|SLC16A11|SLC24A4|ABI3BP|HJURP|CYP4B1|FERMT1|FGD5|AMOTL1|CLEC14A|PDLIM2|ZBTB16|PEAK1|SULT1A1|MYZAP|LPL|SPAAR|CORO2B|HEG1|HIGD1B|SGO1|TPX2|KIF2C|DLGAP5|MAPK4|MGAT3|OTUD1|TNS2|CDO1|MYCT1|TRIM71|CENPI|RALGPS2|CAV2|CENPU|PALM2AKAP2|RRM2|NOVA2|BMX|CD5L|STEAP1|ADARB1|ANO2|ANGPTL7|HMGB3|PTH1R|ESAM|NPNT|DENND3|PSAT1|HHIP|ANLN|KCNA4|DAP",
      "K2|TUBB1|XDH|TMEM100|CLDN5|PDK4|C14ORF132|FOXF1|DNAJC22|PRAM1|IGSF9|CDC6|DNAJC12|CYYR1|PTPRH|NCAPH|FGF2|GINS1|THSD1|DPP6|KIF18B|ADRA1A|DLC1|FEZ1|CYP24A1|CCDC85A|RXFP1|TOM1L2|ADAMTS8|TNS1|STARD8|COL6A6|PCDH15|MB|NMUR1|DEPDC1B|FRMD3|CRYAB|ADH1B|PREX2|COL1A1|AHNAK|CAVIN1|ORC1|CRTAC1|STX1A|MAMDC2|ACOXL|LTBP4|CCN4|RBP2|MTARC2|ALDH18A1|GPA33|SLCO1A2|HMMR",
      "|C1QTNF6|ANOS1|TPPP3|NEK2|ASF1B|DPEP2|PAFAH1B3|AATK|CENPA|PEAR1|BCHE|MARCO|ARRB1|PALMD|RAMP3|KIF14|PPAT|CA9|MFAP4|SH2D3C|CCNB2|NOTCH4|AK1|METTL7A|NME1|ADGRF4|ST14|PTPRM|FAM83D|SEMA6D|ASPM|SLC2A1|FAT3|GHR|RECQL4|BUB1B|ITGA11|BRIP1|CEP55|PDIA4|SPARCL1|TIE1|SNX22|AURKB|LRRN3|SALL4|RGS17|OCIAD2|TRHDE|P3H2|GRIK4|MCM10|CD93|PTPN5|RAPGEF4|HSPB6|TROAP|SEMA",
      "6A|GIMAP8|SKA3|P3H4|CCNA2|TGFBR3|VEGFD|NECTIN4|HBA2|SH3GL2|ADCY8|SULT1C4|BDNF|DUOXA1|P2RY6|PDZD2|XAGE2|ABCA3|GTSE1|SLC35F2|COL5A2|F11|SLC39A8|UHRF1|ZWINT|CCNB1|HSPB8|SEMA5A|GLIPR2|CHRM1|MAD2L1|EPN3|RHOJ|PKMYT1|ITGA8|ADAMTSL4|PAICS|PRKCQ|SPN|MMRN2|E2F8|PTTG1|FHL2|SPTBN1|CGREF1|ANKRD1|SPC24|SFTPD|MMP12|ARHGEF39|MMP13|SYNC|KDELR3|CKAP2L|AURKA|NDC80|CB",
      "X7|A2M|KIF11|CELSR3|TTK|SPAG5|NIM1K|EZH2|C1QTNF7|CENPF|KIF17|NEIL3|LIMCH1|PPP1R14D|HBB|LEPR|HNF4G|SYNJ2|FANCA|SHC3|SLC46A2|SOX5|SYNE3|SYT15|FUT2|PIMREG|ALDH2|CACNA2D2|SLC11A1|EPHB2|BUB1|ORC6|HROB|SYT12|AGTR1|GPBAR1|BCL6B|ACACB|TMPRSS11E|MASP1|F8|WFS1|PLEKHN1|PLPP2|AVPR2|TFAP2A|HELLS|C13ORF46|EPHX4|CCNE1|LGR4|ALPP|RASGRF1|FILIP1\tKIF14|GTSE1|FAM83A|C",
      "CNB1|SLC2A1|DLGAP5|CCNA2|ANLN|KIF20A|PLK1|TPX2|CENPF|TFAP2A|PRKCE|ABCA8|CGNL1|C1QTNF6|PTPN5|SKA3|ABCA3\t-\tKIF14|FAM83A|GTSE1|CCNB1|SLC2A1|PLK1|ANLN|CCNA2|DLGAP5|KIF20A|TFAP2A|TPX2|CENPF|CGNL1|PRKCE|C1QTNF6|ABCA8|PTPN5|ABCA3|SKA3\tnone_linear\t1.0\tlambda.1se\t6\t70\t25\t0.691422594142\t0.699267782427\t956\t2.5473538215\t4|13|17|18|23|24|27|32|42|48|55|57|66|70",
      "|71|79|80|85|92|95|97|101|104|117|118|119|122|139|142|147|149|151|153|155|159|165|167|168|170|172|181|182|184|191|202|203|213|214|225|240|243|253|271|272|278|288|299|305|306|309|311|312|320|333|335|340|341|349|350|351\t44|140|28|138|60|41|70|102|55|88|91|35|120|136|86|96|94|35|116|114|62|126|24|134|47|100|128|118|5|124|64|122|55|106|67|110|98|67|55|",
      "16|38|22|84|130|12|41|108|32|8|50|26|82|55|5|132|91|19|14|79|75|47|19|30|2|10|75|112|79|104|72\t70|138|26|140|84|32|60|106|34|64|90|68|116|132|82|96|98|50|124|118|42|128|12|136|56|100|134|114|28|120|86|126|72|108|62|112|94|48|80|16|66|18|76|130|4|46|104|40|2|78|6|74|36|10|122|92|14|8|58|54|38|24|20|22|30|88|110|44|102|52"
    ),
    paste0(
      "2\t5\t15\t15\t8\t9\tFABP4|PYCR1|FHL1|RTKN2|LIMS2|SLC6A4|EMP2|STX11|UPK3B|SPOCK2|SERTM1|TNNC1|SGCG|TCF21|JAM2|RGCC|TAL1|COL10A1|KIF26B|PTPN21|ADRB2|CAV1|FAM83A|STXBP6|FMO2|FAM189A2|PRX|EPAS1|ST8SIA6|NCKAP5|EFNA4|GREM1|MMP11|GRK5|IQSEC3|CRABP2|GPM6A|PTPRQ|NECAB1|ACTN2|INMT|WWC2|ARHGAP6|CD300LG|RAMP2|CLIC5|PLAC9|TEK|MCEMP1|MEX3A|C10ORF67|GPD1|KANK3|ANGPT4|I",
      "TLN2|PECAM1|GYPE|GPRIN1|EDNRB|AGER|FAM107A|LDB2|MYZAP|RASIP1|OTUD1|WNT3A|FGD5|SASH1|ARHGEF26|TAMALIN|SH3GL3|CLEC3B|JPH4|HSPA12B|THBD|SLC19A3|EFCC1|AOC3|ETV4|ACVRL1|RSPO1|MDK|COL11A1|KL|LIN7A|SIRPB1|ZYG11A|MGAT3|CAVIN2|FGR|S1PR1|SOSTDC1|CA4|PRKCE|RASAL1|MYOC|GPIHBP1|KCNT2|KLB|ADM2|CRYAB|NPR1|PITX2|GDF10|ABCA8|THBS2|GOLM1|CAT|CTHRC1|CCM2L|CES1|ARHGEF",
      "15|CNTN6|SCUBE1|TEDC2|FOLR3|SBSPON|ANGPTL1|OVCH1|IGSF10|DPEP2|ACADL|USHBP1|RS1|ALKAL2|LGI3|ANOS1|UBE2C|RAMP3|TGM1|FGFBP2|SPAAR|HMGB3|LRRC36|GRIA1|STRA6|TOP2A|UBE2T|BTNL9|CD36|B3GNT3|INKA2|PHACTR1|P2RY6|IQGAP3|DENND3|CTXND1|IGSF9|PSAT1|GPA33|SPP1|NMUR1|CLDN18|FCN3|PTPRH|KRT4|HIGD1B|SLIT2|SPAG4|EMCN|KIF20A|SAPCD2|CDC25C|SYNJ2|PTPRB|DUOX1|ANKRD22|LTBP",
      "4|ROBO4|GJB2|CYP1A2|ARRB1|ALDH18A1|KIF4A|KCNA4|HSD17B6|PDLIM2|PGM2L1|ATP10B|GKN2|FREM3|SEMA3G|SH3GL2|GLIPR2|SFTPC|XDH|CILP2|TFR2|PALM2AKAP2|CAV2|CDH5|RCC1|CGNL1|TENT5B|BIRC5|ARHGAP31|CLIC3|ZBTB16|ADRB1|ANKRD1|GSTM5|PKNOX2|TMEM88|CDO1|TRHDE|NUF2|GINS2|DLGAP5|EXO1|WIF1|SH2D3C|BCHE|PTPRM|DAPK2|VEPH1|TK1|TGFBR3|RETN|PPP1R14B|GPT2|DACH1|CDCA8|LRRN3|NHSL",
      "1|ERG|ABCA12|SEMA6A|METTL7A|SRPK1|CLDN5|SULT1A1|MYBL2|CBLC|CCDC141|TPPP3|ASPA|FERMT1|SEMA6D|CCN4|KIF18B|CDC20|C14ORF132|FOXF1|PRKG2|TRIM58|SLC16A11|PRAM1|MARCO|ERCC6L|MYCT1|CBX7|PEAR1|CD5L|LIMCH1|TPX2|HJURP|CYP24A1|ANKRD29|SEC14L6|CYYR1|NOVA2|PLK1|AFF3|WASF3|DEPDC1B|HMMR|ABI3BP|KDELR3|FHL2|CENPF|EFNA3|STIL|DEPDC1|DPP6|FO681492.1|FAT3|HBA2|KIF2C|PAI",
      "CS|PLEKHN1|KIF17|HNF4G|PLA2G4F|LPL|NPNT|CDC6|KIF14|SLC2A1|ANGPTL7|SNX22|AGBL1|PHKA1|FEZ1|MAMDC2|SULT1C4|SALL4|SECISBP2L|CST1|RRM2|GRIK4|DLC1|BUB1B|GIMAP8|TNFRSF21|MELK|CHRM1|EPHA10|IL3RA|SLC35F2|PALMD|RXFP1|ADAMTSL4|SGO1|FGF10|SPAG5|ASPM|ADRA1A|HBB|CD52|CALCRL|RMI2|PEBP4|ADAM12|STARD13|SPTBN1|SLCO1A2|COL1A1|SCN4B|PLA2G1B|CORO2B|CYP27A1|SLC5A9|SLC39",
      "A8|PPAT|GFOD1|UHRF1|E2F8|CENPI|TACC1|CLEC14A|CYP4B1|RBP2|MARCKSL1|STARD9|CAVIN1|AMOTL1|PDK4|RADIL|CPB2|TMEM100|COX4I2|NEK2|LAMP3|STEAP1|COL5A2|TFAP2A|RASGRP4|OSCAR|SPN|TNS1|RAPGEF4|NCAPH|ADCY8|ANO2|LEPR|CCNB1|EEF1A2|CRTAC1|CEP55|ANLN|ORC1|BMX|ESAM|CCNB2|CENPA|EPHB2|PITX1|LYPD1|PAFAH1B3|PTPN5|TMPRSS4|NME1|AHNAK|ARHGEF39|ERO1A|FANCA|GHR|ADGRF4|AQP4|T",
      "ROAP|HYAL1|GCOM1|SLC24A4|EZH2|HSPB8|C13ORF46|MMRN2|SEMA5A|RBP4|LGR4|CKAP2L|MKI67|TSPAN7|CELSR3|TBX2|KIF11|GPR17|PCDH15|STARD8|CFD|AATK|SLC1A1|AGRP|HELLS|C1QTNF6|ECRG4|STX1A|PDIA4|C1QTNF7|ASF1B|CCDC85A|FRMD3|CA9|PDZD2|ALDH2|RECQL4|NEBL|PI16|NXF3|S1PR4|PPP1R14D|LMO2|SLIT3|MFAP4|MYO7B|CENPU|VIPR1|PTTG1|NDC80|COL6A6|GTSE1|TMEM184A|FUT2|MS4A7|CHRM2|XRCC",
      "2|BMP8A|OCIAD2|MYO7A|SLC2A5|SLC46A2|AK1|ADAM8|FAM111B|HSPB6|GINS1|LRP2BP|FAM83D|CGREF1|GLDN|SYNM|B4GALNT4|SOX7|P3H4|RGS17|CLEC1A|BUB1|TNS2|FAM110D|TCEAL2|CYBRD1|SKA3|PCDH9|ANGPT1|SPC24|SLC14A1|CCNE1|TIE1|BRIP1|MMP13|LHFPL3|FAP|TRPV2|TTK|XAGE2|ITPKA|NOTCH4|ONECUT2|RHOJ|CHAF1B|TINCR|TUBB1|SYN2|HEG1|CHEK1|ITGA8|ADAMTS14|NETO1|MASP1|PGM5\tTRHDE|PLK1|KIF",
      "14|CCNB1|CKAP2L|FAM83A|PRKCE|ERCC6L|DLGAP5|PTPN5|KIF20A|GTSE1|CEP55|ANLN|CENPF|DEPDC1|KIF11|KIF4A|CHEK1|METTL7A\t-\tPLK1|TRHDE|KIF14|FAM83A|CCNB1|CKAP2L|PRKCE|DLGAP5|CEP55|PTPN5|GTSE1|ERCC6L|KIF11|ANLN|KIF20A|DEPDC1|CHEK1|CENPF|TPX2|EXO1\tnone_linear\t0.5\tlambda.min\t8\t70\t25\t0.824008138352\t0.738046795524\t983\t18.0737757994\t8|9|15|22|28|51|52|58|59|64|77|",
      "86|90|94|98|100|105|110|111|112|114|125|134|140|154|162|169|174|175|176|179|192|197|200|207|211|217|218|219|223|229|234|236|242|245|247|250|251|252|257|267|273|276|284|285|296|297|300|310|319|322|326|328|330|332|337|338|339|345|346\t56|24|37|90|82|16|19|31|88|56|8|136|19|60|51|138|109|101|56|68|12|122|28|98|10|125|31|130|134|120|45|40|34|64|5|104|45",
      "|128|112|66|132|116|71|118|106|114|5|71|96|37|2|125|62|80|42|77|14|84|92|51|26|48|109|86|74|77|140|101|94|22\t50|42|28|70|100|10|34|14|138|58|16|140|32|84|8|132|126|98|46|96|38|112|48|106|26|92|78|114|76|80|66|2|64|44|12|56|6|124|104|116|134|82|94|72|122|128|108|88|62|60|4|74|22|54|40|86|24|102|118|30|20|18|130|52|90|68|136|120|110|36"
    ),
    paste0(
      "3\t1\t17\t17\t9\t9\tFABP4|FHL1|PYCR1|UPK3B|SERTM1|STX11|EMP2|AGER|SLC6A4|RTKN2|SGCG|FAM83A|GREM1|TNNC1|GPM6A|TCF21|GYPE|COL10A1|JAM2|CAV1|LIMS2|ITLN2|CD300LG|CRABP2|MMP11|NCKAP5|ACTN2|PTPRQ|RGCC|STXBP6|SPOCK2|INMT|ST8SIA6|KIF26B|CLIC5|FMO2|SH3GL3|PTPN21|ETV4|IQSEC3|CES1|PITX2|NECAB1|TAL1|FAM107A|PRX|MGAT3|FAM189A2|CA4|EFNA4|CAT|ADRB2|GDF10|WNT3A|RASIP1|E",
      "DNRB|ARHGAP6|KANK3|THBD|MEX3A|TEK|SOSTDC1|PLAC9|LDB2|KRT4|SIRPB1|PECAM1|RAMP2|JPH4|CAVIN2|GPRIN1|ZYG11A|EPAS1|B3GNT3|MDK|C10ORF67|ARHGEF26|RS1|CLEC3B|S1PR1|MYZAP|ADM2|DPP6|EFCC1|SLC19A3|MYOC|RSPO1|CYP24A1|GRK5|WWC2|ABCA8|LIN7A|GOLM1|KCNT2|COL11A1|KLB|GRIA1|MCEMP1|ANGPTL1|PRKCE|GPD1|ARRB1|CNTN6|SCUBE1|TAMALIN|BTNL9|GPIHBP1|GJB2|CTHRC1|SASH1|ALKAL2|F",
      "GR|ACADL|FCN3|FREM3|FHL2|ADRB1|SBSPON|KL|FOLR3|PSAT1|KIF17|KCNA4|DPEP2|LGR4|AOC3|ALDH18A1|HTR3C|CCM2L|HSPA12B|IGSF10|CDO1|HMGB3|HIGD1B|SPAAR|PTPRH|LGI3|TEDC2|ACVRL1|PLEKHN1|LRRN3|EMCN|THBS2|TGM1|NMUR1|PGM2L1|RASAL1|CD36|FGD5|ARHGEF15|USHBP1|ANGPT4|NPR1|PHACTR1|FGFBP2|WIF1|RBP2|UBE2T|CLDN18|SLCO1A2|STRA6|SYNJ2|TOP2A|CTXND1|OTUD1|SFTPC|UBE2C|INKA2|CL",
      "IC3|EEF1A2|GLIPR2|CYP4B1|CDC25C|RAMP3|SPP1|SLC5A9|DUOX1|ANOS1|ANKRD22|SAPCD2|CILP2|PDLIM2|IQGAP3|XDH|SPAG4|PDIA4|OVCH1|HBA2|TFR2|EPHA10|PTPRM|KIF4A|GPA33|ABI3BP|NUF2|SEMA3G|PKNOX2|PTPRB|GKN2|CRTAC1|CYP1A2|PEBP4|CAV2|TMEM100|GINS2|KDELR3|IGSF9|LRRC36|SLIT2|KIF20A|TRIM58|RAMP1|TENT5B|P2RY6|DEPDC1B|DENND3|DACH1|CD5L|EXO1|TMEM88|CST1|DLGAP5|SLC16A11|AS",
      "PA|XAGE2|GIPC2|MYBL2|SH3GL2|CCN4|PRKG2|SALL4|PLA2G4F|MYCT1|C14ORF132|DAPK2|ZBTB16|SULT1C4|PALMD|CCDC141|TNFRSF21|SULT1A1|ERCC6L|GPT2|HSD17B6|BIRC5|ROBO4|HYAL1|PITX1|DEPDC1|KIF14|ATP10B|C13ORF46|CENPF|LTBP4|ANGPTL7|AGBL1|TRHDE|CDC20|BCHE|METTL7A|NHSL1|LYPD1|EFNA3|SLC2A1|VEPH1|SRPK1|SLC46A2|OCIAD2|ARHGAP31|ASPM|CHRM1|CDH5|CGNL1|STX1A|PALM2AKAP2|HBB|T",
      "PX2|HNF4G|SEMA6D|CFD|SYT12|RNF182|SEMA6A|OSCAR|C1QTNF6|PLA2G1B|PPAT|HJURP|CYP27A1|SLC1A1|NKX1-2|ADAMTS8|CYYR1|CLDN5|PDZD2|CEACAM1|AFF3|FO681492.1|GAD1|TGFBR3|ADRA1A|FOXF1|CDCA8|ACKR4|COL6A6|FRMD3|PAICS|NOVA2|KIF18B|GSTM5|ADCY8|RCC1|GRIK4|PRAM1|STARD9|STIL|SH2D3C|HMMR|B4GALNT4|SECISBP2L|LPL|MARCO|ABCA12|PPP1R14B|AATK|PPP1R14D|CCNB1|PHKA1|SLC39A8|AHN",
      "AK|GIMAP8|BUB1B|MAMDC2|RXFP1|STEAP1|TFAP2A|PEAR1|CRYAB|CBX7|ERG|PLK1|FAT3|GRHL3|CD52|PCDH15|CENPI|FERMT1|PTPN5|ANLN|GFOD1|EPYC|LIMCH1|MELK|SEC14L6|FILIP1|TK1|PDK4|RAPGEF4|TOM1L2|AQP4|TPRG1|SGO1|WASF3|RADIL|TMPRSS4|CBLC|KIF2C|UHRF1|CENPA|ORC1|CLEC14A|ARHGEF39|MMP1|FEZ1|TMEM184A|ANKRD29|ADAM12|COX4I2|FANCA|SCN4B|MAPK4|CDC6|CPB2|NEK2|HSPB6|TPPP3|COL1A",
      "1|CKAP2L|TROAP|ADGRF4|NME1|NEIL3|ADH1B|ERO1A|ADAM8|BUB1|CALCRL|SOX17|ANKRD1|TNS1|DNAJC22|COL5A2|FGF10|GINS1|SPTBN1|TSPAN7|PTCRA|MMP13|RETN|LAMP3|SNX22|KCNN4|SPAG5|MMRN2|PAFAH1B3|P3H4|TRIM71|MKI67|VIPR1|FAM83D|BMP8A|CORO2B|MANEAL|NEBL|SLC35F2|SLC24A4|S1PR4|CA9|CAMP|M1AP|NPNT|PAEP|HBA1|TINCR|CDH19|HHIPL2|PI16|FRMD5|CEP55|RASGRP4|E2F8|KIF11|CCNB2|ITPK",
      "A|ADAMTSL4|LMO7|ALPP|TACC1|GHR|RMI2|RRM2|VEGFD|SYT15|ANO2|IL1RL1|SSTR1|FPR2|NCAPH|GYPC|HELLS|SPN|SEZ6L2|SFTPD|CELSR3|CENPU|ZFP69B|FAP|FGFR4|AMOTL1|DLC1|SKA3|CHRM2|ANGPT1|SOX7|CYBRD1|ACACB|MS4A7|XRCC2|ITGA11|MASP1|RECQL4|AURKA|NDC80|TMEM139|AVPR2|DES|BMX|EZH2|TUBB1|LHFPL3|MMP12|KCNK3|STARD13|IHH|LEPR|CDC45|CGREF1|FHL5|ST6GALNAC3|MYEOV\tCCNB1|KIF20A|P",
      "LK1|FAM83A|ANLN|RRM2|KIF14|DLGAP5|SKA3|CENPF|TPX2|KIF4A|PTPN5|TFAP2A|KIF11|TSPAN7|DEPDC1|CKAP2L|BIRC5|HJURP\t-\tCCNB1|KIF20A|PLK1|FAM83A|ANLN|RRM2|DLGAP5|KIF14|TPX2|CENPF|SKA3|KIF11|KIF4A|TFAP2A|DEPDC1|PTPN5|HJURP|TSPAN7|CDC20|UBE2C\tnone_linear\t0.5\tlambda.1se\t6\t71\t26\t0.654127481714\t0.645245559039\t957\t1.7689328034\t2|4|6|8|11|13|21|35|40|43|49|58|65|66",
      "|73|80|81|82|84|93|94|97|122|125|128|131|138|145|157|159|162|166|171|172|177|178|179|193|201|203|207|216|222|234|238|241|254|261|263|265|271|273|281|283|284|292|294|315|319|322|324|326|328|329|335|341|343|345|347|349|351\t140|44|124|73|21|142|2|138|96|52|8|40|118|116|100|84|36|32|21|92|76|60|126|108|11|4|49|28|69|65|111|89|38|24|106|136|56|11|69|42|",
      "6|80|28|104|122|120|89|132|134|98|49|111|16|46|86|128|54|34|62|28|102|58|130|82|18|114|65|94|14|78|73\t140|74|130|68|18|142|2|136|112|62|8|44|106|122|98|86|60|26|4|92|78|42|124|116|14|12|70|24|80|46|94|88|40|10|100|134|72|28|66|58|6|76|16|114|118|126|90|128|120|102|32|104|34|54|84|132|56|36|50|20|96|48|138|82|30|110|38|108|22|52|64"
    ),
    paste0(
      "3\t2\t27\t27\t9\t9\tSLC6A4|FABP4|PYCR1|SERTM1|RTKN2|AGER|UPK3B|CAV1|MMP11|FHL1|FAM83A|COL10A1|LIMS2|GREM1|JAM2|PLAC9|HSPA12B|IQSEC3|ITLN2|RAMP2|PTPRQ|CLEC3B|KIF26B|EPHA10|PTPN21|NCKAP5|FMO2|CD300LG|EMP2|PNPLA6|GPRIN1|STXBP6|CA4|ST8SIA6|WWC2|CRABP2|INMT|ATP10B|KANK3|KCNT2|EFNA4|SGCG|TAL1|EFCC1|ARHGEF26|MYOC|PRX|MDK|TCF21|TNNC1|GPM6A|RGCC|ACTN2|THBD|ARHGAP",
      "6|SLIT2|FAM189A2|FAM107A|LIN7A|EDNRB|GRK5|GYPE|USHBP1|NECAB1|SOSTDC1|COL11A1|GPD1|RSPO1|SPOCK2|ARHGEF15|JPH4|C10ORF67|LRRC36|ADM2|PECAM1|GRIA1|AOC3|ZYG11A|KRT4|ANGPT4|LGI3|TEK|GKN2|CTHRC1|GSTM5|WNT3A|ANGPTL1|RASIP1|SIRPB1|ACADL|ACVRL1|EMCN|SPAAR|B3GNT3|STX11|GDF10|MEX3A|PGM2L1|EPAS1|SH3GL3|CES1|RS1|PRKG2|TFR2|ABCA8|TAMALIN|CLIC5|SFXN1|GJB2|LRRN3|AN",
      "KRD22|KL|SLC24A4|SLC19A3|BTNL9|NPR1|MCEMP1|RCC1|RASAL1|SASH1|ADRB2|SBSPON|GPA33|CCM2L|UBE2C|CAT|TOP2A|CRYAB|TGM1|INKA2|FOLR3|XDH|KLB|NMUR1|OVCH1|RAMP3|LDB2|FERMT1|CAV2|PTPRH|STRA6|KCNA4|CTXND1|SYNM|ADRB1|SPP1|PITX2|MYZAP|HIGD1B|SYT12|ETV4|ROBO4|TRHDE|ADGRF4|ALKAL2|SAPCD2|SEMA3G|CDC25C|BCHE|CNTN6|FCN3|CLDN18|SCUBE1|TEDC2|FOXF1|KIF20A|SFTPC|CST1|DACH",
      "1|UBE2T|IGSF10|PLA2G1B|FEZ1|PRKCE|CD36|CPB2|DUOX1|LTBP4|PDK4|MYCT1|PLA2G4F|ABCA12|MYBL2|S1PR1|IQGAP3|ARRB1|CGREF1|PKHD1L1|PITX1|THBS2|CALCRL|GPM6B|TMEM100|FGF10|PKNOX2|CILP2|ANLN|DLGAP5|TK1|SALL4|CAVIN2|CLEC1A|BIRC5|SPAG4|MMP12|ADCY8|PPP1R14D|TENT5B|GHR|PSAT1|PDLIM2|ERCC6L|KIF4A|TUBB1|GOLM1|EXO1|CDH5|SLC2A1|RXFP1|P2RY6|OTUD1|GPIHBP1|SULT1A1|PEBP4|C",
      "LDN5|PPP1R14B|WASF3|SRPK1|SH2D3C|CA9|PLK1|SEMA6A|DES|PHACTR1|HBA2|ALDH18A1|ERG|PALM2AKAP2|DEPDC1|KANK2|NHSL1|SLC14A1|ZBTB16|MGAT3|PAFAH1B3|HBB|PRAM1|SLC16A11|CCDC85A|CRTAC1|GPR17|STIL|ANGPTL7|MELK|SGO1|CDO1|LHFPL6|CDCA8|CDC6|HJURP|SYNJ2|KIF18B|MFAP4|CDC20|STARD9|MAPK4|C1QTNF7|ABI3BP|STEAP1|DPEP2|MASP1|EEF1A2|TMEM88|FGFBP2|PODXL2|TSPAN7|DAPK2|KDELR3",
      "|VIPR1|HMMR|FO681492.1|CYP4B1|TMPRSS4|DENND3|PTPRB|LPL|ONECUT2|ARHGAP31|CYYR1|ID4|NUF2|RASGRP4|PLEKHN1|DPP6|TPX2|NOVA2|HSPB6|FREM3|RRM2|VEPH1|KIF14|CHRM1|BUB1B|KIF2C|COLEC10|PPAT|PTPN5|LMO2|CBX7|ADRA1A|TMEM184A|CD5L|GINS2|RALGPS2|HNF4G|TBC1D2|MAMDC2|EFNA3|AFF3|CORO2B|CGNL1|TMEM177|SLCO1A2|IL3RA|NEK2|PTH1R|SLIT3|SULT1C4|RETN|HMGB3|ADAMTS14|AGBL1|ADH",
      "1B|LEPR|CCDC141|DEPDC1B|RMI2|ALDH2|TFAP2A|FUT9|SEMA6D|GINS1|BMX|ANKRD1|TPPP3|ASPM|SLITRK2|MARCKSL1|SPAG5|ASPA|CYP24A1|WIF1|SEC14L6|COL1A1|TBX3|GRIK4|CLIC3|E2F8|PALMD|GPBAR1|MMP13|GPT2|PAICS|STX1A|HSD17B6|SMAD9|FGR|NCAPH|CCNB2|SCN4B|GUCY1A2|FRMD3|CEP55|TIE1|GATA2|CCN4|METTL7A|CENPF|ECSCR|FRMD5|STARD13|INSYN1|ARHGEF39|ORC1|CELSR3|SLC35F2|PTTG1|ADAM8|",
      "FGD5|FAM110D|RBP2|ADAMTSL3|NRG1|ANOS1|AQP4|CENPA|SH3GL2|TNS2|CLEC14A|SOX17|C1QTNF2|ESAM|NDC80|NXPH3|IGSF9|CAVIN1|ADAMTSL4|NME1|GYPC|GLIPR2|CCNE1|GIMAP8|KIF17|ANO2|TNR|AGMAT|GRHL3|ADAMTS8|HEG1|CNTFR|BMP8A|ANGPT1|ADGRD1|CENPI|PEAR1|HOXB9|SNX22|C14ORF132|ZNF385B|CACNA2D2|EPHB2|SYN2|CYS1|CAMP|PCOLCE2|XAGE2|ACKR4|CFD|KCNN4|SLC46A2|SKA3|COX4I2|CCNB1|PI16",
      "|TTK|FAM189A1|AK1|PTPRM|MYO7A|RADIL|THSD1|PCDH15|FAT3|CKAP2L|ALPP|ACACB|RUNX2|ADAM12|KIF11|CHRM2|ASF1B|BRIP1|ZFP69B|BUB1|XRCC2|SPTBN2|CBLC|RHOJ|LIMCH1|CENPU|ITGA8|DNAJC22|EZH2|MMRN2|LAMP3|COL5A2|TGFBR3|VEGFD|C1QTNF6|HSPB8|CDH3|ANXA8L1|NOS1|RAPGEF4|POLQ|COL6A6|GTSE1|TROAP|MKI67|FGFR4|PDIA4|F10|BCL2L15|CCNA2|UHRF1|CHEK1|HTR3A|FHL5|AGRP|AVPR2\tCCNB1|KI",
      "F14|GTSE1|FAM83A|CCNA2|PLK1|CENPF|SLC2A1|TPX2|UBE2T|DEPDC1|BIRC5|RRM2|PTPN5|PRKCE|NEK2|ANLN|KIF20A|EXO1|DLGAP5\t-\tCCNB1|KIF14|FAM83A|GTSE1|CCNA2|PLK1|CENPF|SLC2A1|TPX2|UBE2T|DEPDC1|BIRC5|PTPN5|RRM2|PRKCE|NEK2|EXO1|GIMAP8|KIF20A|ANLN\tnone_linear\t0.25\tlambda.min\t13\t71\t26\t0.721126760563\t0.696713615023\t1065\t17.0794479004\t5|14|16|22|26|32|34|56|59|62|70|",
      "74|78|83|87|89|98|99|102|104|116|117|120|121|124|135|137|143|144|148|154|163|164|173|175|184|185|198|199|205|206|218|221|223|228|229|230|240|243|244|251|252|257|272|274|277|279|280|285|286|290|293|295|296|311|314|317|318|348|350|352\t94|32|96|104|117|108|2|15|100|59|134|132|15|40|28|124|64|68|138|34|4|130|114|6|106|15|66|50|42|59|8|122|72|78|126|76|",
      "136|102|82|24|37|140|84|80|120|128|21|54|37|10|89|112|50|15|89|86|28|117|56|72|72|28|98|92|50|46|44|21|142|110|62\t100|58|88|68|86|120|76|48|132|54|110|138|24|52|10|90|18|104|140|14|40|136|114|16|82|70|102|38|56|62|28|116|44|46|106|78|118|84|64|32|26|134|112|130|72|142|122|94|6|42|74|66|92|12|124|96|50|126|30|22|60|36|98|108|34|8|2|4|128|80|20"
    ),
    paste0(
      "3\t3\t19\t19\t8\t8\tCOL10A1|FABP4|PYCR1|SLC6A4|FHL1|UPK3B|RTKN2|EMP2|GREM1|SERTM1|TAL1|NECAB1|PTPN21|KIF26B|CRABP2|TCF21|PTPRQ|FAM83A|CALCOCO1|JAM2|ITLN2|LIMS2|CAV1|EFNA4|MMP11|TNNC1|EDNRB|PRX|COL11A1|INMT|STXBP6|GRK5|GPD1|EPAS1|ARHGAP6|ST8SIA6|GPIHBP1|RGCC|WWC2|ACTN2|CTHRC1|EFCC1|CD300LG|GYPE|TEK|SASH1|ACADL|FMO2|LDB2|KANK3|RASAL1|GPRIN1|FAM189A2|CA4|FA",
      "M107A|RAMP2|STRA6|C10ORF67|WNT3A|MYZAP|NCKAP5|BTNL9|SGCG|CLEC3B|SFXN1|LIN7A|PLAC9|THBS2|NPR1|GPM6A|ARHGEF26|MCEMP1|SPOCK2|AOC3|ADRB2|AGER|MGAT3|KCNT2|CLIC5|LGI3|RSPO1|CD36|GRIA1|IQSEC3|AMOTL1|KL|GKN2|FCN3|ETV4|SCUBE1|ANGPT4|GDF10|CILP2|MEX3A|NHSL1|ABCA8|ANKRD1|UBE2T|CTXND1|SOSTDC1|SBSPON|CAT|STX11|KLB|INKA2|TEDC2|SH3GL3|MDK|P2RY6|SPP1|ANGPTL1|ALKAL",
      "2|HMGB3|S1PR1|JPH4|CNTN6|TGM1|CLDN18|C14ORF132|PECAM1|DUOX1|SIRPB1|UBE2C|CAVIN2|B3GNT3|IGSF10|KRT4|PHACTR1|PRKCE|RASIP1|MYOC|CCN4|ARHGEF15|ASPA|SFTPC|ZYG11A|SLC19A3|STARD13|HSPA12B|RS1|SEMA6A|TAMALIN|CCM2L|ACVRL1|PSAT1|KANK2|CDH5|PRKG2|NMUR1|PITX2|SH3GL2|THBD|FO681492.1|PKNOX2|SAPCD2|DACH1|LRRC36|CDC25C|GINS2|SLIT2|PEAK1|PPP1R14B|AGBL1|CES1|TGFBR3|",
      "CGNL1|ROBO4|MYBL2|USHBP1|CRYAB|PTPRB|ERG|SECISBP2L|AHNAK|GPA33|PDLIM2|TMEM220|GSTM5|SPAG4|PGM2L1|KCNA4|LTBP4|GOLM1|SPAAR|ABCA12|FREM3|EMCN|KIF20A|TFR2|OTUD1|BIRC5|TOP2A|HIGD1B|SULT1A1|NUF2|CLDN5|IQGAP3|FEZ1|PEBP4|ANGPTL7|ADAM12|CHRM1|KIF4A|DLGAP5|ADM2|PDE5A|PLA2G1B|RAMP3|PLA2G4F|ANKRD22|ZBTB16|GJB2|FOLR3|ADRB1|HMMR|WASF3|PEAR1|ARHGAP31|HYAL1|HSD17B",
      "6|WIF1|TENT5B|CCDC141|RBP2|EXO1|COL1A1|NME1|RCC1|TK1|RAPGEF4|TACC1|GRIK4|VEPH1|CORO2B|ALDH18A1|LAMP3|CRTAC1|CDCA8|PALM2AKAP2|RXFP1|SPTBN1|NLN|ANO2|OVCH1|MYCT1|BCHE|SEMA5A|COL5A2|SULT1C4|EFNA3|FAP|BMX|LYVE1|TMEM88|AFF3|PTPRH|ANOS1|CYYR1|ACSS3|LEPR|SEC14L6|PPAT|CAVIN1|SLC5A9|TMEM100|CLEC14A|CENPI|CDO1|CDC20|HNF4G|DEPDC1B|XDH|FOXF1|DEPDC1|FGF10|SLIT3|",
      "SLC16A11|METTL7A|SLCO1A2|FGD5|AATK|TRHDE|SRPK1|IGSF9|HEG1|SEMA3G|RHOJ|SEMA6D|CYP4B1|NOVA2|CYP24A1|KIF18B|ATP10B|DENND3|RADIL|MELK|MARCO|DLC1|HJURP|PITX1|KIF2C|NPNT|CCNB1|SCN4B|CENPA|TMPRSS4|TOM1L2|STIL|STARD9|PTH1R|PTTG1|GCOM1|PTPN5|RETN|C13ORF46|CBLC|GPT2|MYO7B|CAV2|FAT3|CDC6|CPB2|SGO1|BMP8A|PAFAH1B3|SPARCL1|TPX2|PLK1|GPR17|AQP4|SLC51B|CLIC3|LRRN3",
      "|PAICS|DUOXA1|DAPK2|FANCA|TBX2|SCAI|NCAPH|ARRB1|ANKRD29|EZH2|GHR|VIPR1|ANLN|MMRN2|FGR|FXYD6|MTARC2|SLC2A1|ACKR4|ASF1B|TNS1|RRM2|ADAMTS8|SALL4|NETO1|MAMDC2|ABI3BP|LRP2BP|ADH1B|DPEP2|HHIP|KIF14|BUB1B|CBX7|CST1|MAPK4|LPL|ADRA1A|TIE1|GLIPR2|DPP6|PDZD2|PTPRM|LGI2|ERCC6L|HSPB6|ESAM|SH2D3C|CENPF|E2F8|SNX22|CCNB2|FERMT1|EPHA10|SPC24|PREX2|CA9|GATA6|TSPAN7|",
      "PRSS35|CDH19|RECQL4|ORC1|IHH|SULF1|CALCRL|SPAG5|TNFRSF18|EEF1A2|NEK2|CEP55|PDK4|RASGRP4|ASPM|MMP13|CENPU|GINS1|COL3A1|HBA2|COL6A6|LOXHD1|LGR4|PCDH15|OCIAD2|FAM111B|FGFR4|PALMD|SYT15|TMEM177|PDIA4|TBX4|ADCY8|CHRM2|HSPB8|AVPR2|TPPP3|SLC2A5|C1QTNF7|PI16|SLC35F2|TFAP2A|CKAP2L|COX4I2|ARHGEF39|SYNJ2|UHRF1|KDELR3|FUT2|PKMYT1|CDKN3|KIF17|TRIM71|SLC24A4|FRM",
      "D3|SSTR1|EPN3|FGFBP2|SKA3|XRCC2|TGFBR2|PLEKHN1|SLC39A8|VEGFD|ITGA8|TNS2|GIMAP8|DES|SPRED3|P4HA3|PLLP|SYNM|FHL2|DNASE1L3|LYPD1|FOXP3|CD5L|ALDH2|MASP1|DNAJC22|ZWINT|AK1|TROAP|CDT1|STARD8|SLC46A2|LRRK2|XAGE2|ITGA11|ABCA3|NXF3|COL5A1|PRAM1|BUB1|UTRN|ZNF385B|RBP4|ANGPT1|ADAMTS14|NEBL|CCDC85A|RGS17|CYBRD1|IL3RA|SOX7|SLC14A1|AGRP|STEAP1\tKIF14|CCNB1|FAM83A",
      "|ANLN|TFAP2A|CDH19|CENPF|PRKCE|PLK1|CDKN3|IQGAP3|CKAP2L|DLGAP5|TPX2|PECAM1|TRHDE|KIF20A|EXO1|WIF1|PDE5A\t-\tKIF14|FAM83A|CCNB1|ANLN|PRKCE|TFAP2A|CENPF|PLK1|CDKN3|CDH19|TPX2|DLGAP5|IQGAP3|EXO1|CKAP2L|KIF20A|PECAM1|WIF1|TRHDE|RRM2\tnone_linear\t0.5\tlambda.min\t11\t70\t25\t0.768472906404\t0.69802955665\t1015\t20.8687674229\t10|15|24|25|28|30|39|44|50|51|55|57|60|",
      "67|71|72|76|85|86|88|91|100|107|108|113|136|139|140|149|152|155|160|167|168|176|182|183|186|188|189|194|197|202|209|217|220|224|226|236|237|253|256|262|269|270|275|276|289|302|303|304|307|308|310|320|323|330|331|337|342\t106|36|34|120|104|122|38|70|102|16|49|29|8|114|88|81|118|29|134|110|112|138|124|64|8|90|131|100|61|19|96|22|93|67|126|19|131|26|81",
      "|8|108|32|14|128|45|140|74|53|49|45|84|53|61|2|4|12|86|93|116|78|56|72|136|98|24|67|76|42|58|40\t114|30|2|66|94|76|60|28|120|14|46|34|10|74|110|134|130|44|136|100|70|138|124|98|18|116|122|104|86|12|102|50|118|36|82|22|108|48|92|20|126|88|4|128|16|140|72|64|90|58|80|84|106|6|78|26|42|56|112|38|40|32|132|96|24|8|52|54|62|68"
    ),
    paste0(
      "3\t4\t18\t18\t6\t6\tFABP4|FHL1|PYCR1|SLC6A4|PLAC9|FAM83A|AGER|SERTM1|RTKN2|LIMS2|TAL1|RGCC|C10ORF67|EMP2|UPK3B|COL10A1|MMP11|TCF21|ARHGAP6|TNNC1|PTPRQ|GREM1|GPRIN1|ACTN2|FMO2|INMT|PTPN21|STXBP6|CD300LG|ITLN2|EFNA4|KANK3|JAM2|GPM6A|WNT3A|FAM107A|RAMP2|KIF26B|CLIC5|ST8SIA6|CAV1|SGCG|CRABP2|PITX2|SH3GL3|IQSEC3|NECAB1|GYPE|EFCC1|RSPO1|CCM2L|SPOCK2|CES1|NCKAP",
      "5|SBSPON|GPD1|SFXN1|FAM189A2|MEX3A|EDNRB|STX11|MDK|TEK|KRT4|KL|AOC3|GRK5|NPR1|MYOC|INKA2|ETV4|JPH4|ANGPTL1|ANGPT4|ABCA8|PRX|MCEMP1|WWC2|ECRG4|CLEC3B|IGSF10|CA4|CDC25C|UBE2C|SCUBE1|RASAL1|KLB|ACADL|MGAT3|LIN7A|KCNT2|CAT|ARHGEF26|TAMALIN|IQGAP3|PECAM1|ADRB2|GDF10|KIF4A|ZBTB16|LDB2|TOP2A|BTNL9|GRIA1|COL11A1|ALKAL2|TPPP3|CTHRC1|KIF20A|SIRPB1|ARHGEF15|T",
      "EDC2|TK1|BIRC5|CNTN6|RASIP1|OTUD1|SOSTDC1|SPAG4|SASH1|SPAAR|ADM2|LGI3|UBE2T|MYBL2|SAPCD2|GJB2|CAVIN2|THBS2|HSPA12B|RAMP3|ADRB1|EPAS1|TGM1|ERCC6L|LRRC36|THBD|B3GNT3|SGO1|SPP1|GPIHBP1|C14ORF132|SLC19A3|NMUR1|MAMDC2|STRA6|SYNJ2|ACVRL1|DEPDC1B|HJURP|RS1|PHACTR1|GKN2|FCN3|NUF2|ZYG11A|SFTPC|GSTM5|GINS2|SRPK1|CTXND1|EXO1|USHBP1|CD36|S1PR1|CLDN18|DLGAP5|CO",
      "RO2B|DPEP2|FGR|KIF17|PEBP4|HSD17B6|HMMR|DUOX1|PTPRH|TMEM88|FGF10|KIF2C|KIF18B|PRKCE|CDCA8|ASPA|CCNE1|STIL|TRHDE|GPT2|GOLM1|ALDH18A1|MYZAP|SPAG5|METTL7A|SULT1A1|DEPDC1|HIGD1B|TFR2|RRM2|DPP6|CCDC141|CBX7|WIF1|LPL|PLK1|XDH|GLIPR2|TPX2|KCNA4|FOLR3|TENT5B|CDC20|CYP24A1|FO681492.1|HTR3C|SLIT2|EMCN|ANOS1|CYP4B1|FREM3|CENPA|ANKRD22|CCNB2|CENPI|VEPH1|SCN4B|",
      "BUB1B|PPP1R14B|PSAT1|PAICS|PALMD|DACH1|RADIL|MELK|ATP10B|ANLN|CILP2|BCHE|LRRN3|GPA33|NCAPH|TMEM100|ROBO4|ERG|CDC6|PGM2L1|CDO1|HMGB3|PKNOX2|PDLIM2|KIF14|MARCO|CKAP2L|RCC1|E2F8|EZH2|ASPM|EEF1A2|FERMT1|PTPRB|ABI3BP|ANGPTL7|PLA2G4F|DES|UHRF1|SLC16A11|GRIK4|P2RY6|NHSL1|ADCY8|NDC80|CYYR1|PITX1|TMEM177|FAT3|CST1|CCDC85A|OVCH1|FGD5|TGFBR3|ABCA12|PLA2G1B|CE",
      "P55|CCNB1|CAV2|SEC14L6|CCN4|SEC14L3|BMX|CD5L|HBA2|STX1A|SLC11A1|AFF3|FEZ1|ADH1B|ARHGAP31|ADGRF4|ARRB1|HSPB8|PRKG2|HSPB6|NPNT|DAPK2|SH3GL2|CDH5|NCAPG|NEK2|SLC35F2|TMPRSS4|MS4A15|PI16|PPAT|SKA3|LAMP3|MYCT1|ANKRD1|CENPF|AGBL1|LRP2BP|TSPAN7|CGNL1|ADAMTS8|NOVA2|SEMA3G|COL1A1|CRTAC1|ADRA1A|SLIT3|WASF3|LTBP4|IGSF9|SEMA6A|CBLC|SECISBP2L|AQP4|CHRM1|MFAP4|OR",
      "C1|FHL2|SLC2A1|PALM2AKAP2|MKI67|OCIAD2|C1QTNF7|ASF1B|CAMP|STARD9|KIF11|CRYAB|FANCA|ITGA8|DENND3|STARD13|BUB1|CLDN5|GHR|SH2D3C|EFNA3|GTSE1|RETN|TROAP|PRAM1|SULT1C4|CGREF1|RASGRP4|BRIP1|CLIC3|EPHA10|RBP2|PLEKHN1|SPC24|DLC1|RXFP1|REEP1|ZFP69B|STEAP1|AHNAK|MMP1|NME1|COL5A2|FOXF1|SLC39A8|CENPU|SYT15|PDZD2|SNX22|TACC1|KHDRBS2|SLCO1A2|AARD|RAPGEF4|CPB2|PI",
      "MREG|SESN1|AURKB|PCDH15|LMO2|ZWINT|PAFAH1B3|FGFBP2|PKMYT1|FRMD3|CCNA2|AGRP|PGM5|ARHGEF39|SFTPA1|CELSR3|NEIL3|MMP13|CAVIN1|CAB39L|XRCC2|PDK4|SEMA6D|TBX4|PDE8B|HELLS|AMOTL1|TFAP2A|CLEC14A|SEMA5A|CDC45|TTK|FUT2|PEAR1|TOM1L2|CDCA3|HBB|SLC14A1|FAM83D|TNFRSF21|CHEK1|AVPR2|CDKN3|GIMAP8|KIF23|ANO2|AK1|MMP12|PCLAF|FAM111B|RGS17|LGR4|CALCRL|TNS2|TNXB|ID4|MAR",
      "CKSL1|TNS1|GPBAR1|PTTG1|RMI2|PTH1R|PHKA1|KDELR3|RXRG|SLC24A4|ZNF385B|ESCO2|FAM110D|RECQL4|SUSD2|CD52|CFD|KNL1|LRRK2|SALL4|FOXM1|ADAMTS14|CLSPN|BMP8A|HNF4G|GRHL3|CDCA5|DUOXA1|GINS1|OSCAR|ITGA11|ADAM12|C1QTNF6|SFTPA2|ESAM|ADAMTSL4|SHCBP1|TRIM71|VIPR1|MTARC2|VEGFD|LMNB1|SYT12|KCNN4|SPN|SLC5A9|SCARA5|SPARCL1|XAGE2|HROB|CHRM2|LEPR|COL6A6\tCCNB1|KIF14|FAM",
      "83A|GTSE1|UBE2T|KIF20A|CCNA2|DLGAP5|NEK2|HSPB8|CDKN3|EXO1|PLK1|CENPF|TFAP2A|CKAP2L|HJURP|ASPM|DEPDC1|CBX7\t-\tCCNB1|KIF14|FAM83A|GTSE1|UBE2T|CCNA2|DLGAP5|KIF20A|NEK2|CDKN3|HSPB8|EXO1|PLK1|TRHDE|CENPF|TFAP2A|DEPDC1|HJURP|ASPM|CKAP2L\tnone_linear\t0.5\tlambda.min\t12\t70\t25\t0.703544575725\t0.704081632653\t931\t20.6971301406\t1|3|7|17|27|31|37|38|45|48|52|54|61|",
      "77|92|101|103|105|106|111|123|126|129|130|132|133|142|146|147|151|156|161|165|169|170|174|181|187|190|191|192|195|196|208|211|212|214|231|233|235|245|246|250|258|268|287|288|291|297|299|306|309|312|313|332|333|336|338|339|340\t124|20|138|36|62|16|14|44|54|80|26|10|76|5|118|122|78|130|105|66|108|42|62|52|56|62|12|92|120|105|100|112|102|39|47|128|39|9",
      "0|58|126|47|8|110|30|98|22|34|50|132|116|94|134|2|82|96|73|86|32|18|26|73|69|26|136|88|5|84|140|114|69\t106|22|116|14|32|50|112|48|20|8|30|68|36|12|132|96|54|122|98|52|88|58|4|34|28|90|24|94|124|130|120|86|104|82|74|114|60|138|80|76|2|40|70|46|78|26|42|64|136|56|134|118|126|84|66|108|92|72|10|18|38|6|16|102|110|44|62|140|128|100"
    ),
    paste0(
      "3\t5\t15\t15\t10\t10\tPYCR1|FABP4|FHL1|SLC6A4|RTKN2|MMP11|RGCC|COL10A1|FAM83A|CD300LG|LIMS2|ST8SIA6|EMP2|THBS2|EFNA4|NECAB1|UPK3B|KIF26B|SERTM1|GREM1|TCF21|RAMP2|GPRIN1|CAV1|FAM107A|HSD17B6|ADRB2|ITLN2|KL|STXBP6|TNNC1|CTHRC1|TEDC2|NCKAP5|COL11A1|TAL1|SLC19A3|CA4|SGCG|ACTN2|JPH4|ALDH18A1|ACADL|CRABP2|CTXND1|GRIA1|KLB|LGI3|INMT|SAPCD2|FMO2|STX11|JAM2|PECAM",
      "1|CNTN6|LRRC36|ARHGAP6|SOSTDC1|CLIC5|ACVRL1|PRX|EDNRB|C10ORF67|ETV4|PTPN21|SFTPC|SFXN1|KANK3|IQGAP3|GPM6A|UBE2C|MYBL2|KIF4A|SPOCK2|TEK|SIRPB1|CAT|NMUR1|WNT3A|LIN7A|GYPE|AGER|TOP2A|ALKAL2|SASH1|PTPRQ|DPEP2|CLEC3B|KCNT2|FGR|BTNL9|IGSF9|TAMALIN|S1PR1|MEX3A|CDCA8|STRA6|KIF20A|CAVIN2|AFF3|RSPO1|ABCA8|GJB2|GPT2|SPAG4|IQSEC3|KRT4|PLK1|EPAS1|LDB2|CYP24A1|C",
      "DC20|EEF1A2|ANGPT4|MDK|HSPA12B|AOC3|PLAC9|PHACTR1|ADM2|IGSF10|TPX2|E2F8|UHRF1|MYOC|SNX22|CDC25C|FAM189A2|IL11RA|GRK5|PEBP4|EFNA3|GPD1|CCDC141|RS1|WIF1|CLDN18|EFCC1|FCN3|SEC14L6|WWC2|ERCC6L|ARHGEF26|TGM1|GDF10|GKN2|BIRC5|THBD|PTPRH|MCEMP1|UBE2T|RCC1|KIF2C|ABCA12|SPP1|PITX1|LPL|B3GNT3|SLC16A11|SLC35F2|CENPF|NUF2|SBSPON|GOLM1|CENPI|PRKCE|CES1|INKA2|CC",
      "M2L|RASAL1|SULF1|SEMA3G|EXO1|SH3GL3|RRM2|ORC1|MYZAP|BUB1B|CD52|HJURP|ADRB1|NCAPH|WASF3|DEPDC1|COL1A1|VEPH1|KIF14|SPN|ABI3BP|MELK|DAPK2|ATP10B|CDC6|USHBP1|KIF18B|TK1|TMPRSS4|TFR2|STIL|PLA2G4F|DLGAP5|DUOX1|CELSR3|ANGPTL1|HIGD1B|OTUD1|NPR1|CEP55|ASPA|CYP4B1|RAMP3|ASPM|COL5A2|MKI67|PITX2|ZYG11A|SCUBE1|PTPRB|CPB2|CBLC|ZNF385B|CD36|EMCN|ARHGAP31|ANLN|HEL",
      "LS|TPPP3|PCDH15|CST1|HMGB3|LAMP3|TENT5B|PPP1R14B|SPAG5|ARHGEF15|RECQL4|FOLR3|MGAT3|ZBTB16|SPAAR|PKMYT1|PSAT1|PDE8B|NEK2|F11|SH2D3C|PRKCQ|TACC1|PGM2L1|KIF11|LRRN3|FREM3|TMEM100|SGO1|CAV2|ADRA1A|CILP2|VEGFD|ITGA11|GTSE1|SHCBP1|TMEM88|RASIP1|FO681492.1|PLA2G1B|TROAP|CENPA|P3H4|FERMT1|FANCA|GPIHBP1|XDH|SLCO1A2|GINS2|CCNB2|SH3GL2|SYNJ2|HMMR|SRPK1|GLIPR2",
      "|SPC24|METTL7A|C1QTNF6|NPNT|AURKB|ADH1B|CCDC85A|ANOS1|PKNOX2|CDO1|COL6A6|DLC1|NHSL1|ASF1B|NOVA2|MARCKSL1|CYP1A2|CBX7|MAMDC2|CDCA3|CCN4|SLIT2|PALM2AKAP2|CDT1|AQP4|FOXF1|BRIP1|CHEK1|FOXM1|GPA33|TFAP2A|PRAM1|DACH1|SCAI|DEPDC1B|MCM10|SULT1A1|CD5L|CHRM1|RXFP1|HBA2|NDC80|CDH5|CHAF1B|ESAM|SLC2A1|SECISBP2L|CLSPN|FHL2|COL5A1|CGNL1|ADCY8|BCHE|ANKRD1|SCN4B|AD",
      "AM12|CKAP2L|CCNA2|EPN3|ERG|ZWINT|FAM83D|PAICS|TTK|PALMD|PRKG2|MS4A7|TRPV2|BMX|LRP2BP|EZH2|CCNB1|SFTPD|ADAMTS14|ADAMTS8|SULT1C4|BMP8A|DNAJC22|MCM4|CACNB4|GSTM5|GIMAP8|COL3A1|CRYAB|AGBL1|RHBDL1|TRHDE|CENPU|ANGPTL7|CA9|PHKA1|ANKRD22|KDELR3|CALCRL|FGD5|PCDH9|RBP2|KCNA4|DPP6|SKA3|ARHGEF39|PPP1R14D|LEPR|THSD1|CYYR1|HBB|NEIL3|STARD8|STARD13|ROBO4|LTBP4|RA",
      "SGRP4|GRIK4|RXRG|FGF2|ESPL1|MYCT1|SLC14A1|FEZ1|SLC24A4|AK1|AMOTL1|SEMA6A|TMEM184A|ANKRD29|GINS1|FAM111B|PTTG1|NME1|ADGRF4|CYP27A1|HEG1|MYEOV|HHIP|P2RY6|FRMD3|S1PR4|MXRA5|NECTIN4|AK4|DENND3|KIF23|CRTAC1|RAPGEF4|CLDN5|ANGPT1|IL3RA|SEC14L3|TGFBR3|CLEC1A|SYT15|GHR|XAGE2|STARD9|DNAJC12|HROB|TRIM71|PAFAH1B3|NCAPG|EPHB2|IQANK1|ITGA8|C14ORF132|BUB1|KIFC1|P",
      "IMREG|ARRB1|HSPB8|FGFBP2|ORC6|TNFRSF21|LYPD1|AURKA|CDCA5|TUBB1|RADIL|CACNA2D2|PLPP2|C1QTNF7|PTCRA|STEAP1|PLEKHN1|SLC39A8|MS4A15|OCIAD2|CCNE1|SPTBN2|KIF17|ACOXL|GPC3|DES|MFAP4|CLEC14A|POLQ|BMPER|XRCC2|FBXO32|PPAT|AHNAK|RMI2|OVCH1|SOX4|VIPR1|MMP13|CDC45|TSPAN7|HBA1|SLCO5A1|CGREF1|FUT2|HTR3A|NLRC4|LRRK2|SCN7A|DNASE2B|SPTBN1|ITPKA|ECSCR|ECRG4|RAD54L\tKI",
      "F14|PRKCE|CCNB1|GTSE1|CCNA2|CENPF|PLK1|NEK2|FAM83A|KIF20A|KIF11|RRM2|SH2D3C|CBX7|TPX2|CEP55|EXO1|SPOCK2|ANLN|PIMREG\t-\tKIF14|PRKCE|CCNB1|CCNA2|GTSE1|CENPF|FAM83A|PLK1|NEK2|KIF11|KIF20A|TPX2|RRM2|TRHDE|SH2D3C|CEP55|CBX7|EXO1|ANLN|SPOCK2\tnone_nonlinear\t0.25\tlambda.min\t13\t70\t25\t0.589139344262\t0.551741803279\t976\t21.5229934411\t9|12|18|19|20|23|29|33|36|4",
      "1|42|46|47|53|63|64|68|69|75|79|90|95|96|109|110|112|114|115|118|119|127|134|141|150|153|158|180|200|204|210|213|215|219|225|227|232|239|242|247|248|249|255|259|260|264|266|267|278|282|298|300|301|305|316|321|325|327|334|344|346\t69|87|122|92|20|24|65|34|78|69|40|132|55|28|55|65|102|134|118|84|16|114|112|7|108|96|11|90|52|130|58|44|60|120|40|124|7|9",
      "8|94|30|106|48|100|3|3|140|127|104|136|116|24|62|110|87|18|24|36|127|80|76|82|138|14|48|74|40|48|11|32|72\t48|88|118|92|22|84|50|10|58|90|4|112|56|70|74|68|132|138|140|120|36|124|98|34|100|104|54|94|44|130|62|86|60|134|46|78|26|96|110|42|80|64|102|6|8|128|122|82|136|106|24|40|108|114|18|66|12|28|76|32|116|126|2|20|16|30|14|38|52|72"
    ),
    paste0(
      "4\t1\t19\t19\t7\t7\tTAL1|FHL1|PYCR1|FABP4|KLB|FAM83A|GPM6A|EMP2|LIMS2|RGCC|COL10A1|RTKN2|SLC6A4|AGER|SERTM1|FAM189A2|LIN7A|ANGPTL1|STX11|UPK3B|TCF21|GREM1|TNNC1|NPR1|INMT|NECAB1|MMP11|PTPN21|SGCG|CAV1|CRABP2|SCUBE1|PTPRQ|KL|STXBP6|PLAC9|KANK3|ACTN2|GYPE|ARHGAP6|CLIC5|FMO2|EFCC1|JAM2|SPOCK2|AOC3|SH3GL3|ITLN2|GRK5|CD36|CAT|FAM107A|EDNRB|IQSEC3|WWC2|EFNA4|P",
      "HACTR1|SASH1|EPAS1|MDK|KCNT2|PRX|RSPO1|TNS2|STARD9|STEAP1|TEK|LRRC36|GPIHBP1|B3GNT3|PECAM1|CD300LG|ST8SIA6|PITX1|LDB2|TAMALIN|ZBTB16|NCKAP5|FAM83D|RAMP2|CALCOCO1|SPP1|JPH4|CCDC141|KIF26B|UBE2T|ADM2|RASIP1|SAPCD2|ADRB2|ACADL|CAVIN2|MCEMP1|ETV4|TOP2A|CLEC3B|LGI3|SLIT2|ZNF385B|EPHA10|FGR|SLC16A11|C10ORF67|MYZAP|PSAT1|ANGPTL7|DENND3|ARHGEF26|CTHRC1|CA4",
      "|PKNOX2|PEBP4|S1PR1|THBS2|FEZ1|STIL|SOSTDC1|HSD17B6|INKA2|STRA6|SH3GL2|THBD|COL11A1|DACH1|OTUD1|CYP24A1|WNT3A|DUOX1|SFXN1|RS1|HSPA12B|RASAL1|CTXND1|SPAAR|ARHGAP31|GDF10|PPAT|BTNL9|MEX3A|SYNPO|SPAG4|ABCA12|DAPK2|PITX2|RADIL|IGSF10|ARHGEF15|ACVRL1|SLC19A3|ABCA8|GINS2|NEK2|GOLM1|NHSL1|PTPRH|MGAT3|CNTN6|ERG|PRKG2|PLA2G1B|UBE2C|BIRC5|FOLR3|CDC25C|GPD1|G",
      "RIA1|TEDC2|DEPDC1|EXO1|MYBL2|FO681492.1|ZYG11A|SBSPON|XDH|DEPDC1B|GSTM5|ALKAL2|GKN2|SULT1A1|RASGRP4|GRIK4|CCM2L|GPRIN1|ADRB1|KRT4|SEMA6A|TGM1|PLA2G4F|NUF2|FGFBP2|PDLIM2|HJURP|FCN3|MYOC|E2F8|TOM1L2|MAMDC2|ROBO4|KIF4A|IQGAP3|MELK|CDH5|CGNL1|CDCA8|ADRA1A|ASPA|ESAM|PDK1|FGF10|LAMP3|ERCC6L|CES1|ANO2|HIGD1B|NPNT|HMMR|LRRN3|SIRPB1|TRIM58|MAD2L1|CDC20|PRAM",
      "1|HSPB8|DLGAP5|BCHE|PLK1|GPR17|SLIT3|USHBP1|RBP2|PRKCE|SFTPC|ASPM|DLC1|FERMT1|RXFP1|PGM2L1|UHRF1|ANLN|PTH1R|DPEP2|HBA2|TPX2|PALM2AKAP2|SLC11A1|GINS1|GFOD1|SLC24A4|CENPU|ANGPT4|NMUR1|IGSF9|CDH19|HMGB3|KIF2C|CDC6|TACC1|CYP4B1|AK1|ATP10B|TFR2|CLEC1A|SRPK1|RAPGEF4|AGBL1|TNS1|TENT5B|LRRK2|CCNE1|CA9|CKAP2L|VEPH1|CILP2|TMEM88|CAV2|LTBP4|GJB2|PTPRB|WIF1|RA",
      "LGPS2|TFAP2A|TMEM182|SYT15|BUB1B|KIF14|LYVE1|RAMP3|CCNB2|SLC51B|DPP6|NOVA2|EMCN|CLIC3|KCNA4|RRM2|ADGRF4|FGD5|PAICS|RCC1|ADARB1|CENPA|ARRB1|ACSS3|P2RY6|MFAP4|CCNB1|MYCT1|HTR3C|ORC1|KIF18B|PPP1R14B|SGO1|KIF20A|BUB1|ADAMTSL4|FREM3|LOXHD1|CLDN18|TRHDE|HBB|STARD13|CENPF|CYP27A1|CENPI|CORO2B|LPL|SFTPA1|WASF3|CHEK1|MYO7B|MARCO|ALDH18A1|ACACB|CBX7|TGFBR3|R",
      "ETN|SLC2A1|SLCO1A2|SEMA6D|NDC80|SULT1C4|PDK4|TMEM100|AMOTL1|ABCA3|COL1A1|RNF182|SH2D3C|TMPRSS4|ADAMTS8|CPB2|ARHGEF39|TUBB1|DUOXA1|POLQ|CCNA2|EEF1A2|C14ORF132|KIF17|SCN4B|CDO1|LRP2BP|MMP12|PDE8B|CRYAB|RXRG|PLPP2|TK1|FAT3|SECISBP2L|CCDC85A|SEMA3G|CRTAC1|ANKRD22|HEG1|ADCY8|TBX4|SYNJ2|ECT2|GPBAR1|AFF3|OVCH1|TROAP|CEP55|AGRP|CYYR1|CAVIN1|GPT2|TRPM8|METT",
      "L7A|BRIP1|CST1|CLDN5|CCN4|GTSE1|SEC14L6|AHNAK|FOXF1|C1ORF112|NCAPH|FHL5|NCAPG|SNX22|FXYD6|NOTCH4|SPAG5|PRDX4|STX1A|LIMCH1|PCDH9|SKA3|AATK|GPA33|CYP1A2|PREX2|SPARCL1|TCEAL2|C1QTNF7|TNXB|NEIL3|TMEM177|PEAR1|KIF11|C13ORF46|SHROOM4|SLC5A9|DES|ABI3BP|XAGE2|CELSR3|NHS|CLEC14A|CBLC|GHR|CGREF1|CDH3|KDELR3|PLEKHN1|HSPB6|ADH1B|ANGPT1|FANCA|ASF1B|ADAM12|MASP1",
      "|RMI2|PDIA4|AGMAT|PHKA1|CHRM1|BMX|CDC45|MKI67|MS4A15|NDST1|CHAF1B|FHL2|FUT2|MYEOV|PCDH15|ESCO2|ITGA8|AQP4|DCC|SLC46A2|NME1|SYN2|PALMD|CDCA3|GPC3|CD5L|COL5A2|AURKA|OSCAR|CALCRL|OCIAD2|MCM10|WFS1|MAPK4|MTARC2|NOS1|ANKRD1|F11|FRMD3|HYAL1|GCOM1|SLC39A8|CDKN3|AURKB|SPTBN1|FAM111B|LYPD1|SELENBP1|CFD|XRCC2|SUSD2|CDCA5|GIMAP8|EFNA3|PAFAH1B3\tKIF14|GTSE1|CCN",
      "B1|CCNA2|CENPF|DLGAP5|TFAP2A|KIF20A|FAM83A|NEK2|CDKN3|HJURP|CKAP2L|PLK1|EXO1|CEP55|RRM2|PRKCE|ANLN|SKA3\tKIF14|GTSE1|CCNB1|CENPF|TFAP2A\tKIF14|GTSE1|CCNB1|CCNA2|CENPF|FAM83A|DLGAP5|TFAP2A|CDKN3|KIF20A|NEK2|HJURP|PLK1|CEP55|CKAP2L|KIF11|EXO1|PRKCE|ANLN|RRM2\tnone_nonlinear\t1.0\tlambda.min\t10\t71\t26\t0.711849192101\t0.73473967684\t1114\t14.7620642502\t2|3|12|1",
      "8|24|27|30|31|33|38|48|50|51|52|56|64|65|67|68|70|72|83|91|94|96|106|110|113|114|116|121|142|143|144|146|154|155|159|161|170|180|184|185|187|192|194|200|204|206|207|219|233|245|253|257|262|269|275|287|290|291|298|302|307|314|319|322|324|328|333|340\t142|4|87|140|78|53|113|11|8|70|98|124|2|6|17|58|134|120|108|128|87|42|126|62|106|122|100|29|22|32|37|",
      "17|75|56|94|29|116|48|104|67|11|84|130|92|67|102|96|90|24|37|110|132|136|82|75|45|14|26|72|62|40|50|118|53|80|45|20|113|138|34|62\t136|24|90|132|8|34|72|52|6|80|64|130|12|44|30|50|70|84|124|68|122|60|78|126|98|116|92|36|76|38|10|54|16|82|108|42|120|40|102|100|20|62|96|140|14|114|56|110|18|26|94|134|138|86|106|112|48|74|66|46|104|4|128|32|2|28|22|88|",
      "142|58|118"
    ),
    paste0(
      "4\t2\t16\t16\t8\t8\tPYCR1|FHL1|FABP4|RTKN2|KIF26B|EMP2|EFNA4|GPRIN1|SLC6A4|CD300LG|ACTN2|LIMS2|UPK3B|FAM83A|SERTM1|TCF21|ST8SIA6|RGCC|COL10A1|JAM2|WWC2|CAV1|TAL1|ARHGAP6|FMO2|INMT|TNNC1|SGCG|FAM107A|PTPN21|MMP11|NCKAP5|STXBP6|SFXN1|GREM1|NECAB1|PLAC9|PTPRQ|RAMP2|ADRB2|CLIC5|WNT3A|KANK3|C10ORF67|CRABP2|STX11|MDK|RSPO1|PRX|EDNRB|GRIA1|MYOC|KL|COL11A1|UBE2C",
      "|KCNT2|ITLN2|CLEC3B|ARHGEF26|GYPE|ACADL|CTHRC1|GRK5|PECAM1|EFCC1|JPH4|AOC3|SASH1|SPOCK2|BTNL9|FAM189A2|IQSEC3|MEX3A|SBSPON|NMUR1|GPM6A|CES1|ABCA8|ALDH18A1|LIN7A|GDF10|TEK|SOSTDC1|CA4|CAVIN2|CAT|SH3GL3|TEDC2|RASAL1|IGSF10|LDB2|KRT4|ETV4|AGER|TOP2A|ANGPTL1|THBS2|SAPCD2|ADM2|CNTN6|MYBL2|SIRPB1|LRRC36|HSPA12B|GOLM1|UBE2T|ALKAL2|EPAS1|KLB|STRA6|ARHGEF15",
      "|TAMALIN|THBD|CCM2L|ACVRL1|SLC19A3|GJB2|LGI3|ADRB1|S1PR1|IQGAP3|PHACTR1|KIF20A|ANGPT4|KIF4A|NPR1|SCUBE1|GPD1|EMCN|USHBP1|CDC25C|CTXND1|SFTPC|MGAT3|RASIP1|RS1|BIRC5|PRKCE|GPT2|HSD17B6|MYZAP|AFF3|ZYG11A|DUOX1|NUF2|INKA2|KCNA4|CLDN18|TK1|CDCA8|MCEMP1|SPAG4|PPP1R14B|DLGAP5|PGM2L1|CDC20|TGM1|SLIT2|DPEP2|PITX2|TFR2|PLK1|ZBTB16|HMGB3|FGR|EXO1|RAMP3|FOLR3|",
      "CD36|NHSL1|OTUD1|ERCC6L|PSAT1|TENT5B|TPX2|GINS2|WASF3|B3GNT3|ANKRD22|PTPRH|METTL7A|EEF1A2|HJURP|HIGD1B|GPA33|SPP1|CILP2|SPAAR|RCC1|LTBP4|MAMDC2|SULT1A1|SGO1|RRM2|HMMR|ASPA|SYNJ2|GKN2|CENPF|BCHE|ABI3BP|KIF2C|SRPK1|TMEM88|SLC2A1|ADCY8|KIF18B|KIF14|DPP6|GPIHBP1|DEPDC1B|CBLC|FREM3|PRKG2|DES|CDC6|ROBO4|ATP10B|ASPM|XDH|FCN3|GSTM5|PTPRB|CYP24A1|CDO1|CAV2|",
      "CCDC141|FERMT1|ERG|TMPRSS4|TPPP3|VEPH1|FO681492.1|DACH1|DEPDC1|MELK|SPAG5|ANOS1|SEMA3G|LRRN3|BUB1B|UHRF1|PKNOX2|SLC16A11|SLC35F2|CDH5|CEP55|CCNB1|NCAPH|FRMD3|MKI67|CRYAB|FHL2|CCNB2|PALMD|PEBP4|LEPR|C14ORF132|STIL|ANLN|PDLIM2|WIF1|CENPI|EFNA3|TGFBR3|FOXF1|FEZ1|EZH2|SCN4B|CENPA|ORC1|CCN4|PLA2G4F|KIF17|DAPK2|P2RY6|SULT1C4|CBX7|FGD5|SH2D3C|LPL|MYCT1|AR",
      "RB1|ARHGAP31|GLIPR2|PLA2G1B|STARD13|TRHDE|SEMA6D|IGSF9|PAICS|E2F8|ASF1B|ADAM12|KIF11|COL5A2|NEK2|AGBL1|CGNL1|FANCA|SEC14L6|STARD9|SEMA6A|ADRA1A|CST1|CYYR1|ABCA12|GPR17|PPAT|CRTAC1|SH3GL2|GHR|PITX1|RXFP1|SLCO5A1|PTTG1|ANGPTL7|FGF10|RBP2|PALM2AKAP2|EPHA10|BMX|TSPAN7|PCDH15|LRP2BP|NOVA2|NME1|COL1A1|TACC1|HSPB6|DENND3|TNFRSF21|NPNT|PHKA1|OVCH1|ZNF385B|",
      "LAMP3|ZWINT|SNX22|AURKB|GRIK4|CALCRL|CD5L|GIMAP8|GPM6B|CLDN5|ITGA8|MFAP4|PDZD2|ANGPT1|SECISBP2L|SPC24|PRAM1|CLIC3|FGFBP2|TMEM100|LGR4|CHRM1|PEAR1|ADAMTS8|MARCKSL1|PI16|PAFAH1B3|PPP1R14D|HELLS|CKAP2L|ADH1B|AK1|AHNAK|SLCO1A2|SLIT3|TROAP|PDK4|BUB1|IL3RA|HBA2|ARHGEF39|RAPGEF4|NDC80|GTSE1|CYP4B1|LYPD1|HBB|CORO2B|ADGRF4|C1QTNF7|SALL4|MARCO|EPHB2|DLC1|MTA",
      "RC2|RADIL|RALGPS2|RMI2|PKMYT1|ITGA11|LMO2|MAPK4|NEIL3|CENPU|RASGRP4|ANO2|RECQL4|AURKA|SLC14A1|KDELR3|BRIP1|CHEK1|TFAP2A|TUBB1|FAM83D|PTPN5|CCNE1|CELSR3|PDIA4|SLC7A5|SKA3|CDCA3|CA9|CGREF1|C1QTNF6|PLEKHN1|XAGE2|CPB2|DUOXA1|AMOTL1|STX1A|ECRG4|CLEC14A|OCIAD2|SHCBP1|CCNA2|SYT12|CCDC85A|STEAP1|GINS1|ADAMTS14|CHRM2|TTK|NCAPG|PTPRM|CDT1|ACOXL|XRCC2|SLC5A9|",
      "SLC24A4|SYT15|CDCA7|P3H4|AQP4|TMEM184A|HNF4G|CFD|CD52|CYBRD1|HSPB8|PKHD1L1|F11|MCM4|TNS1|ANKRD1|BMP8A|FOXM1|PTGES|COL6A6|SPN|HYAL1|FAM111B|FAT3|VEGFD|SLC46A2|TBX4|MMP12|CDKN3|CAMP|TCEAL2|ADAMTSL4|RGS17|F8|SEC14L3|RETN|C13ORF46|FUT2|THSD1|SEZ6L2|MCM10|SPTBN1|CAVIN1|STARD8|SLC39A8|ADAM8|CHAF1B|CDCA5|HEG1|KCNN4|COL5A1|ESPL1|ESAM|TOM1L2|LIMCH1\tTRHDE|CC",
      "NB1|KIF14|FAM83A|GTSE1|CCNA2|ANLN|CDKN3|PLK1|PTPN5|CBX7|RRM2|PRKCE|TPX2|KIF20A|UBE2T|SLC2A1|ABCA8|DEPDC1|TFAP2A\t-\tTRHDE|CCNB1|KIF14|FAM83A|CCNA2|GTSE1|PLK1|CDKN3|ANLN|PTPN5|PRKCE|CBX7|TPX2|RRM2|KIF20A|SLC2A1|TFAP2A|UBE2T|DEPDC1|ABCA8\tnone_nonlinear\t0.75\tlambda.1se\t4\t71\t26\t0.595215311005\t0.587559808612\t1045\t5.7694361241\t5|15|17|29|35|37|53|55|61|69|",
      "74|75|84|86|90|95|97|99|101|111|115|129|136|137|139|140|156|158|160|164|165|166|168|182|197|199|205|211|214|218|226|229|232|234|246|247|248|256|259|265|266|274|278|286|293|295|305|306|311|313|315|321|325|332|338|339|343|347|349|350|352\t68|45|80|53|128|40|22|83|78|124|118|110|2|122|12|100|20|37|132|53|73|37|86|28|92|114|97|116|16|59|94|66|28|14|48|1",
      "04|4|106|56|139|33|120|139|88|134|130|112|33|102|97|24|83|126|59|7|73|7|63|45|136|70|50|42|76|142|90|28|10|63|108|18\t68|34|70|36|126|82|58|84|76|128|130|116|2|138|12|114|20|52|120|60|72|24|112|56|100|118|108|106|26|64|102|78|22|14|54|90|10|94|40|140|30|124|136|92|122|134|98|48|86|88|46|80|110|38|6|66|4|50|28|132|62|32|44|74|142|104|18|8|42|96|16"
    ),
    paste0(
      "4\t3\t21\t21\t8\t8\tPYCR1|GREM1|COL10A1|FABP4|GPRIN1|SLC6A4|KIF26B|FHL1|MMP11|JAM2|RTKN2|SERTM1|UPK3B|LIMS2|CD300LG|ST8SIA6|SIRPB1|COL11A1|FAM83A|CTHRC1|ABCA8|EDNRB|STXBP6|PTPN21|ARHGEF26|GYPE|TCF21|CA4|ITLN2|CRABP2|CST1|CES1|FAM107A|IQSEC3|NCKAP5|RGCC|EMP2|GJB2|PITX2|ETV4|EFNA4|RAMP2|TEDC2|PRX|ARHGAP6|NECAB1|CAV1|UBE2C|STRA6|SFTPC|PTPRQ|CDC25C|KIF20A|TH",
      "BS2|ALDH18A1|TNNC1|TEK|SGCG|KANK3|GRIA1|MEX3A|JPH4|CCN4|KRT4|FAM189A2|IQGAP3|KIF4A|FMO2|LGI3|GPD1|ALKAL2|C10ORF67|ACTN2|SAPCD2|GPM6A|GDF10|BTNL9|AGER|INMT|TAL1|ACADL|BIRC5|EFCC1|TK1|CNTN6|PGM2L1|PLAC9|SOSTDC1|SASH1|SEC14L6|WNT3A|PRKCE|CAT|ANGPT4|FCN3|MGAT3|MYOC|P2RY6|LDB2|TAMALIN|CCM2L|CLIC5|THBD|CLEC3B|HMGB3|ACVRL1|MDK|HSPA12B|MYBL2|NUF2|KIF18B|EP",
      "AS1|PSAT1|PECAM1|SFXN1|TOP2A|SPOCK2|CILP2|CAVIN2|ADRB2|CDO1|GRK5|SLC19A3|B3GNT3|RECQL4|UBE2T|CHRM1|IGSF10|ANKRD22|NPR1|CTXND1|LIN7A|DLGAP5|RSPO1|HTR3C|NME1|LRRC36|ZYG11A|STX1A|S1PR1|GPIHBP1|RASIP1|EXO1|ARRB1|SLC35F2|AOC3|RS1|NMUR1|SBSPON|DEPDC1|EFNA3|STX11|SPC24|PPP1R14B|DPEP2|CENPI|ASPA|ABI3BP|CLDN18|WWC2|MYZAP|SECISBP2L|SEMA3G|ADM2|INKA2|SPAG4|SL",
      "C14A1|CDC20|KCNT2|ECRG4|ARHGEF15|HJURP|GKN2|C14ORF132|SH3GL3|MCEMP1|EMCN|KL|NCAPH|HSD17B6|WASF3|LRRN3|ADH1B|DEPDC1B|TPPP3|RAMP3|RASAL1|TMEM100|CDCA8|MELK|DUOX1|WIF1|COL5A2|SLC24A4|HMMR|TPX2|CYP24A1|KIF2C|SYNJ2|SPP1|CD36|FGF10|CENPA|SKA3|SPAG5|SCUBE1|SGO1|COL1A1|GSTM5|CCDC85A|PTPRH|ANGPTL1|USHBP1|CYP4B1|GPT2|ADRB1|ACKR4|FO681492.1|ERCC6L|KCNA4|HROB|",
      "PTPRB|RRM2|ANKRD1|CDC6|COL6A6|CCNB1|VEPH1|FGR|ZBTB16|PAICS|LPL|GINS2|KIF14|SLC2A1|DPP6|OTUD1|SLCO1A2|TROAP|VEGFD|TNR|TENT5B|DNAJC22|FREM3|TGM1|CENPU|AURKB|PLA2G4F|CEP55|PLEKHN1|GPA33|FOLR3|PTPN5|ANLN|PDLIM2|PKMYT1|NETO2|KDELR3|PLK1|AFF3|AMOTL1|TFR2|PCDH15|BUB1B|CGNL1|NHSL1|TSPAN7|FOXF1|SULF1|RCC1|HIGD1B|EEF1AKMT4|PTTG1|PHACTR1|PEBP4|CKAP2L|EZH2|SRP",
      "K1|SPRED3|ATP10B|STIL|SPN|CRTAC1|GOLM1|CBX7|SPTBN2|ADAMTS8|ABCA12|ADAMTS14|GTSE1|ARHGAP31|CAMP|PLA2G1B|SCN4B|HS6ST2|SESN1|CENPF|GINS1|CPB2|KIF17|KLB|CYP1A2|ITGA11|AQP4|PDIA4|COL5A1|TACC1|PALMD|SLC5A9|XDH|ADAM12|METTL7A|CCDC141|CD5L|ALDH2|ORC1|GLIPR2|NDC80|PKNOX2|ASF1B|MMP1|ZWINT|SLC27A3|SLIT2|CCNB2|PITX1|NCAPG|PDK4|PTCRA|OCIAD2|SCN7A|CORO2B|C1QTNF6",
      "|CLSPN|AHNAK|ASPM|BMP8A|CALCRL|MARCKSL1|PIMREG|MMP13|HBA2|CBLC|PAFAH1B3|SPAAR|PRKG2|PRAM1|OVCH1|MKI67|CDCA3|P4HA3|KPNA2|RASGRP4|DACH1|CAV2|CDH5|SULT1C4|C1QTNF7|SLC16A11|NEIL3|FUT2|LRRC2|PPAT|SEC14L3|DNASE1L3|E2F8|KIF23|TGFBR3|HSPB6|PALM2AKAP2|EPN3|AVPR2|FHL2|GHR|SALL4|FAP|CA9|CDKN3|ARHGEF39|S1PR4|HBB|VIPR1|EPHA10|AGBL1|CDC45|LRP2BP|PCLAF|FOXM1|SYT1",
      "2|ANKRD29|SEMA6A|PDZD2|LGR4|TRHDE|RXFP1|IGSF9|NOVA2|PI16|BMX|THSD1|TIMP1|NEK2|UHRF1|MCM10|CELSR3|ANGPTL7|FGD5|HELLS|KIF11|ITGA8|TMEM132A|CLEC14A|TTK|GIMAP8|CLDN5|EGLN3|ANOS1|TMPRSS4|CYYR1|TMEM88|ZFP69B|P3H4|CRYAB|GRIK4|NEBL|BCHE|ADGRF4|NETO1|CHAF1B|CDT1|MYCT1|C13ORF46|HYAL1|PBK|CCNA2|BUB1|SPTBN1|IHH|H2BC5|LAMP3|TMEM184A|ADAMTS12|STARD13|FERMT1|PLPP",
      "4|EEF1A2|XAGE2|KIFC1|AARD|SH3GL2|SFTPD|PODNL1|FRY|DAPK2|MAMDC2|SH2D3C|MMRN2|AK4|TOM1L2|RETN|XRCC2|FGFBP2|ORC6|ITPKA|SRRM3|CHEK1|L1TD1|CACNA2D2|FAT3|LYPD1|ESPL1|SLIT3|ADRA1A|DES|ERG|UTRN|ROBO4|MFAP4|GAD1|CD52|DENND3|NEDD4L|CDCA5|MTURN|HHIP|SLC25A10|SYT15|SULT1A1|SNX22|MARCO|FANCA|AATK|TNFRSF18|FRMD3|ADCY8|FILIP1|SEMA5A|FEZ1|FAM110D|TNFRSF21\tCCNB1|PL",
      "K1|GTSE1|KIF14|SLIT3|CENPF|PRKCE|KIF20A|ANLN|KIF11|CCNA2|CBX7|SH2D3C|TPX2|FAM83A|PECAM1|CALCRL|MTURN|ABCA8|CDKN3\t-\tCCNB1|PLK1|KIF14|SLIT3|GTSE1|PRKCE|CENPF|KIF20A|ANLN|KIF11|CCNA2|TPX2|FAM83A|CBX7|MTURN|CDKN3|DLGAP5|CEP55|SH2D3C|ABCA8\tpack_linear\t0.75\tlambda.1se\t3\t70\t25\t0.602040816327\t0.595663265306\t784\t0.5821817056\t8|16|20|23|25|26|32|39|42|43|44|",
      "45|46|54|71|73|77|81|82|87|93|109|112|122|128|130|131|145|149|152|163|176|183|188|193|198|203|210|216|221|224|228|231|236|237|241|243|252|258|260|264|279|280|281|282|284|288|294|296|299|303|308|310|318|320|329|330|335|337|341\t68|96|22|48|124|132|126|44|50|42|98|52|122|12|72|128|6|38|30|2|64|18|80|120|14|62|4|32|60|28|114|138|140|104|10|110|56|58|74",
      "|78|102|134|66|84|54|118|34|116|94|108|8|26|130|24|76|88|86|46|90|36|70|136|106|16|40|82|100|20|92|112\t56|100|26|54|124|132|130|52|44|46|88|40|122|12|76|126|10|42|34|2|66|14|84|120|22|60|6|32|58|20|116|138|140|104|16|106|70|50|74|78|108|134|72|92|64|118|30|114|94|102|4|24|128|28|68|82|96|48|86|36|62|136|110|8|38|80|98|18|90|112"
    ),
    paste0(
      "4\t4\t14\t14\t10\t10\tFABP4|SLC6A4|RTKN2|PYCR1|EMP2|AGER|FHL1|SERTM1|UPK3B|CAV1|FAM83A|PLAC9|TNNC1|TAL1|C10ORF67|LIMS2|CLEC3B|ITLN2|COL10A1|RAMP2|MMP11|RGCC|PTPN21|STXBP6|PTPRQ|GREM1|NECAB1|TCF21|EFNA4|WNT3A|MEX3A|NCKAP5|CA4|INMT|JAM2|FMO2|ST8SIA6|CRABP2|CD300LG|IQSEC3|KIF26B|SGCG|GPD1|ACADL|GPM6A|SH3GL3|CLIC5|FAM107A|EFCC1|ZYG11A|GRK5|SPAAR|ACTN2|KLB|ST",
      "X11|KANK3|SPOCK2|PRX|RASAL1|CTHRC1|GYPE|ARHGAP6|TEK|GPRIN1|SBSPON|THBD|CES1|ATP10B|WWC2|PITX2|LDB2|EDNRB|HIGD1B|SLC19A3|ANGPT4|JPH4|GRIA1|THBS2|HSPA12B|KCNT2|MDK|GKN2|EPAS1|MYOC|ADRB2|INKA2|RSPO1|GLIPR2|TAMALIN|SFXN1|BTNL9|SIRPB1|RASIP1|LGI3|COL11A1|MGAT3|RS1|SOSTDC1|LIN7A|TGM1|ADM2|GDF10|ALKAL2|FCN3|MCEMP1|CTXND1|ANOS1|CAV2|FAM189A2|CAT|PECAM1|IGS",
      "F9|ARHGEF15|CCM2L|KL|SULT1A1|ETV4|ANKRD22|EMCN|CNTN6|KRT4|S1PR1|ARHGEF26|AOC3|ACVRL1|USHBP1|ANGPTL1|RAMP3|MYZAP|CLDN18|TEDC2|MYCT1|TRHDE|TMEM88|TFR2|KIF20A|FREM3|IGSF10|UBE2C|ROBO4|STRA6|NMUR1|IQGAP3|B3GNT3|GOLM1|NPR1|SPAG4|ABCA8|SPP1|RCC1|GJB2|HTR3C|LRRC36|CYYR1|SASH1|CLDN5|ALDH18A1|SALL4|TOP2A|PTPRH|CAVIN2|SFTPC|KIF4A|FERMT1|CDC25C|GSTM5|ADRB1|GP",
      "A33|CILP2|TPPP3|MYBL2|EFNA3|PEBP4|TENT5B|GPIHBP1|CLIC3|CRTAC1|PTPRB|PRKG2|SCUBE1|CPB2|FOLR3|SEMA6A|UBE2T|HBA2|HMGB3|KCNA4|DAPK2|WIF1|ANLN|FGD5|PRKCE|DUOX1|ERG|CD36|SLIT2|SYNJ2|SLC39A8|PTPRM|BCHE|DACH1|CRYAB|ANKRD1|SAPCD2|RMI2|OTUD1|PLA2G1B|FEZ1|PKNOX2|LRRN3|AGBL1|CAMP|CBX7|CDH5|VEPH1|GPT2|XDH|PALMD|PHACTR1|ERCC6L|ABCA12|DLGAP5|PLA2G4F|TK1|PSAT1|TME",
      "M100|AFF3|FOXF1|PLK1|TPX2|IL3RA|ADCY8|ARRB1|SEMA3G|DPEP2|OVCH1|ANGPTL7|SH2D3C|P2RY6|PALM2AKAP2|SULT1C4|PODXL2|HSD17B6|GINS2|BIRC5|PPP1R14D|SLC16A11|CDCA8|MAPK4|AQP4|PEAR1|KIF2C|BUB1B|CST1|CCDC141|CDC20|ASPA|NOVA2|RBP2|STIL|CD5L|EXO1|GPM6B|TGFBR3|PPP1R14B|TMPRSS4|HMMR|PGM2L1|CENPF|SPAG5|PDLIM2|HBB|CYP4B1|BMX|DEPDC1|CAVIN1|METTL7A|CGNL1|FANCA|CELSR3|",
      "LTBP4|CDO1|ASPM|KIF14|ECRG4|COX4I2|SGO1|NUF2|SCN4B|LEPR|HJURP|SEC14L6|PITX1|COL1A1|FO681492.1|PAFAH1B3|CCN4|VIPR1|NHSL1|KIF18B|ABI3BP|LPL|SYNM|E2F8|RHOJ|RXFP1|CORO2B|CLEC14A|SPTBN1|CGREF1|NCAPH|EEF1A2|CLEC1A|MAMDC2|SH3GL2|C14ORF132|FGR|CYP24A1|SNX22|EPHB2|DES|CHRM1|CDC6|ARHGAP31|SLCO1A2|TSPAN7|TNFRSF21|DPP6|CALCRL|LAMP3|RRM2|SYT12|WASF3|MELK|ZBTB16",
      "|XRCC2|SOX7|FRMD3|TIE1|ORC1|ADGRF4|TFAP2A|CEP55|PAICS|PHKA1|CCNB2|PLEK2|GHR|AHNAK|STARD13|DEPDC1B|CENPI|COL5A2|EZH2|MYO7A|ADRA1A|SOX17|THSD1|ACKR4|CENPA|SEMA6D|B4GALNT4|FAT3|UHRF1|NEK2|FGFBP2|SLC2A1|MKI67|BRIP1|HSPB6|CAB39L|ANXA8L1|SEC14L3|SLC5A9|KIF17|BMP8A|EPHA10|ERO1A|FHL2|PDZD2|MMP13|NXF3|LHFPL3|HEG1|KIF11|SPTBN2|ASF1B|NRG1|RADIL|PDK4|HNF4G|ADA",
      "M12|ECSCR|TTK|CBLC|ABCG2|TBC1D2|STARD9|ALDH2|AK1|GCOM1|PTTG1|PLEKHN1|SECISBP2L|C1QTNF6|SLC14A1|RGS17|ESAM|FGF10|NME1|HELLS|DENND3|RAPGEF4|SFTPD|SLC35F2|SMAD9|NPNT|NDC80|GRIK4|ADH1B|CD52|KDELR3|ID4|XAGE2|FAM110D|MMRN2|CKAP2L|COL6A6|PPAT|CCNB1|FRMD5|TROAP|CHRM2|PTPN5|SOX4|AATK|MYEOV|C1QTNF7|HSPB8|PCDH15|ADAMTSL3|GRHL3|SSTR1|CCNE1|WFS1|DNAJC22|ZC3HAV1",
      "L|RUNX2|DLC1|MARCO|AGRP|MASP1|ZFP69B|LRP2BP|SEMA5A|PRAM1|PKMYT1|RETN|SLC46A2|ARHGEF39|LMO2|PTH1R|GPBAR1|MS4A15|HYAL1|PI16|TMEM184A|FAP|SHCBP1|AMOTL1|ZNF385B|MARCKSL1|DNASE1L3|GIMAP8|MTARC2|ADAMTS8|ADAMTS14|PRSS35|CCDC85A|BUB1|KHDRBS2|LRRK2|FGF2|EPN3|ALPP|SULF1|MMP12|LGR4|TNR|TACC1|GINS1|ODAM|FAM111B|XYLB|P3H4|HTR3A|CHEK1|RASGRP4|MS4A7|HROB\tKIF20A|C",
      "CNB1|PLK1|TPX2|CENPF|RRM2|KIF14|EXO1|CHEK1|FAM83A|KIF4A|SAPCD2|DLGAP5|BIRC5|PRKCE|KIF11|SLC2A1|PTPN5|ANLN|IQGAP3\t-\tKIF20A|CCNB1|PLK1|TPX2|CENPF|RRM2|CHEK1|KIF14|EXO1|FAM83A|KIF4A|SLC2A1|SAPCD2|BIRC5|DLGAP5|PRKCE|KIF11|ANLN|IQGAP3|PTPN5\tnone_linear\t0.75\tlambda.min\t8\t70\t25\t0.632672332389\t0.562795089707\t1059\t8.2328941492\t6|10|11|13|19|21|34|36|47|62|7",
      "6|79|80|92|98|102|103|105|107|117|119|123|124|125|126|127|132|141|147|148|153|157|162|167|171|173|177|178|179|186|190|191|195|201|202|209|215|217|220|222|239|240|242|249|251|263|268|270|271|273|283|285|289|292|304|309|316|323|331|346\t118|96|11|140|78|2|4|72|62|50|102|84|82|98|56|134|76|136|120|130|91|112|91|106|24|16|54|66|114|50|35|66|109|87|20|74",
      "|94|132|43|18|59|124|8|66|11|122|30|43|138|14|126|30|104|46|80|128|100|6|35|109|26|38|87|116|50|70|30|59|40|22\t122|102|18|136|68|22|92|44|58|46|108|98|96|128|20|134|78|138|130|132|106|104|90|110|50|38|34|54|124|28|52|94|72|116|62|12|86|120|70|32|60|114|40|36|16|126|48|10|140|2|112|76|88|30|84|80|82|64|4|100|42|6|66|118|14|24|26|8|74|56"
    ),
    paste0(
      "4\t5\t22\t22\t8\t8\tFABP4|SLC6A4|AGER|SERTM1|RTKN2|UPK3B|PYCR1|FHL1|ITLN2|MMP11|COL10A1|FAM83A|EMP2|CD300LG|TCF21|SPOCK2|NCKAP5|PTPRQ|LIMS2|GREM1|CRABP2|ST8SIA6|INMT|TNNC1|NECAB1|RGCC|STXBP6|FMO2|RAMP2|ACTN2|PRX|CAV1|KIF26B|TAL1|JAM2|SGCG|EFNA4|CA4|GPD1|KANK3|GYPE|EDNRB|C10ORF67|PTPN21|STX11|FAM107A|ADRB2|ETV4|ARHGAP6|ANGPT4|TEK|CLEC3B|MCEMP1|KL|COL11A1|",
      "WNT3A|KCNT2|GRK5|GPM6A|PLAC9|SLC19A3|CLIC5|GRIA1|RSPO1|TGM1|GPRIN1|PECAM1|EPAS1|ACADL|SOSTDC1|MYOC|IQSEC3|FAM189A2|EFCC1|HSPA12B|ACVRL1|KRT4|GDF10|SFXN1|MYZAP|GKN2|LIN7A|WWC2|CNTN6|BTNL9|JPH4|LDB2|FCN3|CTHRC1|LGI3|SIRPB1|AOC3|SASH1|ARHGEF26|SCUBE1|ABCA8|CAT|HTR3C|CTXND1|USHBP1|SH3GL3|CYP1A2|RS1|THBD|MDK|GJB2|KLB|PRKCE|CCM2L|SFTPC|NMUR1|RAMP3|INKA2|",
      "PNPLA6|S1PR1|THBS2|MGAT3|IGSF10|TAMALIN|B3GNT3|SBSPON|GPA33|CD36|GPIHBP1|RASAL1|CLDN18|CES1|ALKAL2|OVCH1|HNF4G|ARHGEF15|MEX3A|ADRB1|RASIP1|PITX2|ADM2|CAVIN2|PHACTR1|SPAAR|ANGPTL1|OTUD1|NPR1|FREM3|WIF1|EMCN|TFR2|LRRC36|TMEM100|FOLR3|SPP1|SLIT2|LTBP4|XDH|ZYG11A|PGM2L1|EEF1A2|PTPRH|TEDC2|STRA6|DACH1|KCNA4|CRYAB|UBE2C|PEBP4|ANKRD1|HIGD1B|SEMA3G|FHL2|GO",
      "LM1|DUOX1|CILP2|SPAG4|SH3GL2|ANOS1|PRKG2|DPEP2|CYP24A1|PTPRB|PKNOX2|CDC25C|UBE2T|LRRN3|C14ORF132|FGR|SAPCD2|IQGAP3|RCC1|LPL|ROBO4|TOP2A|SNX22|ZBTB16|ALDH18A1|CDH5|KIF20A|CYP4B1|ABI3BP|CDO1|ABCA12|DPP6|TENT5B|EPHA10|KDELR3|ASPA|SLCO1A2|HSD17B6|PLEKHN1|RBP2|NLN|KIF4A|NHSL1|CCDC141|VEPH1|PSAT1|FO681492.1|BCHE|CLDN5|TRHDE|SYNJ2|MYBL2|ANGPTL7|CHRM1|METT",
      "L7A|PLA2G4F|GPT2|ADRA1A|PLA2G1B|AFF3|CD5L|SH2D3C|SRPK1|TMEM88|FOXF1|P2RY6|RETN|TK1|RXFP1|HMGB3|LGR4|ARHGAP31|CCN4|PALM2AKAP2|GRIK4|DLGAP5|BIRC5|GINS2|CYYR1|ATP10B|PPP1R14B|SLC16A11|CGNL1|KIF17|AGBL1|GSTM5|TFAP2A|NOVA2|MYCT1|SULT1A1|NUF2|DENND3|COL1A1|SECISBP2L|DAPK2|EXO1|SEMA6A|ERCC6L|SEC14L6|MAMDC2|ANKRD22|AQP4|PDLIM2|GIMAP8|RAPGEF4|LAMP3|PITX1|CR",
      "TAC1|ERG|FGD5|CDCA8|ARRB1|CORO2B|COL6A6|BMX|PRAM1|ADCY8|GLIPR2|CST1|CALCRL|EFNA3|CAV2|ADH1B|PALMD|TPPP3|BMP8A|PCDH15|SALL4|C1QTNF6|AMOTL1|OCIAD2|SPN|STARD13|CDC20|C8B|WASF3|CCDC85A|CBLC|DEPDC1|SULT1C4|GRHL3|ADAMTS8|FGFBP2|CPB2|TGFBR3|PLK1|CLEC14A|PPP1R14D|FEZ1|COL5A2|RADIL|HJURP|MARCO|CBX7|TMPRSS4|IGSF9|FERMT1|STIL|NPNT|CENPI|TPX2|SCN4B|DEPDC1B|MMP",
      "13|SEMA6D|SGO1|HMMR|CHRM2|HBA2|KIF2C|FAT3|PAFAH1B3|KIF18B|SYNM|ADGRF4|SLC2A1|PAICS|VIPR1|STARD9|FGF10|KIF14|DLC1|TACC1|FGF2|ANLN|MELK|GHR|CA9|SLC35F2|BUB1B|SLC5A9|CDC6|ANKRD29|CENPF|TBX2|VEGFD|CLIC3|MS4A15|LMO2|ADAM12|SLC46A2|E2F8|SLIT3|PI16|IL3RA|S1PR4|SLC14A1|PPAT|CENPA|RRM2|CD52|COX4I2|ASPM|XAGE2|SLC24A4|RBP4|HSPB6|PEAR1|TSPAN7|SPAG5|MAPK4|AGRP|",
      "CFD|AGTR1|MASP1|STARD8|ITPKA|TNFRSF21|FANCA|ITGA11|UHRF1|FRMD3|NCAPH|ZFP69B|SYT15|STEAP1|ESAM|HHIP|TUBB1|AATK|ORC1|LEPR|CEP55|AHNAK|PDK4|BMPER|SYT12|SPTBN1|ACKR4|PDZD2|ARHGEF39|GYPC|AVPR2|CCNB2|NEK2|ADAMTS14|CCNB1|P3H4|RASGRP4|LYPD1|C1QTNF7|DES|HSPB8|HBB|ECRG4|NEBL|LRRK2|SFTPD|CELSR3|SLC39A8|PKHD1L1|NME1|MFAP4|ADAMTSL4|THSD1|MARCKSL1|TIE1|ANGPT1|SE",
      "MA5A|RNF182|C13ORF46|MMRN2|CGREF1|EZH2|F11|CAVIN1|ERO1A|CKAP2L|GCOM1|DNAJC22|RGS17|COL3A1|TRIM71|LRP2BP|HEG1|PDIA4|PTTG1|ITGA8|COL5A1|GAD1|TNS1|FHL5|ECSCR|ANO2|PHKA1|ZNF385B|FAM110D|TOM1L2|TMEM184A|RECQL4|MKI67|ASF1B|LHFPL3|TROAP|MANEAL|SFTPA1|NETO1|ALDH2|CYP27A1|RAMP1|SKA3|LIMCH1|FAM111B|NDC80|STX1A|PTPRM|TRPV2|CCNE1|SPC24|FGFR4|PTH1R|KIF11\tFAM83A",
      "|CCNB1|KIF14|SLC2A1|KIF11|TFAP2A|C1QTNF6|MAPK4|CENPF|RRM2|SKA3|PRKCE|ERO1A|DLGAP5|PLK1|UBE2T|ANLN|CEP55|CGNL1|PRAM1\t-\tFAM83A|KIF14|CCNB1|SLC2A1|KIF11|C1QTNF6|TFAP2A|CENPF|DLGAP5|SKA3|MAPK4|PRKCE|RRM2|ANLN|PLK1|ERO1A|UBE2T|CEP55|CGNL1|TPX2\tnone_nonlinear\t0.25\tlambda.1se\t0\t70\t25\t0.660042964554\t0.667561761547\t931\t0.0\t1|4|7|9|14|22|28|40|41|49|57|58|59",
      "|60|63|66|78|85|88|89|100|104|108|118|120|133|134|135|138|150|151|169|172|174|175|181|189|196|208|212|213|223|225|227|230|235|238|244|250|254|255|261|267|272|276|277|297|300|301|312|317|326|327|334|336|342|344|345|348|351\t138|30|108|55|62|115|106|112|55|8|48|36|102|3|73|136|16|48|128|130|110|70|88|32|98|73|76|16|44|120|118|36|62|124|132|36|3|115|68",
      "|62|100|96|23|23|23|126|104|10|6|92|42|122|28|16|80|83|23|90|134|66|48|58|40|12|86|83|52|94|140|78\t138|28|106|53|62|111|116|114|53|6|48|40|102|3|73|136|16|48|130|128|108|70|88|30|92|73|76|16|34|118|120|40|62|124|132|40|3|111|68|62|94|100|23|23|23|126|104|8|10|98|44|122|58|16|80|83|23|90|134|66|48|56|32|12|86|83|36|96|140|78"
    ),
    paste0(
      "5\t1\t21\t21\t8\t8\tFHL1|CAV1|PYCR1|TAL1|AGER|FABP4|EFNA4|LIMS2|EMP2|UPK3B|COL10A1|TCF21|SERTM1|EFCC1|SLC6A4|TNNC1|RTKN2|INMT|PTPRQ|PLAC9|ARHGEF26|RSPO1|FAM107A|MMP11|ACTN2|KRT4|STXBP6|RGCC|FAM83A|CD300LG|KANK3|ACADL|CLIC5|IGSF10|GPM6A|JAM2|ST8SIA6|ITLN2|KIF26B|PTPN21|NECAB1|SCUBE1|CAVIN2|ARHGAP6|NCKAP5|CA4|KL|ADRB2|LGI3|STRA6|BTNL9|EDNRB|WNT3A|AFF3|GREM",
      "1|GYPE|CTXND1|WWC2|NHSL1|ALKAL2|SOSTDC1|FMO2|GRIA1|AOC3|WIF1|RAMP2|SGCG|CAV2|TGM1|GRK5|JPH4|CRABP2|ABCA8|PHACTR1|C10ORF67|LDB2|GPRIN1|ASPA|PRX|MYOC|TEK|RASAL1|SPOCK2|GDF10|SASH1|CLEC3B|SFTPC|STX11|ETV4|KCNT2|PLK1|PECAM1|CTHRC1|MDK|CBX7|ERCC6L|TACC1|SBSPON|COL11A1|TEDC2|TRHDE|SLC19A3|MAMDC2|TMPRSS4|FAM189A2|TAMALIN|MYBL2|PGM2L1|UBE2C|CD36|RS1|LIN7A|",
      "CNTN6|TMEM88|S1PR1|EEF1A2|SPP1|RASIP1|KIF20A|THBS2|SH3GL3|CAT|GKN2|THBD|CDC25C|ANGPTL1|CHRDL1|SPAG4|NMUR1|KLB|ATP10B|SGO1|UBE2T|IQSEC3|KIF4A|ABI3BP|PITX2|ARHGEF15|CCM2L|EFNA3|PEBP4|ROBO4|TENT5B|BIRC5|CENPI|ABCA12|ZBTB16|TOP2A|KCNA4|ZYG11A|CCDC141|LRRC36|FREM3|TFR2|IQGAP3|PPP1R14B|ACVRL1|DLGAP5|MCEMP1|SAPCD2|PALM2AKAP2|STARD13|SPAAR|SLIT2|SCN4B|PLA2",
      "G4F|NPNT|CES1|WASF3|INKA2|EMCN|EPAS1|EXO1|GPIHBP1|MYCT1|CYP24A1|ERG|B3GNT3|GRIK4|PRKCE|CDH5|BMX|SIRPB1|OTUD1|AMOTL1|HSPA12B|NPR1|TK1|ADRA1A|NUF2|STIL|DACH1|PKNOX2|MEX3A|CDCA8|PTPRB|SEC14L6|FEZ1|PDLIM2|USHBP1|FGR|FO681492.1|GPD1|GSTM5|CDC20|TPX2|CLDN18|CYP4B1|AGBL1|GOLM1|ADM2|GINS2|ZNF385B|SRPK1|FGF2|GJB2|ADRB1|ANGPT4|ASF1B|CDO1|LRP2BP|CILP2|RRM2|TS",
      "PAN7|RCC1|ALDH18A1|DUOX1|MGAT3|BCHE|SLIT3|LAMP3|ANGPTL7|FCN3|SLC35F2|AQP4|CCNB2|PITX1|CPB2|HSD17B6|MYZAP|FGF10|CRTAC1|RBP2|BRIP1|ADCY8|CST1|CCNE1|NECTIN4|RAMP3|ANKRD22|MELK|NCAPH|HIGD1B|HMMR|ADH1B|HJURP|CCBE1|GPT2|CENPA|CYYR1|METTL7A|SLC16A11|ANO2|TGFBR3|ORC1|CEP55|SULT1A1|SHCBP1|PRKG2|PLA2G1B|TBX4|ANLN|BUB1B|VEGFD|DPP6|CCDC85A|ADAMTS8|CLEC14A|VEPH",
      "1|ARHGAP31|PCDH15|SLC2A1|CRYAB|DEPDC1B|AHNAK|SPAG5|STARD9|SPARCL1|KIF14|THSD1|CDC6|FOLR3|COL6A6|CGNL1|KIF2C|PTPRH|KIF17|LRRN3|HMGB3|SULT1C4|CCNB1|DEPDC1|PEAR1|AURKB|PTTG1|IL3RA|C14ORF132|PALMD|UHRF1|FERMT1|SEMA6D|KIF18B|E2F8|CAVIN1|GPM6B|EZH2|ANOS1|F11|NOVA2|F8|RAPGEF4|PSAT1|BDNF|GHR|MARCO|TIE1|CBLC|MFAP4|XDH|SH2D3C|AVPR2|ANKRD1|NEK2|CORO2B|PKMYT1|",
      "GPA33|NRG1|FAM110D|GIMAP8|FOXF1|P3H2|RHOJ|DPEP2|SH3GL2|ITGA11|SPC24|CENPF|DLC1|ASPM|LPL|SLCO1A2|LEPR|HSPB8|PTH1R|PDE5A|FHL2|EPHB2|PDZD2|DAPK2|HHIP|IGSF9|CENPU|CLDN5|FRMD3|PAICS|RXFP1|DES|PKHD1L1|GLIPR2|COL1A1|TROAP|HSPB6|TPPP3|NEIL3|SEMA6A|TNS2|PPP1R14D|GTSE1|TRIM71|CCNA2|DENND3|SECISBP2L|MB|PLEKHH2|OVCH1|ITGA8|CKAP2L|SNX22|RALGPS2|CHRM1|FANCA|STAR",
      "D8|KIF11|COL5A2|HELLS|ZWINT|MKI67|ADAM12|SYT15|SEMA3G|TMEM100|NCAPG|SKA3|ANGPT1|ARRB1|FGD5|TTK|SOX5|HBA2|PPAT|NME1|HEG1|EPN3|PI16|ANKRD29|LIMCH1|LTBP4|PLEK2|SPTBN1|P2RY6|SYNJ2|CLIC3|NDC80|SFTPD|PLPP2|AURKA|SLC5A9|OCIAD2|CD93|CHAF1B|ADGRF4|AATK|CACNA2D2|CHEK1|RGS17|SLCO5A1|MMRN2|BCL6B|LYVE1|SRPX|LGR4|PAFAH1B3|CD5L|FAM111B|AK1|TFAP2A|ESAM|CDKN3|CCN4|",
      "C13ORF46|ORC6|MCM10|GPBAR1|HNF4G|MAPK4|RMI2|MTARC2|PREX2|ADARB1|XAGE2|TUBB1|SLC39A8|PRAM1|TNS1|ACSS3|CGREF1|MCM4|TNXB|RASGRP4|EPHA10|MMP12|GINS1|C1QTNF2|SLC24A4|GFOD1|HTR3A|DNAJC12|ACOXL|STX1A|ARHGEF39|FBXO32|C1QTNF7|PDK4|PRKCQ|CA9|AGTR1|TCEAL2|ADAMTSL3|LMO2|FAT3|TOM1L2|A2M|RECQL4|VIPR1|FUT2|KIF23|ALPP|ITIH5|EGLN3|LRRK2\tKIF14|PLK1|CCNA2|GTSE1|CCNB1",
      "|KIF20A|FAM83A|NEK2|ANLN|CEP55|TPX2|SKA3|DLGAP5|CENPF|PRKCE|UBE2T|RRM2|ASPM|DEPDC1|KIF11\tKIF14|PLK1|CCNA2|GTSE1|CCNB1|KIF20A|FAM83A|PRKCE\tKIF14|PLK1|CCNA2|GTSE1|CCNB1|KIF20A|FAM83A|NEK2|ANLN|SKA3|TPX2|CEP55|DLGAP5|CENPF|PRKCE|UBE2T|RRM2|ASPM|KIF4A|DEPDC1\tnone_nonlinear\t0.25\tlambda.min\t11\t71\t26\t0.697115384615\t0.734134615385\t1040\t8.6300034314\t1|6|10|",
      "11|14|18|23|24|29|31|37|39|56|57|63|68|78|85|87|95|97|102|106|111|118|119|130|133|139|143|155|157|163|166|168|173|187|192|193|195|198|210|212|215|218|221|243|249|252|257|259|263|270|274|284|285|286|287|294|296|302|306|311|315|328|329|331|334|336|348|350\t140|136|116|2|15|128|29|62|71|4|80|47|7|67|59|102|7|67|12|124|26|134|118|71|53|126|33|59|108|53|",
      "122|64|120|86|41|84|88|44|19|19|100|41|15|47|132|104|24|29|110|53|114|130|22|94|90|37|74|77|37|92|106|77|53|82|138|96|33|10|98|142|112\t130|132|114|14|26|124|72|10|44|54|68|74|30|58|90|120|16|60|22|122|8|138|108|62|48|134|52|88|104|4|116|102|110|96|18|42|128|2|66|28|112|40|36|50|136|106|12|32|86|82|98|80|78|118|64|6|24|70|56|100|126|34|20|76|140|94|",
      "46|38|92|142|84"
    ),
    paste0(
      "5\t2\t14\t14\t7\t7\tCRABP2|PYCR1|FABP4|SLC6A4|RTKN2|FAM83A|SERTM1|GREM1|COL11A1|FHL1|NECAB1|AGER|GPRIN1|MMP11|COL10A1|UPK3B|ACTN2|KIF26B|EMP2|DUOX1|FAM189A2|ITLN2|KCNT2|C10ORF67|SGCG|PTPRQ|TPPP3|B3GNT3|INMT|TCF21|WWC2|CD300LG|LIMS2|PRX|GRIA1|CAV1|MDK|EPHA10|GPD1|SPOCK2|WNT3A|EFNA4|LIN7A|RAMP2|PTPN21|FMO2|XDH|ARHGAP6|ST8SIA6|CTHRC1|TNNC1|STXBP6|RSPO1|ANGP",
      "TL1|ETV4|ACADL|RGCC|FAM107A|GJB2|IGSF10|MYOC|LRRC36|ADRB1|PLAC9|ABCA12|PRKG2|ANGPT4|ABCA8|CA4|IQSEC3|TAL1|NCKAP5|KANK3|PGM2L1|CNTN6|GPM6A|JAM2|CLIC5|SBSPON|EPAS1|EDNRB|SLC19A3|LTBP4|GPA33|SOSTDC1|HSPA12B|MCEMP1|RASAL1|SH3GL3|STX11|GDF10|THBS2|CAT|CLEC3B|GYPE|CES1|SYNJ2|LGI3|DUOXA1|ARHGEF15|SLIT2|EFCC1|GRK5|PITX2|AOC3|CCM2L|LRRN3|ATP10B|PTPRH|ARHGEF",
      "26|C1QTNF6|KRT4|JPH4|BTNL9|RADIL|TFR2|KDELR3|IQGAP3|SPP1|ADRB2|C14ORF132|KL|SH3GL2|GKN2|TGM1|PLA2G4F|NMUR1|UBE2C|CDC25C|ECRG4|ACVRL1|SFTPC|ADM2|USHBP1|TEK|CILP2|FCN3|CRYAB|SEMA6A|GOLM1|ITPKA|OVCH1|STRA6|SFXN1|VEPH1|TENT5B|SCUBE1|SIRPB1|PITX1|ALKAL2|PSAT1|TK1|NPR1|KCNA4|SNX22|TAMALIN|ADGRF4|TOP2A|FOLR3|FO681492.1|CST1|FHL2|CTXND1|SASH1|PECAM1|ZYG11A",
      "|MYZAP|PLEKHN1|KIF20A|INKA2|ANOS1|SAPCD2|ZBTB16|MEX3A|MGAT3|SYT12|SPAG4|GPIHBP1|KIF4A|SEC14L6|RXFP1|DACH1|RS1|KLB|CLDN18|RAMP3|PHACTR1|SLC2A1|EXO1|SRPK1|EPHX4|CHRM1|LDB2|PKNOX2|CALCRL|TEDC2|CAVIN2|PEBP4|WASF3|HIGD1B|COL1A1|UBE2T|COL5A2|ADAMTS14|METTL7A|OCIAD2|CGNL1|SLCO1A2|BIRC5|FREM3|SPAAR|ZFP69B|TMPRSS4|CA9|BCHE|THBD|HNF4G|SPRED3|SLC16A11|PPP1R14",
      "D|HJURP|HSD17B6|PRKCE|PPAT|PLA2G1B|SCAI|ALDH18A1|ANGPTL7|CGREF1|EMCN|EEF1A2|CYP4B1|MYBL2|HTR3A|FAT3|TFAP2A|RRM2|SEMA3G|KCNN4|MMP1|DLGAP5|DEPDC1|CD36|CCN4|FERMT1|MYO7B|RBP4|CORO2B|NHSL1|ANKRD22|RETN|GINS2|EPYC|SCN4B|ANLN|DPEP2|NHS|FOXF1|TRHDE|P2RY6|FEZ1|LGR4|LAMP3|ADCY8|SEC14L3|MMP13|ADAMTS12|CDCA8|ANKRD1|OTUD1|ARHGAP31|DENND3|ERCC6L|SGO1|MAMDC2|SLC",
      "51B|HMGB3|PDIA4|CYP24A1|CENPI|LPL|STARD9|PPP1R14B|LRP2BP|STEAP1|KIF18B|S1PR1|PDLIM2|AQP4|DES|RASIP1|SULT1A1|CDO1|CAB39L|TNFRSF21|CCDC85A|GPT2|DPP6|DAPK2|EFNA3|ALDH2|CDC6|BMP8A|NUF2|FGFR4|LYPD1|BUB1B|KIF2C|ASPA|CD5L|PTPRB|ADH1B|SYT15|SLC12A8|SECISBP2L|RALGPS2|MARCKSL1|ANGPT1|SPN|P3H4|ADAMTS8|MVB12B|GSTM5|SESN1|ROBO4|NME1|MELK|PDK4|CBX7|PAFAH1B3|CDH5",
      "|CLEC1A|TUBB1|TMEM184A|ID4|PLPP4|PRAM1|STIL|PAICS|FAM111B|CRTAC1|NOVA2|CDC20|HMMR|SEMA6D|HSPB6|SLIT3|RCC1|DEPDC1B|ABCA3|KIF14|ASPM|STX1A|ARRB1|PTPN5|PI16|KHDRBS2|SLC35F2|CACNA2D2|AGBL1|WIF1|ACSS3|KIF17|COL5A1|ADRA1A|IGSF9|TPX2|TMEM100|HRCT1|PCDH15|PALMD|RBP2|SKA3|SLC24A4|TMEM88|AFF3|FGF10|AK4|ABI3BP|RASGRP4|CLDN5|RHBDL2|FGR|AGRP|FUT2|MMP12|HBA2|GRH",
      "L3|CELSR3|SH2D3C|FRMD3|SLC5A9|ADAM12|CCNE1|NEK2|FXYD6|CFD|STYK1|CAV2|CCNB2|NCAPH|ADAMTSL4|ITGA11|GALNT14|TTLL7|KCNE1|SLC46A2|PLK1|CNTFR|RAPGEF4|SPAG5|CCDC141|CENPA|VIPR1|GHR|CKAP2L|E2F8|CEP55|LGI2|GRIK4|UHRF1|COL3A1|FGD5|TACC1|PODNL1|ACACB|CENPF|NPNT|DLC1|FGFBP2|CYYR1|INSYN1|TRIM71|CENPU|FAP|RNF182|MTARC2|NOS1|PHKA1|NDC80|ORC1|TMPRSS11E|MFAP4|TMEM1",
      "77|GTSE1|CCNB1|ERO1A|FHL5|CLEC14A|C1QTNF7|PALM2AKAP2|PDZD2|SULF1|MAPK4|FAM83D|TNS2|SLC50A1|CBLC|NETO1|CPB2|BCL2L15|VEGFD|GPBAR1|CAMP|EZH2|GLIPR2|ACOXL|P4HA3|ASF1B|ESCO2|COL6A6|PROM2|LIMD1|CHRM2|AK1|MARCO|MYCT1|TBX15|THSD1|ARC|FRMD5|COL17A1|SMAD6|INAVA|MANEAL|TNS1|LIFR|CLIC3|SPC24|MKI67|TENM4|HHIPL2|SALL4|RGS17|CDH19|ANXA8L1|LHFPL3|XPR1|MMP17|AMOTL1",
      "\tKIF14|GTSE1|CCNB1|TRHDE|RRM2|PRKCE|SKA3|LIFR|TFAP2A|TNS1|UBE2T|CDH19|EXO1|SLIT3|CBX7|ERCC6L|ANLN|SPOCK2|NEK2|PTPN5\t-\tKIF14|GTSE1|CCNB1|TRHDE|RRM2|SKA3|PRKCE|LIFR|EXO1|TFAP2A|TNS1|SLIT3|CBX7|UBE2T|CDH19|NEK2|PLK1|TPX2|LIMS2|SPOCK2\tnone_linear\t0.25\tlambda.1se\t5\t71\t26\t0.613660062565\t0.615224191867\t959\t1.4349032137\t3|4|16|22|28|34|35|38|42|45|49|50|51",
      "|70|72|74|76|79|86|89|99|103|110|115|116|126|128|132|134|137|140|142|148|154|167|171|172|176|178|180|182|190|199|200|204|216|245|247|253|265|271|278|279|288|289|295|298|301|308|312|316|318|319|325|326|339|341|345|346|351|352\t18|39|84|110|114|2|141|43|48|55|8|104|21|134|88|132|112|86|136|124|68|79|117|91|4|39|10|59|30|65|100|12|55|6|97|34|24|120|138",
      "|14|28|65|76|79|94|74|102|126|72|108|48|128|21|82|97|91|32|141|130|26|43|16|62|48|52|117|122|106|36|70|59\t20|50|82|108|122|12|140|48|38|46|16|104|14|132|98|138|112|94|142|124|74|80|117|88|4|54|26|56|30|70|102|28|52|2|92|34|10|114|134|6|18|72|78|76|96|68|100|130|66|106|42|126|22|84|90|86|32|136|128|24|40|8|62|58|44|117|120|110|36|64|60"
    ),
    paste0(
      "5\t3\t20\t20\t7\t7\tFABP4|PYCR1|SLC6A4|FHL1|AGER|UPK3B|RTKN2|FAM83A|SERTM1|RGCC|EMP2|JAM2|COL10A1|LIMS2|ITLN2|MMP11|PTPRQ|GREM1|STXBP6|FMO2|CAV1|EFNA4|PTPN21|GPRIN1|TAL1|ARHGAP6|SGCG|ST8SIA6|TCF21|GYPE|NCKAP5|TNNC1|CD300LG|KIF26B|CRABP2|GPD1|NECAB1|GPM6A|FAM107A|MEX3A|PLAC9|IQSEC3|PRX|EDNRB|COL11A1|NPR1|C10ORF67|INMT|KANK3|ACTN2|CA4|GRK5|STX11|CLIC5|GDF1",
      "0|WNT3A|CLEC3B|TEK|ANGPT4|EFCC1|RAMP2|MDK|KLB|KL|INKA2|JPH4|MYOC|ETV4|BTNL9|ABCA8|PECAM1|SPOCK2|SOSTDC1|WWC2|KCNT2|SH3GL3|THBD|TEDC2|LDB2|AOC3|LIN7A|GPIHBP1|SIRPB1|TAMALIN|ACADL|CES1|FAM189A2|CAT|CTHRC1|ADRB2|RSPO1|SAPCD2|MCEMP1|DPP6|LGI3|GRIA1|ARHGEF26|RS1|UBE2C|SASH1|STRA6|EPAS1|RASIP1|ADM2|SFXN1|THBS2|GSTM5|HSPA12B|ALKAL2|SBSPON|CNTN6|LRRC36|CAV",
      "IN2|CCM2L|PITX2|MGAT3|B3GNT3|KRT4|GPT2|PPP1R14B|RASAL1|SULT1A1|S1PR1|ANKRD22|OTUD1|ANGPTL1|ZYG11A|SPAAR|MYZAP|RCC1|KIF4A|TOP2A|ACVRL1|GJB2|MYBL2|GKN2|CCDC141|SCUBE1|SPAG4|PRKCE|SLC19A3|PHACTR1|CD36|ARRB1|CDC25C|HSD17B6|ARHGEF15|PTPRH|CLDN18|UBE2T|HMGB3|CTXND1|FCN3|CILP2|NMUR1|EMCN|ALDH18A1|BIRC5|KIF20A|TGM1|TMEM100|IGSF10|ADRB1|FGF10|PEBP4|CPB2|FOL",
      "R3|SFTPC|SPP1|GINS2|ASPA|USHBP1|HTR3C|IQGAP3|CDC20|GOLM1|GPA33|SLIT2|DLGAP5|PSAT1|CRTAC1|DPEP2|TK1|TFR2|LRRN3|FREM3|DACH1|KCNA4|LPL|CDCA8|DUOX1|ABI3BP|PLA2G1B|ERCC6L|AGBL1|NUF2|NHSL1|VEPH1|FGR|PKNOX2|PGM2L1|CYP24A1|RAMP3|ZBTB16|CYP1A2|CCN4|DEPDC1|PLA2G4F|SALL4|CDO1|HIGD1B|CD5L|EXO1|CAV2|KIF2C|MELK|WIF1|TPX2|FERMT1|LTBP4|CYP4B1|ATP10B|TENT5B|PLK1|EE",
      "F1A2|EPHA10|KIF18B|P2RY6|SRPK1|FO681492.1|TRHDE|PDK4|SGO1|SYNJ2|PTPRB|ARHGAP31|HJURP|TMEM88|PRKG2|MAPK4|DEPDC1B|RXFP1|MYCT1|CDH5|GLIPR2|ABCA12|SEMA3G|XDH|ROBO4|C14ORF132|CYYR1|AFF3|IGSF9|COL1A1|FGD5|STIL|PITX1|OVCH1|ERG|BCHE|HMMR|ANLN|CBLC|SEC14L6|FOXF1|CST1|CDC6|CLDN5|PTPRM|SEMA6A|PDLIM2|RRM2|SLC39A8|FEZ1|STX1A|CENPA|ANGPTL7|PAFAH1B3|E2F8|RBP2|SUL",
      "T1C4|SLC16A11|CORO2B|MARCKSL1|WASF3|SCN4B|BMP8A|CRYAB|NCAPH|SLC24A4|SPTBN2|MAMDC2|LAMP3|MARCO|SH3GL2|METTL7A|KIF14|CELSR3|ADAMTS8|CGNL1|STARD13|EFNA3|DAPK2|TSPAN7|HBA2|BUB1B|DENND3|SECISBP2L|PALM2AKAP2|SPAG5|STARD9|ADH1B|CCNB2|CENPI|PALMD|ARHGEF39|FRMD3|SLC35F2|UHRF1|ADCY8|GHR|ORC1|XAGE2|SLCO1A2|AHNAK|CAMP|CHRM1|EZH2|BMX|ANOS1|PRAM1|C1QTNF7|KIF17|C",
      "ENPF|RASGRP4|TPPP3|AQP4|B4GALNT4|AGRP|ADRA1A|STEAP1|FANCA|ASPM|PAICS|ADGRF4|CCDC85A|TGFBR3|C8B|CCNB1|CBX7|MMP13|NEK2|CGREF1|NOVA2|SLC14A1|COL5A2|SH2D3C|TROAP|LRRK2|CEP55|OCIAD2|RAPGEF4|MFAP4|PLEKHN1|FGFBP2|KDELR3|FAT3|GINS1|TACC1|EPHB2|ANKRD1|NPNT|HSPB8|COL6A6|ASF1B|RBP4|SLC2A1|LGR4|CLIC3|FHL2|SEMA5A|PPAT|HBB|ITGA8|HNF4G|HSPB6|C1QTNF6|NME1|KIF11|TF",
      "AP2A|BUB1|PTH1R|RMI2|MKI67|TMPRSS4|SNX22|SKA3|CALCRL|SLIT3|PDZD2|GRIK4|SCN7A|PCOLCE2|ACKR4|RETN|PCDH15|SPC24|PHKA1|SFTPA1|PEAR1|AURKB|CKAP2L|NDC80|ADAM12|RECQL4|AMOTL1|DLC1|GIMAP8|RADIL|SEMA6D|ANO2|AATK|PKMYT1|CYBRD1|XRCC2|GRHL3|PTPN5|HELLS|SPTBN1|ZWINT|TRIM71|SYT12|PI16|CLEC14A|FAM83D|MS4A15|SLC5A9|VEGFD|P3H4|ADAMTS14|LRP2BP|TNFRSF21|CCNE1|PPP1R14",
      "D|BRIP1|GAD1|GPR17|CHRM2|ZNF385B|TNS1|CAVIN1|GTSE1|AURKA|DNAJC22|MMRN2|MTARC2|ECRG4|IL3RA|KCNN4|FRMD5|CDCA7|ESAM|SPN|TNR|ALDH2|RGS17|LEPR|CENPU|TTK|NIM1K|GLDN|OSCAR|HEG1|RHOJ|SYT15|CFD|NEIL3|TUBB1|SFTPD|CDCA3|ADAMTSL4|PTCRA|LMO2|NCAPG|LYPD1|LHFPL3|ITGA11|FUT2|MYEOV|SLC11A1|TMEM184A|CHEK1|AK1|ABCG2|KHDRBS2|NXPH3|TIE1|ALPK2|CDT1|DES\tCCNB1|PLK1|KIF14|",
      "GTSE1|ANLN|TPX2|CENPF|FAM83A|RRM2|KIF20A|PRKCE|KIF11|HJURP|SCN7A|MYBL2|ABCA8|DLGAP5|CHEK1|TRHDE|KIF4A\tCCNB1|PLK1|KIF14|GTSE1|CENPF|PRKCE\tCCNB1|PLK1|KIF14|TPX2|GTSE1|KIF11|ANLN|CENPF|PRKCE|FAM83A|KIF20A|RRM2|HJURP|MYBL2|DLGAP5|CHEK1|CGNL1|TRHDE|ABCA8|SCN7A\tnone_nonlinear\t0.25\tlambda.min\t11\t70\t25\t0.707434052758\t0.679256594724\t834\t15.4946992223\t2|9|15",
      "|19|20|32|46|48|52|59|62|77|100|109|112|114|117|123|136|138|141|144|150|151|156|161|165|169|177|181|183|184|185|189|201|203|207|208|209|214|220|224|228|230|231|234|236|238|239|241|242|251|255|262|266|267|268|281|290|292|307|309|310|313|317|323|324|327|332|335\t140|60|44|80|17|118|132|102|10|72|24|17|128|8|84|12|114|136|106|40|37|64|122|126|110|82|10",
      "4|53|100|53|98|68|116|14|37|46|20|66|134|62|124|70|89|3|34|89|77|108|130|112|86|77|56|22|28|32|120|6|49|94|30|49|92|138|58|26|96|42|74|3\t138|54|28|66|10|108|86|82|30|132|26|16|136|14|106|40|128|130|124|80|52|68|134|126|118|100|110|96|56|58|88|62|90|22|24|48|18|64|122|36|140|92|60|76|44|94|112|42|104|120|74|78|34|84|50|8|72|46|32|102|4|12|116|114|2|",
      "6|70|20|98|38"
    ),
    paste0(
      "5\t4\t17\t17\t8\t8\tGREM1|FABP4|PYCR1|COL10A1|SLC6A4|UPK3B|FHL1|SERTM1|EMP2|KIF26B|STX11|LIMS2|MMP11|TNNC1|RTKN2|CD300LG|FAM83A|KLB|SGCG|JAM2|PTPN21|PLAC9|GPM6A|SH3GL3|CTHRC1|PITX2|MGAT3|RGCC|GYPE|TCF21|RAMP2|INMT|NCKAP5|CRABP2|EPAS1|STXBP6|IQSEC3|CAT|MCEMP1|CLEC3B|CAV1|MEX3A|ACTN2|FAM189A2|GRK5|SPOCK2|TAL1|C10ORF67|KANK3|PTPRQ|SFXN1|ST8SIA6|ADRB2|TOP2A|",
      "ARHGAP6|AGER|NPR1|GPRIN1|RASIP1|CLIC5|GPD1|FAM107A|ITLN2|EFNA4|JPH4|NECAB1|PRX|MYZAP|CCN4|TEDC2|CA4|TEK|SIRPB1|THBD|UBE2C|THBS2|EDNRB|ADM2|EFCC1|HTR3C|ANGPTL1|SLC16A11|NUF2|SOSTDC1|FMO2|KL|RASAL1|UBE2T|P2RY6|PECAM1|GKN2|WNT3A|LDB2|SPP1|CLIC3|COL11A1|SLC19A3|PSAT1|ETV4|HSPA12B|MDK|MYBL2|PRKCE|WWC2|KIF20A|RS1|STIL|FGR|CNTN6|GOLM1|KCNT2|HBA2|DEPDC1B|H",
      "MMR|CAVIN2|RSPO1|GRIA1|MYOC|CDC25C|SBSPON|ASPM|FGFBP2|HSD17B6|CTXND1|AOC3|BTNL9|KRT4|IQGAP3|STRA6|FOLR3|DLGAP5|SASH1|SPAAR|S1PR1|ALDH18A1|FCN3|SAPCD2|TPX2|KIF14|ARHGEF15|DEPDC1|GDF10|GJB2|CCM2L|BIRC5|EXO1|CYP24A1|KIF4A|HJURP|KIF18B|ZYG11A|SCUBE1|CYP27A1|ARHGEF26|TAMALIN|ALKAL2|NMUR1|KIF17|OTUD1|ABCA8|LIN7A|CENPF|ACADL|CLDN18|PLA2G1B|ANLN|CYP4B1|RAM",
      "P3|USHBP1|ERCC6L|BCHE|HIGD1B|BUB1B|CDC6|POLQ|CILP2|TGM1|B3GNT3|GPIHBP1|EMCN|DPEP2|CCNB1|LRRC36|INKA2|PLK1|LGI3|HBB|ACVRL1|WIF1|CDC20|CKAP2L|SFTPC|CD36|GLIPR2|IGSF10|ANGPT4|MELK|SEMA3G|KIF2C|ORC1|HMGB3|BUB1|CES1|ADAM12|CDCA8|RCC1|NDC80|UHRF1|PHACTR1|GINS2|DAPK2|ADRB1|CENPA|GINS1|FOXP3|CDO1|TFR2|TMEM100|KCNA4|PKNOX2|FREM3|ANKRD22|PEBP4|TMEM88|RBP2|XD",
      "H|SLCO1A2|TROAP|PTPRH|ERG|SPAG4|ZBTB16|E2F8|STEAP1|SULT1A1|CENPI|KIF11|SPAG5|PPAT|DES|CHEK1|PDIA4|ARRB1|AK1|PALMD|SULT1C4|DUOX1|ARHGEF39|CCDC141|ALDH2|PITX1|NCAPH|NEK2|HYAL1|SGO1|TENT5B|OVCH1|IL3RA|SH3GL2|PDE8B|XRCC2|IGSF9|CEP55|SYNJ2|SLC24A4|ATP10B|CST1|KIF23|CYP1A2|NEIL3|DACH1|MKI67|MYCT1|COL1A1|SRPK1|PRAM1|GPA33|CHRM1|METTL7A|CCNB2|ANKRD1|SOX17|",
      "CLDN5|RETN|MMP12|PLEKHN1|CHAF1B|CCNA2|C13ORF46|COL5A2|AURKA|TK1|CRYAB|PTTG1|TGFBR3|GSTM5|RECQL4|RRM2|TTK|CBX7|ASPA|SKA3|FAP|SLC2A1|PAICS|KNTC1|PDLIM2|CENPU|DNAJC22|CDC45|CELSR3|CDCA3|VIPR1|FAM83D|SLIT2|PGM2L1|XAGE2|ANGPTL7|CAV2|DENND3|ROBO4|RAD54L|PRKG2|EZH2|PTPRB|NCAPG|BMP8A|CAMP|AGBL1|BRIP1|HELLS|HBA1|FOXM1|ADRA1A|GTSE1|PLA2G4F|SEMA6A|TRIM58|GRIK",
      "4|FO681492.1|C1QTNF7|CD5L|CDH5|FOXF1|CRTAC1|CORO2B|LEPR|KNL1|CPB2|CGNL1|AFF3|CDKN3|VEPH1|MARCO|SLC27A3|ANKRD29|LPL|PLLP|RASGRP4|DPP6|NETO1|CFD|CD52|HSPB6|MAMDC2|PALM2AKAP2|RXRG|PDZD2|LRRN3|SLC46A2|TPPP3|CYYR1|FUT9|TOM1L2|LYPD1|FEZ1|CDCA2|NHSL1|FERMT1|SALL4|GPT2|KIF15|ABI3BP|SH2D3C|C1ORF112|HROB|AURKB|SEMA6D|LTBP4|ADAMTS8|ARHGAP31|SPC24|S1PR4|CCNE2|",
      "SECISBP2L|ADGRF4|ACKR4|ASF1B|PCDH15|ADH1B|ANOS1|CCNF|EFNA3|SCN4B|NOVA2|ECRG4|CLSPN|ABCA12|CALCRL|FANCA|PHKA1|IHH|AATK|KDELR3|MASP1|ESCO2|CBLC|MCM6|SHCBP1|STARD9|SLC14A1|MCM4|AHNAK|OSCAR|TFAP2A|NME1|PPP1R14B|BMX|LAMP3|STX1A|EEF1A2|SEC14L6|CDCA5|FHL2|ADCY8|GFOD1|MCM10|SNX22|DIO2|LGR4|GHR|RMI2|LIMCH1|C1QTNF6|ADAMTSL4|DLC1|WASF3|FILIP1|FAT3|SULF1|MAD2L",
      "1|FAM111B|FGD5|EPHA10|PRR11|C14ORF132|RADIL|TNS1|MYEOV|ZWINT|WDHD1|ALAS2|TRHDE|AQP4|COL3A1|PDK4|B4GALNT4|MAPK4|RXFP1|NPNT|TMPRSS4|SLC35F2|LMO2|CCNE1|SYN2|ITGA11|CA9|TNR|PIMREG|SPTBN1|SYT12|ESAM|TUBB1|PTH1R|SLC5A9|FGF10|MMRN2|CDT1|GPR17|TICRR|MTURN|MS4A15|COX4I2|KIFC1|GIMAP8|CLEC14A|COL5A1|ZNF385B|HSPB8|FRY\tFAM83A|CCNB1|TFAP2A|KIF20A|KIF14|GTSE1|CEN",
      "PF|LGR4|PLK1|CCNA2|GIMAP8|BCHE|PTPRH|FGR|CBX7|SLC2A1|CKAP2L|IGSF10|DPEP2|CDKN3\t-\tFAM83A|CCNB1|TFAP2A|GTSE1|KIF14|KIF20A|CENPF|CCNA2|PLK1|BCHE|LGR4|SLC2A1|PTPRH|IGSF10|CDKN3|GIMAP8|FGR|DPEP2|TPX2|CKAP2L\tnone_linear\t0.5\tlambda.1se\t0\t70\t25\t0.617217898833\t0.618190661479\t1028\t0.0\t5|8|12|13|26|30|44|47|53|54|58|60|61|65|69|73|75|80|82|83|91|92|93|94|96|1",
      "05|121|122|124|127|129|147|149|152|153|158|159|170|174|175|179|194|196|197|202|205|206|211|226|227|229|235|244|246|258|260|264|269|273|293|297|305|321|322|330|333|337|340|344|347\t88|68|97|140|119|119|86|65|59|18|38|9|74|100|132|116|90|83|12|16|107|114|80|71|76|136|4|110|112|46|65|134|59|36|49|128|62|49|124|130|54|103|92|42|28|30|44|107|56|24|126|10",
      "3|14|138|78|97|9|2|122|33|26|33|20|40|94|6|83|71|52|22\t88|68|93|140|119|119|86|65|59|14|44|9|74|100|132|116|98|83|16|20|111|108|80|71|76|136|4|114|106|42|65|134|59|36|49|128|62|49|124|130|54|103|96|46|26|28|40|111|56|22|126|103|12|138|78|93|9|2|122|33|24|33|30|38|90|6|83|71|52|18"
    ),
    paste0(
      "5\t5\t19\t19\t10\t10\tFABP4|PYCR1|RTKN2|SLC6A4|FHL1|FMO2|RGCC|ST8SIA6|LIMS2|RAMP2|CES1|TAL1|JAM2|EMP2|STXBP6|TCF21|IQSEC3|SERTM1|PTPN21|NECAB1|NCKAP5|EDNRB|FAM83A|COL10A1|UPK3B|TEK|SASH1|SIRPB1|ACVRL1|PECAM1|LDB2|LIN7A|PRX|KIF26B|ITLN2|CD300LG|MMP11|TNNC1|CAV1|MEX3A|S1PR1|INMT|GYPE|SPOCK2|ARHGAP6|KANK3|CA4|STX11|SGCG|EFNA4|FGD5|HSPA12B|CLEC3B|GREM1|TAMAL",
      "IN|MYZAP|SFXN1|ACADL|ADRB2|FAM107A|CRABP2|ETV4|PLAC9|AGER|PTPRQ|GPRIN1|CLIC5|C10ORF67|ACTN2|ANGPT4|CYP1A2|SLC19A3|THBS2|JPH4|ARHGEF26|EPAS1|THBD|AOC3|ZYG11A|RASIP1|FCN3|WWC2|WNT3A|KL|GRK5|ALDH18A1|DPEP2|RAMP3|GPIHBP1|HIGD1B|GPM6A|FAM189A2|CD36|PTPRB|CLDN18|USHBP1|EFCC1|CCM2L|INKA2|ADM2|MGAT3|GPD1|KCNT2|CAT|PRKCE|SBSPON|CNTN6|ABCA8|GDF10|NMUR1|IGSF9",
      "|MDK|EMCN|GJB2|CTXND1|LGI3|HMGB3|ALKAL2|IQGAP3|TEDC2|SEMA3G|SAPCD2|UBE2C|PTPRH|ARHGEF15|ANOS1|MYOC|RSPO1|RS1|COL11A1|GRIA1|BTNL9|UBE2T|KLB|SOSTDC1|SH2D3C|LRRC36|SPAG4|CTHRC1|CDH5|SFTPC|SH3GL3|PITX2|FGR|ROBO4|PSAT1|NOVA2|SPAAR|CDC25C|CAVIN2|KIF4A|ARHGAP31|LRRN3|OTUD1|ANGPTL1|NPR1|HTR3C|KRT4|TOP2A|TMEM100|STRA6|MCEMP1|SLIT2|ADRB1|GLIPR2|RASAL1|TGM1|D",
      "APK2|C14ORF132|LPL|GOLM1|ERG|FOLR3|GPT2|PHACTR1|PALM2AKAP2|B3GNT3|GSTM5|IGSF10|RCC1|KIF20A|PAICS|STARD13|CALCRL|CLDN5|FOXF1|SCUBE1|GKN2|TGFBR3|CYYR1|CGNL1|SYNJ2|TK1|CDC20|BIRC5|CDCA8|SECISBP2L|PPP1R14B|MYCT1|GIMAP8|AFF3|CCDC141|PEAR1|ANKRD1|FERMT1|ABI3BP|SULT1C4|PGM2L1|WASF3|GPA33|CENPF|DACH1|HSD17B6|SEMA6A|SLC35F2|ZBTB16|COX4I2|COL6A6|EFNA3|PRKG2|",
      "SLC5A9|PTPRM|AHNAK|PDLIM2|WIF1|RAPGEF4|VEPH1|DUOX1|TFR2|LEPR|P2RY6|CD52|CDO1|ANKRD22|GINS2|ARRB1|CYP24A1|NUF2|SLC14A1|NME1|XDH|PKNOX2|MYBL2|KIF2C|FREM3|MS4A7|GRIK4|ATP10B|TRHDE|SEMA5A|ACKR4|TMEM88|PLK1|FANCA|FO681492.1|CBLC|DENND3|SALL4|RXFP1|DLGAP5|ESAM|KCNA4|CLEC14A|TPX2|CHRM1|CAV2|PAFAH1B3|SRPK1|DEPDC1|EXO1|CYP4B1|AMOTL1|SPAG5|CILP2|SLC1A1|HMMR|",
      "EPHA10|ASPA|SPP1|LTBP4|FEZ1|TENT5B|MMRN2|SULT1A1|FGFBP2|CBX7|TSPAN7|KIF14|ANGPTL7|OVCH1|SEC14L6|BMX|SNX22|STARD8|NEK2|SPTBN1|FHL2|KIF18B|E2F8|NHSL1|SLC2A1|PALMD|SH3GL2|METTL7A|PRAM1|HEG1|NXF3|DEPDC1B|HJURP|ASPM|SPN|CRYAB|CLEC1A|CD5L|CST1|EEF1A2|PTPN5|BUB1B|PEBP4|ADCY8|DPP6|FGF10|CEP55|CYBRD1|GCOM1|HBA2|ITGA8|FRMD3|CCN4|PHKA1|MELK|CDC6|CELSR3|DNAJC2",
      "2|COL1A1|TFAP2A|GHR|SLCO1A2|TIE1|PLEKHN1|KDELR3|RRM2|RADIL|NCAPH|RASGRP4|DLC1|MKI67|ERCC6L|ADRA1A|PDK4|SULF1|MAMDC2|CENPI|UHRF1|PPAT|STARD9|AGBL1|STIL|RECQL4|BCHE|TACC1|VIPR1|TMEM177|LAMP3|CENPA|RBP2|PDE5A|TNR|NOTCH4|PITX1|RHOJ|CCNB1|PCDH15|ADAMTS14|LYVE1|SLC39A8|CCNB2|TPPP3|COL5A2|HBB|HNF4G|SESN1|CCDC85A|LMO2|ANLN|AQP4|CPB2|FRMD5|SGO1|MMP13|PLA2G4",
      "F|ABCA12|CORO2B|ORC1|TROAP|SLC16A11|CLIC3|ANO2|RMI2|SCN4B|TOM1L2|SYNM|GYPC|MFNG|SEMA6D|DNASE1L3|CA9|CRTAC1|MFAP4|CAVIN1|HSPB8|TNFRSF21|CKAP2L|ARHGEF39|MASP1|ZWINT|EZH2|TNS1|SLIT3|SLC24A4|SPC24|BMPER|TMPRSS4|LHFPL6|TMEM184A|C1QTNF7|ECSCR|SPTBN2|ADAM12|PLA2G1B|AATK|KIF17|RHBDL1|ANGPT1|KIF11|B4GALNT4|SOX7|GAD1|TRPV2|PKMYT1|PTTG1|OCIAD2|SFTPD|FUT2|THSD",
      "1|RETN|OSCAR|FAT3|PTCRA|ASF1B|GPX3|HSPB6|HELLS|PI16|GINS1|SSTR1|MARCO|ADCY4|CHEK1|TINCR|CENPU|CDT1|ADGRF4|FAM110D|ITGA11|XAGE2|GIMAP1|GPR17|NDC80|S1PR4|DNASE2B|P3H4|STX1A|VEGFD|PDIA4|ADAMTS8|LGR4|LRP2BP|MARCKSL1|AURKB|CYP27A1|IQANK1|ECRG4|CHRM2|SYT15|IL3RA|TUBB1|STEAP1|BMP8A|NPNT|XRCC2|FHL5|SEC14L3|TIMP1|AGRP|PREX2|NLN|ONECUT2|AVPR2|ZFP69B\tCENPF|CC",
      "NB1|KIF14|FAM83A|DLGAP5|KIF20A|PRKCE|CEP55|ASPM|SLC2A1|ANLN|PLK1|NEK2|TPX2|KIF11|TFAP2A|DEPDC1|CBX7|RRM2|EXO1\t-\tCENPF|CCNB1|KIF14|FAM83A|DLGAP5|PRKCE|KIF20A|CEP55|SLC2A1|ASPM|PLK1|ANLN|KIF11|TPX2|NEK2|TFAP2A|DEPDC1|TRHDE|CBX7|EXO1\tnone_linear\t0.25\tlambda.min\t9\t70\t25\t0.713619402985\t0.631996268657\t1072\t13.8720864437\t7|17|21|25|27|33|36|40|41|43|55|64",
      "|66|67|71|81|84|88|90|98|101|104|107|108|113|120|125|131|135|145|146|160|162|164|186|188|191|213|217|219|222|223|225|232|233|237|240|248|250|254|256|261|272|275|276|277|280|282|283|291|299|300|303|304|314|320|338|342|343|349\t136|44|2|110|76|4|88|102|39|54|68|78|126|108|96|39|20|116|23|70|122|28|128|74|10|104|118|6|15|28|100|32|120|80|48|94|130|106|",
      "61|114|28|34|18|134|138|61|52|124|8|90|64|132|15|12|92|57|112|98|50|36|23|82|85|66|42|46|140|57|72|85\t130|50|6|78|42|2|52|110|56|74|100|66|126|80|106|86|8|122|28|22|104|20|136|90|16|128|134|26|46|34|114|58|82|54|62|92|108|72|18|120|14|116|10|132|138|64|94|118|84|102|76|96|12|44|48|88|124|68|32|98|30|112|60|36|4|40|140|70|24|38"
    ),
    paste0(
      "6\t1\t15\t15\t10\t10\tFABP4|PYCR1|SLC6A4|FHL1|RTKN2|SERTM1|AGER|FAM83A|MMP11|COL10A1|LIMS2|ETV4|TAL1|RGCC|UPK3B|SPOCK2|INMT|PTPN21|PLAC9|PTPRQ|TCF21|ITLN2|NCKAP5|STXBP6|EMP2|GREM1|ST8SIA6|TNNC1|CD300LG|SLC19A3|CRABP2|KLB|EDNRB|GPD1|KIF26B|MCEMP1|JAM2|IQSEC3|NECAB1|ACTN2|KANK3|FAM107A|GYPE|PRX|FMO2|ANGPT4|C10ORF67|TEK|RAMP2|ADRB2|WNT3A|CAV1|LIN7A|KL|GPM6A",
      "|EPAS1|EFNA4|SGCG|AOC3|CLIC5|ARHGAP6|CA4|SASH1|STX11|SIRPB1|JPH4|COL11A1|WWC2|RSPO1|EFCC1|THBS2|OTUD1|GRK5|NMUR1|TAMALIN|GRIA1|KCNT2|GJB2|KRT4|GDF10|CTXND1|XDH|SCUBE1|CYP24A1|HSD17B6|PECAM1|CTHRC1|CDO1|PNPLA6|TGM1|SPAG4|ARHGEF26|LDB2|ABCA8|CAVIN2|SFXN1|ACADL|CLEC3B|GPRIN1|ZBTB16|SBSPON|RS1|FAM189A2|NPR1|BTNL9|C14ORF132|PHACTR1|B3GNT3|RAMP3|GPIHBP1|",
      "RASIP1|S1PR1|ACVRL1|MYOC|CCM2L|ALDH18A1|SOSTDC1|FGR|SAPCD2|LGI3|CES1|SH3GL3|DPEP2|KCNA4|PITX2|CCDC141|LRRC36|CAT|CD36|CNTN6|MDK|FOLR3|MGAT3|PRKCE|ANKRD1|HSPA12B|SFTPC|ALKAL2|ADM2|KIF17|UBE2C|GRIK4|FCN3|ADRB1|INKA2|MYZAP|WIF1|SLCO1A2|TEDC2|OVCH1|PTPRH|IGSF10|THBD|LPL|AMOTL1|LRRN3|ARHGAP31|SH3GL2|GKN2|MEX3A|SPN|ZYG11A|RASAL1|ANGPTL1|CDC25C|KDELR3|AFF",
      "3|UBE2T|STRA6|ADRA1A|RETN|FHL2|PEBP4|COL1A1|PRKG2|GPA33|TOP2A|TRHDE|GOLM1|CLDN18|IQGAP3|USHBP1|RADIL|ARHGEF15|KIF4A|SPP1|PGM2L1|HNF4G|PKNOX2|ANGPTL7|SPAAR|FREM3|FO681492.1|KIF20A|SLIT2|CBX7|CD5L|RCC1|CILP2|PI16|SNX22|PLEKHN1|PTPRB|FGF10|CDCA8|GSTM5|MAMDC2|STARD13|DLC1|CCN4|DEPDC1|PRAM1|CYP1A2|SYNJ2|NOVA2|SEMA5A|CA9|PSAT1|TFR2|DACH1|TMEM100|SLC35F2|",
      "ABI3BP|VEPH1|BIRC5|SECISBP2L|TFAP2A|DUOX1|COL5A2|ARRB1|CRYAB|FGD5|SLC2A1|SEMA3G|CDC20|ZNF385B|CBLC|SLC16A11|GPT2|MYBL2|PGM5|BCHE|CCDC85A|LTBP4|PPP1R14B|CHRM1|CGNL1|SH2D3C|NLN|ASPA|ERG|LAMP3|EMCN|ANOS1|ROBO4|DPP6|GINS2|TK1|DENND3|TMEM88|P2RY6|NUF2|E2F8|HMMR|STIL|DNAJC22|ADAMTS14|CDH5|ABCA12|RAPGEF4|CD52|PALM2AKAP2|ADCY8|CYP27A1|ADAMTS8|WASF3|DLGAP5|",
      "HMGB3|FERMT1|SRPK1|PCDH15|PDLIM2|HIGD1B|CCNE1|CST1|PITX1|TENT5B|FILIP1|EEF1A2|SALL4|PAICS|CYP4B1|ITGA8|SEMA6A|DAPK2|COL5A1|SCAI|KIF2C|ADH1B|ANKRD29|MARCO|FAT3|TGFBR3|GAD1|ITGA11|DEPDC1B|EXO1|PLK1|HSPB8|EPHA10|NEK2|FOXF1|GHR|SULT1C4|NHSL1|PDE8B|NME1|STEAP1|PLA2G1B|SULT1A1|BUB1B|CLDN5|HJURP|AK4|ERCC6L|LEPR|CPB2|PDZD2|CENPI|COL3A1|RXFP1|CALCRL|MELK|SE",
      "C14L6|PLA2G4F|KIF18B|SCN4B|C1QTNF6|TMPRSS4|GLIPR2|METTL7A|SLC14A1|TPX2|NLRC4|BMX|ANLN|CENPF|PDIA4|ANKRD22|SLC5A9|RRM2|CAV2|P3H4|RBP2|AGBL1|MFAP4|CDC6|FEZ1|CFD|ATP10B|MYEOV|ESAM|AHNAK|CRTAC1|SYT12|EFNA3|CENPA|HEG1|ECRG4|SULF1|KIF14|STARD9|HBA2|SLIT3|NPNT|PCDH9|MANEAL|ARHGEF39|TACC1|GIMAP8|CORO2B|ORC1|SGO1|LGR4|AGRP|TPPP3|CELSR3|COL6A6|CYYR1|CCNB2|C1",
      "QTNF7|RXRG|LYVE1|MYCT1|UHRF1|NCAPH|SPAG5|AK1|SYT15|CENPU|RASGRP4|CEP55|CGREF1|FBXO32|TOM1L2|TSPAN7|VEGFD|VIPR1|RECQL4|SEMA6D|FGFBP2|PPAT|FAM111B|ASPM|AQP4|MMP13|ANO2|OSCAR|PDK4|OCIAD2|CKAP2L|IGSF9|ADGRF4|PTCRA|FANCA|CCNB1|DNASE2B|BMPER|FRMD3|S1PR4|TRIM71|STARD8|C8B|TNS2|TMEM177|MS4A7|MMRN2|SLC24A4|PAFAH1B3|CHEK1|TNFRSF21|PALMD|CLIC3|NDC80|GRHL3|PTP",
      "RM|CLEC14A|FUT2|TMEM184A|CAVIN1|MARCKSL1|MMP1|TNS1|MAPK4|L1TD1|F11|HSPB6|BMP8A|TRPV2|IL3RA|TBX2|TNXB|EZH2|ALOX5|DES|PODNL1|PEAR1|ABCA3|ACP5|CHRM2|LRP2BP|CDCA3|TROAP|RNF182|GLDN|NXPH3|SKA3|CD101|TNR|MKI67|FAM83D|MS4A15|RHBDL2|HBB|ADAM12|PLCL1|KHDRBS2|SLC39A8|TIE1|RAMP1|GYPC|STX1A|GINS1|ZFP69B|RHBDL1|ALDH2|ZWINT|SPTBN1|TTK|SFTPA1\tKIF14|PLK1|CCNB1|DEP",
      "DC1|NEK2|RRM2|CENPF|EXO1|SKA3|DLGAP5|TRHDE|CKAP2L|TPX2|FAM83A|UBE2T|KIF20A|KIF4A|ABCA3|NUF2|CDCA3\t-\tKIF14|PLK1|CCNB1|TRHDE|DEPDC1|NEK2|CENPF|RRM2|DLGAP5|EXO1|TPX2|SKA3|NUF2|ABCA3|CKAP2L|ANLN|UBE2T|FAM83A|KIF20A|KIF4A\tpack_nonlinear\t0.25\tlambda.min\t9\t71\t26\t0.653377630122\t0.642857142857\t903\t13.8389722337\t12|25|28|31|37|49|51|54|62|68|75|83|84|89|93|9",
      "6|99|103|112|129|134|138|141|145|157|158|160|162|178|193|198|200|201|202|209|212|216|217|232|236|239|240|242|245|246|248|249|251|258|259|266|269|276|282|285|287|294|295|296|299|301|302|314|321|322|329|334|335|339|351|352\t96|102|142|6|110|44|16|2|34|104|126|66|18|108|98|72|48|76|80|62|38|28|52|40|50|122|46|106|124|4|112|94|60|32|120|22|86|70|140|88|",
      "134|56|118|132|136|138|25|78|84|114|25|68|74|90|10|64|30|128|92|12|130|100|20|54|36|82|8|14|116|58|42\t100|86|140|46|142|52|2|40|12|130|136|42|4|64|54|26|62|112|92|10|84|56|68|20|80|88|36|98|132|50|110|70|22|6|128|28|74|44|134|104|118|76|96|138|106|114|34|66|108|78|58|90|48|94|38|120|82|124|102|24|116|126|8|32|14|72|30|60|122|18|16"
    ),
    paste0(
      "6\t2\t16\t16\t8\t8\tFABP4|FHL1|PYCR1|EMP2|RTKN2|LIMS2|GPRIN1|NECAB1|SLC6A4|RAMP2|RGCC|FMO2|KIF26B|CAV1|CD300LG|JAM2|COL10A1|EFNA4|ST8SIA6|TCF21|FAM83A|SGCG|TAL1|TNNC1|STXBP6|UPK3B|MMP11|TEDC2|SERTM1|GRIA1|PRX|MEX3A|ARHGAP6|THBS2|EEF1A2|NCKAP5|INMT|GREM1|CRABP2|ITLN2|GYPE|KANK3|ALDH18A1|CLEC3B|CTHRC1|MDK|PTPN21|MYBL2|HSPA12B|ACVRL1|COL11A1|IQGAP3|ADM2|EDN",
      "RB|ACADL|LDB2|ACTN2|ABCA8|STX11|SFXN1|KIF4A|PTPRQ|GDF10|CAVIN2|ETV4|CLIC5|TEK|ZYG11A|PLAC9|CNTN6|EMCN|PECAM1|LRRC36|UBE2C|SLC19A3|WNT3A|THBD|EFCC1|IQSEC3|BTNL9|ADRB2|CAT|GPM6A|MYZAP|MYOC|TAMALIN|TOP2A|C10ORF67|FAM189A2|KL|KIF20A|STRA6|RASIP1|IGSF9|FAM107A|JPH4|EFNA3|KCNT2|GRK5|SPOCK2|AGER|LIN7A|CA4|HSD17B6|SAPCD2|RASAL1|GJB2|RSPO1|S1PR1|LGI3|GPT2|H",
      "MGB3|AOC3|GOLM1|ANGPT4|SOSTDC1|DPP6|PLK1|TPX2|UBE2T|CDC25C|CES1|HIGD1B|CAV2|PITX2|ADRB1|USHBP1|KRT4|CENPF|SASH1|CDC20|RAMP3|ARHGEF26|SIRPB1|WWC2|PTPRH|ANOS1|NMUR1|TK1|DUOX1|BIRC5|SH3GL3|ABCA12|EXO1|SFTPC|PGM2L1|ALKAL2|PRKCE|CDCA8|FGD5|DLGAP5|IGSF10|CLDN18|ABI3BP|TENT5B|LTBP4|MKI67|ARHGEF15|NUF2|PLA2G4F|B3GNT3|RRM2|MGAT3|KIF2C|KIF14|SPAG5|CILP2|ANGP",
      "TL1|SBSPON|NCAPH|ASPA|DAPK2|SEC14L6|INKA2|CTXND1|KLB|RS1|SCUBE1|SLIT2|ATP10B|SEMA3G|UHRF1|MELK|PPP1R14B|TPPP3|KIF18B|EPAS1|ASPM|CD36|FANCA|SYNJ2|CENPI|CCM2L|FCN3|GPD1|IL11RA|BUB1B|GPA33|ERCC6L|AFF3|HELLS|WASF3|DEPDC1|SPAAR|SCN4B|SPP1|PSAT1|CEP55|NPR1|ASF1B|GKN2|FREM3|SPAG4|PHACTR1|HJURP|ROBO4|GLIPR2|SPC24|DPEP2|CDC6|VEPH1|RCC1|KIF11|ORC1|SEZ6L2|TRO",
      "AP|PPP1R14D|TFR2|SRPK1|ANKRD22|PKMYT1|CYYR1|KCNA4|PEBP4|FOXF1|ECSCR|MAMDC2|CRTAC1|C1QTNF6|GINS2|MARCKSL1|E2F8|ADAM12|TGFBR3|LRRN3|FGR|SGO1|MCEMP1|ARRB1|CCNB2|TACC1|SNX22|TMEM88|TGM1|CST1|FOLR3|ANLN|CCDC141|ZWINT|CGNL1|CDH5|PAFAH1B3|MYCT1|P3H4|OTUD1|GSTM5|METTL7A|PTPRB|GTSE1|PLA2G1B|SULT1C4|NHSL1|PALM2AKAP2|CYP24A1|CLDN5|B4GALNT4|STIL|SLC2A1|ERG|MCM",
      "4|NEK2|HMMR|TMEM100|BCHE|PALMD|CENPA|SH2D3C|CCNB1|PITX1|SEMA6A|FHL2|DEPDC1B|GPIHBP1|CRYAB|CDT1|AURKB|CD5L|BRIP1|DACH1|RECQL4|CCN4|EPHA10|COL1A1|EZH2|SULT1A1|TRHDE|SHCBP1|TNFRSF21|FERMT1|CACNB4|CELSR3|COX4I2|CDO1|RALGPS2|ZBTB16|CBX7|MCM10|CALCRL|XAGE2|GINS1|ADCY8|RBP2|WIF1|P2RY6|COL5A2|XDH|FEZ1|SLC16A11|PEAR1|SCN7A|FRMD3|FOXM1|ESPL1|PKNOX2|ANGPT1|FO",
      "681492.1|SKA3|CKAP2L|PHKA1|MB|EPHB2|CD52|NOVA2|ARHGAP31|PAICS|ADRA1A|LGR4|SLC1A1|RAPGEF4|C14ORF132|PDLIM2|PTPRM|NPNT|LAMP3|PRKG2|RMI2|C1QTNF7|HNF4G|OCIAD2|CPB2|CDCA3|SH3GL2|SLC35F2|THSD1|KDELR3|ARHGEF39|CLEC1A|LRP2BP|PREX2|AQP4|FGFBP2|SULF1|BUB1|CHAF1B|CAB39L|CENPU|OVCH1|KIFC1|MMP13|AURKA|SECISBP2L|TTK|NME1|CHRM1|NEIL3|ESAM|ADGRF4|PCDH15|GPM6B|COL6",
      "A6|AGBL1|BMX|HROB|CCNA2|NDC80|LHFPL3|PTTG1|STARD9|LEPR|HBA2|CLIC3|SPTBN1|ANGPTL7|RXFP1|TMPRSS4|DENND3|DUOXA1|HBB|AMOTL1|CYP4B1|ITGA8|GIMAP8|ADCY4|NCAPG|GHR|CBLC|CDCA5|ADAMTS8|CLSPN|CLEC14A|KIF23|SESN1|LPL|ITGA11|PDK4|PLEKHN1|FAM83D|ANKRD1|ITPKA|CDCA7|FGF10|SPTBN2|C13ORF46|SLCO1A2|STARD13|XRCC2|PDIA4|SALL4|EPN3|LMO2|TENM4|GALNT14|IL3RA|PRAM1|CCNE1|T",
      "SPAN7|SLC5A9|SPN|MTURN|HTR3A|BMP8A|PTPN5|MFAP4|COL5A1|ERO1A|CDK5R1|ORC6|HSPB6|GRIK4|AHNAK|TRIM71|PPAT|SLC39A8|CHEK1|TINCR|SFTPD|KIF17|TFAP2A|RADIL|ECRG4|SOX7|ALDH2|ACKR4|F11|SLC24A4|SOX4|ACOXL|ANO2|TNS1|VEGFD|FAM111B|HSPB8|SLC46A2|TIE1|CCDC85A|TMEM184A|CORO2B|CCNF|RASGRP4|ANKRD29|KCNN4|MS4A7|ZFP69B|ODAM|GCOM1|RHOJ|SEC14L3|FAP|ONECUT2|HBA1\tPRKCE|CCN",
      "B1|KIF14|CCNA2|FAM83A|GTSE1|TRHDE|SULT1A1|CBX7|ANOS1|PDLIM2|ABCA8|EXO1|TNS1|ANLN|MTURN|PTPN5|TPX2|RRM2|LMO2\t-\tPRKCE|CCNB1|KIF14|CCNA2|TRHDE|FAM83A|ANLN|GTSE1|TNS1|SULT1A1|ABCA8|MTURN|ANOS1|CBX7|PDLIM2|EXO1|TPX2|RRM2|ERCC6L|KIF20A\tnone_linear\t0.75\tlambda.min\t9\t71\t26\t0.665186500888\t0.657193605684\t1126\t15.0900432514\t7|11|13|15|18|23|29|30|33|35|36|39|",
      "42|57|58|63|64|77|81|97|100|101|113|114|119|120|125|127|130|139|142|144|161|166|168|170|176|177|179|184|189|195|197|213|229|234|237|253|256|264|265|268|274|277|278|281|284|286|288|291|298|300|303|306|307|317|325|330|340|342|345\t132|22|140|40|138|56|69|114|2|142|81|42|46|27|34|65|69|4|24|59|134|128|8|14|106|108|121|31|50|121|16|38|126|99|62|46|118|1",
      "24|53|84|8|12|36|110|136|116|53|81|59|8|112|102|91|87|130|18|94|73|91|31|20|96|77|77|65|27|46|99|73|87|104\t128|18|134|36|136|96|56|112|4|138|74|76|8|46|30|98|68|12|70|14|140|104|20|48|120|106|130|78|58|124|38|50|132|114|28|54|94|86|110|72|22|34|88|66|142|102|80|60|84|10|126|42|116|64|24|52|32|26|100|92|6|108|44|40|16|2|62|82|122|90|118"
    ),
    paste0(
      "6\t3\t17\t17\t10\t10\tFABP4|COL10A1|PYCR1|SLC6A4|AGER|FHL1|UPK3B|SERTM1|GREM1|MMP11|RTKN2|LIMS2|EMP2|PLAC9|FAM83A|RAMP2|RGCC|KIF26B|ACTN2|TNNC1|FAM107A|CRABP2|CAV1|CD300LG|COL11A1|TCF21|CLEC3B|INMT|EFNA4|PTPRQ|TAL1|PTPN21|JAM2|CA4|C10ORF67|ST8SIA6|STXBP6|NECAB1|EFCC1|JPH4|SGCG|PITX2|NCKAP5|PRX|ARHGEF26|IQSEC3|KANK3|CTHRC1|GYPE|ANGPTL1|GPM6A|ITLN2|ARHGAP6",
      "|ACADL|EPAS1|THBS2|WNT3A|FMO2|ALKAL2|SH3GL3|CAT|MCEMP1|STX11|SBSPON|EDNRB|SPP1|GRK5|KRT4|RSPO1|SFXN1|GPD1|MYOC|ADRB2|GPRIN1|CLIC5|SPOCK2|BTNL9|TEK|HBA2|HSPA12B|CILP2|THBD|TOP2A|GRIA1|NMUR1|SIRPB1|LIN7A|FAM189A2|UBE2C|GDF10|AOC3|RASIP1|ABCA8|KLB|LDB2|SLC51B|MEX3A|SOSTDC1|USHBP1|TAMALIN|GPIHBP1|CTXND1|SLC16A11|ETV4|MGAT3|FCN3|ADM2|ARHGEF15|SEMA6A|MDK",
      "|MYZAP|CNTN6|ERCC6L|FOLR3|RS1|UBE2T|MYBL2|CCM2L|HIGD1B|KIF20A|NPR1|WWC2|SCUBE1|STRA6|GKN2|PPAT|IQGAP3|TEDC2|INKA2|LGI3|ACVRL1|KCNT2|KL|SASH1|WIF1|SLC19A3|ANGPT4|HBB|SFTPC|S1PR1|CDC25C|PSAT1|HTR3C|NUF2|CYP4B1|PECAM1|CLDN18|HMGB3|CES1|FEZ1|GPA33|ZYG11A|IGSF10|CD36|BIRC5|OTUD1|SPAAR|PLA2G1B|PGM2L1|DES|GJB2|PRKCE|SAPCD2|RAMP3|TFR2|B3GNT3|TPX2|TMEM88|RA",
      "SAL1|ANKRD22|DLGAP5|KIF4A|PKNOX2|TENT5B|CAVIN2|EMCN|RCC1|ATP10B|HJURP|ANLN|CLDN5|P2RY6|GINS2|ASPM|BCHE|CRYAB|ADRB1|ADAM12|EXO1|DEPDC1B|DEPDC1|RBP2|KIF14|SPAG4|CST1|PHACTR1|ABCA12|LRRC36|PLK1|MMP12|XDH|HMMR|STIL|TGM1|LEPR|SH3GL2|PRAM1|OVCH1|SRPK1|CHRM1|DAPK2|CDC20|CDH19|DUOX1|MYCT1|SULT1C4|SULT1A1|FO681492.1|AGBL1|SLC24A4|CDC6|PRKG2|LTBP4|MELK|ALDH1",
      "8A1|SEMA3G|ERG|CLIC3|CDCA8|PEBP4|DACH1|GSTM5|ANGPTL7|PDLIM2|ZBTB16|TK1|NHSL1|PALMD|BUB1B|CAV2|CCN4|ROBO4|CYP24A1|COL1A1|CYP1A2|PHKA1|CBLC|KIF18B|AFF3|FGR|FREM3|CKAP2L|DPEP2|KCNA4|KIF2C|CEP55|SPAG5|BUB1|HSPB6|ORC1|SGO1|UHRF1|PTPRB|WASF3|CENPI|PLA2G4F|SLCO1A2|TSPAN7|SLIT2|CDH5|HBA1|CENPA|CENPF|TRHDE|GOLM1|TMEM100|RXFP1|ADH1B|NDC80|FOXF1|IL3RA|SLC35F2",
      "|NOVA2|SH2D3C|CA9|PAICS|CCNB2|PTPRH|LRRN3|MMP13|FGFBP2|ADAMTS8|CRTAC1|GLIPR2|XRCC2|NEK2|CCNB1|SYNJ2|NEIL3|CORO2B|SOX17|RETN|ABI3BP|GINS1|ASPA|IGSF9|BRIP1|GPBAR1|FXYD6|RADIL|AURKA|MYO7B|PCDH15|MAMDC2|KIF17|MASP1|COL5A2|HSD17B6|CPB2|PITX1|CDO1|SLC5A9|CYYR1|SCN4B|TMPRSS4|E2F8|TROAP|NCAPH|MKI67|ANKRD1|PPP1R14B|CHEK1|C1QTNF7|SEC14L6|PI16|EZH2|AHNAK|RRM2",
      "|GPT2|COX4I2|GHR|DPP6|ARRB1|RECQL4|ADCY8|LPL|KIF11|SCARA5|GRIK4|TGFBR3|TPPP3|FERMT1|NHS|VEPH1|ANOS1|POLQ|ARHGEF39|EPHA10|ADGRF4|SLC2A1|CCDC141|RASGRP4|STARD9|KIF23|SYT12|CAMP|CFD|AK1|VIPR1|LMO2|SKA3|MARCO|PTTG1|ADRA1A|BMX|EFNA3|AURKB|CCNA2|HYAL1|NETO1|SNX22|LYPD1|FHL2|FUT9|C13ORF46|XAGE2|CCDC85A|LAMP3|ADAM8|GPR17|FAM110D|CBX7|C14ORF132|SHCBP1|MAPK4",
      "|PEAR1|FAP|TUBB1|BMP8A|AQP4|ASF1B|SLC46A2|NCAPG|PTH1R|ITGA11|VEGFD|TFAP2A|CALCRL|CLEC14A|PLEKHN1|METTL7A|FANCA|CGNL1|ARHGAP31|CDC45|MFAP4|SLC14A1|CENPU|FGD5|ADAMTS14|SYNM|TTK|PALM2AKAP2|CD5L|FGF10|SYT15|RAPGEF4|STX1A|LRP2BP|MCM10|ADAMTSL4|CDCA2|RBP4|EEF1A2|SPC24|FAM83D|DENND3|CDCA3|AGRP|COL3A1|SEMA6D|TBX4|HSPB8|TBX2|F10|ANKRD29|TBC1D2|HELLS|GTSE1|N",
      "PNT|SPN|PKHD1L1|CELSR3|AATK|SPTBN1|MTARC2|PDK4|STEAP1|KCNK3|CD52|CDCA5|FOXM1|NME1|RMI2|SECISBP2L|S1PR4|ZWINT|CCNE1|CDKN3|KDELR3|FOXP3|LYVE1|TIE1|HROB|CGREF1|GIMAP8|SLIT3|C1QTNF6|RGS17|AMOTL1|MAD2L1|MMP1|THSD1|RAD54L|KNL1|CHRM2|FAM111B|ZNF385B|PAFAH1B3|ECRG4|SULF1|C1ORF115|MMRN2|ALPK2|SMAD9|NXPH3|GCOM1|RUNX2|ALDH2|TOM1L2\tFAM83A|CCNB1|KIF14|SLC2A1|GT",
      "SE1|C1QTNF6|TRHDE|CENPF|ANLN|TPX2|DLGAP5|PLK1|PRKCE|RRM2|CBX7|CEP55|CHEK1|KIF20A|CDKN3|CCNA2\t-\tFAM83A|KIF14|CCNB1|SLC2A1|GTSE1|C1QTNF6|TRHDE|CENPF|ANLN|TPX2|PLK1|DLGAP5|CBX7|PRKCE|CEP55|CHEK1|RRM2|CCNA2|CDKN3|DEPDC1\tnone_linear\t0.25\tlambda.1se\t0\t70\t25\t0.625\t0.622081712062\t1028\t0.0\t6|22|26|52|55|59|65|66|72|73|76|78|80|85|86|87|91|92|95|104|107|110|",
      "115|121|124|131|132|136|140|143|146|147|150|151|155|165|167|175|188|191|206|214|221|227|230|233|235|238|241|252|254|257|261|262|272|280|283|289|290|297|309|311|313|315|323|324|331|333|336|338\t122|110|96|20|56|70|116|128|65|92|89|9|58|28|138|18|86|124|120|24|126|114|68|4|81|2|44|74|81|35|72|100|60|102|112|89|77|108|65|130|26|22|42|13|13|134|118|106|",
      "104|84|62|35|132|46|9|96|35|77|51|16|51|35|140|30|48|96|40|6|54|136\t126|110|96|20|56|70|122|124|65|92|89|9|60|30|138|18|86|120|118|22|128|114|68|4|81|2|42|74|81|35|72|100|58|102|112|89|77|108|65|130|24|26|48|13|13|136|116|106|104|84|62|35|132|44|9|96|35|77|51|16|51|35|140|28|46|96|40|6|54|134"
    ),
    paste0(
      "6\t4\t24\t24\t7\t7\tPYCR1|FABP4|FAM189A2|UPK3B|RTKN2|FHL1|SLC6A4|EMP2|NPR1|JAM2|FAM83A|TCF21|COL10A1|PTPN21|GRK5|SERTM1|TAL1|GPM6A|GREM1|ITLN2|CLIC5|CES1|ARHGAP6|GPRIN1|LIMS2|MEX3A|STX11|CAV1|TNNC1|EFNA4|STXBP6|SGCG|PTPRQ|KIF26B|FMO2|WWC2|ST8SIA6|CD300LG|RGCC|MMP11|NECAB1|EDNRB|CALCOCO1|GPD1|RASAL1|INMT|KANK3|SASH1|IQSEC3|KL|SH3GL3|MDK|GYPE|PECAM1|KLB|AN",
      "KRD22|RSPO1|NCKAP5|TEK|MGAT3|SPOCK2|STRA6|CRABP2|FAM107A|ACTN2|GPIHBP1|SOSTDC1|C10ORF67|LDB2|SCUBE1|ARHGEF15|CCM2L|ARHGEF26|SIRPB1|NHSL1|CA4|CAT|KCNT2|GOLM1|IGSF10|EFCC1|ANGPTL1|CTHRC1|EPAS1|ANGPT4|KANK2|PHACTR1|PLAC9|PRX|BIRC5|WNT3A|CDC25C|CD36|GKN2|MYZAP|BTNL9|UBE2C|LGI3|MYOC|ACADL|ETV4|PITX2|AOC3|ABCA8|GSTM5|UBE2T|SAPCD2|SFXN1|COL11A1|INKA2|CLEC",
      "3B|ALKAL2|PSAT1|AGER|SPAAR|TEDC2|TOP2A|JPH4|LRRC36|CNTN6|MYBL2|P2RY6|DUOX1|VEPH1|THBD|SULT1A1|ADM2|ASPA|ADRB2|DENND3|CAVIN2|SPAG4|PLA2G4F|PDLIM2|GRIA1|SECISBP2L|S1PR1|RS1|CLDN18|ZYG11A|AGBL1|GDF10|GINS2|DACH1|HSPA12B|STARD9|ARHGAP31|RASIP1|LIN7A|FGF10|RAMP2|KRT4|KIF4A|MCEMP1|EXO1|DEPDC1B|TAMALIN|TGM1|CCN4|TK1|SLC39A8|FO681492.1|FGR|GJB2|PPP1R14B|SB",
      "SPON|METTL7A|HIGD1B|SGO1|STEAP1|PRKG2|CCDC141|HJURP|TOM1L2|SPP1|PLA2G1B|KIF18B|DLGAP5|CTXND1|DPEP2|KIF20A|PKNOX2|HMMR|B3GNT3|LRRK2|ACVRL1|ZBTB16|CDCA8|SRPK1|NUF2|HMGB3|RASGRP4|PTH1R|PEBP4|ACKR4|USHBP1|ADRB1|THBS2|IQGAP3|FCN3|PTPRB|OTUD1|MAPK4|TRIM58|CDH5|SLC19A3|FERMT1|KIF2C|STIL|C14ORF132|SFTPC|PRKCE|HSD17B6|CPB2|CILP2|AATK|MELK|SLIT3|CENPA|ATP10B",
      "|STX1A|MARCO|CORO2B|CDC20|HYAL1|CGNL1|GFOD1|DEPDC1|FREM3|HTR3C|LAMP3|ERG|RRM2|SLIT2|TNS2|AARD|EMCN|SEMA6D|FOLR3|PALM2AKAP2|PITX1|PTPRH|SALL4|PAICS|KCNA4|ANO2|LPL|IGSF9|TMEM177|PDK4|TNS1|LMNB1|ROBO4|TFR2|CCNB1|CLEC14A|PEAK1|NCAPH|TMEM100|FAT3|ALDH18A1|TPX2|ANLN|FGFBP2|SYNJ2|CYP4B1|BMP8A|TACC1|CDC6|CYYR1|CYP24A1|RXFP1|ERCC6L|PPAT|ARRB1|NMUR1|MYCT1|ST",
      "ARD13|EZH2|CENPI|PGM2L1|FGD5|AHNAK|CENPU|NME1|PTPRM|TGFBR3|RCC1|AQP4|TGFBR2|SEC14L6|GPT2|ESAM|PLK1|WIF1|PDZD2|ANGPTL7|KIF14|PIMREG|TSPAN7|C13ORF46|TMPRSS4|ASF1B|TRIM71|CLIC3|BUB1B|HSPB6|SPAG5|LRP2BP|CDO1|ASPM|SLC24A4|CCNB2|TPPP3|CLDN5|SCN4B|CAVIN1|CRTAC1|DPP6|MAMDC2|FRMD3|ADAMTSL4|UHRF1|GIMAP8|SLC16A11|SEMA3G|AMOTL1|CYP1A2|NOVA2|BCHE|GPA33|ZNF385B|",
      "GRIK4|NDC80|SESN1|ANKRD1|ACACB|ABCA3|NEK2|TMEM88|PAFAH1B3|CBX7|KPNA2|DLC1|DAPK2|E2F8|CKAP2L|MARCKSL1|CAV2|BUB1|CDKN3|SH3GL2|PEAR1|LTBP4|GTSE1|SPTBN1|CENPF|RBP2|ALDH2|SLC2A1|LRRN3|FOXF1|AFF3|SKA3|XDH|NCAPG|ADGRF4|ABCA12|MFAP4|ABI3BP|PTTG1|CEP55|TRHDE|PXMP4|FUT2|GINS1|CST1|FAM83D|HEG1|NPNT|C1QTNF7|PALMD|TUBB1|COL1A1|GLIPR2|SPRED3|TRPM8|IHH|AVPR2|BMX|",
      "ADAMTS8|EFNA3|DUOXA1|MMRN2|MS4A15|FEZ1|ADARB1|SLC11A1|SYT15|SLC27A3|COL5A2|LIMCH1|FHL5|SH2D3C|PDCD2L|ADRA1A|TENT5B|OCIAD2|OVCH1|COL6A6|KIF11|WASF3|CYBRD1|AK1|ORC1|SFTPA1|SULT1C4|HSPB8|RAMP3|MTARC2|MMP12|PRAM1|ADH1B|KIF17|ECRG4|CA9|P3H2|TFAP2A|CHRM1|MAD2L1|AURKB|FANCA|TNFRSF18|TROAP|FAP|SPC24|RMI2|CD5L|FHL2|SEMA5A|PCOLCE2|RHOJ|PKMYT1|XRCC2|CCDC85A|R",
      "GS17|NIM1K|NEBL|EPHB2|ADAM12|PREX2|EPN3|SEMA6A|CDC45|BRIP1|XAGE2|SLC35F2|CBLC|HHIP|SPARCL1|SLC5A9|CELSR3|TNR|RALGPS2|SOX4|DNAJC22|CCNA2|PCDH15|ALPP|OSCAR|ITGA8|ESCO2|SYT12|RAPGEF4|TMEM156|B4GALNT4|ARHGEF39|SUSD2|CRYAB|TBX4|HELLS|GHR|SLC14A1|ERO1A|PTPN5|RASGRF1|MKI67|RADIL|TIE1|CDCA5|ZFP69B|RXRG|VEGFD|TTK|HNF4G|PHKA1|MMP13|NOTCH4|SLCO1A2|DES\tFAM83A|",
      "CCNB1|TFAP2A|KIF14|CCNA2|CBX7|CENPF|KIF20A|GTSE1|PLK1|PTPRH|RRM2|SLC2A1|SH2D3C|PRKCE|ANLN|KIF11|UBE2T|DLGAP5|TPX2\t-\tFAM83A|CCNB1|TFAP2A|KIF14|CCNA2|PLK1|CBX7|CENPF|KIF20A|GTSE1|PRKCE|KIF11|SLC2A1|SH2D3C|DLGAP5|RRM2|TPX2|ANLN|HJURP|PTPRH\tnone_nonlinear\t0.75\tlambda.1se\t7\t70\t25\t0.642391304348\t0.640217391304\t920\t3.5532612856\t3|5|8|9|10|14|16|17|24|27|3",
      "2|40|43|44|45|46|47|48|53|56|60|69|70|71|88|90|94|106|117|123|133|148|149|152|154|159|171|173|183|185|187|190|194|205|207|208|210|211|215|220|224|225|228|243|244|247|260|263|267|270|271|293|312|316|318|326|337|341|346|349\t6|91|58|78|98|8|88|80|74|54|130|108|60|95|47|134|54|118|37|20|29|122|114|82|132|13|62|128|120|138|54|47|37|18|29|42|110|84|106|1",
      "16|95|42|101|2|34|70|42|126|67|140|91|16|112|22|24|136|86|124|26|32|64|4|13|67|10|50|104|101|76|72\t8|88|64|76|108|20|86|78|34|44|130|120|66|84|38|118|56|112|74|22|40|136|104|90|128|14|82|126|124|134|80|30|50|6|32|46|106|62|102|116|132|54|96|18|28|68|42|122|52|140|98|2|94|12|58|138|100|110|24|72|26|16|10|60|4|36|114|92|70|48"
    ),
    paste0(
      "6\t5\t19\t19\t6\t6\tFABP4|SLC6A4|PYCR1|UPK3B|SERTM1|AGER|RTKN2|FHL1|FAM83A|GREM1|CAV1|EMP2|COL10A1|MMP11|CRABP2|CD300LG|WWC2|PTPRQ|KIF26B|EFNA4|ACTN2|TCF21|SGCG|NCKAP5|PTPN21|ST8SIA6|CA4|STXBP6|GPRIN1|LIMS2|TNNC1|KCNT2|RGCC|LIN7A|TAL1|FMO2|INMT|PLAC9|C10ORF67|ARHGAP6|NECAB1|JAM2|ITLN2|FAM107A|GYPE|PRX|SPOCK2|ADRB2|WNT3A|RAMP2|EDNRB|TGM1|SOSTDC1|EPHA10|FA",
      "M189A2|GPM6A|CLEC3B|STX11|MDK|KANK3|EFCC1|B3GNT3|CLIC5|ACADL|SLIT2|ARHGEF26|KL|PECAM1|SH3GL3|IQSEC3|SBSPON|RSPO1|IGSF10|SFXN1|TEK|CES1|RASAL1|COL11A1|FCN3|LRRN3|MYOC|LGI3|BTNL9|GRIA1|AOC3|GKN2|JPH4|CAT|TFR2|CTHRC1|GRK5|GDF10|HSPA12B|INKA2|GPD1|RS1|KRT4|CNTN6|PTPRH|SASH1|CTXND1|THBD|CLDN18|CCM2L|ATP10B|ETV4|SLC19A3|SIRPB1|EPAS1|MEX3A|SFTPC|ABCA8|ACV",
      "RL1|LDB2|LRRC36|ARHGEF15|ANGPTL1|PRKCE|SPAAR|TAMALIN|MCEMP1|STRA6|ZYG11A|EMCN|ALKAL2|RAMP3|PGM2L1|USHBP1|KLB|ADRB1|MGAT3|UBE2C|NMUR1|S1PR1|PITX2|DUOX1|TENT5B|XDH|SCUBE1|GJB2|TEDC2|FREM3|CAVIN2|ANOS1|PITX1|CDC25C|RASIP1|THBS2|SPP1|ANGPT4|ADCY8|EEF1A2|LPL|NPR1|IQGAP3|CD36|CLEC1A|WIF1|RCC1|PTPRB|DACH1|MYZAP|TRHDE|ADM2|GPIHBP1|SPAG4|PHACTR1|KIF20A|UBE2",
      "T|KCNA4|PRKG2|BCHE|PEBP4|SAPCD2|FOLR3|TMEM100|SULT1A1|CRYAB|PKNOX2|GOLM1|EFNA3|TMPRSS4|CDO1|TPPP3|SEMA3G|TOP2A|CAV2|GPA33|CST1|PSAT1|TMEM88|HIGD1B|ROBO4|ZBTB16|METTL7A|ALDH18A1|LGR4|SLCO1A2|ARRB1|GPT2|CALCRL|KIF4A|PODXL2|WASF3|CDH5|PLEKHN1|GLIPR2|ERCC6L|PALM2AKAP2|FEZ1|CHRM1|CGNL1|PPP1R14D|FERMT1|SEMA6D|RXFP1|PALMD|PPP1R14B|DLGAP5|SYNJ2|CPB2|CRTAC1",
      "|CBX7|CORO2B|MYCT1|ANGPTL7|DPEP2|ABCA12|OTUD1|BMX|CCDC141|DPP6|C14ORF132|ADGRF4|PLA2G4F|TMEM184A|FOXF1|ANKRD1|OVCH1|STARD13|FGR|TK1|CGREF1|SEC14L6|GSTM5|EXO1|HBA2|NHSL1|HMGB3|MYBL2|FAT3|SLC16A11|ABI3BP|ASPA|GRHL3|SLC2A1|SEMA6A|GINS2|FO681492.1|CYP4B1|ARHGAP31|RBP2|CYP24A1|BIRC5|NUF2|KDELR3|CILP2|SH3GL2|AFF3|HSD17B6|ANKRD22|VEPH1|KIF17|CYYR1|COL6A6|",
      "IGSF9|PTPN5|SGO1|AQP4|CCDC85A|MAMDC2|GHR|ANLN|CHRM2|PLK1|SRPK1|FRMD3|PLA2G1B|KCNN4|ERG|PDLIM2|CD5L|PDK4|ADRA1A|P2RY6|SNX22|LTBP4|ID4|ECRG4|HJURP|FGF10|TMEM177|CDCA8|HMMR|GPM6B|CAMP|CDC20|HBB|STIL|PAFAH1B3|NME1|SH2D3C|VIPR1|SALL4|GRIK4|ADAMTS14|TFAP2A|AGBL1|AGTR1|NPNT|HTR3A|DEPDC1|FGD5|CLIC3|TPX2|NOVA2|DAPK2|ADH1B|SULT1C4|DES|CCN4|PHKA1|CLEC14A|SLC3",
      "5F2|DEPDC1B|CDC6|STX1A|FGFBP2|CBLC|KIF18B|FHL2|ANGPT1|CENPI|ST6GALNAC3|LAMP3|PLEK2|RRM2|ANXA8L1|E2F8|BUB1B|GIMAP8|SCN4B|DLC1|XAGE2|DENND3|BCL2L15|GYPC|RAPGEF4|RADIL|OCIAD2|SLC24A4|LIMCH1|CAVIN1|KIF14|KIF2C|SYT12|GPBAR1|SECISBP2L|PAICS|TACC1|MELK|TUBB1|CCNB2|PCDH15|CLDN5|PDIA4|PPAT|COL5A2|BMPER|CELSR3|SLC5A9|CCNB1|FUT2|TGFBR3|SLIT3|COL1A1|ASPM|IL3RA",
      "|PEAR1|SPTBN1|CENPA|NECTIN4|NCAPH|DNAJC22|BDNF|STARD9|LRP2BP|SYT15|CACNA2D2|PKHD1L1|BMP8A|KHDRBS2|SPAG5|HNF4G|CENPF|PTTG1|SLC14A1|RETN|HEG1|AVPR2|NEK2|ACSS3|ORC1|PDZD2|C1QTNF6|RMI2|CCNE1|MMP12|ADAMTS8|VEGFD|ACKR4|AHNAK|COLEC10|CAB39L|STEAP1|TSPAN7|FRMD5|RASGRP4|CA9|GPC3|LMO2|CEP55|ARHGEF39|HSPB6|LIFR|ITPKA|ZFP69B|SEC14L3|UNC5CL|AMOTL1|MASP1|AK1|ITG",
      "A11|DUOXA1|PRAM1|RGS17|LYPD1|FPR2|UHRF1|THSD1|EZH2|LEPR|TNFRSF21|FANCA|FGFR4|TOM1L2|TCEAL2|WFS1|ALPP|SPC24|SLC39A8|SKA3|CKAP2L|CDH3|SPN|ASF1B|AATK|ESAM|SYNM|HBA1|TIE1|GCNT3|SFTPA1|RHBDL1|MARCO|PID1|FAM111B|EPHB2|MKI67|MFAP4|ZWINT|ADAMTSL4|TROAP|SLC46A2|KIF11|MAPK4|PI16|ANO2|FGF2|TTK|PPP1R15A|NDC80|NEIL3|CFD|CHAF1B|ADAM12|RALGPS2|SYN2|RHOJ|PCDH9\tKIF",
      "20A|CENPF|PLK1|CCNB1|UBE2T|HJURP|DLGAP5|KIF14|ANLN|TPX2|KIF11|ASPM|NEK2|TFAP2A|TROAP|SKA3|RRM2|CKAP2L|MYBL2|CEP55\t-\tKIF20A|CENPF|PLK1|CCNB1|HJURP|DLGAP5|UBE2T|KIF14|TPX2|KIF11|ANLN|ASPM|NEK2|TFAP2A|TROAP|SKA3|MYBL2|RRM2|FAM83A|CEP55\tnone_linear\t0.25\tlambda.min\t9\t70\t25\t0.653039832285\t0.649895178197\t954\t8.7222066023\t1|2|4|19|20|21|34|38|41|50|61|67|7",
      "4|79|82|98|102|105|108|109|111|116|118|122|126|128|135|137|153|156|163|164|169|172|174|180|181|182|186|192|196|199|203|204|218|219|222|223|226|231|250|255|273|275|279|292|304|305|308|310|319|320|327|328|332|343|344|347|348|350\t114|134|51|90|10|2|4|57|36|104|84|108|124|96|24|73|126|129|94|20|80|6|54|116|51|12|16|77|61|110|122|82|41|30|120|20|41|32|4",
      "6|61|100|86|48|98|136|112|34|88|69|65|8|38|118|14|27|132|69|27|138|102|73|44|57|129|92|77|65|20|140|106\t126|128|82|64|4|10|74|68|46|122|84|78|130|96|32|34|132|140|102|20|90|18|42|94|70|40|62|92|72|112|118|44|76|2|116|6|58|12|36|16|100|56|48|110|136|106|8|108|50|88|60|80|104|52|38|134|24|22|114|124|30|66|28|138|98|14|54|26|120|86"
    ),
    paste0(
      "7\t1\t19\t19\t7\t7\tFABP4|AGER|SERTM1|SLC6A4|PYCR1|UPK3B|FHL1|COL10A1|TCF21|RTKN2|ARHGEF26|WWC2|EFNA4|JAM2|GYPE|FMO2|EMP2|TAL1|MMP11|FAM83A|PTPN21|CAV1|CES1|SASH1|CD300LG|NECAB1|CA4|INMT|LIMS2|ST8SIA6|EPHA10|GREM1|LIN7A|PTPRQ|STXBP6|CRABP2|NCKAP5|EDNRB|ITLN2|LGI3|ARHGAP6|CLEC3B|SLIT2|TNNC1|KIF26B|NHSL1|KANK3|COL11A1|FAM189A2|LDB2|AOC3|GPRIN1|THBD|PECAM1|",
      "KCNT2|SGCG|IQSEC3|ACTN2|ACADL|EFCC1|GRIA1|FAM107A|PLAC9|SFTPC|GPIHBP1|RAMP2|RSPO1|CLIC5|CLDN18|TEK|ABCA8|GPM6A|SPOCK2|RGCC|KL|CD36|MYOC|PRX|ALKAL2|GRK5|WNT3A|MDK|KRT4|ARHGEF15|GDF10|RS1|SOSTDC1|STRA6|STX11|PGM2L1|BTNL9|SIRPB1|SCUBE1|IGSF10|S1PR1|GKN2|ACVRL1|HSPA12B|KLB|USHBP1|CCM2L|ETV4|C10ORF67|PNPLA6|PHACTR1|PDLIM2|B3GNT3|CAT|ZYG11A|STARD13|SFXN1",
      "|RASIP1|CAVIN2|CGNL1|CDH5|EMCN|ANGPT4|ANKRD22|GPD1|ADRB2|JPH4|NPR1|EPAS1|DACH1|PITX2|CNTN6|SBSPON|MNX1|SLC19A3|FO681492.1|ADM2|ACSS3|LRRN3|CTHRC1|C14ORF132|ROBO4|ANGPTL1|MEX3A|UBE2T|DUOX1|PEBP4|TGM1|LRRC36|TFR2|PTPRB|CTXND1|HIGD1B|TSPAN7|WASF3|FCN3|MYZAP|GPA33|SALL4|ERG|CCDC141|UBE2C|SH3GL3|PITX1|PKHD1L1|ANGPTL7|SPP1|SPAG4|SULT1A1|GJB2|RASAL1|AGBL1",
      "|KANK2|SPAAR|KCNA4|CDC25C|SECISBP2L|MCEMP1|ASPA|CST1|INKA2|PTPRM|SLIT3|TEDC2|PKNOX2|CLEC1A|TAMALIN|SAPCD2|GSTM5|PALM2AKAP2|FREM3|PTPRH|CPB2|EFNA3|PRKCE|TMPRSS4|WIF1|COL6A6|IQGAP3|MYCT1|ZBTB16|MGAT3|CYYR1|NMUR1|FOXF1|P2RY6|TACC1|FRMD3|TK1|SLC2A1|AMOTL1|PDK4|SEC14L6|RXFP1|PLA2G4F|SEMA6D|PSAT1|FGF10|CLEC14A|ADCY8|ATP10B|GRIK4|PTPN5|PRKG2|GINS2|ANO2|EE",
      "F1A2|FRMD5|STX1A|TENT5B|ADH1B|AVPR2|RAMP3|PEAR1|FOLR3|ADRB1|LPL|LAMP3|THBS2|HEG1|BIRC5|VEPH1|ARHGAP31|GIMAP8|CLDN5|RAPGEF4|ABI3BP|TMEM100|CYP4B1|PAFAH1B3|CYP24A1|OVCH1|RHOJ|CCDC85A|GHR|TOP2A|CRYAB|MAPK4|AQP4|AHNAK|MYBL2|KIF4A|NME1|KIF20A|LHFPL6|XDH|MMRN2|LYVE1|CALCRL|CILP2|PLA2G1B|CDO1|VEGFD|FEZ1|UTRN|DPP6|OTUD1|AATK|DPEP2|BMX|ARRB1|RBP2|BCHE|SPARC",
      "L1|HSD17B6|PLEKHN1|FGD5|NUF2|ADRA1A|SRPK1|PPP1R14B|GOLM1|TNS1|LRP2BP|TRHDE|ALDH18A1|SEMA5A|SLC24A4|TMEM88|DLGAP5|AFF3|PALMD|EXO1|GPR17|CDCA8|CAV2|F8|TIE1|MTARC2|CRTAC1|METTL7A|LEPR|SLC5A9|RCC1|MAMDC2|CORO2B|ANOS1|NOVA2|ACKR4|DLC1|TFAP2A|SYT15|ADGRF4|CAVIN1|FAM110D|HMMR|SULT1C4|CYBRD1|ADAMTS8|PDE5A|PAICS|ABCA12|STIL|TGFBR3|SYT12|DNASE1L3|DEPDC1|SEMA",
      "3G|GPT2|DEPDC1B|CDC20|HMGB3|NDST1|CA9|SGO1|PCDH15|ADAMTSL3|ANGPT1|HSPB6|SYNJ2|DES|MMP12|ANKRD1|MMP13|STARD9|SLC16A11|FGR|CENPI|SCN4B|ADAM8|ITGA8|HNF4G|DAPK2|HBA2|LTBP4|ERCC6L|HJURP|CD5L|FANCA|FHL2|PLK1|LIMCH1|GUCY1A2|CENPA|KIF18B|SH2D3C|KDELR3|MASP1|SFTPA1|ANLN|SH3GL2|FGFR4|SLC46A2|KIF17|NEBL|DENND3|BCL6B|CACNA2D2|MARCO|BMPER|COX4I2|IGSF9|PID1|PREX",
      "2|DNAJC22|CELSR3|LIMD1|GYPC|CBLC|EZH2|PPAT|SPTBN1|CHRM2|HYAL1|CHRM1|SLCO1A2|TOM1L2|KIF2C|TRIM71|RRM2|ARHGEF39|LGR4|SEMA6A|E2F8|TMEM184A|TPX2|RASGRP4|CDC6|FGFBP2|AK1|PDZD2|THSD1|MELK|XAGE2|F12|BUB1B|RECQL4|ORC1|FAT3|PTH1R|DUOXA1|RETN|MAP7D2|RUNX2|SLC35F2|CCNB2|ESAM|HHIP|LMO2|EEF1AKMT4|SLC39A8|GAD1|PTTG1|ZFP69B|GRHL3|NXPH3|TBX4|L1TD1|NEK2|STARD8|ASF1",
      "B|HSPB8|NCAPH|FUT2|FERMT1|ITGA11|KIF14|TBC1D2|LRRK2|NPNT|SFTPA2|ADAMTS14|RAB3B|SPAG5|OCIAD2|NOS1|ABCA3|STEAP1|HBB|FHL5|CFD|RADIL|CGREF1|GLIPR2|CCNB1|CBX7|SOX7|COL22A1|ID4|SYNM|TNS2|ADARB1|F11|TCEAL2|KCNN4|CD93|CCNE1|TROAP|ALPP|TNXB|NOTCH4|PPP1R14D|SFTPD|CNTFR|C13ORF46|CCN4|ITPKA|CENPF|SKA3|SPC24|TINCR|CLIC3|ASPM|COL1A1|CEP55|ZNF385B\tFAM83A|TFAP2A|C",
      "CNB1|SLC2A1|KIF14|ASPM|CENPF|CEP55|ABCA8|PLK1|TRHDE|PTPN5|TPX2|PRKCE|MAPK4|ANLN|RRM2|KIF20A|ABCA3|DAPK2\t-\tFAM83A|SLC2A1|TFAP2A|CCNB1|KIF14|ASPM|CENPF|CEP55|TRHDE|PLK1|ABCA8|TPX2|PRKCE|ANLN|PTPN5|RRM2|ABCA3|MAPK4|DAPK2|KIF20A\tnone_nonlinear\t0.25\tlambda.min\t9\t71\t26\t0.630029440628\t0.605495583906\t1019\t16.3494813889\t13|20|24|25|26|27|39|40|41|43|50|55|7",
      "3|74|82|83|85|92|97|99|100|104|110|115|116|117|120|129|137|138|145|150|151|152|154|163|166|173|174|177|188|191|192|206|218|219|220|221|229|238|240|247|249|254|255|267|268|279|280|288|291|293|301|304|316|320|326|331|336|346|349\t122|14|54|97|93|38|50|118|60|42|116|79|97|126|76|74|58|112|23|38|124|9|100|72|18|129|104|38|30|45|9|134|114|6|12|106|67|86|",
      "132|108|70|138|45|16|140|90|120|88|129|102|50|142|27|67|56|32|110|3|93|79|20|3|136|23|50|82|27|34|84|64|62\t118|14|4|52|84|8|56|114|102|74|128|62|60|132|66|46|70|126|28|54|122|16|98|86|20|142|112|6|72|96|10|138|116|2|34|78|88|50|110|100|68|120|12|30|124|106|140|104|134|40|94|130|48|76|44|22|64|32|108|80|92|26|136|36|38|82|18|42|90|58|24"
    ),
    paste0(
      "7\t2\t23\t22\t10\t10\tFABP4|FHL1|PYCR1|SLC6A4|COL10A1|RGCC|SERTM1|TAL1|UPK3B|EMP2|RTKN2|LIMS2|PLAC9|FAM83A|MMP11|ACTN2|GREM1|CRABP2|TNNC1|PTPRQ|STXBP6|SGCG|WNT3A|TCF21|FAM107A|INMT|KANK3|ITLN2|EFCC1|PTPN21|KIF26B|PRX|JAM2|RAMP2|GPM6A|TAMALIN|CAV1|GYPE|CD300LG|ST8SIA6|IQSEC3|GDF10|NECAB1|C10ORF67|RASIP1|SBSPON|EDNRB|NCKAP5|FMO2|SEMA6A|CLIC5|SH3GL3|JPH4|EF",
      "NA4|ARHGAP6|THBS2|TEK|CA4|ZYG11A|GPRIN1|ETV4|SCUBE1|SFXN1|SPOCK2|MDK|ACADL|COL11A1|MYZAP|CLEC3B|HMGB3|CTHRC1|MEX3A|FCN3|KRT4|CAVIN2|DPP6|EPAS1|HBA2|CDO1|GPD1|B3GNT3|BTNL9|LDB2|LGI3|PITX2|AGER|ADM2|LIN7A|STX11|ADRB1|MCEMP1|NMUR1|RASAL1|CES1|ABCA8|RAMP3|AOC3|SPP1|GRIA1|RSPO1|TMEM88|RADIL|ANOS1|ADRB2|MYOC|GRK5|CILP2|HSPA12B|FAM189A2|KCNA4|ANGPTL1|KIF1",
      "7|THBD|TENT5B|EEF1A2|WIF1|ARHGEF26|CNTN6|STRA6|ALKAL2|SLC19A3|NPR1|SOSTDC1|ALDH18A1|WWC2|GPIHBP1|PSAT1|INKA2|KL|KCNT2|CCM2L|SH3GL2|ARRB1|MGAT3|SIRPB1|CTXND1|KLB|RS1|ACVRL1|PTPRH|PECAM1|TEDC2|ANGPT4|S1PR1|TRHDE|MAMDC2|FOLR3|SPAAR|SASH1|DUOX1|PRKCE|CRTAC1|XDH|LRRC36|FEZ1|LRRN3|MYO7B|SPAG4|HTR3C|GOLM1|CAT|USHBP1|TGFBR3|ZBTB16|OTUD1|ABCA12|SFTPC|PGM2L1",
      "|CLDN18|ROBO4|IGSF10|CFD|HIGD1B|ARHGEF15|FREM3|CAV2|GJB2|EMCN|ERCC6L|CHRM1|SYNJ2|BCHE|UBE2C|FGD5|TOP2A|SLCO1A2|SLC5A9|HBB|UBE2T|CD36|B4GALNT4|GKN2|SAPCD2|LGR4|LTBP4|IQGAP3|KIF4A|TGM1|PEBP4|ASPA|GSTM5|PTPRB|TFR2|GPA33|ABI3BP|PLA2G1B|CDC25C|GPT2|CCN4|ANKRD22|PTPRM|SLIT2|COL1A1|P2RY6|RCC1|KIF20A|CYP24A1|TENM4|GLIPR2|ADRA1A|ANGPTL7|CYP4B1|FGR|FGF10|ADA",
      "MTS8|PKNOX2|ADCY8|SULT1C4|ATP10B|MYBL2|SLC2A1|PDIA4|ALAS2|CLDN5|C14ORF132|SULT1A1|ECRG4|PHACTR1|RAPGEF4|EXO1|FGFBP2|SLC51B|DACH1|ERG|CST1|CDH5|CLIC3|SCN4B|PDLIM2|RBP2|HBA1|GINS2|DAPK2|AGBL1|PRKG2|BIRC5|NUF2|HYAL1|GRIK4|PPP1R14B|FOXF1|CORO2B|FXYD6|SEMA3G|DLGAP5|SLC16A11|HSD17B6|FO681492.1|PLK1|TMEM100|AFF3|PEAR1|PI16|PLA2G4F|MFAP4|RGS17|DPEP2|FERMT1",
      "|PPAT|CDC20|DEPDC1|DEPDC1B|CCDC141|TNFRSF21|CD5L|ANKRD1|STX1A|PALMD|OVCH1|CDCA8|EPHA10|MMP13|SPAG5|TPPP3|HJURP|ADAM12|CGREF1|PDZD2|MYCT1|EFNA3|C1QTNF7|SH2D3C|OCIAD2|BMX|CYYR1|SRPK1|FHL2|ARHGEF39|SEZ6L2|DES|NOVA2|SYT12|KIF2C|FAT3|IGSF9|CENPF|RXFP1|SEC14L6|CRYAB|NHSL1|CBX7|TK1|COL5A2|STIL|MASP1|ADH1B|VIPR1|TMPRSS4|WASF3|MELK|HSPB8|RETN|HMMR|BUB1B|CCN",
      "E1|METTL7A|GPBAR1|E2F8|CENPI|SNX22|KIF18B|SLC24A4|TPX2|NEK2|FGFR4|HNF4G|XAGE2|VEPH1|HSPB6|SGO1|NPNT|LYPD1|KIF14|CDC6|XRCC2|AGRP|SCARA5|MAPK4|CDH19|ASPM|RBP4|CPB2|CGNL1|PITX1|PLEKHN1|SOX7|PAICS|SALL4|CAB39L|RASGRP4|PRAM1|GCOM1|COX4I2|PDK4|LAMP3|DUOXA1|ARHGAP31|ANO2|MARCO|RRM2|PALM2AKAP2|PHKA1|AQP4|CLEC14A|SLIT3|CALCRL|CCNB2|NCAPH|C1QTNF6|LPL|IHH|ANL",
      "N|NXF3|FAM110D|CDCA7|CKAP2L|SLC35F2|FAP|CCNB1|CENPA|GPR17|MMP1|PCDH15|TSPAN7|CAMP|ITGA11|ITGA8|RMI2|AMOTL1|ADAMTS14|IL3RA|NETO1|TBX4|TUBB1|NHS|CBLC|ORC1|GINS1|ADGRF4|CA9|NOS1|BMP8A|TACC1|KDELR3|KIF11|UHRF1|CEP55|AHNAK|SPTBN1|DENND3|NME1|BUB1|LEPR|SKA3|EPYC|CHRM2|CENPU|GHR|KHDRBS2|ONECUT2|DLC1|PAFAH1B3|MKI67|SOX17|AATK|CCNF|SPN|EZH2|FANCA|TROAP|SLC1",
      "A1|CCDC85A|ZNF385B|LHFPL3|SYT15|GIPC2|COL3A1|ASF1B|C13ORF46|SECISBP2L|MMRN2|SEMA6D|ID4|STARD13|MTURN|BRIP1|COL5A1|TMEM139|SSTR1|LIPN|NCAPG|PTH1R|NDC80|COL6A6|SCN7A|C8B|PREX2|GAD1|ANGPT1|TMEM63C|HTR3A|TFAP2A|VEGFD|ESAM|PODNL1|SMAD6|TINCR|AK1|TNR|MTARC2|STARD9|SYN2|ADAMTSL4|CLEC1A|SEMA5A|ZFP69B|ACKR4|LGI2|LYVE1|CHEK1\tCCNB1|ANLN|KIF14|RRM2|CKAP2L|EXO1",
      "|DEPDC1|PLK1|KIF20A|CENPF|CBX7|TPX2|CHEK1|TFAP2A|DLGAP5|KIF4A|NEK2|KIF11|FAM83A|UBE2T\t-\tCCNB1|ANLN|KIF14|RRM2|DEPDC1|CKAP2L|EXO1|PLK1|KIF20A|TPX2|CHEK1|CENPF|CBX7|DLGAP5|TFAP2A|KIF4A|KIF11|NEK2|PRKCE|UBE2C\tever_linear\t0.25\tlambda.min\t10\t71\t26\t0.657060518732\t0.695965417867\t1041\t13.1940837942\t7|9|11|16|30|31|35|37|60|66|67|68|71|72|75|80|88|90|93|101",
      "|103|105|107|121|125|126|128|135|140|148|155|156|157|160|162|170|186|190|193|195|196|197|201|202|205|209|231|237|243|245|257|263|273|274|276|281|285|286|290|294|300|308|310|318|323|329|337|340|341|344|348\t132|42|23|90|122|16|140|32|6|114|116|124|80|94|106|87|120|4|66|126|48|138|128|2|96|46|10|14|98|60|84|118|69|30|109|52|38|63|10|10|100|44|69|23|26",
      "|130|34|58|28|102|50|134|109|76|78|19|36|40|73|56|92|136|104|19|63|82|87|73|112|54|142\t126|28|24|86|72|44|138|60|14|118|76|140|90|132|134|130|102|66|34|80|94|142|120|6|100|62|64|50|116|22|106|110|96|46|42|74|54|98|52|30|70|78|20|8|10|124|68|58|4|136|92|40|84|104|26|48|18|16|36|38|112|128|122|2|12|56|88|108|82|32|114"
    ),
    paste0(
      "7\t3\t16\t16\t9\t9\tSLC6A4|PYCR1|FABP4|RTKN2|UPK3B|STX11|COL10A1|LIMS2|FHL1|EMP2|NCKAP5|CD300LG|MMP11|FAM107A|FAM83A|EPAS1|GREM1|KIF26B|GPM6A|SERTM1|ST8SIA6|FGR|RGCC|SPOCK2|JAM2|PTPN21|STXBP6|JPH4|TCF21|CTHRC1|SIRPB1|SOSTDC1|ACTN2|RAMP2|TEK|EFNA4|ADRB2|TNNC1|EDNRB|FAM189A2|PRX|SGCG|ARHGAP6|CAV1|GPRIN1|CCM2L|IQSEC3|C10ORF67|TAL1|CA4|SFXN1|GRK5|PECAM1|DPEP",
      "2|INMT|ITLN2|CLIC5|TAMALIN|SH3GL3|CLEC3B|THBS2|KANK3|CRABP2|ACVRL1|SASH1|S1PR1|HSPA12B|PLAC9|GJB2|RASAL1|PTPRQ|MYZAP|GPD1|ATP10B|MGAT3|RSPO1|SH2D3C|NMUR1|NECAB1|FMO2|AGER|ARHGEF15|GYPE|WNT3A|CNTN6|EFCC1|KL|BTNL9|MEX3A|LDB2|GOLM1|SLC19A3|USHBP1|PITX2|THBD|FCN3|SBSPON|HTR3C|WWC2|ACADL|GRIA1|ANGPTL1|PRKCE|STRA6|MYOC|GKN2|TOP2A|ANGPT4|CTXND1|SPAG4|SEMA",
      "3G|IGSF10|MDK|UBE2C|CDC25C|P2RY6|KCNT2|WIF1|RASIP1|KRT4|TEDC2|ARHGEF26|UBE2T|TNR|KIF20A|RAMP3|TGM1|HMGB3|LIN7A|ABCA8|PTPRH|ALKAL2|TMPRSS4|ARHGAP31|CCN4|PTPRB|PSAT1|SCUBE1|B3GNT3|AOC3|NPR1|CLDN18|DENND3|IQGAP3|COL11A1|ANKRD22|ADM2|HIGD1B|FOLR3|MCEMP1|SLC14A1|SAPCD2|ABCA12|HMMR|ALDH18A1|ADRB1|XDH|CAT|BIRC5|GDF10|HJURP|CAVIN2|LGI3|MYBL2|PRAM1|ETV4|PKN",
      "OX2|KIF4A|EMCN|RS1|FGFBP2|CILP2|EXO1|DACH1|INKA2|NOVA2|ZYG11A|SRPK1|RASGRP4|AFF3|SPAAR|LPL|KIF18B|OTUD1|VEPH1|METTL7A|KLB|CHRM1|LRRC36|DLGAP5|SFTPC|FERMT1|CES1|SLC16A11|TK1|NUF2|GIMAP8|VIPR1|PHACTR1|PRKG2|TMEM88|PAICS|GPIHBP1|CBX7|DUOX1|STIL|ZBTB16|TPPP3|ANLN|ANKRD1|SLC35F2|ERCC6L|DEPDC1B|CDCA8|SGO1|DEPDC1|CD36|FO681492.1|RCC1|SYNJ2|TFR2|GINS2|KIF2",
      "C|PLA2G1B|COL5A2|MELK|FOXF1|DES|CDC20|IGSF9|ABI3BP|KIF14|CA9|CDH5|SPN|GRIK4|CENPI|CLIC3|PPAT|TUBB1|PALM2AKAP2|LMO2|SLIT2|SLCO1A2|STEAP1|ADGRF4|CST1|BUB1B|PITX1|SPP1|PTTG1|ROBO4|CYP24A1|HSPB6|SECISBP2L|ERG|MYCT1|CDO1|COL1A1|FGD5|SH3GL2|HBA2|GPT2|TRIM58|PLA2G4F|ASPM|ADAMTSL4|CYP4B1|GSTM5|KDELR3|CDC6|SLC2A1|OSCAR|SULT1C4|RRM2|FAP|CLDN5|SEMA6A|CAV2|CYY",
      "R1|TRPV2|NDC80|NEK2|CCNB1|EFNA3|TPX2|ECRG4|GLIPR2|CEP55|LRRN3|PCDH15|PPP1R14B|KCNA4|SPAG5|SEMA6D|ESAM|CENPF|BUB1|CORO2B|PIMREG|PLK1|CENPA|ASPA|RXFP1|MFNG|S1PR4|CKAP2L|FREM3|TGFBR3|BCHE|CCNB2|CBLC|AGBL1|TMEM100|CRYAB|CYP1A2|NCAPH|GPA33|TFAP2A|PDLIM2|AARD|ACACB|PEBP4|MFAP4|PALMD|GFOD1|SULF1|LTBP4|PGM2L1|BMP8A|UHRF1|FUT2|STARD9|TRHDE|CHEK1|ADAM12|C14O",
      "RF132|KIF17|TNS2|BMX|CLEC14A|ADAMTS14|SYT12|E2F8|ADAMTS8|KIF11|CENPU|SEC14L3|CALCRL|HBB|ADH1B|SKA3|DLC1|TTK|CD52|SCN4B|SEC14L6|LMNB1|GPR17|SNX22|CCDC85A|DNAJC22|MARCO|FHL2|ZNF385B|BRIP1|LYPD1|MAPK4|LRRC2|FAT3|ARRB1|STARD8|ALDH2|DAPK2|CCDC141|PHKA1|HELLS|EZH2|AK1|TMEM177|SLC24A4|ANOS1|RGS17|IL3RA|EEF1A2|WASF3|NHSL1|MAMDC2|CDCA3|GTSE1|ADRA1A|HSD17B6|",
      "ORC1|EPN3|ITGA11|GPR146|OVCH1|MS4A7|PLEKHN1|SALL4|LEPR|AQP4|SPC24|ANGPTL7|NCAPG|CGNL1|CCNA2|PTCRA|LAMP3|KIF23|RHBDL1|PTH1R|TOM1L2|ASF1B|ZMYND15|GINS1|RADIL|NETO1|CAVIN1|THSD1|AHNAK|TROAP|TIMP1|COX4I2|ZFP69B|MKI67|CYP27A1|STARD13|NME1|SLIT3|SESN1|GHR|FRMD3|XRCC2|ESCO2|VEGFD|PI16|GIMAP1|COL6A6|TENT5B|FGF10|SOX4|CRTAC1|PLLP|CPB2|RBP2|SCGB1A1|LDHA|PEAR",
      "1|HYAL1|CDKN3|FEZ1|SYNM|SULT1A1|IHH|RAPGEF4|NPNT|C1QTNF7|CASKIN2|SHCBP1|AATK|COL5A1|CASQ2|HROB|GCOM1|FGF2|PDZD2|RMI2|HNF4G|CHAF1B|LGR4|CDC45|DPP6|FOXP3|CCNE1|TNFRSF21|AMOTL1|PPP1R14D|AK4|KPNA2|COL3A1|FHL5|ERO1A|HHIP|GPBAR1|CACNA2D2|ACP5|NEIL3|HEG1|EPHA10|C13ORF46|LRP2BP|SMAD6|KHDRBS2|XAGE2|STX1A|MMP12|FANCA|ARHGEF39|ZWINT\tPLK1|CCNB1|KIF14|FAM83A|CC",
      "NA2|CENPF|KIF20A|GTSE1|CDKN3|DLGAP5|KIF11|PRKCE|RRM2|ANLN|CHEK1|TRHDE|EXO1|CEP55|KIF4A|TFAP2A\t-\tPLK1|CCNB1|KIF14|FAM83A|CCNA2|CENPF|KIF20A|CDKN3|GTSE1|KIF11|DLGAP5|PRKCE|ANLN|CHEK1|EXO1|TFAP2A|CEP55|RRM2|TPX2|TRHDE\tnone_nonlinear\t1.0\tlambda.min\t15\t70\t25\t0.736208625878\t0.658475426279\t997\t39.5055225263\t10|15|17|19|22|38|44|45|46|47|56|61|62|64|69|70|",
      "86|89|94|95|106|108|112|114|118|119|124|131|136|139|141|146|158|161|169|180|194|198|208|212|215|217|223|234|246|251|253|256|259|261|262|269|270|275|282|283|296|297|298|299|303|311|317|324|334|338|342|345|347|351\t82|55|72|102|112|49|76|25|130|36|12|70|25|45|122|114|118|132|60|96|124|78|106|15|55|135|135|32|116|100|42|98|128|88|64|7|90|84|39|4|49|34|",
      "74|94|138|92|68|28|110|126|22|18|30|20|80|55|86|2|39|10|66|55|62|108|15|140|104|120|7|45\t114|22|78|62|66|60|50|16|96|38|24|72|30|52|126|68|138|118|94|108|88|110|106|56|32|134|128|20|124|86|36|98|82|100|92|12|140|104|58|44|46|6|130|102|120|84|80|34|74|76|90|42|112|40|64|28|122|14|4|10|54|8|2|70|48|136|116|132|26|18"
    ),
    paste0(
      "7\t4\t15\t15\t6\t6\tFABP4|PYCR1|RTKN2|FHL1|SERTM1|EMP2|LIMS2|SLC6A4|COL10A1|KIF26B|CAV1|FAM83A|TNNC1|RGCC|MCEMP1|CAT|UPK3B|NECAB1|JAM2|PTPN21|GPD1|GREM1|FMO2|C10ORF67|STXBP6|PTPRQ|PLAC9|TAL1|ITLN2|ST8SIA6|RAMP2|TCF21|GPRIN1|SGCG|CRABP2|MMP11|INMT|PRX|MEX3A|GRK5|ARHGAP6|WWC2|NCKAP5|EFNA4|ACADL|ADRB2|FAM107A|CD300LG|KANK3|ETV4|GPM6A|LIN7A|GYPE|EDNRB|STX11|",
      "SPOCK2|FAM189A2|ACTN2|THBS2|MDK|AGER|CLEC3B|IQSEC3|MGAT3|KIF4A|SLC19A3|LRRC36|KCNT2|CES1|WNT3A|IQGAP3|UBE2C|CLIC5|ANGPT4|TEK|MYBL2|IGSF9|COL11A1|CTHRC1|TOP2A|SH3GL3|JPH4|EFCC1|TPX2|KLB|ANGPTL1|LDB2|ARHGEF26|AOC3|CA4|CRYAB|OTUD1|HSPA12B|RCC1|EPAS1|RSPO1|SIRPB1|PECAM1|GRIA1|INKA2|LTBP4|RASAL1|GDF10|SPP1|CD36|KL|THBD|TEDC2|RASIP1|ALKAL2|MYOC|ALDH18A1|",
      "SASH1|CTXND1|TAMALIN|NPR1|CAVIN2|OVCH1|SAPCD2|KIF20A|ABCA8|ZYG11A|LGI3|RS1|SBSPON|S1PR1|DAPK2|KIF14|GPA33|BIRC5|CNTN6|CDC25C|ACVRL1|DLGAP5|PGM2L1|GPIHBP1|MYZAP|GJB2|UBE2T|NLN|ASPM|TGM1|HIGD1B|STRA6|SPAAR|CLDN18|CDC20|TENT5B|ADRB1|HMGB3|FOLR3|GSTM5|CENPF|PITX2|ARHGEF15|PRKG2|SOSTDC1|NUF2|PRKCE|TFR2|CAV2|UHRF1|ANLN|EXO1|IGSF10|EMCN|PRAM1|GKN2|ADM2|LR",
      "RN3|SFTPC|FCN3|PTPRH|CILP2|USHBP1|BTNL9|CDCA8|RAMP3|ERCC6L|CCM2L|KRT4|ATP10B|PLK1|FREM3|SCUBE1|FEZ1|NHSL1|KIF2C|CD5L|PHACTR1|ABCA12|SRPK1|SEC14L6|SPAG4|DEPDC1|SEMA3G|HSD17B6|MELK|GOLM1|TK1|CEP55|DUOX1|KIF18B|ASPA|B3GNT3|NMUR1|ANOS1|BUB1B|PPP1R14B|MKI67|RETN|HJURP|SLIT2|CCN4|KCNA4|SPAG5|RBP2|SPTBN2|DENND3|SLC16A11|SULT1A1|NCAPH|CBLC|CDC6|CELSR3|STIL",
      "|STARD9|SH3GL2|GPT2|PKNOX2|SPTBN1|DPEP2|PLA2G1B|XDH|SEMA6A|CDO1|TACC1|FGF10|PSAT1|E2F8|DEPDC1B|RRM2|CYP24A1|SYNJ2|PPAT|FGR|ANKRD1|DACH1|GINS2|CENPI|GLIPR2|GINS1|PHKA1|SNX22|PALM2AKAP2|ARRB1|CPB2|HMMR|VEPH1|SCN4B|ORC1|ANKRD22|SGO1|ZBTB16|CALCRL|PAFAH1B3|ABI3BP|HBB|MYCT1|CENPA|ARHGAP31|PTPRB|BCHE|TMEM88|PAICS|CGNL1|SULT1C4|WASF3|CST1|CLDN5|CCDC141|AN",
      "GPTL7|ADCY8|CORO2B|TROAP|PDLIM2|ANKRD29|FERMT1|CCNB2|DPP6|C14ORF132|CKAP2L|ERG|EEF1A2|GTSE1|CCNB1|NEK2|PEBP4|RXFP1|CYYR1|ACKR4|GHR|HELLS|NEIL3|FOXM1|CHRM1|METTL7A|EZH2|CLIC3|PALMD|TMEM184A|FOXF1|AURKB|WIF1|AURKA|ROBO4|MARCKSL1|LPL|FGD5|P2RY6|TRHDE|FAM111B|LEPR|TPPP3|FO681492.1|NDC80|ASF1B|CD52|FHL2|TMEM100|TTYH3|CDH5|FANCA|AFF3|NOVA2|AMOTL1|COL1A1|",
      "KIF11|XAGE2|EFNA3|PITX1|RECQL4|PLA2G4F|ADAM12|CGREF1|SLCO1A2|CYP4B1|KDELR3|BUB1|SYNM|TOM1L2|AGBL1|PKMYT1|KIF17|MCM10|STARD13|HNF4G|NCAPG|CAMP|SH2D3C|PTPN5|NME1|AHNAK|MAMDC2|HBA2|PDK4|SEMA6D|CBX7|SLC24A4|SLC35F2|LAMP3|CCNA2|COL6A6|CDCA5|FAT3|CHAF1B|NPNT|EPHA10|SPC24|LRP2BP|CENPU|SKA3|CLSPN|SECISBP2L|SLC5A9|THSD1|CLEC1A|BMX|BRIP1|IL3RA|AGRP|PLEKHN1|S",
      "LC2A1|HSPB8|CLEC14A|FGFBP2|COL5A2|C1QTNF7|KIF23|SHCBP1|TTK|CYS1|SEMA5A|HEG1|AQP4|RAPGEF4|SLC39A8|CDC45|NEBL|FRMD3|ZWINT|TBX2|PCDH15|ADGRF4|CAVIN1|SPN|MARCO|ESPL1|C13ORF46|FAM83D|SLC14A1|MCM4|SULF1|ADRA1A|JCAD|TGFBR3|TINCR|CDKN3|CRTAC1|TNFRSF21|TFAP2A|RASGRP4|EPHB2|PDIA4|CDCA3|GPX3|TSPAN7|DLC1|GRIK4|FAM189A1|BMP8A|HSPB6|CHEK1|MYO7A|SLC46A2|SYT15|GPR",
      "17|PDZD2|WFS1|GPM6B|ADH1B|LGR4|ANXA8L1|CCDC85A|MFAP4|PTTG1|TNS1|NXF3|GIMAP8|KIFC1|RBP4|FPR2|PI16|ANGPT1|RALGPS2|PEAR1|CA9|ESAM|OCIAD2|DNAJC22|RADIL|PODXL2|ECRG4|AATK|ALDH2|TMPRSS4|STEAP1|CCNE1|SLIT3|SALL4|CFD|C1QTNF6|ERO1A|ARHGEF39|MMRN2|CYBRD1|PKHD1L1|RAD54L|LHFPL3|POLQ|BDNF|SKA1|SFTPD|PCOLCE2|CDT1|ABCG2|COX4I2|KNL1|KPNA2|PTH1R\tKIF14|GTSE1|CCNB1|C",
      "ENPF|UBE2T|KIF20A|NEK2|PRKCE|DLGAP5|TPX2|CDCA3|SKA3|CCNA2|FAM83A|TFAP2A|SLC2A1|TROAP|HJURP|CDKN3|EXO1\t-\tKIF14|GTSE1|CCNB1|CENPF|UBE2T|NEK2|PRKCE|KIF20A|DLGAP5|FAM83A|TPX2|CDCA3|SLC2A1|CCNA2|SKA3|TFAP2A|PLK1|HJURP|EXO1|TROAP\tnone_nonlinear\t0.25\tlambda.1se\t10\t70\t25\t0.624721603563\t0.594097995546\t898\t8.6740408915\t1|2|3|4|5|12|14|23|28|32|33|34|36|51|59",
      "|65|76|77|78|79|81|91|127|144|147|149|165|175|176|178|179|181|182|187|189|200|203|204|207|211|214|216|222|228|230|233|235|241|242|244|250|252|258|264|271|278|284|287|289|292|302|305|307|315|328|333|335|343|350|352\t138|140|24|50|76|84|32|46|86|94|2|4|70|29|89|116|109|11|22|82|40|105|58|64|120|56|109|136|118|134|48|42|36|78|19|92|44|89|7|105|34|72|38",
      "|98|14|132|122|126|114|26|7|100|74|19|54|130|80|66|124|128|112|29|62|68|102|11|16|60|96|52\t128|140|30|52|106|104|34|66|98|116|2|48|46|4|118|74|122|16|28|110|62|96|60|70|120|54|114|112|102|132|100|44|22|136|20|84|42|108|12|82|32|86|8|72|64|138|58|124|80|24|50|88|90|10|18|56|76|78|92|126|130|6|36|68|134|38|40|14|94|26"
    ),
    paste0(
      "7\t5\t18\t18\t5\t5\tFABP4|PYCR1|FHL1|SLC6A4|FAM83A|HSD17B6|UPK3B|SERTM1|AGER|RTKN2|GREM1|MMP11|NECAB1|KLB|CAV1|EFNA4|COL11A1|EMP2|CD300LG|KL|COL10A1|TCF21|KIF26B|GPRIN1|PTPRQ|FMO2|ARHGAP6|ETV4|RGCC|CRABP2|TNNC1|LIMS2|INMT|ST8SIA6|ITLN2|SGCG|ACTN2|TAL1|TEDC2|STXBP6|GRIA1|KCNT2|CLIC5|CTHRC1|UBE2C|SAPCD2|RSPO1|RAMP2|ADRB2|KRT4|MEX3A|JAM2|CAT|NCKAP5|C1QTNF6|",
      "ABCA8|PHACTR1|PTPN21|PLAC9|STX11|ADM2|CA4|C10ORF67|NPR1|CNTN6|GYPE|MYOC|CCDC141|WNT3A|BTNL9|TGM1|AOC3|SOSTDC1|IGSF10|INKA2|SLC19A3|PITX2|GPD1|CDC25C|PRX|KIF20A|EFCC1|KANK3|ANGPT4|GPM6A|LRRC36|TOP2A|MYBL2|SPOCK2|GRK5|IQSEC3|EDNRB|FAM107A|FAM189A2|MDK|PDE8B|GJB2|ACADL|THBS2|CYP24A1|CTXND1|PECAM1|TMEM100|CLEC3B|NMUR1|SFXN1|UBE2T|GDF10|ARHGEF26|P3H4|GO",
      "LM1|LIN7A|SH3GL3|TEK|PLA2G4F|WWC2|RS1|PEBP4|ANGPTL1|PLK1|B3GNT3|JPH4|BIRC5|KIF4A|LGI3|PPP1R14B|TK1|IQGAP3|MCEMP1|SFTPC|TPPP3|NUF2|MGAT3|SIRPB1|PRKCE|DLGAP5|LDB2|GPT2|CDCA8|CBX7|CDC20|CES1|SPAAR|DUOX1|SULT1A1|PPP1R14D|RASAL1|HSPA12B|ADRB1|CAVIN2|GINS2|SASH1|STRA6|ALDH18A1|VEPH1|RRM2|ACVRL1|SBSPON|SPAG4|TPX2|CLDN18|CDC6|DEPDC1|AFF3|ALKAL2|COL5A2|MARC",
      "KSL1|GPIHBP1|EXO1|EPAS1|GKN2|ZBTB16|CCM2L|FREM3|PSAT1|KIF2C|HJURP|ARHGEF15|MAMDC2|PITX1|FERMT1|SPP1|SGO1|COL1A1|DPEP2|TRHDE|CYP4B1|TFR2|ORC1|SCUBE1|CD36|SLC16A11|HTR3C|GLIPR2|KIF18B|CPB2|LPL|BCHE|CENPA|EMCN|STIL|MELK|OTUD1|DEPDC1B|SYNJ2|SNX22|WASF3|HMMR|CYP1A2|ERCC6L|MYZAP|ANLN|THBD|ZYG11A|SLIT2|TENT5B|PGM2L1|S1PR1|USHBP1|LAMP3|TAMALIN|FCN3|ASPA|KC",
      "NA4|ADRA1A|CELSR3|CRTAC1|UHRF1|NCAPH|BUB1B|GALNT14|METTL7A|FOLR3|CILP2|CCNB1|FGR|E2F8|XDH|EFNA3|STEAP1|CGNL1|PKNOX2|CCNB2|DPP6|CENPI|PTPRH|GPA33|ASPM|FHL2|PLEKHN1|KIF14|FANCA|CCN4|RASIP1|CENPF|PLA2G1B|RAMP3|TRIM71|RCC1|ADAMTS12|SRPK1|BMP8A|PRKG2|SLC35F2|GSTM5|AQP4|DAPK2|NPNT|ABI3BP|DACH1|CEP55|C14ORF132|HIGD1B|FO681492.1|SEMA3G|EEF1A2|ARHGAP31|FAM8",
      "3D|STARD9|TFAP2A|KIF11|SLC39A8|NHSL1|SPAG5|CD5L|ARHGEF39|MKI67|NEK2|GRHL3|LRRN3|RMI2|PKMYT1|TROAP|CCDC85A|CDH5|SEC14L6|PAFAH1B3|RECQL4|ATP10B|ROBO4|ADH1B|SECISBP2L|C1QTNF7|ADAM12|NDC80|CST1|LRP2BP|ASF1B|COL5A1|CAV2|F11|ALDH2|RBP2|SPC24|SCN4B|SH3GL2|MMP1|MS4A15|NME1|KDELR3|ADAMTS8|ANGPTL7|SUSD2|CBLC|PALMD|ANOS1|CHEK1|ANKRD22|ARRB1|EPHA10|CDKN3|CKAP2",
      "L|MYCT1|OCIAD2|PTTG1|P2RY6|CDT1|OVCH1|GTSE1|TSPAN7|PCDH15|CACNB4|EZH2|AURKB|ADGRF4|WIF1|TMEM177|STARD13|LRRK2|TGFBR3|ZWINT|ZNF385B|SLC12A8|AGBL1|ITGA8|RXRG|FRMD3|CDCA3|CDO1|HMGB3|BMPER|RADIL|CCNA2|SLCO1A2|SLC2A1|ERG|RXFP1|AURKA|IGSF9|CGREF1|PALM2AKAP2|CHRM1|PTPRB|ADCY8|GHR|COL3A1|DLC1|ADAMTS14|ANKRD1|HELLS|TTK|PDLIM2|PAICS|CCNE1|SKA3|ABCA12|PCDH9|T",
      "MEM88|FOXF1|CENPU|MARCO|GPC3|CYP27A1|FEZ1|BMX|FGD5|DNAJC22|SPN|MMP13|FOXM1|GRIK4|NOVA2|LTBP4|PDK4|CYYR1|VEGFD|TNFRSF21|NEIL3|CRYAB|TACC1|FAM111B|DUOXA1|BUB1|AMOTL1|SFTPD|CD52|AHNAK|GPM6B|GINS1|ESAM|BRIP1|FGF10|HNF4G|SALL4|SNX25|RETN|HROB|AK1|PTPN5|KCNN4|SFTPA1|IL3RA|SCN7A|MYEOV|ECRG4|PDIA4|ITGA11|SULT1C4|DENND3|PDZD2|CLSPN|ALPP|SULF1|CNKSR2|XRCC2|T",
      "NS1|CLDN5|CLIC3|EPHB2|SLC24A4|EPHX4|VIPR1|ALPK2|LHFPL3|KIF23|POLQ|SEMA6A|CAMP|LYPD1|MCM10|KIF17|KHDRBS2|CDCA5|B4GALNT4|LIMCH1|SEC14L3|HSPB8|STX1A|MCM4|SH2D3C|SYT15|ANGPT1|TMPRSS4|CDCA7|ABCA3|KIFC1|NCAPG|NETO1|CHRM2|MMP12|MTARC2|XAGE2|TOM1L2|OSCAR|CDC45|MFAP4|CORO2B|SHCBP1|PIMREG|CAVIN1|PGM5|PI16|FUT2|RASGRP4|HSPB6|TNXB|ITPKA|COL6A6|P3H2|ZC3HAV1L\tKI",
      "F14|GTSE1|CCNB1|KIF20A|ABCA3|CCNA2|PRKCE|PTPRH|PLK1|FAM83A|SH2D3C|PTPN5|RRM2|HJURP|METTL7A|NEK2|DLGAP5|TRHDE|ABCA8|TPX2\t-\tKIF14|GTSE1|CCNB1|ABCA3|KIF20A|CCNA2|PRKCE|PLK1|FAM83A|TRHDE|HJURP|DLGAP5|TPX2|SH2D3C|PTPRH|NEK2|RRM2|PTPN5|METTL7A|ABCA8\tnone_linear\t0.25\tlambda.1se\t12\t70\t25\t0.697841726619\t0.68345323741\t973\t9.7353209756\t6|8|18|21|29|42|48|49|5",
      "2|53|54|57|58|63|84|87|96|98|102|109|111|113|122|123|130|132|133|134|142|143|153|159|164|167|168|171|172|183|184|185|199|210|213|224|225|226|227|232|236|239|248|260|265|266|272|277|295|306|309|312|313|314|319|321|322|325|327|330|332|339\t126|80|140|2|80|50|94|6|27|64|8|38|40|75|20|22|96|64|134|16|80|4|128|124|54|60|75|32|11|44|50|70|85|112|70|34|24|",
      "120|90|132|92|70|116|104|16|56|16|138|100|130|122|108|118|58|11|98|110|88|85|27|136|42|64|36|30|50|46|106|102|114\t130|74|138|14|70|16|66|10|68|90|64|88|40|92|2|20|50|34|140|22|72|38|134|126|58|52|96|60|36|26|54|56|62|114|42|82|30|124|80|122|78|84|106|104|8|76|4|136|118|120|110|108|128|94|6|100|98|46|32|24|132|12|44|28|18|86|48|102|112|116"
    ),
    paste0(
      "8\t1\t20\t20\t6\t6\tFABP4|PYCR1|FHL1|SERTM1|UPK3B|SLC6A4|MMP11|COL10A1|RTKN2|FAM83A|LIMS2|KLB|CAV1|ACTN2|GREM1|CRABP2|C10ORF67|IQGAP3|EFNA4|INMT|PTPRQ|CD300LG|KIF20A|NCKAP5|ETV4|JAM2|PLAC9|KCNT2|RSPO1|JPH4|TNNC1|TCF21|CLEC3B|EMP2|KIF26B|ARHGAP6|NECAB1|GJB2|FAM189A2|MDK|ST8SIA6|STXBP6|SBSPON|KRT4|FMO2|RAMP2|CA4|EPHA10|GYPE|RGCC|SGCG|TGM1|AOC3|TOP2A|ITLN2|",
      "GPRIN1|CTXND1|IGSF10|TAL1|FAM107A|UBE2C|ANLN|WNT3A|IQSEC3|ACADL|PTPN21|CTHRC1|MYOC|NPR1|EFCC1|LIN7A|ADRB2|ABCA8|SPOCK2|KANK3|BIRC5|CDC25C|EDNRB|ERCC6L|SYNJ2|HJURP|SH3GL3|BCHE|LRRC36|ARHGEF26|SLC19A3|STIL|KL|ANGPTL1|CLIC5|PRX|GPM6A|CAT|PLK1|B3GNT3|KIF4A|GDF10|ATP10B|THBS2|SLIT2|RS1|ADM2|CYP24A1|KIF18B|COL11A1|NDC80|SOSTDC1|GRK5|AGER|MCEMP1|TK1|ALKAL",
      "2|TPX2|SLC16A11|HSD17B6|NUF2|GPD1|STX11|DLGAP5|MYBL2|GKN2|TEDC2|BTNL9|KIF23|ZBTB16|BUB1B|PGM2L1|USHBP1|RRM2|CCM2L|PDE8B|XDH|DEPDC1|FO681492.1|CENPA|SGO1|TEK|CAVIN2|EPAS1|CNTN6|PITX2|MELK|SHCBP1|KCNA4|SPP1|CLDN18|SLCO1A2|SPAG5|FREM3|RASIP1|CES1|SIRPB1|CDCA8|GRIA1|ARHGEF15|NMUR1|SPAAR|LGI3|PHACTR1|SCUBE1|LDB2|KIF14|SRPK1|CCDC141|NCAPH|CDC20|TPPP3|CBX",
      "7|CCNA2|HMMR|ABCA12|GTSE1|PRKCE|SFTPC|MEX3A|ID4|EXO1|PLEKHN1|C14ORF132|SAPCD2|DACH1|GOLM1|PTPRH|CDC6|DES|MGAT3|RASAL1|KIF17|WIF1|PEBP4|PECAM1|HSPA12B|ASPM|CEP55|DUOX1|FAM111B|TENT5B|WWC2|THBD|CST1|EMCN|FHL2|PLA2G1B|INKA2|SKA3|CCN4|CKAP2L|TAMALIN|SPAG4|PRKG2|TMEM100|UHRF1|KIF2C|CDO1|DEPDC1B|CYP4B1|HIGD1B|STRA6|UBE2T|SASH1|CCNB2|FOLR3|ZYG11A|E2F8|ACV",
      "RL1|LRRN3|ABI3BP|HSPB6|CENPF|TROAP|EEF1A2|TTK|CRYAB|KIF11|TFR2|ANGPT4|KNL1|HTR3C|MKI67|CLSPN|RAMP3|CD36|NCAPG|RCC1|AFF3|CAV2|S1PR1|MYCT1|METTL7A|SCN4B|TNFRSF21|ALDH18A1|PDIA4|CENPI|MYZAP|ECRG4|FOXM1|PKNOX2|EZH2|NHSL1|ADRB1|TFAP2A|VEPH1|MAMDC2|OTUD1|COL5A2|PI16|FCN3|TRHDE|TMEM88|HBA2|GINS2|STEAP1|ANKRD1|IL3RA|BRIP1|GPIHBP1|PSAT1|AK1|ASF1B|ANKRD22|AN",
      "GPTL7|CDCA3|SNX22|CYP1A2|CRTAC1|CHRM1|GSTM5|COL1A1|AURKB|ADH1B|HMGB3|DAPK2|C1QTNF7|ORC1|ADRA1A|THSD1|C1QTNF6|SLC35F2|ARRB1|ADCY8|CDC45|CLEC1A|CCDC85A|PITX1|ROBO4|LEPR|LMO2|SEMA3G|FEZ1|CBLC|PALMD|DPEP2|CILP2|PDK4|ASPA|GLIPR2|CENPU|HBB|FGR|SCARA5|SEC14L6|TMPRSS4|PLA2G4F|FOXF1|CPB2|PCDH15|TACC1|ERG|CD5L|STX1A|PKMYT1|SPC24|CLDN5|MASP1|ADGRF4|P2RY6|CYYR",
      "1|GRIK4|SYT15|CALCRL|NEIL3|POLQ|HELLS|CCNB1|SULT1A1|LAMP3|PTTG1|ESCO2|FERMT1|KDELR3|RETN|SH3GL2|PPP1R14B|ARHGEF39|PIMREG|GPM6B|SEC14L3|ESPL1|RBP2|RXFP1|VIPR1|SLC2A1|MCM10|RAD54L|SMAD9|GPA33|PALM2AKAP2|LPL|GINS1|PAICS|SEMA6A|DPP6|OCIAD2|TPBG|HNF4G|AGBL1|AQP4|CHEK1|BMX|PDZD2|NOVA2|LYPD1|RXRG|NPNT|SULT1C4|ANOS1|OVCH1|CNKSR2|RADIL|PTPRB|ALDH2|CLIC3|PPP",
      "1R14D|NEK2|HROB|KIFC1|CLEC14A|CYP27A1|CDH5|ZNF385B|PRAM1|GPT2|ADAMTS8|CCNE1|ZWINT|SH2D3C|RNF182|CORO2B|CACNA2D2|CDH3|ITGA11|CHAF1B|RECQL4|TMEM184A|ANKRD29|SALL4|GHR|KCNN4|CELSR3|TRIM71|FGF10|ANXA8L1|CFD|SECISBP2L|PPAT|CDKN3|GPBAR1|BUB1|PYGM|CDCA5|GPC3|ADAMTS14|PCLAF|ADAM12|CHRDL1|AMOTL1|DNAJC22|TGFBR3|ANGPT1|LRP2BP|SLCO5A1|BDNF|COL5A1|SOX17|C2CD4A|",
      "MMP13|RMI2|LTBP4|GYPC|MMP1|FILIP1|F11|EFNA3|SLC14A1|GAD1|ORC6|MFAP4|SLC24A4|CGNL1|WASF3|AARD|TCEAL2|AURKA|HBA1|NETO1|P3H4|CAVIN1|BMP8A|XRCC2|SEMA6D|RAMP1|CGREF1|PDLIM2|BLACAT1|VEGFD|ARHGAP31|FANCA|MAPK4|KIF15|AHNAK|NECTIN4|ZFP69B|PRR11|XAGE2|NME1|GRHL3|MMRN2|ABCG2|SPN|BMPER|CA9|STARD9|PEAR1|PKHD1L1|SYT12|FGD5|LGR4|FGFBP2|CCNF\tFAM83A|KIF14|CCNB1|TFA",
      "P2A|SLC2A1|GTSE1|CCNA2|FGR|SPN|CENPF|SAPCD2|CHEK1|ANLN|DLGAP5|TPX2|DEPDC1|PLK1|NEK2|UBE2T|PRAM1\t-\tFAM83A|KIF14|CCNB1|TFAP2A|SLC2A1|GTSE1|CCNA2|FGR|TRHDE|SPN|DEPDC1|DLGAP5|SAPCD2|CENPF|ANLN|TPX2|CHEK1|PLK1|CGNL1|NEK2\tnone_linear\t0.75\tlambda.1se\t0\t71\t26\t0.666172106825\t0.668150346192\t1011\t0.0\t4|8|9|23|26|41|45|49|50|51|53|55|56|93|95|96|102|103|106|11",
      "3|116|121|122|124|131|133|137|144|148|151|155|156|161|164|167|169|171|177|186|191|198|202|204|210|213|235|236|241|244|246|247|252|260|262|268|271|275|276|291|294|299|304|308|314|328|330|333|345|346|348|352\t36|70|25|46|108|25|52|12|84|28|59|81|18|114|128|78|136|76|111|10|2|6|123|106|4|68|63|42|52|111|117|104|120|72|102|30|66|117|48|132|96|22|92|63|1",
      "00|126|81|134|14|138|123|98|88|59|90|40|16|74|38|44|32|52|140|34|130|86|8|94|20|142|56\t40|70|29|50|108|29|54|12|92|22|61|81|18|114|124|78|140|76|111|10|2|6|127|100|4|68|65|38|54|111|117|106|120|72|94|34|48|117|42|134|90|20|88|65|104|122|81|130|14|136|127|102|86|61|96|44|16|74|32|46|24|54|138|36|132|84|8|98|26|142|58"
    ),
    paste0(
      "8\t2\t17\t17\t13\t13\tFABP4|WWC2|RTKN2|ARHGEF26|PYCR1|FHL1|EMP2|FAM83A|TCF21|PTPN21|COL10A1|TAL1|CAV1|SLC6A4|RGCC|SERTM1|EDNRB|GPD1|LIN7A|KIF26B|NCKAP5|STXBP6|JAM2|ARHGAP6|PTPRQ|CAT|GYPE|TNNC1|FMO2|LIMS2|ADRB2|SPOCK2|INMT|SASH1|NECAB1|SIRPB1|UPK3B|ST8SIA6|FAM107A|GRK5|STX11|PLAC9|PRX|EFNA4|SGCG|PECAM1|IQSEC3|MMP11|CD36|PNPLA6|GPIHBP1|RAMP2|C10ORF67|S1PR1",
      "|KANK3|ARHGAP31|AOC3|TEK|JPH4|MCEMP1|KL|ITLN2|PHACTR1|ACTN2|CLIC5|GREM1|OTUD1|SLC19A3|THBD|CD300LG|ACVRL1|ARHGEF15|AGER|LDB2|EPAS1|BTNL9|ANGPT4|FAM189A2|EFCC1|WNT3A|GPM6A|ACADL|ALKAL2|INKA2|STARD13|GPRIN1|SPAG4|ABCA8|MDK|PRKCE|TAMALIN|CRABP2|SCUBE1|IGSF10|PKNOX2|GDF10|NHSL1|DPEP2|STRA6|FOLR3|DENND3|CLEC3B|NPR1|CA4|COL11A1|ETV4|MGAT3|RS1|RASAL1|PITX",
      "2|LPL|TGM1|RSPO1|CCM2L|HSPA12B|GRIA1|ANGPTL1|KLB|CCDC141|OVCH1|CDH5|CNTN6|FGR|GPA33|LRRN3|CAVIN2|USHBP1|SBSPON|PDLIM2|GPT2|LGI3|RASIP1|SFXN1|UBE2C|PRAM1|SH3GL3|CTXND1|STARD9|SAPCD2|ADRB1|MYOC|THBS2|PALM2AKAP2|KCNT2|MEX3A|NOVA2|DLC1|SPAAR|RCC1|DACH1|GINS2|UBE2T|SPP1|CES1|KRT4|B3GNT3|CTHRC1|NMUR1|ERG|SOSTDC1|SULT1A1|CRYAB|DUOX1|SLIT2|TENT5B|SFTPC|EMC",
      "N|ANGPTL7|CLDN18|LRRC36|PTPRB|MYCT1|ZBTB16|TEDC2|ADM2|TRHDE|HMGB3|MYZAP|CDC25C|ROBO4|ZYG11A|TOP2A|TOM1L2|WASF3|PGM2L1|AMOTL1|PRKG2|CGNL1|VEPH1|CBLC|TFR2|LTBP4|SLC2A1|RBP2|ALDH18A1|ANOS1|PPP1R14B|SEMA3G|FRMD3|RAMP3|STARD8|BIRC5|SULT1C4|CCDC85A|C14ORF132|FGD5|SEMA6D|SH2D3C|SPN|FREM3|AFF3|XDH|WIF1|DLGAP5|ANKRD22|CDO1|CYP24A1|RASGRP4|COL6A6|TACC1|CA9|G",
      "PR17|FCN3|ASPA|RETN|CYYR1|TMPRSS4|SLC35F2|KIF4A|KANK2|SECISBP2L|PAFAH1B3|GHR|UTRN|AGBL1|CST1|MARCO|KCNA4|DAPK2|GJB2|HIGD1B|ADCY8|FEZ1|GOLM1|NUF2|ABI3BP|ANKRD1|HSD17B6|MYBL2|SYNM|RAPGEF4|FERMT1|IQGAP3|KIF20A|GKN2|CDC20|SPTBN1|TPX2|CAV2|LAMP3|AATK|EXO1|BCHE|HEG1|FO681492.1|TSPAN7|ANKRD29|SEC14L6|SH3GL2|CILP2|CLDN5|ACSS3|DPP6|PSAT1|PAICS|PITX1|FOXF1|G",
      "LIPR2|SLC16A11|FAM83D|STIL|CALCRL|PPAT|FHL2|SCAI|DEPDC1B|SEMA6A|GRIK4|PALMD|FAT3|CDCA8|HNF4G|DNAJC22|SLIT3|LRP2BP|HMMR|PEAR1|GSTM5|ARRB1|HSPB8|TK1|NEK2|TBX2|SEMA5A|RXFP1|SRPK1|PLK1|CLEC14A|CCNB1|PCDH15|HJURP|ESAM|ERCC6L|PLA2G4F|AHNAK|SLC24A4|SGO1|GRHL3|GIMAP8|LIMCH1|TFAP2A|ADRA1A|SCN4B|TMEM184A|PTPRH|MAMDC2|CD52|E2F8|ANO2|DEPDC1|CCNB2|SLC46A2|PEBP4",
      "|CORO2B|LOXHD1|ATP10B|CENPA|MELK|KIF17|PDZD2|KDELR3|UHRF1|KIF2C|SLC39A8|TMEM100|FPR2|GLDN|IL3RA|TIE1|NOTCH4|TMEM88|TGFBR3|CYP4B1|OLR1|P2RY6|CHRM1|S1PR4|WFS1|CD5L|ASPM|CPB2|ORC1|RRM2|CDC6|TNS1|SYNJ2|CELSR3|CLIC3|MMP12|C13ORF46|PKHD1L1|F8|FUT2|KIF14|PTPRM|STEAP1|METTL7A|KIF18B|FGF10|IGSF9|ITGA8|TBX4|CD93|TRPV2|BUB1B|SLC5A9|NEBL|ABCA12|FANCA|PCDH9|CBX",
      "7|PLA2G1B|LRRK2|PDK4|SYT15|RADIL|MS4A7|CENPF|GINS1|EFNA3|SHROOM4|PREX2|ADAMTS14|NPNT|CCN4|PTH1R|ADAMTSL4|CENPI|CEP55|PRDX4|AGRP|DENND2A|TMEM177|FILIP1|RECQL4|NIM1K|NEIL3|PHKA1|CHEK1|SALL4|SYT12|GFOD1|RHOJ|NDST1|MTARC2|EPHA10|AQP4|DOCK4|ASF1B|CAVIN1|BUB1|PLEKHN1|SPARCL1|HBA2|ADARB1|OSCAR|EZH2|LEPR|ANLN|SLCO1A2|XAGE2|SNX22|NME1|DES|FAM110D|ADAMTS8|CK",
      "AP2L|ADGRF4|CDH19|AK1|JCAD|ANGPT1|SLC14A1|CGREF1|THSD1|AURKA|MMRN2|SPTBN2|TPPP3|HSPB6|COL5A2|AK4|EPN3|NCAPH|STX1A|TROAP|NDC80|CDKN3|SLC11A1|GAD1|ABCA3|ALOX5|TNS2|CLEC1A|PTCRA|ZWINT|COL1A1|RBP4|LMO2|CDCA5|FAM111B|PTPN5|BMX|KHDRBS2|FAM155B|NLRC4|SPAG5|SULF1|RADX|TRIM71|AURKB|LYVE1|GYPC|SERINC2|FGFBP2|AVPR2|ADH1B|CRTAC1|ITGA11|SKA3\tCCNB1|KIF14|CENPF|U",
      "BE2T|KIF20A|FAM83A|PRKCE|TPX2|TFAP2A|ASPM|DLGAP5|EPHA10|HJURP|PDLIM2|CBX7|PTPN5|CEP55|ANLN|PLK1|CDKN3\t-\tCCNB1|KIF14|CENPF|UBE2T|PRKCE|KIF20A|FAM83A|TPX2|DLGAP5|TFAP2A|ASPM|EPHA10|HJURP|PDLIM2|ANLN|CDKN3|CEP55|CBX7|SH2D3C|PTPN5\tnone_linear\t0.25\tlambda.min\t12\t71\t26\t0.702868852459\t0.643954918033\t976\t25.8366560411\t2|21|24|27|28|34|48|58|60|63|65|66|68|",
      "73|74|78|83|87|88|97|108|109|110|111|132|135|140|145|150|153|158|166|181|182|190|195|197|199|203|215|219|221|225|227|229|232|233|240|243|249|250|266|267|272|274|278|282|284|285|288|292|297|303|310|312|315|329|343|347|350|351\t140|2|51|75|118|6|88|43|10|75|116|124|126|120|134|16|28|32|112|66|102|21|114|79|68|16|108|38|90|58|130|104|43|36|71|12|46|86|",
      "51|55|122|92|25|25|132|142|136|55|40|63|8|63|4|16|97|128|84|100|60|97|138|30|82|106|34|48|94|71|21|110|79\t134|16|4|56|108|78|50|28|10|100|118|110|138|114|132|52|76|32|130|22|122|42|120|62|88|36|106|18|126|74|94|98|54|44|96|64|82|68|72|34|128|90|12|2|142|136|140|102|8|30|80|92|6|38|124|70|40|66|14|112|104|46|48|116|58|24|84|26|20|86|60"
    ),
    paste0(
      "8\t3\t21\t21\t6\t6\tFABP4|SLC6A4|FHL1|PYCR1|EMP2|GREM1|UPK3B|SERTM1|COL10A1|CRABP2|MMP11|CES1|RGCC|RTKN2|TAL1|TCF21|FAM83A|TNNC1|ITLN2|PLAC9|EFCC1|LIMS2|PTPRQ|FAM107A|STXBP6|EFNA4|ST8SIA6|COL11A1|PRX|WNT3A|CA4|CD300LG|GPM6A|INMT|CAV1|ACTN2|PTPN21|KANK3|JAM2|RAMP2|GDF10|CLIC5|FMO2|NECAB1|FCN3|KIF26B|LGI3|IQSEC3|THBS2|EDNRB|GYPE|SGCG|C10ORF67|NCKAP5|TAMALI",
      "N|CTHRC1|TEK|STRA6|GPRIN1|ACADL|CLEC3B|AGER|ZYG11A|CILP2|B3GNT3|PITX2|SPOCK2|ARHGAP6|BTNL9|EPAS1|STX11|SH3GL3|MYOC|SBSPON|MYZAP|RASIP1|SCUBE1|SOSTDC1|RAMP3|GRIA1|JPH4|SEMA6A|GPD1|SFXN1|THBD|LDB2|ETV4|MEX3A|SIRPB1|PSAT1|CAVIN2|GKN2|ANOS1|LIN7A|RSPO1|SFTPC|GRK5|ANGPTL1|HMGB3|GPIHBP1|FAM189A2|ALKAL2|ABCA8|KL|TMEM88|NMUR1|DPP6|ADM2|HSPA12B|CLDN18|WWC2|",
      "MDK|CNTN6|AOC3|ANGPT4|PECAM1|EFNA3|ABCA12|ARHGEF26|KRT4|KLB|RASAL1|RADIL|ACVRL1|SLC5A9|SASH1|ADRB2|PGM2L1|CTXND1|KCNT2|RS1|S1PR1|HIGD1B|MGAT3|CCM2L|ANKRD22|CRTAC1|LRRN3|ADRB1|PTPRM|SLC19A3|TRHDE|EMCN|PTPRB|INKA2|SPAG4|PTPRH|IGSF10|CAT|MCEMP1|MYO7B|CAV2|SPP1|ROBO4|GPA33|PEBP4|NPR1|GJB2|FOXF1|STX1A|ARRB1|HTR3C|ALDH18A1|TENT5B|LRRC36|MAMDC2|TFR2|USHBP",
      "1|WIF1|FEZ1|FREM3|SALL4|KCNA4|TEDC2|ARHGEF15|AGBL1|MMP13|MAPK4|SH3GL2|P2RY6|ABI3BP|COL1A1|CHRM1|ASPA|XDH|FGD5|DUOX1|SLIT2|CD36|SPAAR|FOLR3|SULT1A1|SYNJ2|HBA2|PRKCE|CYP24A1|CDO1|ATP10B|CPB2|ANGPTL7|CST1|UBE2C|GSTM5|OTUD1|TMPRSS4|FO681492.1|CDH5|PLA2G1B|TGM1|CLDN5|GOLM1|SAPCD2|PKNOX2|KIF4A|UBE2T|FGFR4|ZBTB16|KIF20A|TGFBR3|CCN4|ERCC6L|CDC25C|ADCY8|PHA",
      "CTR1|FGR|IGSF9|TOP2A|ADH1B|CD5L|LTBP4|EPHA10|NHSL1|SCN4B|CYP4B1|ADRA1A|CLIC3|SEC14L6|GLIPR2|PITX1|TMEM100|OCIAD2|COL6A6|IQGAP3|RXFP1|AFF3|RAPGEF4|DACH1|GPT2|PEAR1|SEMA3G|KDELR3|GINS2|LGR4|FGF10|SLCO1A2|ADAM12|FERMT1|PPP1R14B|CYYR1|CCDC141|COL5A2|SULT1C4|FRMD3|ECRG4|FGFBP2|ADAMTS8|RCC1|EEF1A2|GCOM1|FAP|CORO2B|AQP4|HYAL1|MYBL2|CGREF1|LPL|SLC51B|LAMP3",
      "|CGNL1|PDK4|C14ORF132|TSPAN7|NOS1|SLC2A1|RBP2|MYCT1|CRYAB|ADAMTS14|COX4I2|PALMD|FAT3|FRMD5|TENM4|PLA2G4F|HSD17B6|SLC16A11|DPEP2|BCHE|AATK|SYT12|ITGA11|CFD|TPPP3|KIF17|BIRC5|SH2D3C|VEGFD|BMP8A|PDLIM2|PRKG2|DLGAP5|SLIT3|ADGRF4|EXO1|TK1|FXYD6|RUNX2|VEPH1|CLEC14A|NETO1|PHKA1|ERG|TMEM63C|SOX7|GRIK4|RGS17|WASF3|ANKRD1|DEPDC1B|CDCA8|CENPI|PTPN5|DEPDC1|CDC",
      "20|VIPR1|OVCH1|NOVA2|NPNT|CBX7|CCNE1|HSPB8|TNFRSF21|CDH19|STIL|METTL7A|PI16|MFAP4|DAPK2|SSTR1|BMX|NXF3|E2F8|ACKR4|PCSK9|NUF2|PPAT|HS6ST2|MAP7D2|HBB|GPBAR1|LYPD1|XAGE2|PLEKHN1|AVPR2|SNX22|ARHGAP31|C1QTNF6|SECISBP2L|PAICS|B4GALNT4|FUT2|PDE5A|KIF2C|PPP1R14D|PLK1|ZNF385B|PALM2AKAP2|PROM2|GIMAP8|NME1|MARCO|BUB1B|SGO1|SLC35F2|HMMR|PAFAH1B3|TINCR|P3H4|SPA",
      "G5|EPHB2|MELK|XRCC2|DNASE1L3|HNF4G|MASP1|SYT15|IHH|HJURP|MMP1|CHRM2|CALCRL|CAB39L|PRAM1|HSPB6|PODNL1|CBLC|COL3A1|FHL2|MTARC2|GAD1|AHNAK|TPX2|ANO2|LYVE1|SRRM3|RRM2|FAM110D|TMPRSS11E|NEK2|PCDH15|DLC1|ANLN|CA9|SLC24A4|KCNN4|SPTBN1|KIF18B|AMOTL1|CCNB2|MB|DES|CAMP|CELSR3|THSD1|TUBB1|SULF1|CCDC85A|SCARA5|ADAMTSL4|CDC6|ANGPT1|KCNK3|TACC1|STEAP1|DENND3|ARH",
      "GEF39|NHS|SEMA5A|SEMA6D|LHFPL3|NCAPH|ORC1|GHR|PDIA4|CCNB1|ID4|NOSTRIN|SPN|STARD13|AK1|KIF14|COL5A1|ESAM|RASGRP4|PDZD2|RMI2|TNXB|RHOJ|AGRP|CENPA|GPX3|LIMCH1|TBX4|COL22A1|SPTBN2|RETN|RBP4|MARCKSL1|SFTPD|CENPF|BRIP1|C13ORF46|CLEC1A|SKA3|ITGA8|MMRN2|STARD9|UHRF1|ASPM|ZFP69B|SEC14L3|SCN7A|CDCA7|KHDRBS2|SPRED3|PTH1R|TFAP2A|PLPP2|EZH2|FANCA\tFAM83A|CCNB1|C",
      "1QTNF6|TRHDE|KIF14|KIF20A|CENPF|TFAP2A|PLK1|TPX2|ANLN|CDH19|SKA3|EXO1|RRM2|CBX7|PRKCE|NEK2|DLGAP5|HJURP\t-\tFAM83A|CCNB1|C1QTNF6|KIF14|TRHDE|TFAP2A|CENPF|KIF20A|PLK1|TPX2|ANLN|CDH19|SKA3|RRM2|EXO1|PRKCE|CBX7|DLGAP5|NEK2|CYP4B1\tnone_linear\t0.5\tlambda.1se\t7\t70\t25\t0.677335640138\t0.659602076125\t1156\t2.6670976266\t1|5|7|10|11|13|16|17|18|19|20|30|31|33|38|",
      "43|46|64|67|72|79|82|85|86|90|100|104|107|112|115|117|119|125|126|129|146|165|174|175|187|188|189|200|201|205|223|224|234|253|256|258|273|279|281|283|286|290|296|302|307|309|313|316|324|331|332|338|339|342|349\t112|78|128|98|12|138|82|24|136|68|4|107|8|2|33|36|120|50|100|87|84|18|26|130|20|132|22|116|64|90|126|94|114|28|45|92|104|124|122|76|87|6|70|",
      "48|14|42|80|110|60|40|62|118|16|10|30|54|54|74|102|45|54|134|33|107|38|72|140|96|66|58\t90|78|126|98|8|136|70|22|138|56|6|96|14|2|50|54|122|60|92|94|88|26|24|134|10|132|12|114|66|86|130|100|110|40|32|84|112|124|120|102|82|4|52|36|20|72|74|106|62|44|68|104|18|16|28|34|58|80|116|48|42|128|30|108|38|76|140|118|64|46"
    ),
    paste0(
      "8\t4\t17\t17\t11\t11\tPYCR1|FABP4|FHL1|SLC6A4|RTKN2|AGER|FAM83A|LIMS2|SERTM1|EMP2|UPK3B|CD300LG|TAL1|CAV1|EFNA4|COL10A1|KIF26B|PTPN21|TCF21|JAM2|IQSEC3|ACTN2|ST8SIA6|INMT|SGCG|FMO2|GREM1|RGCC|MMP11|ARHGAP6|ITLN2|GPRIN1|FAM107A|TNNC1|STXBP6|NECAB1|GRIA1|NCKAP5|SFXN1|KCNT2|KL|RSPO1|PTPRQ|PLAC9|KANK3|CLIC5|UBE2T|MEX3A|GPM6A|GYPE|WNT3A|STX11|ANGPT4|ADRB2|TEK",
      "|SOSTDC1|PRX|SASH1|CRABP2|CLEC3B|CA4|C10ORF67|KRT4|UBE2C|SAPCD2|COL11A1|RAMP2|EDNRB|ADRB1|AOC3|MYOC|ADM2|ANGPTL1|GRK5|LDB2|TEDC2|FAM189A2|TOP2A|RASAL1|NMUR1|GPD1|CDC25C|BTNL9|SPOCK2|MDK|EFCC1|PECAM1|TAMALIN|LRRC36|LIN7A|ABCA8|CES1|GDF10|WWC2|CTHRC1|TFR2|SH3GL3|LGI3|ALDH18A1|ACADL|CAT|KANK2|CCM2L|MYBL2|ZYG11A|GOLM1|ETV4|KIF4A|HSPA12B|NUF2|MGAT3|BIRC",
      "5|JPH4|EEF1A2|CAVIN2|EXO1|DEPDC1|TK1|EPAS1|IQGAP3|SLC19A3|PRKG2|S1PR1|GPIHBP1|NPR1|MCEMP1|GSTM5|IGSF10|KLB|CNTN6|HTR3C|RS1|SIRPB1|WASF3|ARHGEF26|THBS2|SCUBE1|CDCA8|INKA2|SBSPON|HSD17B6|TGM1|PDLIM2|PPP1R14B|STRA6|DLGAP5|KIF20A|ARHGEF15|PITX2|CDC20|THBD|CTXND1|ACVRL1|PITX1|PLA2G4F|RASIP1|GJB2|GINS2|STARD9|PGM2L1|PTPRH|KCNA4|ALKAL2|SFTPC|PHACTR1|ZBTB1",
      "6|ATP10B|GPT2|CLDN18|BMX|SLIT2|MELK|MYZAP|GKN2|CD36|EMCN|DPEP2|HMMR|PLK1|CYP24A1|SGO1|SRPK1|KIF14|SPAAR|WIF1|PSAT1|FERMT1|FCN3|LTBP4|DUOX1|HJURP|B3GNT3|HIGD1B|NME1|DEPDC1B|USHBP1|PTPRB|CENPI|XDH|RRM2|ABCA12|ASPA|NCAPH|CDC6|RALGPS2|PRKCE|KIF2C|SPP1|BUB1B|NEK2|FOLR3|DACH1|RCC1|VEPH1|PAICS|EFNA3|TPX2|CEP55|ASPM|KIF18B|SPAG4|FGF10|C14ORF132|SULT1A1|CEN",
      "PF|IL11RA|LEPR|ORC1|CCNB2|METTL7A|TNS2|FGR|PTPN5|AFF3|ARHGAP31|CYP1A2|LPL|ANO2|CENPU|OTUD1|FGD5|DPP6|CYP4B1|STARD13|CCNB1|RAMP3|FREM3|PKNOX2|ERG|C1QTNF7|ANKRD22|MAMDC2|ERCC6L|EZH2|PEBP4|SEMA3G|SPAG5|TPPP3|NHSL1|GPA33|CDO1|STIL|CGNL1|CENPA|ZWINT|CCDC141|PPAT|SLC2A1|TUBB1|CORO2B|DAPK2|TENT5B|MFAP4|ADAMTS8|ADGRF4|LRP2BP|TGFBR3|UHRF1|ARHGEF39|BCHE|CBX7",
      "|TMEM88|MKI67|ABI3BP|CILP2|ANLN|BUB1|FANCA|SLC16A11|LRRN3|SYNJ2|RXFP1|LGR4|P2RY6|GRIK4|HMGB3|ITGA8|E2F8|KIF11|NPNT|DENND3|PALMD|ASF1B|IGSF9|ROBO4|FO681492.1|TSPAN7|FHL2|CKAP2L|GHR|DLC1|AGMAT|TFAP2A|SEMA6A|ADRA1A|SH2D3C|CRYAB|PTTG1|GINS1|CDH5|OVCH1|CAV2|RASGRP4|SPC24|TMEM177|PLA2G1B|ARRB1|AHNAK|TRHDE|RGS17|PAFAH1B3|CYYR1|HSPB6|SNX22|SULT1C4|TACC1|CA",
      "VIN1|TMEM100|MARCKSL1|SLIT3|RBP2|MYCT1|SLC35F2|STEAP1|ANGPTL7|PALM2AKAP2|NOVA2|EPHA10|GLIPR2|AGBL1|ZNF385B|SH3GL2|TTK|AURKB|ANOS1|RADIL|SCN4B|PRAM1|SLCO1A2|TNS1|ZC3HAV1L|CRTAC1|GTSE1|CST1|SECISBP2L|GPR17|PKMYT1|SLC39A8|MS4A15|RMI2|ADH1B|NEIL3|SEC14L6|SYT12|NDC80|HBA2|TROAP|CCNA2|SKA3|BRIP1|HELLS|AMOTL1|MCM10|FGF2|FRMD3|CHRM2|CHRM1|ACACB|ANKRD1|KIF1",
      "7|SLC24A4|NCAPG|OCIAD2|TMPRSS4|CCN4|PCDH15|CDCA7|PDIA4|MARCO|CYBRD1|CLEC14A|CBLC|CCNE1|RETN|PDZD2|SEMA6D|CHEK1|AQP4|CPB2|CDCA3|HEG1|MAD2L1|FEZ1|ADAM12|ADCY8|MYEOV|CDKN3|SLC14A1|MMP12|AURKA|DUOXA1|CLDN5|HSPB8|PI16|ADAMTSL4|KDELR3|FOXF1|HBB|BMP8A|XRCC2|PEAR1|PLEKHN1|NXPH3|GPM6B|GIMAP8|COL1A1|CDT1|TOM1L2|LAMP3|COL5A2|C8B|FGFBP2|MMRN2|ACOXL|PDCD2L|RECQ",
      "L4|FAM83D|ESAM|ECRG4|CLIC3|RAPGEF4|HBA1|HNF4G|SLC46A2|B4GALNT4|NLN|PTH1R|AGRP|PRDM11|SEMA5A|PGM5|PDK4|CCDC85A|VIPR1|PPP1R14D|CELSR3|RHOJ|CLSPN|ESCO2|COL6A6|PIMREG|IL3RA|ANGPT1|STARD8|TRIM71|ZFP69B|ALDH2|CD5L|C1QTNF6|PCLAF|FAT3|TNFRSF21|ADARB1|CA9|SLCO5A1|SUSD2|SLC5A9|POLQ|CALCRL|SALL4|MAPK4|FAM111B|MCM4|SHCBP1|DES|VEGFD|EPHB2|C13ORF46|ITIH5|SLC11A1",
      "\tCCNB1|CCNA2|GTSE1|KIF14|RRM2|PLK1|SLC2A1|PRKCE|KIF20A|ANLN|CENPF|TPX2|NEK2|KIF4A|HJURP|DLGAP5|BIRC5|KIF11|CDCA3|FAM83A\tCCNB1|CCNA2|GTSE1|KIF14|RRM2|PLK1|SLC2A1|PRKCE\tCCNB1|CCNA2|KIF14|GTSE1|PLK1|RRM2|CENPF|TPX2|PRKCE|ANLN|SLC2A1|NEK2|KIF20A|KIF4A|HJURP|FAM83A|KIF11|DLGAP5|BIRC5|EXO1\tnone_nonlinear\t0.75\tlambda.min\t7\t70\t25\t0.598006644518\t0.627353266",
      "888\t903\t11.6494670683\t3|6|12|15|25|29|35|47|52|54|57|62|69|70|71|75|76|77|89|98|114|118|123|127|128|134|159|160|168|176|178|184|185|194|196|206|207|208|211|216|226|230|231|238|242|248|255|259|261|263|269|277|280|293|295|305|306|317|318|319|321|323|325|326|327|334|335|340|341|344\t6|140|86|63|106|70|134|66|22|18|73|36|131|122|90|120|108|24|137|43|11|",
      "63|137|52|20|31|48|31|48|110|131|84|126|97|100|28|26|82|114|94|40|8|55|112|104|118|68|116|128|124|34|92|102|15|88|15|80|73|4|43|78|48|58|38|60|11|2|76|97|55\t30|132|98|36|94|58|134|70|44|74|88|40|140|90|126|136|114|22|128|6|50|56|138|78|86|76|26|52|18|92|130|100|110|122|72|10|24|80|84|104|48|116|54|46|82|112|62|118|106|68|64|108|124|16|102|8|38|4|2|",
      "28|32|14|66|12|20|34|42|120|96|60"
    ),
    paste0(
      "8\t5\t15\t15\t6\t6\tFABP4|PYCR1|SLC6A4|UPK3B|FHL1|RTKN2|GREM1|LIMS2|GPRIN1|SERTM1|KIF26B|COL10A1|EMP2|NECAB1|RAMP2|MMP11|TNNC1|FAM83A|SGCG|ITLN2|RGCC|JAM2|CD300LG|STXBP6|GPM6A|MEX3A|STX11|IGSF9|CRABP2|ST8SIA6|HSPA12B|PTPN21|GRK5|COL11A1|FMO2|SFXN1|KANK3|MYZAP|CTHRC1|PECAM1|FAM189A2|CAV1|TAL1|NCKAP5|PRX|SPOCK2|CNTN6|TEDC2|TCF21|PTPRQ|ETV4|CA4|GYPE|EDNRB|E",
      "FNA4|TEK|SOSTDC1|THBS2|CLIC5|ACVRL1|EPAS1|INMT|ACADL|ARHGAP6|FAM107A|SH3GL3|ACTN2|C10ORF67|CLEC3B|GKN2|ADRB2|AGER|GRIA1|MDK|KCNT2|GPD1|LDB2|PLAC9|CAT|SLC19A3|SASH1|RASAL1|MGAT3|THBD|FCN3|PITX2|SIRPB1|WWC2|MCEMP1|IQSEC3|NPR1|MYOC|KL|UBE2C|EFCC1|RASIP1|CCN4|CILP2|LRRC36|ABCA8|FGFBP2|SAPCD2|CYP1A2|ANGPT4|INKA2|CLDN18|SPAAR|LGI3|LIN7A|WNT3A|PSAT1|MYBL2",
      "|JPH4|PRKCE|UBE2T|RSPO1|USHBP1|P2RY6|ALKAL2|ARHGEF15|BTNL9|SFTPC|GJB2|GOLM1|S1PR1|KRT4|STRA6|ZYG11A|KLB|ALDH18A1|KIF4A|TOP2A|SPP1|CCM2L|IQGAP3|DUOX1|CAVIN2|FGR|CDC25C|CTXND1|RAMP3|CD36|ARHGEF26|HMGB3|B3GNT3|TMEM100|ADM2|TAMALIN|HIGD1B|CES1|RS1|DPEP2|PEBP4|KIF20A|PTPRH|PLA2G4F|SBSPON|COL1A1|HSD17B6|AOC3|SEMA3G|GPIHBP1|SCUBE1|OTUD1|EMCN|TGM1|TRIM58|I",
      "GSF10|GDF10|ACKR4|KIF2C|NMUR1|KIF18B|CENPF|GSTM5|SPAG4|PLA2G1B|ANKRD22|METTL7A|ANGPTL1|PHACTR1|EXO1|SEC14L6|RCC1|DAPK2|GPA33|CDCA8|CGNL1|ASPA|BIRC5|PHKA1|NUF2|SH3GL2|BMP8A|DLGAP5|EEF1A2|CPB2|ADRB1|TPX2|TK1|VEPH1|CDH5|PPP1R14B|CDC20|PALM2AKAP2|KIF14|HJURP|CYP4B1|FOLR3|GLIPR2|ADAM12|CDC6|SECISBP2L|COL5A2|TPPP3|ANLN|ASPM|DENND3|SPTBN1|OVCH1|WIF1|CD5L|",
      "MARCKSL1|FREM3|ANKRD1|GPT2|PLK1|TFR2|FANCA|ROBO4|SNX22|ARRB1|HMMR|EFNA3|TMEM88|ERCC6L|SLC16A11|PTPRB|AQP4|CLDN5|FGF10|SLIT2|GINS2|CENPI|CLIC3|DACH1|CAV2|FOXF1|DEPDC1|DEPDC1B|SPAG5|ECSCR|SLC24A4|TENT5B|HBA2|CHRM1|KCNA4|IL11RA|ATP10B|ERG|SYNJ2|FEZ1|PRKG2|CALCRL|SULT1A1|CDO1|RXFP1|WASF3|ARHGAP31|FO681492.1|PKNOX2|SLCO1A2|TMEM177|LAMP3|AFF3|NCAPH|CELSR",
      "3|RECQL4|CBX7|ANOS1|CD52|MELK|PGM2L1|CACNB4|C1QTNF6|PDLIM2|LRRN3|SULF1|XAGE2|PITX1|NHSL1|LTBP4|BUB1B|SRPK1|TGFBR3|STIL|UHRF1|LYPD1|CAMP|CST1|CENPA|PPP1R14D|SH2D3C|BCHE|CRTAC1|ZBTB16|ALDH2|RBP2|PLEKHN1|AGBL1|GIMAP8|HELLS|FGD5|SLC14A1|MYCT1|CRYAB|MKI67|PTTG1|HROB|XPR1|VIPR1|XDH|CCNB1|CCDC141|RRM2|SGO1|PAFAH1B3|ESAM|ADH1B|ORC1|PPAT|SULT1C4|CEP55|E2F8|",
      "NOVA2|PAICS|NME1|DPP6|NEK2|FERMT1|CYYR1|C13ORF46|ABI3BP|HBB|SPC24|TROAP|LPL|GRIK4|EPN3|SEMA6D|PALMD|FAT3|CORO2B|AHNAK|SEMA6A|SALL4|PKMYT1|P4HA3|PCDH15|KIF11|IHH|KIF17|EPHA10|MARCO|RAPGEF4|COL5A1|B4GALNT4|BMX|SOX4|SPTBN2|CKAP2L|CYP24A1|ADCY8|RASGRP4|TRHDE|CHAF1B|VEGFD|SCN4B|CBLC|KDELR3|C14ORF132|ARHGEF39|HYAL1|GTSE1|ABCA12|DUOXA1|XRCC2|MAMDC2|COX4I2",
      "|SFTPD|FAP|ANGPTL7|C1QTNF7|ECRG4|SLC2A1|GINS1|HHIP|PDIA4|TMPRSS4|SLC35F2|CDT1|P3H4|ADRA1A|GHR|LMO2|LMNB1|EZH2|CGREF1|COL3A1|PDK4|FHL2|HNF4G|SLC39A8|FOXP3|BUB1|GPX3|CENPU|ASF1B|ADAMTS8|NDC80|AMOTL1|DES|CCDC85A|ADGRF4|TNS1|MAPK4|MMP13|AURKA|CCNB2|CAVIN1|SPRED3|CYP27A1|SLC7A5|TFAP2A|CA2|FOXM1|CCNE1|PREX2|F11|ERO1A|PRAM1|NPNT|FAM83D|TMEM184A|TACC1|RMI2",
      "|STARD13|CHEK1|ANKRD29|HSPB8|TTK|CLEC1A|STARD9|CDKN3|SYT7|TNR|GCOM1|MMRN2|SLC5A9|CAB39L|SKA3|PTH1R|LRP2BP|CLEC14A|PODNL1|TIE1|ITGA11|AURKB|LEPR|NEIL3|LGI2|GFOD1|CLSPN|AK1|TINCR|GAREM2|LGR4|GATA6|SEC14L3|RETN|TSPAN7|PI16|MFAP4|PEAR1|TUBB1|OSCAR|MCM4|ANGPT1|ZWINT|COL6A6|PDZD2|RASGRF1|LRRK2|ACACB|STEAP1|FAM189A1|EPHB2|SESN1|SYNM|PCOLCE2\tKIF14|PLK1|CCN",
      "B1|EXO1|KIF20A|PRKCE|DEPDC1|GTSE1|CDKN3|FAM83A|CENPF|RRM2|KIF11|DLGAP5|SKA3|TFAP2A|ANLN|CKAP2L|TRHDE|CBX7\t-\tKIF14|PLK1|CCNB1|EXO1|PRKCE|KIF20A|FAM83A|CDKN3|GTSE1|DEPDC1|KIF11|DLGAP5|CENPF|TRHDE|RRM2|TFAP2A|SKA3|SLC2A1|ANLN|CKAP2L\tnone_linear\t0.25\tlambda.1se\t5\t70\t25\t0.684329199549\t0.665163472379\t887\t1.6307018462\t14|22|32|36|37|39|40|42|44|59|61|80|8",
      "1|84|91|92|94|99|101|105|120|130|136|138|139|141|142|143|147|149|152|154|157|162|163|170|172|173|179|180|183|192|193|209|212|214|217|218|220|222|228|237|239|245|251|254|257|264|265|270|287|289|298|300|301|311|320|322|336|337\t18|104|106|74|28|44|102|49|88|94|76|85|36|14|109|112|70|64|124|136|109|54|96|49|119|67|10|40|126|62|22|5|67|122|132|49|18|78|",
      "58|12|119|49|8|128|18|34|58|138|140|25|116|58|130|100|82|92|40|5|114|2|72|98|32|90|134|40|30|25|80|85\t16|102|108|58|38|52|104|36|82|96|70|94|48|2|106|122|78|72|124|136|114|46|98|62|120|76|26|32|126|66|8|12|68|110|132|54|10|60|64|6|118|40|22|128|28|34|44|138|140|14|112|50|130|100|88|92|56|4|116|20|74|86|30|90|134|42|24|18|80|84"
    ),
    paste0(
      "9\t1\t22\t22\t7\t8\tFABP4|PYCR1|AGER|SLC6A4|UPK3B|COL10A1|EMP2|RTKN2|FHL1|SERTM1|GREM1|TNNC1|KIF26B|CD300LG|ITLN2|FAM83A|GPRIN1|RAMP2|MMP11|LIMS2|RGCC|ST8SIA6|NECAB1|JAM2|FMO2|STXBP6|CTHRC1|GYPE|CRABP2|SGCG|CAV1|CA4|SFXN1|TCF21|KANK3|NCKAP5|MEX3A|TAL1|PTPRQ|EDNRB|THBS2|GPD1|PTPN21|EFNA4|ACTN2|ARHGAP6|INMT|WWC2|CLEC3B|PITX2|GKN2|PLAC9|PRX|C10ORF67|SIRPB1|",
      "THBD|SLC19A3|FAM107A|GPM6A|MCEMP1|FCN3|MYZAP|CCN4|MDK|PECAM1|CAT|HTR3C|GRIA1|IQSEC3|ETV4|CNTN6|ACADL|MYOC|TEK|STX11|JPH4|WNT3A|KCNT2|SOSTDC1|CLIC5|ARHGEF26|ALDH18A1|SPOCK2|ADRB2|LDB2|COL11A1|FAM189A2|STRA6|SH3GL3|SFTPC|CLDN18|MGAT3|GRK5|KRT4|HSPA12B|RASAL1|EFCC1|ALKAL2|LGI3|RAMP3|BTNL9|KL|LIN7A|CTXND1|CES1|TMEM100|GPA33|ADM2|EMCN|RASIP1|IGSF9|ACVRL",
      "1|CILP2|ZYG11A|ANGPT4|RS1|HIGD1B|TEDC2|ARHGEF15|SBSPON|SASH1|RSPO1|GOLM1|PRKCE|CAVIN2|S1PR1|KIF17|INKA2|GLIPR2|AOC3|CCM2L|EPAS1|SPAAR|KLB|NMUR1|B3GNT3|PDIA4|USHBP1|WIF1|ABCA8|GDF10|HMGB3|TGM1|CD36|UBE2C|SLCO1A2|CDO1|NPR1|SCUBE1|GPIHBP1|LRRC36|FOLR3|FREM3|SPP1|KCNA4|SAPCD2|SEMA3G|TAMALIN|PSAT1|TMEM88|CAMP|IQGAP3|PEBP4|PTPRH|IGSF10|CDC25C|EEF1A2|TOP2",
      "A|ADCY8|ANGPTL1|KIF4A|P2RY6|MYBL2|UBE2T|ADRB1|DPEP2|GJB2|KIF20A|EFNA3|ERG|SULT1A1|CALCRL|ANOS1|OTUD1|SPAG4|ASPA|DUOX1|RCC1|CHRM1|XAGE2|TFR2|ANKRD1|TMPRSS4|PLA2G1B|MNX1|PRKG2|FRMD3|RBP2|OVCH1|DLGAP5|ACKR4|DACH1|EXO1|SLIT2|CD5L|CST1|CENPF|EPN3|FGR|PHACTR1|METTL7A|NUF2|ROBO4|SALL4|CAV2|GPT2|GSTM5|CLDN5|COL1A1|HSD17B6|CDH5|CYP4B1|FOXF1|HYAL1|ATP10B|DAP",
      "K2|ANKRD22|FEZ1|CYYR1|PLA2G4F|VEPH1|COL5A2|DPP6|BCHE|PTPRB|CYP24A1|CENPI|ABCA12|XDH|KIF14|ASPM|PITX1|BIRC5|HJURP|TPX2|HMMR|CDCA8|SULT1C4|KIF18B|TENT5B|FAP|HBA2|TRHDE|SH3GL2|AGBL1|PGM2L1|LTBP4|DES|GINS2|ADAM12|PLK1|KIF2C|AQP4|PALMD|LPL|RETN|VIPR1|CCDC141|SLC2A1|DNAJC22|FOXP3|ZBTB16|DEPDC1B|FO681492.1|ERCC6L|PDLIM2|RAPGEF4|LRRN3|BUB1B|ARRB1|STIL|FGFB",
      "P2|ANGPTL7|SPTBN1|PLEKHN1|CELSR3|RXFP1|CGNL1|PKNOX2|MYCT1|SYNJ2|NHSL1|SEMA6A|TK1|PPP1R14B|CDC20|CPB2|PPP1R14D|FANCA|SEC14L6|BMP8A|TGFBR3|PDZD2|E2F8|SRPK1|ANLN|ABI3BP|ECSCR|DEPDC1|FERMT1|PHKA1|HNF4G|CLIC3|SH2D3C|NCAPH|PALM2AKAP2|UHRF1|EPHA10|AFF3|C14ORF132|CRYAB|CENPA|SECISBP2L|ONECUT2|SPAG5|SGO1|SLC16A11|CDC6|KDELR3|CCNB1|ITGA11|PPAT|EZH2|PCDH15|LA",
      "MP3|COX4I2|LGR4|MARCO|SNX22|HBB|CRTAC1|SLC24A4|CFD|GRIK4|AHNAK|WASF3|CD52|SULF1|FGD5|ADH1B|CBX7|ARHGAP31|PAICS|MELK|CORO2B|SLC5A9|VEGFD|NOVA2|SCN4B|GALNT7|MAMDC2|ADRA1A|MKI67|CBLC|IL3RA|ADTRP|SLC14A1|CA2|ORC1|GHR|RECQL4|FHL2|TMEM184A|ANKRD29|HELLS|CLEC1A|HTR3A|FGF10|PRAM1|GPR17|NEK2|PTPN5|GIMAP8|RASGRP4|ESAM|SPC24|AGRP|STARD13|BMPER|SOX4|ALDH2|CLEC",
      "14A|ZFP69B|SLC35F2|KIF11|TUBB1|BMX|NETO1|B4GALNT4|CEP55|AMOTL1|ADAMTS8|TFAP2A|LYPD1|TPPP3|IHH|GCOM1|AK1|FRMD5|PEAR1|HSPB6|SEMA6D|RRM2|PAFAH1B3|CA9|STARD9|CKAP2L|SLC27A3|LMO2|SFTPD|NME1|RGS17|PTTG1|MAPK4|MMP12|DENND3|FILIP1|TROAP|RXRG|TSPAN7|BUB1|FUT2|COL6A6|HROB|TACC1|MMP13|EPHB2|NPNT|TIE1|CHRM2|SPN|RMI2|RADIL|SLC39A8|ECRG4|STX1A|COL5A1|CCDC85A|PTP",
      "RM|HEG1|AATK|CHAF1B|CCNB2|XRCC2|BRIP1|HSPB8|ADGRF4|ANGPT1|MTARC2|NEIL3|COL3A1|P4HA3|F11|LIPN|CHEK1|FAT3|ASF1B|DLC1|CDT1|SPRED3|SLC46A2|ARHGEF39|CENPU|PDK4|HHIP|LEPR|GPX3|SYNM|GINS1|MS4A15|DUOXA1|SLC7A5|NDC80|MASP1|FAM110D|SRRM3|S1PR4|ZNF385B|LRP2BP|C8B|SPTBN2|FAM83D|SOX17|LGI2|SLCO5A1|TOM1L2|PIP5K1B|SKA3|PKMYT1|RHOJ\tKIF14|CCNB1|PLK1|TRHDE|KIF20A|CE",
      "NPF|PTPN5|PRKCE|ANLN|RRM2|CBX7|NEK2|EXO1|KIF11|FAM83A|UBE2T|TPX2|KIF4A|CALCRL|CDC20\tKIF14|CCNB1|PLK1\tKIF14|PLK1|CCNB1|TRHDE|KIF20A|CENPF|PRKCE|ANLN|PTPN5|KIF11|RRM2|NEK2|EXO1|CBX7|TPX2|FAM83A|CEP55|CDC20|UBE2T|HJURP\tnone_nonlinear\t0.25\tlambda.min\t17\t71\t26\t0.689419795222\t0.63566552901\t1172\t32.7903467141\t1|6|10|18|21|26|27|30|36|37|39|40|44|52|56|57|",
      "62|69|71|73|74|77|83|91|92|93|101|103|104|106|112|119|120|122|137|139|145|148|149|152|161|176|186|198|209|220|226|239|241|243|245|257|268|269|272|273|275|285|293|298|299|306|308|309|313|314|317|326|330|341|347\t130|142|84|120|60|93|40|93|54|78|42|104|72|11|7|57|27|124|64|98|112|22|68|107|88|118|140|76|19|114|80|110|107|136|36|100|19|27|32|16|82|96|6",
      "2|74|134|122|34|126|90|24|128|44|116|46|7|102|14|38|4|66|11|52|132|48|138|50|57|30|70|86|2\t124|136|94|106|44|86|32|76|58|140|98|100|46|30|38|70|28|132|56|66|130|16|54|62|126|114|104|118|18|88|96|134|102|112|50|90|22|42|82|6|108|68|64|84|128|142|36|110|122|2|138|78|74|80|4|60|48|40|20|52|12|34|120|26|116|10|14|8|72|92|24"
    ),
    paste0(
      "9\t2\t16\t16\t7\t7\tCOL10A1|FHL1|FABP4|RTKN2|AGER|KLB|TCF21|CAV1|SLC6A4|PYCR1|SERTM1|UPK3B|EMP2|FAM83A|TAL1|NECAB1|INMT|CES1|PTPRQ|ARHGEF26|CRABP2|MMP11|ITLN2|SPP1|GREM1|ACTN2|LIMS2|PTPN21|COL11A1|KL|PGM2L1|KIF26B|WWC2|EFNA4|LGI3|TNNC1|ST8SIA6|RGCC|CD300LG|STXBP6|ETV4|JAM2|ARHGAP6|CLIC5|EDNRB|AOC3|NPR1|GPM6A|RSPO1|SGCG|CA4|EFCC1|PHACTR1|KCNT2|GRIA1|ACADL",
      "|BTNL9|HSD17B6|GDF10|NHSL1|WNT3A|KRT4|FMO2|KANK3|STRA6|GYPE|CTXND1|GRK5|FAM107A|PLAC9|CAT|ANGPTL1|IGSF10|PRX|ABCA8|NCKAP5|SCUBE1|PRKG2|NMUR1|THBS2|SFTPC|LIN7A|SPAAR|SULT1A1|CTHRC1|TENT5B|RS1|SPOCK2|CYP24A1|CAVIN2|GPIHBP1|TSPAN7|LRRC36|SOSTDC1|CLEC3B|MEX3A|FAM189A2|RAMP2|ADM2|MYOC|TFR2|SLC19A3|ASPA|ALKAL2|TACC1|SASH1|TEK|LDB2|TGM1|PKNOX2|CPB2|SEMA6A",
      "|STX11|GPRIN1|C10ORF67|TEDC2|CCDC141|PEBP4|GPD1|JPH4|CLDN18|SFXN1|CD36|ADRB2|SLC39A8|EPAS1|PLA2G4F|ADRA1A|MYZAP|ANGPTL7|PSAT1|MYBL2|CILP2|NPNT|MDK|IQSEC3|FO681492.1|DACH1|RASAL1|DUOX1|SBSPON|UBE2C|TOP2A|FREM3|B3GNT3|SLC16A11|GKN2|AGBL1|PECAM1|ZBTB16|INKA2|CAV2|GJB2|AMOTL1|TRIM71|ARHGEF15|SPAG4|MCEMP1|FHL2|LRRN3|CNTN6|USHBP1|SH3GL2|SAPCD2|CYP4B1|CCM",
      "2L|VEPH1|LAMP3|ANGPT4|PLA2G1B|ABCA12|BIRC5|IQGAP3|RBP2|MAMDC2|S1PR1|SH3GL3|PLK1|PITX2|THBD|SCAI|HIGD1B|KIF20A|KIF4A|TAMALIN|MGAT3|NUF2|FEZ1|FCN3|SIRPB1|COL6A6|E2F8|BCHE|ADAM12|CDC25C|PAFAH1B3|TFAP2A|UBE2T|ACVRL1|GOLM1|RASIP1|RXFP1|GPA33|KCNA4|HSPA12B|PALM2AKAP2|ADRB1|PDE5A|RRM2|ORC1|C14ORF132|TMEM100|GINS2|SLIT2|STIL|EXO1|NEBL|PTPRB|RCC1|PDLIM2|CDC",
      "20|ARHGAP31|CDCA8|EMCN|ABI3BP|ALDH18A1|SGO1|SCN4B|MELK|SLC5A9|ANKRD22|NCAPH|CRTAC1|TPX2|HS6ST2|ERCC6L|HTR3C|AFF3|WASF3|CDH5|BUB1B|PITX1|ZNF385B|LRP2BP|DPP6|PRKCE|CLEC14A|CDC6|DLGAP5|DEPDC1|PDE8B|RADIL|STK39|CENPA|ASF1B|TK1|UHRF1|OCIAD2|CHRM1|CST1|ERG|OTUD1|TMPRSS4|WIF1|STARD13|KIF18B|C1QTNF6|PPP1R14B|MS4A15|DAPK2|COL5A2|SYNJ2|TRHDE|LPL|THSD1|F11|ZY",
      "G11A|EZH2|COL1A1|AQP4|DEPDC1B|VEGFD|CENPI|SPAG5|ROBO4|MMP13|SLCO1A2|XDH|SYT15|SECISBP2L|ALPK2|ABCA3|ADH1B|HJURP|EFNA3|ADCY8|GSTM5|GRIK4|FOXF1|CCNB2|PTPRH|MASP1|GPT2|ATP10B|METTL7A|TGFBR3|OVCH1|C1QTNF7|SLIT3|SRPK1|ADAMTS8|SPTBN1|RAPGEF4|STARD9|HMGB3|MYCT1|SEC14L6|EEF1A2|P2RY6|PCDH15|HMMR|CELSR3|TBX4|CGNL1|PDZD2|ARHGEF39|SFTPD|ADAMTS14|FXYD6|KANK2|IT",
      "GA11|KIF14|CENPF|SNX22|CLDN5|CYYR1|GTSE1|PTH1R|IL11RA|CRYAB|LRRK2|CCN4|EPHA10|SEMA6D|DPEP2|NOVA2|KIF2C|AURKB|FOLR3|HHIP|BRIP1|CCDC85A|FAM111B|CGREF1|CEP55|NME1|RAMP1|TROAP|PEAR1|SLC24A4|CDO1|STEAP1|C13ORF46|FANCA|LEPR|MTARC2|ANOS1|IGSF9|ADAM8|SULT1C4|FGR|P3H2|CCNA2|KIF11|FRMD3|PKHD1L1|CHRDL1|SYT12|ANGPT1|FUT9|GINS1|SLC2A1|ASPM|SHCBP1|DENND3|ANKRD29",
      "|FERMT1|TMEM88|SFTPA1|PKMYT1|NEK2|PCDH9|ANLN|DLC1|LYVE1|CCNB1|LTBP4|RASGRF1|HEG1|CA9|ANO2|RAMP3|CYP27A1|MYO7B|BMX|PREX2|RNF182|MKI67|HYAL1|GHR|PLPP4|HBA2|MCM10|ADAMTS12|PALMD|BMP8A|HSPB8|AATK|RECQL4|ABCG2|DNASE1L3|AVPR2|HSPB6|CLIC3|SLC35F2|PDK4|NDC80|TOM1L2|GRHL3|SLC51B|MCM4|DUOXA1|CENPU|ACKR4|TNS1|CKAP2L|TNXB|CDH19|AK1|PAQR4|LHFPL3|PPAT|ANKRD1|SPA",
      "RCL1|SULF1|CFD|P3H4|FGFR4|GAD1|HELLS|RBP4|CDT1|NEIL3|SKA3|FGFBP2|PAICS|RXRG|FGF10|TMEM184A|RHOJ|MMP12|SPC24|GCOM1|SPRED3|NCAPG|RETN|STX1A|MAPK4|SFTPA2|MARCO|FHL5|GIMAP8|KCNN4|ITGA8|CLSPN|SH2D3C|LYPD1|CDC45|AHNAK|GPM6B|NETO1|TTK|CHAF1B|F8|COL3A1|KIF23|ESAM|CDCA3|MB|TNS2|MMP1|SEMA3G|POLQ|GLIPR2|SSTR1|TUBB1|CNKSR2|HNF4G|MANEAL|PI16\tTRHDE|FAM83A|CCNB1|",
      "TFAP2A|ARHGAP31|PRKCE|KIF14|CCNA2|GTSE1|UBE2T|CKAP2L|SH2D3C|PDLIM2|DLC1|EPHA10|SKA3|ABCA3|ANLN|CDC20|PLK1\t-\tTRHDE|FAM83A|TFAP2A|CCNB1|PRKCE|KIF14|ARHGAP31|CCNA2|GTSE1|ABCA3|DLC1|UBE2T|ANLN|CKAP2L|EPHA10|SH2D3C|CDC20|CEP55|PDLIM2|TNS1\tnone_linear\t0.25\tlambda.1se\t13\t71\t26\t0.671686746988\t0.680722891566\t996\t8.8731629306\t3|4|7|11|23|24|29|34|41|43|49|54",
      "|55|61|72|75|78|81|84|86|90|96|99|100|110|121|123|131|132|134|138|140|151|159|160|164|168|178|182|187|188|190|197|204|218|221|222|227|229|232|234|235|244|247|248|249|253|256|258|259|261|277|288|303|332|335|337|340|346|349|350\t22|46|132|22|55|44|70|2|29|50|8|12|89|84|103|100|14|29|22|140|32|96|68|138|120|6|122|4|58|41|48|110|118|64|41|73|64|142|34|9",
      "8|103|64|38|106|129|60|36|16|136|129|112|124|10|126|116|55|82|52|80|114|134|86|89|77|92|18|94|73|26|77|108\t18|66|126|14|76|8|54|22|46|52|4|26|90|72|108|112|20|50|12|142|36|82|88|136|122|2|120|10|44|38|74|106|132|58|60|64|40|138|24|130|98|84|56|104|128|68|16|6|140|124|116|102|28|134|110|42|94|70|62|118|114|96|92|48|78|32|80|100|30|34|86"
    ),
    paste0(
      "9\t3\t19\t19\t7\t7\tFABP4|FHL1|PYCR1|SLC6A4|SERTM1|AGER|RGCC|TAL1|FAM83A|EMP2|RTKN2|UPK3B|PLAC9|LIMS2|GREM1|FMO2|GPM6A|PTPRQ|STXBP6|TNNC1|JAM2|MMP11|COL10A1|IQSEC3|ITLN2|TCF21|FAM107A|PTPN21|CAV1|GYPE|EFNA4|KANK3|ST8SIA6|EFCC1|ARHGAP6|KIF26B|NCKAP5|GPRIN1|INMT|CD300LG|CRABP2|SGCG|MGAT3|ACTN2|RASIP1|WNT3A|STX11|RAMP2|EDNRB|TAMALIN|ZYG11A|C10ORF67|PRX|NECA",
      "B1|GDF10|CLIC5|TEK|CAT|MDK|SH3GL3|MEX3A|CA4|LIN7A|PITX2|COL11A1|GRK5|FGF10|GPD1|SCUBE1|ETV4|JPH4|CLEC3B|DPP6|SIRPB1|ANGPTL1|MYOC|LDB2|SPOCK2|NPR1|ADM2|KLB|LGI3|ABCA8|UBE2C|GSTM5|RSPO1|ACADL|AOC3|KL|GPIHBP1|OTUD1|KRT4|PECAM1|SAPCD2|INKA2|CTHRC1|CAVIN2|B3GNT3|THBD|ARHGEF26|RS1|HSPA12B|WWC2|HMGB3|ADRB2|BTNL9|FAM189A2|KCNT2|TEDC2|FGD5|MCEMP1|SBSPON|CES",
      "1|S1PR1|SOSTDC1|ANGPT4|FOLR3|TOP2A|FCN3|CD36|KIF4A|MYBL2|MYZAP|ARRB1|THBS2|PTPRM|RAMP3|UBE2T|EPAS1|GRIA1|ALKAL2|CNTN6|CILP2|SASH1|ACVRL1|LRRN3|STRA6|CDC25C|ANKRD22|CCM2L|BIRC5|SPAG4|RASAL1|KCNA4|LRRC36|GKN2|DLGAP5|GINS2|EMCN|ASPA|SLC19A3|PEBP4|SALL4|PHACTR1|TRHDE|ERCC6L|PTPRH|CCDC141|SFTPC|ALDH18A1|RCC1|DEPDC1B|PPP1R14B|ZBTB16|CDO1|CD5L|ADRB1|CYP24",
      "A1|GJB2|CDC20|ARHGEF15|ABI3BP|TMEM88|IQGAP3|SLIT2|ROBO4|NUF2|PRKCE|TPX2|CYP4B1|CRTAC1|CTXND1|KIF20A|NMUR1|HSD17B6|GOLM1|HIGD1B|MAMDC2|FREM3|SYNJ2|USHBP1|DEPDC1|GPT2|SRPK1|HTR3C|IGSF10|FGR|CDCA8|EXO1|PSAT1|KIF2C|SPAAR|SULT1C4|SPP1|TGFBR3|CLDN18|TGM1|DAPK2|TK1|TENT5B|CYP1A2|SULT1A1|CAV2|PLA2G1B|MELK|PTPRB|AGBL1|PKNOX2|NHSL1|PDK4|FEZ1|FERMT1|DUOX1|SEM",
      "A3G|TFR2|TMEM100|WIF1|PLK1|STARD9|STIL|LTBP4|HJURP|PGM2L1|ATP10B|CCN4|HMMR|CPB2|RBP2|MYCT1|CLIC3|DPEP2|ANOS1|COL1A1|ANLN|SGO1|CDH5|KIF14|KIF17|AFF3|ADAMTS8|DACH1|ADCY8|CBLC|SCN4B|MFAP4|PRAM1|EEF1A2|XDH|CCNB1|ASPM|GPA33|KIF18B|SLC16A11|SEMA6A|GLIPR2|FO681492.1|CYYR1|HBA2|P2RY6|CORO2B|ANGPTL7|CCNE1|PPAT|CENPI|CENPA|PITX1|CLDN5|NEK2|MARCKSL1|GHR|CCNB2",
      "|AHNAK|PEAR1|LPL|FOXF1|CDC6|CGREF1|MAPK4|UHRF1|ADH1B|GINS1|EPHA10|BUB1|SEC14L6|ORC1|SPAG5|CBX7|ABCA12|PAICS|RRM2|MARCO|XAGE2|ERG|STX1A|EPHB2|OVCH1|BCHE|ADRA1A|ARHGAP31|E2F8|CST1|NOVA2|SOX7|BUB1B|PALMD|ADGRF4|EFNA3|VEPH1|CEP55|C14ORF132|CKAP2L|PLA2G4F|CENPF|SH3GL2|DENND3|PDLIM2|SPTBN2|RADIL|BMX|TROAP|GRIK4|FAM83D|ADAM12|WASF3|RAPGEF4|C13ORF46|PRKG2|",
      "SH2D3C|AURKA|CGNL1|HSPB8|RXFP1|LGR4|FAM110D|FRMD3|SEMA5A|IGSF9|CRYAB|LAMP3|ANO2|CHRM1|METTL7A|NCAPH|BMP8A|SLC5A9|SLIT3|PI16|PAFAH1B3|AATK|HBB|NXF3|PLEKHN1|STEAP1|B4GALNT4|SLC24A4|ARHGEF39|SLCO1A2|TNFRSF21|AQP4|ITGA8|SLC35F2|NDC80|MKI67|CCDC85A|STARD13|PALM2AKAP2|SLC2A1|FAT3|NEIL3|RASGRP4|CELSR3|KDELR3|CYBRD1|FHL2|SECISBP2L|SLC11A1|FGFBP2|TPPP3|AURK",
      "B|C1QTNF6|SLC14A1|ANKRD1|RMI2|SKA3|C1QTNF7|COL5A2|TOM1L2|ASF1B|FANCA|HSPB6|ZNF385B|MMP12|P3H4|ACACB|NCAPG|OCIAD2|MMP1|PHKA1|IHH|CFD|TSPAN7|SPTBN1|GAD1|GRHL3|SNX22|ACKR4|EZH2|XRCC2|PCDH15|RGS17|MMP13|MMRN2|BRIP1|NME1|TMPRSS4|TNR|CHEK1|VEGFD|KIF11|TACC1|SPC24|PTH1R|NOTCH4|CENPU|CDCA5|AMOTL1|SCN7A|HYAL1|CDKN3|CDCA3|GPR17|RECQL4|ZWINT|TNS1|HNF4G|CLEC14",
      "A|RUNX2|SEMA6D|NPNT|DES|ECRG4|ESAM|COL6A6|FOXM1|AGRP|KCNN4|RETN|LHFPL3|SYT15|CALCRL|MAD2L1|PCOLCE2|GTSE1|MYEOV|PPP1R14D|FUT2|VIPR1|CDH19|DNAJC22|SYT12|ITGA11|GCOM1|TNXB|AK1|NXPH3|LRP2BP|FGFR4|DLC1|HELLS|SPARCL1|CHAF1B|CAMP|CA9|COX4I2|PKMYT1|COL3A1|ONECUT2|CCNA2|TIE1|GIMAP8|PDZD2|FAP|CDC45|LRRK2|ADAMTSL4|ADARB1|LIMCH1|ANGPT1|TNS2|CDCA7\tCCNB1|KIF14|C",
      "DH19|CENPF|GTSE1|CCNA2|KIF20A|PRKCE|TPX2|DLGAP5|KIF11|RRM2|EXO1|BIRC5|FAM83A|PLK1|ASPM|ANLN|KIF4A|HJURP\t-\tCCNB1|KIF14|CENPF|CCNA2|GTSE1|CDH19|PRKCE|KIF20A|TPX2|DLGAP5|KIF11|EXO1|PLK1|FAM83A|MYBL2|BIRC5|HJURP|ASPM|RRM2|ANLN\tnone_linear\t0.25\tlambda.min\t8\t70\t25\t0.710398445092\t0.657434402332\t1029\t19.9449920026\t8|9|15|17|31|32|33|38|46|48|58|64|65|67|68",
      "|76|85|87|97|107|113|115|117|125|127|128|135|142|146|155|157|166|170|177|183|194|200|202|203|205|208|210|215|216|223|224|233|237|240|250|251|254|260|262|278|281|283|287|291|300|310|316|318|321|325|329|334|343|345|348\t75|38|47|36|16|106|2|53|132|86|42|75|128|116|122|118|40|26|64|130|6|102|136|125|31|8|13|13|104|111|72|97|59|111|125|120|84|22|44|24|2",
      "8|69|53|80|82|92|138|62|53|4|90|97|100|66|134|19|47|78|31|94|114|53|19|34|59|88|10|69|108|140\t64|38|28|26|40|94|2|42|104|54|20|76|132|84|136|120|70|12|10|134|18|102|140|126|50|32|34|36|100|106|112|96|82|56|110|124|46|6|58|14|60|52|48|74|118|98|138|68|90|44|78|114|92|116|80|62|24|86|88|108|130|22|4|8|66|72|30|16|122|128"
    ),
    paste0(
      "9\t4\t17\t17\t7\t7\tPYCR1|FABP4|FHL1|LIMS2|RTKN2|UPK3B|CAV1|ADRB2|EFNA4|SLC6A4|EMP2|SERTM1|SGCG|JAM2|STX11|PTPN21|FAM189A2|ACTN2|TNNC1|C10ORF67|KIF26B|PTPRQ|CD300LG|ST8SIA6|SPOCK2|INMT|RGCC|FAM107A|TCF21|PRX|ARHGAP6|COL10A1|GPRIN1|TAL1|FMO2|MMP11|STXBP6|PLAC9|EPAS1|CLIC5|FAM83A|NCKAP5|NECAB1|WWC2|RSPO1|UBE2C|SASH1|IQSEC3|SH3GL3|GRK5|JPH4|CRABP2|GPM6A|MCE",
      "MP1|GREM1|TEK|ACADL|KIF20A|CDC25C|IQGAP3|GYPE|PRKCE|ABCA8|WNT3A|SBSPON|RAMP2|EDNRB|EFCC1|ANGPT4|LDB2|GPD1|IGSF10|KANK3|PECAM1|MYOC|UBE2T|TK1|KRT4|GDF10|TOP2A|ETV4|RASAL1|GJB2|ARHGEF26|BTNL9|BIRC5|MEX3A|CLEC3B|NPR1|CCM2L|AOC3|CTHRC1|CBX7|MDK|THBD|ITLN2|CAVIN2|OTUD1|TGM1|SOSTDC1|TEDC2|ANGPTL1|C14ORF132|KIF4A|COL11A1|GPIHBP1|AGER|KL|CA4|LIN7A|TAMALIN|",
      "FGR|CRYAB|PITX2|CES1|SLC19A3|RASIP1|KCNT2|SAPCD2|ALKAL2|CTXND1|SCUBE1|TPPP3|SIRPB1|CNTN6|KIF18B|KLB|S1PR1|THBS2|DPEP2|ARHGEF15|HSPA12B|ACVRL1|CAT|NUF2|CDCA8|MGAT3|HJURP|PPP1R14B|FOLR3|GOLM1|MYZAP|CAVIN1|DLGAP5|CD36|PHACTR1|LRRC36|PSAT1|RS1|ARRB1|OVCH1|GRIA1|HMMR|GINS2|SYNJ2|USHBP1|SPAAR|ANKRD22|ANLN|CBLC|KCNA4|SRPK1|EXO1|INKA2|CDC20|ZBTB16|PDLIM2|P",
      "2RY6|PALM2AKAP2|ZYG11A|DUOX1|ANKRD1|ADRB1|LEPR|STRA6|FGD5|RRM2|METTL7A|DENND3|IGSF9|TPX2|KIF14|LTBP4|GPA33|FO681492.1|PAICS|CDC6|ADM2|SPAG4|AHNAK|SGO1|ALDH18A1|CENPF|HMGB3|SEMA6D|NMUR1|KIF2C|DEPDC1B|PGM2L1|DEPDC1|ERCC6L|CGNL1|SLC35F2|EMCN|MYBL2|CAV2|CENPA|SPAG5|SLIT2|PLK1|NME1|STARD13|CEP55|HSD17B6|TRHDE|SPP1|LGI3|TFR2|LMNB1|RAMP3|PRKG2|GSTM5|AFF3|",
      "B3GNT3|SH3GL2|PLA2G4F|FGFBP2|ASPM|SLC16A11|NHSL1|MYCT1|WASF3|MELK|IL3RA|ATP10B|TENT5B|CYP1A2|PTPRH|MKI67|SFTPC|ROBO4|CKAP2L|BUB1B|CLDN18|RCC1|HIGD1B|ARHGAP31|CRTAC1|FAM111B|XDH|GLIPR2|STIL|ERG|GPT2|TRIM58|TMEM88|PI16|BCHE|FREM3|NCAPH|ECRG4|ANOS1|CENPI|UHRF1|SECISBP2L|VEPH1|FHL2|NDC80|CDH5|TNFRSF21|CCN4|CCNB2|EZH2|SULT1A1|PTPRB|HSPB6|HNF4G|DAPK2|ASF",
      "1B|PPAT|PTTG1|CCDC141|LMO2|CCNB1|BMX|GFOD1|CORO2B|MAMDC2|GTSE1|FGF10|SEC14L6|ZFP69B|CILP2|GKN2|TNS1|GIMAP8|FERMT1|RETN|SEMA5A|PHKA1|KIF17|FCN3|CDO1|CLIC3|PTPN5|MARCO|ABI3BP|PLEKHN1|DES|PKNOX2|AMOTL1|PRAM1|CDKN3|ASPA|TROAP|GRIK4|CYYR1|EEF1A2|FEZ1|SEMA3G|PLA2G1B|DACH1|CENPU|EFNA3|ZWINT|KIF11|SKA3|COL5A2|SNX22|SCN4B|ABCA12|SLC2A1|PALMD|SPC24|MMRN2|TGF",
      "BR3|NCAPG|NOVA2|LRP2BP|AURKB|LRRN3|NEK2|ALDH2|PKMYT1|FOXF1|LIMCH1|SH2D3C|ANKRD29|DPP6|SESN1|ERO1A|CDC45|STARD9|FAT3|PIMREG|CLDN5|ANGPTL7|WIF1|FANCA|SEC14L3|HBB|STX1A|E2F8|HELLS|SLCO5A1|CD5L|EPHA10|HBA2|AGBL1|LGR4|COL1A1|CDCA3|TCEAL2|PGM5|CHRM1|TTK|GHR|PTGES|DLC1|NPNT|ORC1|CLEC14A|ARHGEF39|SLCO1A2|RECQL4|C1QTNF7|LPL|SEMA6A|KDELR3|CYP24A1|BUB1|ADAM8|",
      "PAQR5|STEAP1|CLSPN|MYO7A|ANO2|CD52|LAMP3|TACC1|CST1|MAPK4|CCNA2|RASGRP4|PEAR1|PAFAH1B3|CYP4B1|TMPRSS4|ESCO2|AARD|CYBRD1|RADIL|CALCRL|ADAMTSL4|FOXM1|OSCAR|CDCA5|LYPD1|SYT15|NXPH3|TMEM100|MFAP4|CCDC85A|SULT1C4|PDK4|ITGA8|ACACB|PCLAF|CHEK1|BRIP1|PDZD2|RMI2|SLIT3|ADAMTS8|GPBAR1|TSPAN7|HEG1|SLC46A2|LYVE1|FRMD3|CELSR3|AK1|ACSS3|NEIL3|KIF23|RBP2|ADGRF4|PC",
      "DH15|MARCKSL1|CCNE1|TIE1|CPB2|PPP1R14D|SLC5A9|TIMP1|SLC14A1|XRCC2|PDIA4|OCIAD2|ADRA1A|RHOJ|HSPB8|ADCY8|RXFP1|SLC7A5|STARD8|PEBP4|RAPGEF4|ADAM12|SPN|ANXA8L1|THSD1|VIPR1|NEBL|CYP27A1|PDE8B|AVPR2|GINS1|SALL4|TRPV2|GAS6|SPTBN1|TBX2|TNS2|CHRM2|GPM6B|AURKA|S1PR4|TFAP2A|KPNA2|PTPRM|REEP1|KNL1|MT1M|SLC24A4|RAMP1|ESAM|ESPL1|PITX1|MS4A7\tFAM83A|CCNB1|PTPRH|PL",
      "K1|KIF20A|CCNA2|PTPN5|KIF14|TFAP2A|DLGAP5|TRHDE|CENPF|SLC2A1|TPX2|KIF11|ABCA8|GTSE1|SH2D3C|CKAP2L|RRM2\t-\tFAM83A|CCNB1|PLK1|PTPRH|KIF20A|CCNA2|KIF14|PTPN5|TFAP2A|DLGAP5|TRHDE|CENPF|TPX2|SLC2A1|KIF11|SH2D3C|GTSE1|ABCA8|CKAP2L|ANLN\tnone_linear\t0.5\tlambda.1se\t9\t70\t25\t0.715545755237\t0.665931642778\t907\t6.0176406139\t2|5|12|13|14|16|20|22|25|28|35|45|50|53",
      "|63|82|94|95|98|102|105|109|111|129|133|136|141|150|153|154|156|158|169|171|172|173|174|179|189|192|195|199|212|213|214|219|225|236|238|265|266|270|274|284|289|292|295|297|301|304|305|307|311|319|320|323|327|331|338|339\t136|88|92|138|22|90|3|102|112|118|130|51|100|56|65|26|74|116|56|130|134|13|72|65|65|96|70|80|41|7|107|120|34|32|22|76|124|46|7|41|",
      "10|78|22|104|30|114|13|83|122|107|48|3|83|86|98|126|94|16|130|51|18|65|36|56|28|60|38|44|140|110\t134|78|90|138|24|84|4|92|102|118|130|42|120|74|64|36|72|114|22|136|132|10|68|28|86|112|48|88|56|8|116|104|66|34|14|38|122|76|6|30|12|58|26|98|50|110|2|100|106|108|62|52|96|80|82|128|94|16|126|70|18|54|20|40|46|32|44|60|140|124"
    ),
    paste0(
      "9\t5\t16\t16\t7\t7\tPYCR1|SLC6A4|FABP4|RTKN2|FHL1|FAM83A|MMP11|NCKAP5|RAMP2|LIMS2|GREM1|STXBP6|TCF21|CLEC3B|RGCC|SPOCK2|HSPA12B|SERTM1|FAM107A|ST8SIA6|EMP2|KIF26B|LIN7A|PTPN21|NECAB1|ACVRL1|UPK3B|COL10A1|PRX|JAM2|INMT|CD300LG|EDNRB|TAL1|KANK3|XDH|FAM189A2|EFNA4|TAMALIN|C10ORF67|B3GNT3|TEK|EPAS1|CRABP2|STX11|IQSEC3|CLIC5|ACTN2|PLAC9|CNTN6|SGCG|SIRPB1|GPRI",
      "N1|KCNT2|ARHGAP6|ADRB1|CTHRC1|CAV1|GRIA1|CA4|WNT3A|PECAM1|FMO2|SLIT2|KL|SASH1|MDK|ATP10B|ADRB2|GRK5|EFCC1|ITLN2|ACADL|GYPE|SEMA3G|COL11A1|PTPRH|AGER|ABCA8|IGSF10|AOC3|CLDN18|ANGPT4|RAMP3|EPHA10|S1PR1|TPPP3|LRRC36|JPH4|SLC19A3|SFXN1|DUOX1|ARHGEF15|LPL|PTPRQ|GJB2|RSPO1|NMUR1|SPAG4|LDB2|TNNC1|THBS2|ETV4|ADGRF4|CCM2L|SH2D3C|SBSPON|USHBP1|GPM6A|SOSTDC1|",
      "PRKCE|CST1|PITX1|LRRN3|PTPRB|LGI3|SH3GL3|RASAL1|ADM2|DACH1|ZYG11A|UBE2T|DPEP2|INKA2|PKNOX2|WWC2|SEC14L6|UBE2C|THBD|FCN3|WASF3|STRA6|CAT|ANGPTL1|KDELR3|ALKAL2|TEDC2|GDF10|CTXND1|RASIP1|ARHGEF26|EMCN|GKN2|FGR|TOP2A|SAPCD2|BTNL9|SLC2A1|TGM1|ARHGAP31|MYOC|ALDH18A1|AFF3|VEPH1|HTR3C|GPD1|IQGAP3|MEX3A|SFTPC|CDC25C|MGAT3|HIGD1B|CES1|FERMT1|TFR2|PHACTR1|NOV",
      "A2|TFAP2A|GPT2|RS1|GOLM1|CGNL1|SPN|CALCRL|ABI3BP|PITX2|WIF1|KIF20A|PGM2L1|KIF4A|CLEC1A|CDH5|FOLR3|ABCA12|CAVIN2|MYZAP|NPR1|RXFP1|TK1|CD36|PLA2G4F|RCC1|CYP24A1|KLB|ZBTB16|ROBO4|PALMD|SNX22|PRAM1|PSAT1|BCHE|RASGRP4|SCUBE1|DEPDC1|ANOS1|BIRC5|CDO1|SRPK1|CRYAB|FOXF1|EXO1|AK4|DLC1|GSTM5|NEK2|TENT5B|CLDN5|SLC14A1|CDC20|ERCC6L|CCDC85A|MYCT1|CORO2B|SEMA6A|S",
      "TIL|DLGAP5|PLEKHN1|HSD17B6|PRKG2|OTUD1|TMEM88|EFNA3|COL6A6|PAICS|HJURP|SLC16A11|CDCA8|SLC35F2|SPAAR|ESAM|KIF2C|MCEMP1|MYBL2|KANK2|SULT1C4|ADAMTS14|PCDH15|LTBP4|ARRB1|HMGB3|HBA2|SYNJ2|PLK1|KRT4|HMMR|SLC24A4|CCDC141|TUBB1|ECRG4|SECISBP2L|METTL7A|ANKRD22|DENND3|MELK|STEAP1|ERG|TNR|FAT3|PPP1R14B|FGD5|NUF2|CBX7|DAPK2|MFAP4|SYT12|FREM3|CA9|LAMP3|CHRM1|TN",
      "S2|P2RY6|CYYR1|HBB|GPIHBP1|C1QTNF6|MMP13|GRIK4|C14ORF132|PDK4|PDLIM2|ANLN|EEF1A2|CDC6|CILP2|GINS2|GPA33|BMX|GYPC|ANGPTL7|RRM2|CCNB2|CYP4B1|RALGPS2|TMEM177|SCN4B|ITPKA|BUB1B|TMPRSS4|PDE1C|SLIT3|GIMAP8|STARD9|PLA2G1B|FO681492.1|MAMDC2|RADIL|TPX2|DUOXA1|NHSL1|ADRA1A|COL1A1|PTTG1|PPAT|KCNA4|SH3GL2|ASPM|FUT2|IGSF9|KHDRBS2|NME1|PALM2AKAP2|MFNG|BMP8A|SGO1",
      "|CEP55|CLEC14A|SPP1|CBLC|SYNM|GLIPR2|LGR4|E2F8|CAV2|KIF14|ASPA|MARCKSL1|TACC1|CCNB1|TGFBR3|OCIAD2|VIPR1|FHL2|CASKIN2|SEC14L3|CCNE1|GHR|DEPDC1B|PPP1R14D|PODXL2|CENPF|TRHDE|KIF18B|CENPI|KCNN4|FGFBP2|TMEM184A|S1PR4|ORC1|LIFR|AQP4|CAB39L|CACNA2D2|COL5A2|ANGPT1|CHEK1|ID4|CPB2|FGF10|STARD13|STARD8|CLIC3|CD52|CDH3|IL11RA|CCN4|SPAG5|NCAPH|FEZ1|ALDH2|RGS17|",
      "ADAMTS8|GPC3|SMAD9|TMEM182|OVCH1|DPP6|BUB1|ADAMTSL3|P3H4|DNAJC22|CENPU|SLC46A2|ITGA8|C1QTNF7|TTK|ANKRD1|CD5L|HSPB6|TMEM100|PAFAH1B3|TNS1|RAPGEF4|ADAMTSL4|ACSS3|EPHX4|TMPRSS11E|NPNT|CGREF1|GINS1|CRTAC1|RBP2|PHKA1|DES|SULT1A1|COX4I2|PEBP4|CKAP2L|SKA3|PLEK2|AGBL1|PTPN5|PTH1R|SULF1|GPM6B|HSPB8|LRP2BP|GPR17|KIF11|MMP1|LEPR|SLCO1A2|TOM1L2|HNF4G|NDC80|ACA",
      "CB|RSPO2|ADCY8|STX1A|RHBDL1|PEAR1|LRRK2|LMO2|PDZD2|SEMA6D|AGTR1|TSPAN7|LRRC2|AK1|ZNF385B|LIMD1|HEG1|RECQL4|TIE1|RETN|ADGRD1|FAM83D|CHRM2|UHRF1|LYPD3|FHL5|KIF17|FANCA|CENPA|ZWINT|ARHGEF39|AMOTL1|SPC24|SLC5A9|MAD2L1|CCNA2|ITIH5|NOTCH4|SLC11A1|TRPV2|MS4A7|AATK|SLC50A1|HBA1|IL3RA|VEGFD|GRHL3|NEIL3|GUCY1A2|GTSE1|HROB|LIMCH1|SALL4|RMI2|TROAP|GATA2\tKIF14|",
      "CCNB1|GTSE1|CENPF|DLGAP5|KIF20A|FAM83A|DEPDC1|CCNA2|NEK2|ANLN|PLK1|SKA3|RRM2|LYPD3|SLC2A1|TPX2|KIF4A|CHEK1|TFAP2A\t-\tKIF14|CCNB1|GTSE1|CENPF|FAM83A|DLGAP5|KIF20A|DEPDC1|CCNA2|NEK2|ANLN|PLK1|SKA3|SLC2A1|LYPD3|RRM2|TPX2|CHEK1|KIF4A|TFAP2A\tnone_linear\t1.0\tlambda.1se\t1\t70\t25\t0.654761904762\t0.658928571429\t840\t1.3435778587\t19|42|47|51|59|60|66|70|79|80|88",
      "|89|108|114|116|118|124|126|130|143|144|147|162|163|165|167|175|180|181|184|185|191|193|196|201|206|207|211|217|228|230|231|242|246|252|255|263|264|267|271|276|279|280|282|286|290|294|296|302|312|315|322|324|328|333|336|342|344|351|352\t82|43|62|27|94|11|126|136|90|85|92|132|88|16|4|37|112|32|52|37|54|116|120|128|106|104|134|18|24|73|138|122|14|100|",
      "64|40|6|98|56|114|20|47|118|140|96|22|130|11|2|43|73|27|109|76|69|69|50|85|102|30|58|34|109|124|8|78|80|47|66|60\t80|35|70|18|104|4|126|136|94|88|98|128|84|20|8|44|96|40|58|32|38|112|116|134|110|92|130|14|42|74|138|118|16|100|62|26|6|90|60|108|52|47|120|140|102|28|124|12|2|35|72|24|114|76|67|67|54|86|122|30|50|22|106|132|10|78|82|47|64|56"
    ),
    paste0(
      "10\t1\t15\t15\t7\t7\tFHL1|SLC6A4|FABP4|COL10A1|PYCR1|RTKN2|SERTM1|LIMS2|FAM83A|KIF26B|MMP11|GREM1|STXBP6|CTHRC1|UPK3B|SIRPB1|IQSEC3|ITLN2|RAMP2|KRT4|CAV1|NECAB1|GPRIN1|FAM107A|ARHGEF26|PTPRQ|MGAT3|FAM189A2|KCNT2|B3GNT3|CRABP2|PLAC9|GPM6A|ST8SIA6|MDK|CD300LG|LIN7A|TCF21|RGCC|TAL1|FERMT1|CA4|EDNRB|ACTN2|CBX7|EMP2|PITX2|INMT|LGI3|NCKAP5|COL11A1|ETV4|TRHDE|P",
      "RX|SPOCK2|PTPN21|CLDN18|RSPO1|CCDC85A|TNNC1|THBS2|ACADL|GJB2|ATP10B|FMO2|ARHGAP6|EPHA10|SLC19A3|SPAG4|DUOX1|ABCA8|JPH4|GRIA1|GPD1|TAMALIN|KANK3|CLIC5|EFCC1|CNTN6|TEK|ANGPT4|ACVRL1|SOSTDC1|GOLM1|TGM1|CDC25C|ADM2|IQGAP3|CTXND1|SYNJ2|JAM2|AOC3|CYP24A1|XDH|BTNL9|EFNA4|ZYG11A|TPPP3|MEX3A|KIF20A|HSPA12B|CST1|WNT3A|IGSF10|SGCG|SLIT2|SCUBE1|CA9|ABCA12|LRRN",
      "3|C10ORF67|GKN2|COL5A2|MYOC|PLA2G4F|CCM2L|STX11|SFTPC|FHL2|STRA6|GYPE|CAT|PGM2L1|COL1A1|PTPRH|AGER|VEPH1|SBSPON|CILP2|TEDC2|SFXN1|RASAL1|MYZAP|GRK5|HMGB3|SH3GL3|ALKAL2|LRRC36|ZBTB16|CLEC3B|EPAS1|SEC14L6|NMUR1|C1QTNF6|ADRB2|CHRM1|ANGPTL1|KIF4A|EXO1|SEMA3G|BIRC5|KCNA4|PODNL1|KL|PECAM1|FCN3|ADRB1|ARHGEF15|RAMP3|FGD5|AFF3|PNPLA6|UBE2C|RS1|ANKRD22|DPEP2",
      "|FGR|TOP2A|CCN4|ANKRD1|VIPR1|KDELR3|FOLR3|GDF10|PHACTR1|SAPCD2|SASH1|OTUD1|MYBL2|CAVIN2|PEBP4|SLC35F2|SRPK1|PSAT1|DLGAP5|RASIP1|PRKG2|SPP1|ERCC6L|DACH1|COL5A1|WWC2|CENPI|MCEMP1|FREM3|CES1|CD36|VCAN|TK1|USHBP1|PTPRB|UBE2T|PLPP4|HJURP|NPR1|FAP|ECRG4|S1PR1|SALL4|PRKCE|NOVA2|FO681492.1|LDB2|ALDH18A1|SH2D3C|AARD|DEPDC1|AQP4|TGFBR3|SPN|TMPRSS4|ADAM12|ALD",
      "H2|INKA2|GALNT14|P2RY6|ROBO4|P3H4|PAICS|SCN4B|ANLN|CENPU|ABI3BP|C14ORF132|SLCO1A2|WASF3|PITX1|ASPA|SECISBP2L|THBD|RRM2|HIGD1B|CCNE1|IHH|METTL7A|STIL|ARHGAP31|CPB2|PPP1R14D|GRIK4|PLA2G1B|RXFP1|GLIPR2|TFAP2A|SYT12|SGO1|MELK|ITGA11|PRAM1|KIF18B|NCAPH|ESAM|TNFRSF21|SNX22|HMMR|CHRDL1|MAMDC2|AMOTL1|TACC1|PDLIM2|PCDH15|SESN1|PLK1|TENT5B|CYP1A2|GSTM5|CDH5|",
      "ADAMTS14|ACACB|GPIHBP1|SULF1|MMP1|RADIL|DEPDC1B|CD5L|CAV2|REEP1|LPL|DUOXA1|NUF2|TPX2|FUT2|PPP1R14B|CCNB1|CYP4B1|EEF1A2|ADGRF4|KIF2C|PLEKHN1|AGBL1|KLB|CRTAC1|RASGRP4|MFAP4|HTR3A|EMCN|SCAI|SLC2A1|OCIAD2|HSD17B6|P4HA3|FGF10|TMEM100|NEK2|CDCA8|LAMP3|BCHE|TPBG|CCDC141|WIF1|ADAMTS8|ITPKA|DENND3|PPAT|RALGPS2|ADH1B|GINS2|CDC20|PKNOX2|F11|SPAAR|EPYC|GAD1|KI",
      "F14|OVCH1|MARCKSL1|STARD9|CDO1|C13ORF46|CDC6|NHSL1|CENPA|SPAG5|NDC80|GTSE1|CKAP2L|SPC24|ADCY8|CEP55|CACNA2D2|CAB39L|CLEC1A|DAPK2|RSPO2|BMP8A|ANOS1|EFNA3|ANGPTL7|ADRA1A|CALCRL|TNR|TNS2|ASPM|SPRED3|BUB1B|PTTG1|MARCO|SH3GL2|TFR2|VEGFD|CCNB2|ADAMTS12|TSPAN7|PALM2AKAP2|GINS1|ZNF385B|DNAJC12|SEMA6A|LYPD1|MMP13|STEAP1|FEZ1|COL3A1|SLC16A11|GPA33|SKA3|LHFPL",
      "3|SLC11A1|PLEK2|MXRA5|LRP2BP|ARRB1|HNF4G|P3H2|EGLN3|CRYAB|LRRC15|LOXL1|CENPF|DES|CHEK1|GPT2|THSD1|FOXF1|CGNL1|SSTR1|AK4|PDK4|CCNA2|RGS17|TUBB1|SLC14A1|TIMP1|TMEM88|C1QTNF7|TRIM71|SOX4|CDKN3|RMI2|RETN|EPHX4|ASF1B|NCAPG|KCNAB1|ANGPT1|CA2|PI16|TROAP|DNAJC22|CLIC3|SLC24A4|OSCAR|E2F8|EPN3|SHCBP1|CLDN5|MB|HROB|LRRK2|MYCT1|NRG1|PIMREG|TRPV2|KIF17|COL6A6|R",
      "NF182|SLIT3|CD52|TMPRSS11E|SMAD6|PKMYT1|SULT1C4|ORC1|HHIP|ACE|UHRF1|SOX7|ODAM|CASKIN2|HS6ST2|LRRC2|SPTBN1|EZH2|DPP6|HYAL1|NME1|RECQL4|TOM1L2|HBA2|AHNAK|PEAR1|SLC5A9|CYYR1|CLEC14A|CGREF1|GHR|CORO2B|RCC1|TBX15|SEC14L3|HSPB8|GATA6|GALNT7|TMEM184A|TNFRSF18|TTK|NETO1|LGR4|MYRF|LTBP4|PRKCQ|ANO2|NXF3|RAPGEF4|NEBL|MAD2L1|AADAC|CERCAM|GCOM1|FAT3\tGTSE1|KIF14",
      "|CCNB1|SKA3|FAM83A|ANLN|CCNA2|EXO1|PIMREG|CENPF|PLK1|CHEK1|ERCC6L|TPX2|KIF20A|DLGAP5|DEPDC1|RRM2|SLC2A1|CDC25C\tGTSE1|KIF14|CCNB1|SKA3|FAM83A|EXO1\tGTSE1|KIF14|CCNB1|FAM83A|SKA3|CCNA2|ANLN|EXO1|CENPF|PIMREG|PLK1|CHEK1|TPX2|ERCC6L|DLGAP5|KIF20A|DEPDC1|SLC2A1|RRM2|C1QTNF6\tnone_linear\t0.75\tlambda.min\t10\t71\t26\t0.691570881226\t0.72653256705\t1044\t13.2784389",
      "3\t5|7|18|21|22|23|31|42|44|45|49|51|52|54|61|64|66|70|75|79|80|85|88|90|102|108|109|110|112|116|125|128|131|156|163|167|170|174|180|186|187|197|203|209|213|216|218|221|223|224|225|227|268|269|275|282|287|291|295|296|298|299|301|311|323|325|330|331|336|339|348\t92|140|142|2|106|58|20|52|89|60|10|28|32|15|68|64|118|130|104|97|83|42|120|32|133|86|20|10",
      "9|80|6|122|12|8|116|124|102|52|128|20|38|89|44|46|126|114|70|138|76|74|94|25|25|112|4|15|72|66|36|100|83|40|32|133|48|62|52|97|56|78|109|136\t104|96|142|38|54|84|60|8|48|32|18|10|46|70|66|62|124|76|122|128|108|30|80|14|138|112|28|72|110|16|116|24|44|130|98|118|82|100|20|36|140|42|26|132|92|52|136|114|134|102|4|12|68|58|56|78|64|74|90|106|2|22|120|6|",
      "34|50|88|40|86|126|94"
    ),
    paste0(
      "10\t2\t14\t14\t8\t8\tFABP4|PYCR1|SLC6A4|UPK3B|FHL1|AGER|RTKN2|STX11|SGCG|SERTM1|LIMS2|EMP2|COL10A1|TNNC1|MMP11|JAM2|RGCC|ITLN2|GPM6A|FAM83A|GREM1|NCKAP5|CD300LG|ST8SIA6|PTPN21|TCF21|KIF26B|STXBP6|CAV1|INMT|FAM107A|SPOCK2|TAL1|EFNA4|ACTN2|PRX|PTPRQ|KANK3|SOSTDC1|SH3GL3|GRK5|CLIC5|CRABP2|EPAS1|ADRB2|FMO2|PECAM1|FAM189A2|NECAB1|TEK|GPRIN1|CA4|GYPE|ARHGAP6|I",
      "QSEC3|EDNRB|PLAC9|RAMP2|WWC2|LGI3|KL|SASH1|MDK|C10ORF67|WNT3A|COL11A1|CLEC3B|ACADL|MYOC|MEX3A|CAVIN2|GRIA1|THBD|ETV4|EFCC1|KCNT2|HSPA12B|GDF10|LDB2|GPD1|JPH4|CTHRC1|FGR|MYZAP|KLB|NPR1|CNTN6|RASIP1|RS1|RSPO1|SIRPB1|KRT4|RASAL1|ARHGEF26|LIN7A|ACVRL1|GKN2|S1PR1|SCUBE1|CCM2L|GPIHBP1|TAMALIN|SLC19A3|GJB2|TEDC2|ANKRD22|AOC3|CES1|ABCA8|THBS2|CAT|CTXND1|SF",
      "TPC|MCEMP1|FCN3|EEF1A2|BTNL9|ANGPT4|ZYG11A|DPEP2|UBE2C|INKA2|TGM1|SBSPON|LRRC36|ALKAL2|WIF1|FGFBP2|PRKCE|STRA6|OTUD1|CD36|IGSF10|MGAT3|SAPCD2|NMUR1|ANGPTL1|SPAAR|SPAG4|CLDN18|ALDH18A1|TOP2A|ARHGEF15|IGSF9|PHACTR1|PTPRH|GOLM1|PEBP4|UBE2T|ADM2|B3GNT3|CILP2|PSAT1|ADRB1|DUOX1|KIF4A|RCC1|PTPRB|SPP1|USHBP1|ARRB1|PITX2|TRIM58|CDC25C|TFR2|GSTM5|IQGAP3|FOLR",
      "3|MYBL2|SH3GL2|SULT1A1|CDO1|GPT2|P2RY6|HBA2|KCNA4|RAMP3|FGF10|NHSL1|MAPK4|PLA2G1B|KIF20A|PLA2G4F|METTL7A|ZBTB16|EMCN|PGM2L1|AGBL1|CPB2|HIGD1B|HSD17B6|FREM3|TMEM88|SLIT2|BIRC5|PKNOX2|DACH1|DENND3|SEMA3G|GINS2|PPP1R14B|ATP10B|FHL2|GPA33|CYP4B1|SYNJ2|NUF2|SALL4|TK1|HMGB3|SEC14L6|ASPA|ERCC6L|PDLIM2|CCDC141|LRRN3|SEMA6D|DPP6|CDH5|CD5L|EXO1|PALM2AKAP2|SL",
      "CO1A2|ARHGAP31|CDCA8|XDH|KIF18B|SRPK1|FO681492.1|SLC16A11|ROBO4|HBB|BMP8A|TMEM100|DLGAP5|CDC20|CCN4|LPL|RXFP1|VEPH1|COL1A1|CAV2|BMX|CRTAC1|PRKG2|TENT5B|OVCH1|ABI3BP|CENPF|CLIC3|KIF2C|SH2D3C|TPX2|FGD5|AFF3|BCHE|CORO2B|CGNL1|LGR4|HJURP|SLC24A4|PLK1|ERG|KIF14|SECISBP2L|FEZ1|CRYAB|SGO1|FOXF1|CLDN5|DEPDC1B|DEPDC1|ANLN|LTBP4|STIL|AQP4|CDC6|MAMDC2|KIF17|P",
      "ITX1|SEMA6A|ADRA1A|GFOD1|SYT12|GRIK4|EFNA3|FERMT1|ANGPTL7|RBP2|CYP24A1|HMMR|TMPRSS4|WASF3|FAT3|CHRM1|GIMAP8|ABCA12|MYCT1|DAPK2|PHKA1|MELK|TRHDE|PDK4|C14ORF132|PALMD|SNX22|PTPRM|CBX7|LAMP3|ADAMTS8|CST1|ANOS1|AGTR1|CENPI|COL5A2|ANKRD1|GLIPR2|TPPP3|ASPM|NPNT|CYYR1|PAICS|PLEKHN1|SLC2A1|NOVA2|SULT1C4|EPHA10|STARD13|ADH1B|SPAG5|NME1|CENPA|BUB1B|RRM2|ARHG",
      "EF39|MARCKSL1|CGREF1|ADCY8|SCN4B|SLC35F2|CBLC|TNS1|TGFBR3|SLC46A2|SLC39A8|CLEC14A|SPTBN1|PRAM1|PPAT|CEP55|NCAPH|STX1A|RASGRP4|DLC1|GHR|LIMCH1|PCDH15|CYP27A1|SLC14A1|UHRF1|AATK|CCDC85A|MMRN2|COL6A6|TACC1|E2F8|ORC1|ADAM12|FGFR4|NEK2|MKI67|IL3RA|ANO2|HELLS|ACKR4|KDELR3|STEAP1|LYPD1|RAPGEF4|PI16|SLC5A9|HBA1|TFAP2A|CDCA7|STARD9|MARCO|ASF1B|TROAP|SLIT3|T",
      "SPAN7|VEGFD|EPHB2|KIF11|CYBRD1|RGS17|CCNB2|ADGRF4|EZH2|CHRM2|CKAP2L|S1PR4|ADAM8|GTSE1|XAGE2|ITGA11|C1QTNF6|HNF4G|CFD|CELSR3|CALCRL|AHNAK|CAVIN1|FANCA|PPP1R14D|HSPB6|OCIAD2|TUBB1|TMEM184A|ZNF385B|CCNB1|PDZD2|CD52|LEPR|AMOTL1|PTH1R|SFTPD|TNFRSF21|HHIP|RADIL|PAFAH1B3|DNAJC22|CAMP|ADAMTSL4|ALDH2|MFAP4|PEAR1|XRCC2|DUOXA1|PTTG1|ECRG4|NDC80|ESAM|FRMD3|SYT",
      "15|PDIA4|C1QTNF7|HSPB8|AK1|ADAMTS14|VIPR1|SPN|C13ORF46|CENPU|CHAF1B|HYAL1|LMO2|GYPC|ANKRD29|STARD8|RMI2|DES|TNR|TRPM8|TRIM71|SPC24|LRP2BP|RECQL4|OSCAR|B4GALNT4|GPM6B|BUB1|AARD|AURKB|GINS1|ZFP69B|ACACB|COL5A1|P3H4|HEG1|TCEAL2|SPTBN2|SEMA5A|LRRK2|FRMD5|TTK|ZWINT|RETN|TNS2|FGF2|FAM83D|FAM189A1|COL3A1|BRIP1|ERO1A|COX4I2|CCNE1|NEIL3|MMP13|GPX3|MASP1\tTFA",
      "P2A|FAM83A|CCNB1|PRKCE|KIF14|TRHDE|KIF20A|GTSE1|PLK1|HSPB8|TPX2|SLC2A1|DLGAP5|CENPF|RRM2|SH2D3C|DEPDC1|HJURP|GIMAP8|METTL7A\t-\tFAM83A|TFAP2A|CCNB1|TRHDE|PRKCE|KIF14|KIF20A|GTSE1|TPX2|PLK1|HSPB8|SLC2A1|DLGAP5|CENPF|DEPDC1|RRM2|HJURP|C1QTNF6|ANLN|SH2D3C\tnone_linear\t1.0\tlambda.min\t10\t71\t26\t0.669256381798\t0.65371809101\t901\t16.7473854402\t10|30|32|35|37|3",
      "9|50|56|58|59|60|81|94|103|105|113|114|115|117|118|133|140|142|143|148|155|158|159|161|173|175|181|184|191|195|207|208|210|222|226|231|236|239|242|246|248|252|253|255|258|260|263|283|288|289|302|305|310|315|319|320|324|332|333|335|342|345|347|349|350|351\t120|115|96|140|2|46|92|17|35|94|9|28|66|80|136|9|14|90|138|42|62|106|17|42|54|108|126|59|118|76",
      "|130|35|72|128|12|4|20|59|30|52|50|83|132|122|142|124|104|70|32|74|88|134|42|83|98|112|26|110|38|56|48|115|86|6|24|78|101|22|68|101|64\t132|86|126|138|56|72|116|8|40|140|20|80|134|92|142|14|46|98|136|26|122|110|24|2|28|114|78|70|104|18|84|42|76|94|38|4|16|62|6|44|60|108|120|90|130|100|64|96|50|58|112|82|10|102|74|118|12|124|66|34|36|106|88|52|54|48|",
      "128|30|32|68|22"
    ),
    paste0(
      "10\t3\t18\t18\t7\t7\tFABP4|COL10A1|PYCR1|FHL1|CES1|RTKN2|FMO2|EMP2|LIMS2|RGCC|SLC6A4|SERTM1|GREM1|MCEMP1|KIF26B|FAM83A|IQSEC3|TCF21|UPK3B|PTPN21|ARHGAP6|TNNC1|WWC2|PLAC9|JAM2|NECAB1|PTPRQ|SGCG|MMP11|CRABP2|GPIHBP1|PRX|GPD1|CAV1|INMT|TAL1|EFNA4|ST8SIA6|RAMP2|C10ORF67|ACTN2|GPRIN1|PITX2|AOC3|CAT|ADRB2|MEX3A|GYPE|ANGPTL1|ITLN2|STXBP6|COL11A1|NCKAP5|LIN7A|UB",
      "E2C|STX11|KANK3|EDNRB|ANGPT4|EFCC1|CD300LG|AGER|SPOCK2|SASH1|CTHRC1|PSAT1|UBE2T|EPAS1|JPH4|THBS2|PNPLA6|GRK5|NPR1|FAM189A2|GPA33|CLEC3B|WNT3A|ETV4|TEK|LDB2|SIRPB1|OTUD1|FOLR3|SBSPON|INKA2|SFXN1|ADM2|MDK|TOP2A|MGAT3|FAM107A|MYOC|CD36|LTBP4|ARHGEF26|PECAM1|THBD|GDF10|ABCA8|SAPCD2|BIRC5|NUF2|GINS2|CA4|TEDC2|KL|TAMALIN|SH3GL3|CDC25C|RSPO1|IQGAP3|SPP1|H",
      "SPA12B|GPM6A|KCNT2|RASIP1|KIF20A|DLGAP5|ALKAL2|OVCH1|MYZAP|PPAT|GRIA1|CRYAB|RETN|CAVIN2|KIF4A|S1PR1|FEZ1|ACADL|KLB|SLC19A3|ACVRL1|CLDN18|ARHGEF15|SULT1A1|CCM2L|PRAM1|CLIC5|FRMD3|CNTN6|CILP2|EXO1|BTNL9|DEPDC1B|TENT5B|ZYG11A|P2RY6|CTXND1|NMUR1|RASAL1|STRA6|TPX2|RS1|PPP1R14B|TK1|SEMA6A|PRKCE|SCUBE1|DEPDC1|ZBTB16|LRRC36|C14ORF132|CDC20|RCC1|SLC51B|MYBL",
      "2|PGM2L1|FCN3|CDCA8|HMGB3|CDC6|HIGD1B|RAMP3|GSTM5|PHACTR1|LGI3|DAPK2|FGD5|KIF18B|USHBP1|PAICS|PLK1|CBLC|AHNAK|ERG|HMMR|SFTPC|HJURP|PDE5A|B3GNT3|DPEP2|IGSF10|SPAAR|HSD17B6|SH3GL2|PDLIM2|CYP4B1|RECQL4|LEPR|ERCC6L|KIF14|MELK|TGM1|STARD13|HBB|SLC5A9|PALMD|NHSL1|CKAP2L|FGR|XDH|AGRP|ASPM|SOSTDC1|BCHE|STARD9|SLIT2|CCNB1|CCDC141|DUOX1|KCNA4|KIF2C|SPAG4|SRP",
      "K1|ALDH18A1|SEMA3G|UHRF1|PKNOX2|PRKG2|GPT2|CDH5|BUB1|ANOS1|HBA2|IGSF9|RBP4|KRT4|RADIL|BUB1B|CYBRD1|PTPRB|ABCA12|CELSR3|GINS1|SPAG5|ADCY8|LPL|GLIPR2|CENPA|FXYD6|SLC16A11|EMCN|LRRN3|CGNL1|RBP2|PTPRH|PEBP4|CEP55|MARCO|ANGPTL7|GHR|CLDN5|TRHDE|ADAMTSL4|CCNB2|CCN4|DPP6|STIL|CORO2B|NEK2|NME1|CENPI|FUT9|CENPF|TFR2|ROBO4|ADRB1|EZH2|CHRM1|SEMA5A|GOLM1|ARRB1|",
      "CDO1|ARHGEF39|WASF3|ANKRD22|TGFBR3|MAMDC2|C1QTNF7|RRM2|ARHGAP31|LYVE1|FERMT1|ADAM12|SULT1C4|SGO1|FO681492.1|SECISBP2L|SLC24A4|ANKRD1|GKN2|FREM3|ZWINT|DACH1|ORC1|TSPAN7|TROAP|CYP24A1|CENPU|FAM83D|CST1|PAFAH1B3|DENND3|SLC35F2|CDH19|ANLN|NCAPH|AURKA|AMOTL1|TMEM100|PTPN5|TMEM177|NEIL3|HYAL1|NDC80|AGBL1|CAV2|RASGRP4|SYNJ2|SPN|CLIC3|E2F8|CBX7|MKI67|ABI3B",
      "P|XRCC2|PLA2G1B|ITGA8|TMEM88|MYCT1|SLCO1A2|SPC24|FGF10|KIF17|MYO7B|DLC1|AURKB|CFD|CD5L|RXFP1|SCN4B|EFNA3|BRIP1|CALCRL|FGFBP2|MT1M|METTL7A|EPHA10|TACC1|SEMA6D|CHEK1|ATP10B|SEC14L6|ASF1B|ADH1B|BMX|ASPA|GJB2|NHS|STX1A|FANCA|TNS1|NOVA2|CAVIN1|FAM111B|CDCA7|IL3RA|CDKN3|MMP13|COL1A1|RAPGEF4|FOXF1|FRMD5|PLEKHN1|GPBAR1|AATK|CYYR1|XAGE2|MAD2L1|GPR17|LRP2BP|",
      "MMRN2|AFF3|CDC45|NCAPG|PGM5|PALM2AKAP2|CCNA2|COL5A2|ADAMTS14|SKA3|BMP8A|MCM10|TPPP3|ANKRD29|GRIK4|SNX22|CDCA5|SLIT3|VEPH1|DES|PEAR1|HNF4G|OVCH2|HSPB8|CLEC14A|CPB2|PDK4|SLC2A1|SH2D3C|STEAP1|KIF11|LOXHD1|CA9|MMP12|PDIA4|HBA1|GLDN|WIF1|ADRA1A|PI16|TBX2|HSPB6|TOM1L2|OCIAD2|AQP4|MASP1|CD52|FHL2|CAMP|HEG1|NPNT|OLR1|PLA2G4F|MTARC2|C13ORF46|CRTAC1|CHRM2|DE",
      "NND2A|CDT1|PBK|FAT3|NDST1|AGMAT|ACKR4|ANO2|COL6A6|MFAP4|LMO2|ADAMTS8|ITGA11|PTTG1|PTPRM|FOXM1|GTSE1|KDELR3|LAMP3|PKMYT1|B4GALNT4|CLSPN|TINCR|RMI2|TUBB1|GCOM1|POLQ|PITX1|TFAP2A|NEBL|LGR4|HELLS|FAP|NXPH3|PHKA1|NETO1|CDCA2|KIF23|ALPK2|GIMAP8|RHOJ|SALL4|COX4I2|TMPRSS4|SYNPO|ESCO2|TTK|TIE1|ADGRF4|CDCA3|L1TD1\tCCNB1|KIF14|PLK1|CDKN3|UBE2T|TRHDE|CCNA2|DLGA",
      "P5|KIF20A|GTSE1|HJURP|FAM83A|CBX7|CENPF|SH2D3C|PRKCE|TPX2|SLIT3|KIF4A|NEK2\t-\tKIF14|CCNB1|PLK1|CDKN3|CCNA2|UBE2T|TRHDE|DLGAP5|GTSE1|KIF20A|FAM83A|HJURP|CENPF|CBX7|TPX2|SH2D3C|CEP55|NUF2|PRKCE|KIF11\tnone_linear\t0.25\tlambda.min\t12\t70\t25\t0.654545454545\t0.637878787879\t990\t18.9900658275\t1|8|9|12|13|19|25|28|33|38|40|43|48|53|65|68|72|73|74|77|82|83|86|89",
      "|104|121|135|146|153|157|160|162|166|179|182|183|188|189|192|193|200|205|217|220|228|229|230|232|234|235|238|244|251|254|262|266|267|274|276|280|292|300|306|309|313|318|326|338|343|346\t122|62|36|88|138|74|95|112|4|38|102|44|72|55|118|106|88|95|128|8|22|24|132|114|30|6|16|92|41|60|32|110|83|47|28|108|88|10|41|13|70|26|47|136|99|126|18|130|104|116|12",
      "0|13|77|83|55|51|2|77|68|99|124|80|66|64|134|20|51|140|58|34\t122|60|34|92|126|70|82|106|8|58|114|54|46|88|66|130|118|72|132|18|24|30|140|86|12|6|48|96|40|112|42|76|98|84|22|100|90|36|10|62|56|16|28|138|64|134|78|128|104|52|74|20|80|116|94|68|2|110|38|108|124|102|50|32|120|4|26|136|14|44"
    ),
    paste0(
      "10\t4\t19\t19\t8\t8\tPYCR1|KLB|TAL1|FHL1|FABP4|EFNA4|SLC6A4|AGER|RTKN2|UPK3B|CD300LG|TCF21|INMT|MMP11|SERTM1|KL|FAM83A|JAM2|GREM1|CAV1|EMP2|CLEC3B|LIMS2|ST8SIA6|TFR2|ACTN2|PTPN21|RSPO1|ARHGAP6|RAMP2|GYPE|PLAC9|EMCN|CRABP2|KANK3|ITLN2|GRK5|COL10A1|EFCC1|NCKAP5|USHBP1|WWC2|TNNC1|PTPRQ|EDNRB|CLIC5|NECAB1|BTNL9|IGSF10|ARHGEF15|C10ORF67|LDB2|CA4|STXBP6|FMO2|H",
      "SD17B6|SFXN1|KIF26B|SPAAR|SGCG|SASH1|COL11A1|RGCC|WNT3A|GPRIN1|FAM107A|HSPA12B|TEK|GDF10|ARHGEF26|GPM6A|ADRB2|LGI3|NPR1|GRIA1|PHACTR1|SOSTDC1|ACADL|AOC3|ABCA8|SPOCK2|STRA6|ALKAL2|NMUR1|MYOC|CAT|PRX|PECAM1|UBE2C|PKNOX2|BMPER|FAM189A2|KRT4|RASAL1|CCM2L|KCNT2|GJB2|ANGPTL1|LRRC36|MYCT1|ACVRL1|PRKCE|GKN2|EPAS1|LIN7A|S1PR1|TEDC2|RS1|PITX1|STX11|TOP2A|ASP",
      "A|JPH4|SFTPC|SLC16A11|SAPCD2|TGM1|FOXF1|RASIP1|THBD|NHSL1|CNTN6|SCUBE1|MYBL2|HTR3C|HIGD1B|CCDC141|SH3GL3|CYYR1|ERG|ROBO4|SLIT2|MEX3A|FCN3|SBSPON|CYP1A2|CTHRC1|MYZAP|UBE2T|SLC19A3|MDK|ETV4|CTXND1|ANGPT4|RAMP3|TMEM100|INKA2|ADM2|CYP24A1|AFF3|DACH1|SYNM|IQSEC3|STIL|CAVIN2|PGM2L1|PRKG2|KIF20A|ADRB1|PDE8B|CDC25C|GPIHBP1|TAMALIN|GPD1|CD36|CDH5|NUF2|MCEMP",
      "1|ALDH18A1|TK1|SULT1A1|CDCA8|IL11RA|CLDN18|RRM2|SGO1|CDC20|E2F8|CGNL1|FO681492.1|LHFPL6|SLC39A8|SPP1|RHOJ|PLK1|HSPB6|PALM2AKAP2|PAFAH1B3|BIRC5|IQGAP3|GOLM1|RCC1|ZYG11A|ADRA1A|PEAR1|B3GNT3|THBS2|SLC2A1|HMMR|ORC1|GIMAP8|ANGPTL7|VEPH1|PEBP4|WIF1|LAMP3|KIF4A|SPAG4|TMEM88|TENT5B|CYP4B1|FREM3|SIRPB1|WASF3|LEPR|SULT1C4|EFNA3|CRYAB|AK1|DUOX1|CES1|CLDN5|MAM",
      "DC2|BUB1B|DLGAP5|DEPDC1|LPL|ABI3BP|ATP10B|PLA2G4F|GPT2|GSTM5|MGAT3|ZBTB16|KCNA4|PITX2|GINS2|NOVA2|BCHE|ADGRF4|PTH1R|EEF1A2|ADH1B|HJURP|ERCC6L|TPX2|STARD13|ARHGAP31|DEPDC1B|FANCA|PTPRB|KANK2|MS4A15|LRRN3|NPNT|SEMA6D|GPM6B|MELK|KIF2C|ADAMTSL3|CENPA|AVPR2|C1QTNF2|HEG1|EXO1|CDC6|BMX|CLEC14A|CCNB2|GRIK4|ZNF385B|SEMA6A|GPA33|CPB2|SRPK1|RBP2|DPP6|CBLC|ANK",
      "RD22|ANLN|SEMA3G|NCAPH|SLIT3|CAV2|ASPM|PALMD|PPP1R14B|PODXL2|PCDH15|PLA2G1B|CST1|EZH2|UHRF1|TIE1|KIF11|KIF14|PTTG1|PTPRH|SH2D3C|STEAP1|KIF18B|DPEP2|XDH|AGBL1|SYT15|GHR|SPARCL1|ANOS1|FOLR3|CENPF|SCN4B|PDZD2|SPAG5|HMGB3|CCNB1|NEK2|OTUD1|CEP55|COX4I2|TGFBR3|GUCY1A2|ASF1B|PDE5A|SYNJ2|CDO1|DAPK2|THSD1|DES|TSPAN7|NME1|TRIM71|LRP2BP|RXFP1|SNX25|TFAP2A|CRT",
      "AC1|STARD9|CENPI|C14ORF132|EPHA10|VEGFD|TBX2|METTL7A|PSAT1|CILP2|TTK|PDK4|LMO2|ESAM|PKHD1L1|MKI67|GRHL3|SLC14A1|RAPGEF4|LIMCH1|CLIC3|TMPRSS4|FGR|DLC1|TPPP3|DNAJC22|FERMT1|FEZ1|AQP4|AURKB|ADAMTS8|COL6A6|DENND3|SKA3|PDLIM2|F11|CHAF1B|HSPB8|RASGRF1|ANKRD1|P2RY6|SH3GL2|LTBP4|CGREF1|CORO2B|ANO2|MMP12|STX1A|TBX4|SEC14L6|TACC1|CALCRL|MASP1|PREX2|AMOTL1|SP",
      "TBN1|CCN4|CCNE1|SECISBP2L|NDC80|FGF10|ACOXL|TROAP|ATP1B2|CAVIN1|ARRB1|PCDH9|KCNN4|TOM1L2|POLQ|ADCY8|C1QTNF7|CDCA3|CCNA2|TCEAL2|AURKA|MTARC2|CHRM1|ARHGEF39|ITGA8|SLC46A2|PLEKHN1|ABCA3|FGFBP2|PLEKHH2|ABCA12|RXRG|CELSR3|GLIPR2|FAM111B|PKMYT1|VIPR1|SLC35F2|ANGPT1|GTSE1|KIF17|OVCH1|SHCBP1|IGSF9|MMP13|MMRN2|KIF23|PAICS|KDELR3|BRIP1|PTPN5|SNX22|TNS2|COL1A",
      "1|PYGM|IL3RA|CCDC85A|F8|STARD8|SLC24A4|CKAP2L|TNS1|HNF4G|HELLS|CHEK1|ZWINT|FRMD3|NEIL3|MCM4|WFS1|F10|SYT12|CHRM2|CA9|FGD5|FAM83D|SFTPA1|HPSE2|LGI4|RMI2|TNFRSF21|COLEC10|CACNA2D2|FHL5|AHNAK|ADAM12|HBA2|MFAP4|KNL1|COL5A2|MARCO|ERO1A|PPP1R14D|GINS1|TUBB1|SHROOM4|RADIL|SFTPA2|NOTCH4|ZFP69B|SLCO5A1|CLEC1A|MARCKSL1|ID4|MAPK4|SMAD9|NETO1|FHL2|TRHDE|HHIP\tF",
      "AM83A|CCNB1|KIF14|GTSE1|CENPF|PRKCE|CCNA2|PLK1|KIF20A|TFAP2A|RRM2|ANLN|KIF11|DAPK2|UBE2T|MKI67|CKAP2L|CEP55|DLGAP5|SLC2A1\t-\tFAM83A|CCNB1|KIF14|GTSE1|CENPF|PRKCE|CCNA2|PLK1|TFAP2A|KIF20A|RRM2|KIF11|ANLN|DAPK2|MKI67|CEP55|UBE2T|CKAP2L|DLGAP5|TPX2\tnone_linear\t1.0\tlambda.min\t8\t70\t25\t0.718403547672\t0.640798226164\t902\t8.6906979428\t3|6|14|15|20|24|27|29|3",
      "4|41|55|63|69|71|84|87|91|92|95|96|98|99|107|111|120|122|123|124|129|130|134|138|139|141|145|149|151|152|154|165|172|178|185|190|194|196|204|212|214|237|247|249|250|257|259|261|265|278|279|284|290|294|303|304|307|321|322|327|340|352\t11|120|20|41|6|38|70|79|2|36|92|70|139|88|11|15|101|116|112|90|61|70|126|79|101|129|124|98|70|50|32|46|114|76|27|61|1",
      "22|24|8|108|20|139|136|64|110|104|96|20|34|52|129|54|4|41|118|134|106|132|15|94|83|48|86|56|70|30|27|44|83|58\t26|122|46|40|10|4|34|64|82|74|100|86|140|92|2|14|94|138|126|72|8|90|134|60|114|108|124|104|16|78|56|98|116|54|24|88|130|12|48|110|22|132|120|62|112|84|96|36|42|68|136|44|50|80|128|102|118|52|58|76|66|70|38|32|30|6|20|18|106|28"
    ),
    paste0(
      "10\t5\t25\t24\t8\t9\tFABP4|PYCR1|EMP2|SLC6A4|FHL1|AGER|RTKN2|UPK3B|FAM83A|SERTM1|RGCC|COL10A1|TNNC1|CAV1|JAM2|LIMS2|NECAB1|STXBP6|GREM1|ITLN2|GYPE|CRABP2|C10ORF67|MMP11|CD300LG|PTPN21|TCF21|SGCG|NCKAP5|PTPRQ|TAL1|GPRIN1|EFNA4|ST8SIA6|WNT3A|KIF26B|FMO2|GPM6A|RAMP2|FAM107A|KANK3|ACTN2|ETV4|PRX|EDNRB|CLIC5|CLEC3B|INMT|ARHGAP6|CA4|THBS2|PLAC9|JPH4|ACADL|SLC1",
      "9A3|STX11|EFCC1|SPOCK2|SFXN1|THBD|MEX3A|GPD1|LDB2|SH3GL3|SBSPON|CTHRC1|IQSEC3|COL11A1|GDF10|MDK|ADRB2|TEK|KCNT2|TAMALIN|FAM189A2|CES1|PECAM1|LIN7A|ALDH18A1|MCEMP1|GRIA1|PTPRH|STRA6|SOSTDC1|KL|RASAL1|B3GNT3|CNTN6|CAT|BTNL9|ABCA8|MYOC|GRK5|IGSF9|WWC2|KLB|CAVIN2|RASIP1|ALKAL2|LRRC36|RSPO1|INKA2|ARHGEF26|KRT4|S1PR1|ZYG11A|TEDC2|RS1|CTXND1|SIRPB1|GKN2|A",
      "OC3|SASH1|FCN3|EPAS1|PITX2|WIF1|IGSF10|ADRB1|DPP6|ANGPT4|CAV2|EMCN|CDO1|ADM2|KIF4A|LGI3|HIGD1B|SPAAR|HMGB3|HSPA12B|NPR1|TMEM88|ACVRL1|NMUR1|UBE2C|PRKCE|ANGPTL1|SCUBE1|MYZAP|GOLM1|SAPCD2|SPP1|IQGAP3|FREM3|CCM2L|ANOS1|MGAT3|GJB2|TGM1|TOP2A|CLDN18|KIF17|EEF1A2|RAMP3|RCC1|SFTPC|CDC25C|ARRB1|ABCA12|UBE2T|MYBL2|KIF20A|GLIPR2|GPIHBP1|LTBP4|ARHGEF15|CCN4|S",
      "PAG4|CD36|USHBP1|KCNA4|HTR3C|SLCO1A2|PEBP4|GPA33|PHACTR1|GPT2|ATP10B|OTUD1|PSAT1|FOLR3|TENT5B|CILP2|SLIT2|ASPA|EFNA3|TFR2|LRRN3|DUOX1|DAPK2|ERCC6L|CDCA8|XDH|DLGAP5|DPEP2|DACH1|RBP2|C14ORF132|PGM2L1|HSD17B6|EXO1|CYP24A1|ERG|BCHE|GSTM5|ABI3BP|CDC20|FGR|CYYR1|PALMD|CRTAC1|TMPRSS4|PITX1|PPP1R14B|PHKA1|TMEM100|KIF2C|CCDC141|CYP4B1|CENPF|XAGE2|BIRC5|VEPH",
      "1|ANKRD22|PRKG2|PLA2G1B|HBA2|TPPP3|CPB2|TRHDE|TPX2|MYCT1|E2F8|PKNOX2|SYNJ2|PDIA4|SULT1A1|HJURP|PLK1|DEPDC1|OVCH1|NUF2|BUB1B|SH3GL2|PLA2G4F|FEZ1|PDLIM2|METTL7A|ZBTB16|EPHA10|GINS2|CGNL1|SULT1C4|FANCA|SRPK1|PTPRB|ADCY8|SEMA6A|CST1|TK1|SLC2A1|KIF14|LGR4|AFF3|CENPI|WASF3|SLC16A11|SPAG5|FOXF1|KIF18B|SEC14L6|SEMA3G|FO681492.1|ASPM|CORO2B|RAPGEF4|ANGPTL7|",
      "CLDN5|ROBO4|HMMR|CRYAB|ANLN|MELK|SNX22|FERMT1|CALCRL|CD5L|P2RY6|NHSL1|PALM2AKAP2|FRMD3|ARHGAP31|STIL|UHRF1|PDZD2|HNF4G|LPL|ANKRD1|ECRG4|CDH5|SGO1|DEPDC1B|KDELR3|SCN4B|COL1A1|NCAPH|CHRM1|FAT3|CELSR3|RXFP1|PLEKHN1|AGBL1|CLEC1A|BMX|AQP4|AHNAK|HBB|MAMDC2|CENPA|CDC6|PAICS|NEK2|CAMP|CBLC|MKI67|RRM2|LAMP3|CBX7|SH2D3C|PPAT|FGD5|CCNB2|ORC1|CLIC3|FGF10|RADIL",
      "|PPP1R14D|OCIAD2|PAFAH1B3|ADRA1A|ACKR4|COL6A6|CFD|SLC5A9|KIF11|CEP55|TFAP2A|ADAMTS8|STARD13|NOVA2|HSPB6|SECISBP2L|HELLS|TGFBR3|ADGRF4|STARD9|SPTBN2|GRIK4|ADH1B|FGFBP2|FHL2|ARHGEF39|PRAM1|COL5A2|CCNB1|DENND3|STX1A|SLC35F2|RETN|BUB1|DLC1|DES|IL3RA|TACC1|SPTBN1|LEPR|EPN3|PCDH15|NME1|TMEM184A|NPNT|SKA3|CKAP2L|EZH2|CLEC14A|TROAP|GHR|AMOTL1|PDK4|RASGRP4|",
      "AGRP|CD52|CAVIN1|SALL4|KHDRBS2|SEC14L3|B4GALNT4|SLC24A4|BRIP1|LRP2BP|ASF1B|PTPRM|CGREF1|VEGFD|C8B|SPC24|VIPR1|HEG1|PKMYT1|MAPK4|ZNF385B|ABCG2|SEMA6D|SPN|SFTPD|ZWINT|CHRM2|SULF1|TSPAN7|CCDC85A|GIMAP8|PEAR1|PI16|FILIP1|GPR17|TNFRSF21|HSPB8|NDC80|GINS1|MFAP4|SYT15|MMP13|CHAF1B|NEIL3|COX4I2|MARCO|BMP8A|ESAM|RECQL4|FUT2|ANKRD29|CA9|ANGPT1|CDT1|ECSCR|AK1",
      "|NCAPG|ADAM12|RHOJ|STEAP1|CENPU|XRCC2|PROM2|RMI2|CCNE1|C1QTNF7|HYAL1|TTK|SLC39A8|SLIT3|ITGA11|MMP1|DNAJC22|LYPD1|FAM83D|CHEK1|GTSE1|ZFP69B|CAB39L|ANO2|MS4A15|AATK|HTR3A|C1QTNF6|TOM1L2|TUBB1|AURKB|GAD1|THSD1|SCN7A|SLC46A2|RALGPS2|RGS17|CDCA3|SLC14A1|KCNN4|SYT12|ID4|ERO1A|GPBAR1|ITGA8|PTTG1|FRMD5|HROB|CCNF|FAM189A1|TIE1|MMRN2|GPX3\tCCNB1|KIF14|GTSE1|C",
      "ENPF|RRM2|KIF20A|PLK1|TRHDE|DLGAP5|ANLN|TPX2|CBX7|DEPDC1|BIRC5|ABCA8|CDCA3|NEK2|ANOS1|FAM83A|EXO1\t-\tCCNB1|KIF14|TRHDE|GTSE1|CENPF|PLK1|RRM2|KIF20A|ANLN|DLGAP5|TPX2|DEPDC1|CBX7|BIRC5|ABCA8|CDCA3|NEK2|ANOS1|PRKCE|FAM83A\tnone_linear\t0.25\tlambda.1se\t12\t70\t25\t0.730245231608\t0.690281562216\t1101\t6.5290933325\t2|4|11|16|17|26|36|46|47|57|62|67|76|78|93|97|1",
      "00|101|106|119|126|127|132|136|137|144|147|150|164|168|169|171|176|177|198|199|201|202|206|211|215|219|233|240|241|243|245|256|264|270|271|272|273|277|281|285|286|293|297|308|312|314|316|317|328|329|334|337|341|344\t138|45|17|92|32|114|80|130|72|37|63|110|112|9|102|63|140|128|124|98|45|28|66|96|69|30|118|84|77|69|40|34|120|104|94|82|74|17|25|108|50|",
      "116|136|50|126|25|100|60|4|2|54|9|122|87|12|58|77|20|14|132|22|42|50|37|134|87|6|90|106|56\t136|76|26|92|28|104|62|116|72|70|46|100|124|16|90|24|140|122|120|114|54|44|40|112|84|38|130|82|58|42|86|64|106|98|96|60|52|2|14|108|68|118|134|78|128|4|126|74|8|50|20|12|102|94|56|34|30|18|32|132|22|10|48|6|138|80|36|88|110|66"
    )
  )
  read.delim(text=paste(rows,collapse="\n"),stringsAsFactors=FALSE,
             quote="",comment.char="",check.names=FALSE)
}
tryCatch(run(),error=function(e) {
  say("STOPPED | ",conditionMessage(e)," | ",paste(deparse(conditionCall(e)),collapse=" "))
  quit(save="no",status=1L)
})
message("Output file: ",report)
})
