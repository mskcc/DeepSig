#' Use DL-trained Model to Make Signature Calls
#' @param catalog Matrix of mutational catalog with samples in rows and 96 trinucleotides 
#'                in columns
#' @param cancer.type Cancer type
#' @param model.path Root directory for managed model caches, separated by platform,
#'          version and cancer type. If \code{NA}, use a temporary cache. The default is
#'          \code{./.DeepSig}, or \code{./.DeepSig_torch} for the torch backend so that
#'          downloaded Keras and torch models never share a directory.
#' @param platform Types of sequencing data mutation catalog derives from; 
#'        \code{c('impact', 'wes')}
#' @param mode Input mode, normally \code{catalog}.
#' @param min.M Minimum no. of mutations. Samples below this threshold retain their
#'          IDs and mutation counts with \code{NA} signature results. If none qualify,
#'          return these unassessable results without Python inference.
#' @param min.attr Mininum attribution
#' @param npv Threshold parameters in terms of negative predictive value
#' @param pinE Ternary call types to include in exposure inference; either
#'        \code{'P'} or \code{'PI'}.
#' @param verbose Verbosity level
#' @param progress.bar Progress bar
#' @param version Model version directory on the model server.
#' @param model.dir Explicit directory containing a custom or pre-downloaded model.
#'          Unlabelled directories are used only when explicitly selected here.
#' @param backend Model framework, \code{'keras'} (TensorFlow, default) or
#'          \code{'torch'} (torch.export MLP models; needs the python \code{torch}
#'          module available to \code{reticulate}). Use a separate
#'          \code{model.path} for each backend; only the selected framework is loaded. Torch models use
#'          \code{thresholds.tsv} (columns \code{signature}, \code{threshold_precision},
#'          \code{threshold_npv}) and ignore \code{npv}; a score above the precision
#'          threshold is called \code{P}, below the npv threshold \code{N}, else \code{I}. On macOS the
#'          torch backend cannot share an R session with \code{data.table}, and
#'          TensorFlow and torch should not be used in the same R session.
#' @param ... Other parameters to `modelFetch`
#' @examples 
#' data <- read.table(system.file('extdata', 'tcga-brca_catalog.txt',package='DeepSig'))
#' z <- DL.call(catalog = t(data), cancer.type = 'breast')
#' head(z$exposure)
#' 
#' @export

DL.call <- function(catalog, cancer.type = 'pancancer', model.path = if(backend == 'torch') './.DeepSig_torch' else './.DeepSig', 
                    platform = 'impact', mode = 'catalog', 
                    verbose = 1,  progress.bar = TRUE, 
                    min.M = 1,  min.attr = 1, npv = TRUE, pinE = 'PI',
                    version = 'v1.0', model.dir = NULL, backend = 'keras',
                    ...){
  
  checkModelPlatform(platform)
  checkModelBackend(backend)
#  Sys.setenv(TF_USE_LEGACY_KERAS = 1)
  
  if(is.character(catalog))
    catalog <- read.table(catalog, header=TRUE, sep='\t', check.names = F)
  catalog <- as.matrix(catalog)
  if(mode=='catalog')
    if(NCOL(catalog)!=96) stop('No. of columns in catalog does not match 96 trinucleotides')
  
  cancer.type <- tolower(cancer.type) # no upper casing necessary
  known.types <- c('breast', 'ovary', 'prostate', 'pancreas', 'bladder','colorect',
                   'gct','skin','cns','head_neck','kidney','uterus', 'nsclc','liver',
                   'sclc', 'esophagus','pancancer')
  
  if(pinE !='P' & pinE!='PI') stop('Invalid pinE')

  if(!is.null(model.dir)) {
    mfile <- explicitModelDirectory(model.dir, platform, backend)
  } else {
    if(!cancer.type %in% known.types) cancer.type <- oncoTree(onco = cancer.type)
    mfile <- modelCache(model.path, cancer.type, platform, version, verbose,
                       backend = backend, ...)
  }
  
  x0 <- catalog
  sid0 <- rownames(catalog)
  if(is.null(sid0)) {
    sid0 <- as.character(seq_len(NROW(catalog)))
    rownames(catalog) <- sid0
  }
  M0 <- setNames(rowSums(catalog), sid0)

  sid.bad <- sid0[M0 < min.M]
  sid <- sid0[M0 >= min.M]
  M <- M0[M0 >= min.M]
  nsamp <- length(M)
  catalog <- catalog[sid,,drop=F]

  frefsig <- paste(mfile,'refsig.txt',sep='/')
  if(!file.exists(frefsig)) stop(paste0(frefsig, ' does not exist'))
  refsig <- read.table(frefsig, header = TRUE, sep = '\t')
      
  if(backend == 'torch'){
    fthr <- paste(mfile, 'thresholds.tsv', sep = '/')
  } else if(npv){
    fthr <- paste(mfile, 'threshold_npv.txt', sep = '/')
  } else{
    fthr <- paste(mfile, 'threshold_cut.txt', sep='/')
  }
  if(!file.exists(fthr)) stop(paste0(fthr, ' does not exist'))
  thr <- read.table(fthr, header = TRUE, sep = '\t')
  
  S <- colnames(refsig)
  nsig <- length(S)

  if(nsamp == 0L) {
    unassessed <- function(value) {
      calls <- matrix(value, nrow = length(sid0), ncol = nsig,
                      dimnames = list(sid0, S))
      data.frame(sid = sid0, M = unname(M0), calls, row.names = sid0,
                 check.names = FALSE)
    }
    if(verbose > 0) cat('No samples meet min.M; signature results are NA.\n')
    return(list(score = unassessed(NA_real_),
                ternary.call = unassessed(NA_character_),
                exposure = unassessed(NA_real_),
                ref.sig = refsig, threshold = thr))
  }

  if(backend == 'keras'){
    checkBackendConflict('keras')
    tf <- reticulate::import('tensorflow')
    pd <- reticulate::import('pandas')
    np <- reticulate::import('numpy')
  }
  
  tcall <- matrix('N', nrow = nsamp, ncol = nsig)  # ternary calls
  rownames(tcall) <- sid
  colnames(tcall) <- S
  
  if(verbose > 0) cat('Making ternary DL calls...\n')
  if(backend == 'keras'){
    if(mode=='catalog')
      xa <- np$array(catalog)
    else{
      z <- expos(b)
      z <- z*tmb(b)
      xa <- np$array(z)
    }
  }
  pr <- matrix(0, nrow = nsamp, ncol = nsig)  # predicted score
  rownames(pr) <- sid
  colnames(pr) <- S
  if(backend == 'torch')
    pr[] <- torchScores(paste(mfile, 'model.pt2', sep = '/'), catalog, nsig)
  
  for(s in S){
    if(verbose > 0) cat(paste0(s,'...\n'))
    if(backend == 'keras'){
      fl <- paste0(mfile,'/',s,'.keras')
      if(!file.exists(fl)) fl <- paste0(mfile, '/',s, '/', s,'.keras')
      if(!file.exists(fl)) stop(paste0('Trained model for ',s,' cannot be found'))
      model <- tf$keras.models$load_model(fl)
      mp <- model$predict(xa, verbose = 0)
      pr[, s] <- mp
    }
    if(backend == 'torch'){
      tmp <- thr[thr$signature == s, ]
      if(NROW(tmp) != 1) {
        warning('No unique thresholds for ', s, '; all calls are I')
        tcall[, s] <- 'I'
      } else{
        tcall[, s] <- 'I'
        tcall[pr[, s] < tmp$threshold_npv, s] <- 'N'
        tcall[pr[, s] > tmp$threshold_precision, s] <- 'P'
      }
    } else if(npv){
      tmp <- thr[thr$S==s, c('measure', 'threshold')]
      if(NROW(tmp)!=2) stop('Less/more than 2 cutoff exists in threshold file')
      z1 <- tmp[tmp$measure == 'precision', 'threshold']
      z0 <- min(c(z1, tmp[tmp$measure == 'npv', 'threshold']))
      tcall[, s] <- 'I'
      tcall[pr[, s] > z1, s] <- 'P'
      tcall[pr[, s] <= z0, s] <- 'N'
    } else{
      tmp <- thr[thr$S==s, c('Threshold', 'Precision.cutoff')]
      if(NROW(tmp)!=2) stop('Less/more than 2 cutoff exists in threshold file')
      z1 <- tmp[tmp$Precision.cutoff == min(tmp$Precision.cutoff),'Threshold']
      z2 <- tmp[tmp$Precision.cutoff == max(tmp$Precision.cutoff),'Threshold']
      tcall[pr[, s] > z1, s] <- 'I'
      tcall[pr[, s] > z2, s] <- 'P'
    }
  }

  if(verbose > 0) cat('Fitting catalogs to ref. sigs...\n')
  b <- DeepSig(data = t(catalog), signat = refsig)
  if(pinE=='PI') screen <- as.matrix(tcall!='N')
  else screen <- as.matrix(tcall=='P')
  b <- extractSig(b, method = 'mle', screen = screen, min.tmb = min.M, progress.bar = progress.bar)
  E0 <- cbind(data.frame(sid = sid, M = M), expos(b))

  A <- E0[,-2:-1]*E0$M
  E1 <- E0
  E1[,-2:-1] <- E1[,-2:-1]*(A >= min.attr)

  B <- cbind(E1[,1:2], tcall) # ternary calls
  pr <- cbind(E1[,1:2], pr)   # scores
  
  if(length(sid.bad)>0){
    na <- matrix(NA, nrow=length(sid.bad), ncol=nsig)
    rownames(na) <- sid.bad
    colnames(na) <- S
    E1 <- rbind(E1, cbind(data.frame(sid = sid.bad, M = M0[sid.bad]), na))
    E1 <- E1[sid0, ]
    B <- rbind(B, cbind(data.frame(sid=sid.bad, M = M0[sid.bad], na)))
    B <- B[sid0, ]
    pr <- rbind(pr, cbind(data.frame(sid=sid.bad, M = M0[sid.bad], na)))
    pr <- pr[sid0, ]
  }
  
  x <- list(score = pr,
            ternary.call = B, 
            exposure = E1, 
            ref.sig = refsig, 
            threshold=thr)
  return(x)
}
