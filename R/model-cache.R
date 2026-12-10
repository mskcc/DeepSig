checkModelPlatform <- function(platform) {
  if(length(platform) != 1L || is.na(platform) || !platform %in% c('impact', 'wes'))
    stop('Unknown platform: use impact or wes')
}

checkModelBackend <- function(backend) {
  if(length(backend) != 1L || is.na(backend) || !backend %in% c('keras', 'torch'))
    stop('Unknown backend: use keras or torch')
}

checkModelFiles <- function(directory, backend = 'keras') {
  reference <- file.path(directory, 'refsig.txt')
  thresholds <- file.path(directory, if(backend == 'torch') 'thresholds.tsv'
                                     else c('threshold_npv.txt', 'threshold_cut.txt'))
  if(!file.exists(reference) || !any(file.exists(thresholds)))
    stop('Model directory must contain refsig.txt and a threshold table: ', directory)
  reference.table <- read.table(reference, header = TRUE, sep = '\t', check.names = FALSE)
  signatures <- colnames(reference.table)
  if(backend == 'torch') {
    if(!length(signatures) || !file.exists(file.path(directory, 'model.pt2')))
      stop('Model weights are missing in ', directory)
    # Torch outputs are matched to refsig.txt columns by position, so catch a damaged
    # reference or a threshold table for different signatures before using them.
    thresholds <- read.table(thresholds, header = TRUE, sep = '\t')
    if(NROW(reference.table) != 96L || !'signature' %in% colnames(thresholds) ||
       !identical(signatures, as.character(thresholds$signature)))
      stop('refsig.txt must have 96 rows and the same signatures as thresholds.tsv: ', directory)
    return(invisible(directory))
  }
  weights <- file.exists(file.path(directory, paste0(signatures, '.keras'))) |
    file.exists(file.path(directory, signatures, paste0(signatures, '.keras')))
  if(!length(signatures) || !all(weights)) stop('Model weights are missing in ', directory)
}

checkModelCache <- function(directory, request) {
  invalid <- function() stop('Unverified or mismatched model cache: ', directory,
                             '. Remove this cache to download it again, pass the folder as model.dir to use ',
                             'its files as they are, or label files you placed yourself with ',
                             'modelRegister(..., overwrite = TRUE).')
  filename <- file.path(directory, '.deepsig-model.json')
  if(!file.exists(filename)) invalid()
  metadata <- tryCatch(jsonlite::read_json(filename),
                       error = function(e) NULL)
  if(!is.list(metadata) || !identical(metadata$format, 1L) ||
     !is.list(metadata$request) || !is.list(metadata$files)) invalid()
  cached <- if(is.null(metadata$request$backend)) 'keras' else metadata$request$backend
  wanted <- if(is.null(request$backend)) 'keras' else request$backend
  if(!identical(cached, wanted))
    stop('Unverified or mismatched model cache: ', directory, '. It holds ', cached,
         ' model files but the ', wanted, ' backend was requested; use a separate model.path for each backend.',
         call. = FALSE)
  if(!all(vapply(names(request), function(key) {
    identical(metadata$request[[key]], request[[key]])
  }, logical(1)))) invalid()
  files <- names(metadata$files)
  if(!length(files) || any(grepl('(^|/)[.][.](/|$)|^/|\\\\|:', files))) invalid()
  # An added root-level weight can shadow a recorded nested weight in DL.call.
  # Verify the complete file set, not just the files recorded at download time.
  present <- list.files(directory, recursive = TRUE, all.files = TRUE, no.. = TRUE)
  present <- setdiff(present, '.deepsig-model.json')
  if(!setequal(files, present)) invalid()
  expected <- vapply(metadata$files, function(value) {
    if(!is.character(value) || length(value) != 1L || is.na(value)) invalid()
    value
  }, character(1))
  actual <- unname(tools::md5sum(file.path(directory, files)))
  if(anyNA(actual) || !identical(actual, unname(expected))) invalid()
  checkModelFiles(directory, if(is.null(request$backend)) 'keras' else request$backend)
  invisible(directory)
}

# Cache location and request metadata shared by modelCache and modelRegister.
modelLocation <- function(model.path, cancer.type, platform, version, backend, arguments = list()) {
  checkModelPlatform(platform)
  checkModelBackend(backend)
  if(length(version) != 1L || !is.character(version) || is.na(version) || !grepl('^[[:alnum:]_.-]+$', version) ||
     version %in% c('.', '..')) stop('version must be a single model version directory name')
  if(length(model.path) != 1L) stop('model.path must be a directory path')
  if(is.na(model.path)) model.path <- file.path(tempdir(), 'DeepSig')
  if(!is.character(model.path) || !nzchar(model.path)) stop('model.path must be a directory path')
  if(length(arguments) && (is.null(names(arguments)) || any(!nzchar(names(arguments)))))
    stop('Additional modelFetch arguments must be named')
  url <- if(is.null(arguments$url)) 'https://api.github.com' else arguments$url
  keras.path <- '/repos/mskcc/DeepSig/contents/inst/extdata/dlsig/'
  default.path <- if(backend == 'torch')
    paste0('/repos/mskcc/DeepSig/contents/inst/extdata/dlsig_torch/', platform, '/') else keras.path
  path <- if(is.null(arguments$path)) default.path else arguments$path
  source.path <- path
  if(backend == 'keras' && platform == 'wes' && path == keras.path)
    source.path <- paste0(path, 'wes/')
  request <- list(platform = platform, version = version, cancer.type = cancer.type,
                  url = url, path = source.path)
  directory <- file.path(model.path, platform, version, cancer.type)
  if(backend == 'torch') {
    # The backend is part of the request, so a cache cannot be reused by the other backend.
    request$backend <- backend
    arguments$path <- path
  }
  list(directory = directory, request = request, arguments = arguments)
}

# Record the request and a checksum of every file, then verify the result.
writeModelMetadata <- function(directory, request) {
  files <- list.files(directory, recursive = TRUE, all.files = TRUE, no.. = TRUE)
  files <- setdiff(files, '.deepsig-model.json')
  hashes <- tools::md5sum(file.path(directory, files))
  if(anyNA(hashes)) stop('Cannot checksum model files in ', directory)
  checksums <- as.list(unname(hashes))
  names(checksums) <- files
  metadata <- list(format = 1L, request = request, files = checksums)
  jsonlite::write_json(metadata, file.path(directory, '.deepsig-model.json'), auto_unbox = TRUE, pretty = TRUE)
  checkModelCache(directory, request)
}

modelCache <- function(model.path, cancer.type, platform, version, verbose,
                       backend = 'keras', ...) {
  location <- modelLocation(model.path, cancer.type, platform, version, backend, list(...))
  directory <- location$directory
  request <- location$request
  if(dir.exists(directory)) {
    checkModelCache(directory, request)
    return(directory)
  }
  parent <- dirname(directory)
  if(!dir.exists(parent)) dir.create(parent, recursive = TRUE, showWarnings = FALSE)
  if(!dir.exists(parent)) stop('Cannot create cache directory: ', parent)
  staging <- tempfile(pattern = paste0('.', cancer.type, '-'), tmpdir = parent)
  if(!dir.create(staging)) stop('Cannot create temporary model directory')
  on.exit(unlink(staging, recursive = TRUE), add = TRUE)
  if(verbose) cat('Downloading ', platform, ' ', version, ' model for ', cancer.type, '...\n', sep = '')
  do.call(modelFetch, c(list(cancer.type = cancer.type, platform = platform, version = version,
                            verbose = verbose, model.path = staging), location$arguments))
  checkModelFiles(staging, backend)
  writeModelMetadata(staging, request)
  if(!suppressWarnings(file.rename(staging, directory))) {
    if(!dir.exists(directory)) stop('Cannot publish downloaded model cache: ', directory)
    checkModelCache(directory, request) # Another process may have published first.
  }
  directory
}

#' Register Manually Placed Model Files in the Model Cache
#'
#' \code{DL.call} only uses a folder under \code{model.path} if it carries a
#' checksum record (\code{.deepsig-model.json}), which is written automatically
#' for downloaded models. Use this function once to label a folder whose files
#' you placed there yourself, after checking that its files are the ones you
#' intend to use. Later changes to the files are detected as for any cache.
#' To use a folder without registering it, pass it as \code{model.dir} to
#' \code{DL.call} instead.
#'
#' @param cancer.type Cancer type; the folder name used by \code{DL.call}
#'        (e.g. \code{'breast'}, \code{'gct'}).
#' @param model.path Root of the model cache, as in \code{DL.call}; by default
#'        \code{./.DeepSig}, or \code{./.DeepSig_torch} for the torch backend.
#' @param platform Sequencing platform; \code{'impact'} or \code{'wes'}.
#' @param version Model version directory name.
#' @param backend \code{'keras'} or \code{'torch'}. The files are expected in
#'        \code{<model.path>/<platform>/<version>/<cancer.type>} for both backends;
#'        use a separate \code{model.path} for each backend.
#' @param overwrite Replace an existing record, for example after changing files.
#' @return The registered directory, invisibly.
#' @examples
#' \dontrun{
#' # files already placed in ./.DeepSig/impact/v1.0/breast
#' modelRegister('breast')
#' z <- DL.call(catalog, cancer.type = 'breast')
#' }
#' @export
modelRegister <- function(cancer.type, model.path = if(backend == 'torch') './.DeepSig_torch' else './.DeepSig',
                          platform = 'impact',
                          version = 'v1.0', backend = 'keras', overwrite = FALSE) {
  if(length(cancer.type) != 1L || !is.character(cancer.type) || is.na(cancer.type))
    stop('cancer.type must be a single cancer type name')
  location <- modelLocation(model.path, tolower(cancer.type), platform, version, backend)
  directory <- location$directory
  if(!dir.exists(directory)) stop('Model directory does not exist: ', directory)
  if(file.exists(file.path(directory, '.deepsig-model.json')) && !isTRUE(overwrite))
    stop('Model directory is already registered: ', directory, '. Use overwrite = TRUE to replace the record.')
  checkModelFiles(directory, backend)
  writeModelMetadata(directory, location$request)
  invisible(directory)
}

explicitModelDirectory <- function(directory, platform, backend = 'keras') {
  if(length(directory) != 1L || !is.character(directory) || is.na(directory) || !dir.exists(directory))
    stop('model.dir must name an existing model directory')
  if(file.exists(file.path(directory, '.deepsig-model.json')))
    checkModelCache(directory, if(backend == 'torch') list(platform = platform, backend = backend)
                               else list(platform = platform))
  else
    checkModelFiles(directory, backend)
  directory
}

dataTableLoaded <- function() 'data.table' %in% loadedNamespaces()

pythonModuleLoaded <- function(module) {
  reticulate::py_available() &&
    isTRUE(reticulate::py_eval(sprintf("'%s' in __import__('sys').modules", module)))
}

# TensorFlow and torch can crash the python process when both are imported.
checkBackendConflict <- function(backend) {
  other <- if(backend == 'torch') 'tensorflow' else 'torch'
  if(pythonModuleLoaded(other))
    stop('python ', other, ' is already loaded in this R session and conflicts with the ',
         backend, ' backend (the process can crash). Restart R and use one backend per session.',
         call. = FALSE)
}

# Scores for all signatures from a torch.export model, in refsig.txt column order.
torchScores <- function(model.file, catalog, nsig) {
  checkBackendConflict('torch')
  # On macOS, data.table and torch each bundle an OpenMP runtime; whichever is
  # loaded second aborts or segfaults the R session, so fail early instead.
  if(Sys.info()[['sysname']] == 'Darwin' && dataTableLoaded())
    stop('data.table is loaded in this R session and conflicts with python torch on macOS. ',
         'Restart R and use the torch backend without data.table (including MAF input).',
         call. = FALSE)
  predictor <- tryCatch(
    reticulate::import_from_path('predict', path = system.file('python', package = 'DeepSig')),
    error = function(e) stop('The torch backend needs the python module torch; ',
                             'install it in the python environment used by reticulate. ',
                             conditionMessage(e), call. = FALSE))
  scores <- predictor$predict_scores(model.file, unname(catalog))
  if(NCOL(scores) != nsig || NROW(scores) != NROW(catalog))
    stop('Torch model returned ', NCOL(scores), ' scores, but refsig.txt has ', nsig, ' signatures')
  scores
}
