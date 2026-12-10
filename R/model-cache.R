checkModelPlatform <- function(platform) {
  if(length(platform) != 1L || is.na(platform) || !platform %in% c('impact', 'wes'))
    stop('Unknown platform: use impact or wes')
}

checkModelFiles <- function(directory) {
  reference <- file.path(directory, 'refsig.txt')
  thresholds <- file.path(directory, c('threshold_npv.txt', 'threshold_cut.txt'))
  if(!file.exists(reference) || !any(file.exists(thresholds)))
    stop('Model directory must contain refsig.txt and a threshold table: ', directory)
  signatures <- colnames(read.table(reference, header = TRUE, sep = '\t'))
  weights <- file.exists(file.path(directory, paste0(signatures, '.keras'))) |
    file.exists(file.path(directory, signatures, paste0(signatures, '.keras')))
  if(!length(signatures) || !all(weights)) stop('Model weights are missing in ', directory)
}

checkModelCache <- function(directory, request) {
  invalid <- function() stop('Unverified or mismatched model cache: ', directory,
                             '. Use a different model.path or remove this cache to download it again.')
  filename <- file.path(directory, '.deepsig-model.json')
  if(!file.exists(filename)) invalid()
  metadata <- tryCatch(jsonlite::read_json(filename),
                       error = function(e) NULL)
  if(!is.list(metadata) || !identical(metadata$format, 1L) ||
     !is.list(metadata$request) || !is.list(metadata$files)) invalid()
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
  checkModelFiles(directory)
  invisible(directory)
}

modelCache <- function(model.path, cancer.type, platform, version, verbose, ...) {
  checkModelPlatform(platform)
  if(length(version) != 1L || !is.character(version) || is.na(version) || !grepl('^[[:alnum:]_.-]+$', version) ||
     version %in% c('.', '..')) stop('version must be a single model version directory name')
  if(length(model.path) != 1L) stop('model.path must be a directory path')
  if(is.na(model.path)) model.path <- file.path(tempdir(), 'DeepSig')
  if(!is.character(model.path) || !nzchar(model.path)) stop('model.path must be a directory path')
  arguments <- list(...)
  if(length(arguments) && (is.null(names(arguments)) || any(!nzchar(names(arguments)))))
    stop('Additional modelFetch arguments must be named')
  url <- if(is.null(arguments$url)) 'https://api.github.com' else arguments$url
  path <- if(is.null(arguments$path)) '/repos/mskcc/DeepSig/contents/inst/extdata/dlsig/' else arguments$path
  source.path <- path
  if(platform == 'wes' && path == '/repos/mskcc/DeepSig/contents/inst/extdata/dlsig/')
    source.path <- paste0(path, 'wes/')
  request <- list(platform = platform, version = version, cancer.type = cancer.type,
                  url = url, path = source.path)
  directory <- file.path(model.path, platform, version, cancer.type)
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
                            verbose = verbose, model.path = staging), arguments))
  checkModelFiles(staging)
  files <- list.files(staging, recursive = TRUE, all.files = TRUE, no.. = TRUE)
  files <- setdiff(files, '.deepsig-model.json')
  hashes <- tools::md5sum(file.path(staging, files))
  if(anyNA(hashes)) stop('Cannot checksum downloaded model files')
  checksums <- as.list(unname(hashes))
  names(checksums) <- files
  metadata <- list(format = 1L, request = request, files = checksums)
  jsonlite::write_json(metadata, file.path(staging, '.deepsig-model.json'), auto_unbox = TRUE, pretty = TRUE)
  checkModelCache(staging, request)
  if(!suppressWarnings(file.rename(staging, directory))) {
    if(!dir.exists(directory)) stop('Cannot publish downloaded model cache: ', directory)
    checkModelCache(directory, request) # Another process may have published first.
  }
  directory
}

explicitModelDirectory <- function(directory, platform) {
  if(length(directory) != 1L || !is.character(directory) || is.na(directory) || !dir.exists(directory))
    stop('model.dir must name an existing model directory')
  if(file.exists(file.path(directory, '.deepsig-model.json')))
    checkModelCache(directory, list(platform = platform))
  else
    checkModelFiles(directory)
  directory
}
