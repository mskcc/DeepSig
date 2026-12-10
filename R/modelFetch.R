#' Load Pre-trained Models from Github
#' 
#' Download pre-trained models onto the local machine. The file listing is
#' obtained with a single GitHub API request and the files themselves are
#' downloaded from \code{raw.githubusercontent.com}, which is not subject to the
#' API rate limit. If the environment variable \code{GITHUB_PAT} or
#' \code{GITHUB_TOKEN} is set, it is used to authenticate the listing request.
#' 
#' @param url Main API url
#' @param path Repository path of the model 
#' @param version Version number
#' @param cancer.type Cancer type
#' @param platform Types of sequencing data; \code{c('impact', 'wes')}
#' @param ref Git branch or tag of the repository to download from
#' @param raw.url Base url for raw file downloads
#' @param verbose Print progress messages
#' @param model.path Model path where downloaded data are to be placed 
#' dir <- modelFetch()
#' print(dir)
#' 
#' @export
modelFetch <- function(url = 'https://api.github.com', 
                       path = '/repos/mskcc/DeepSig/contents/inst/extdata/dlsig/',
                       version = 'v1.0', cancer.type = 'breast', 
                       platform = 'impact',
                       verbose = TRUE, model.path,
                       ref = 'main', raw.url = 'https://raw.githubusercontent.com'){
  if(platform == 'wes' & 
    path == '/repos/mskcc/DeepSig/contents/inst/extdata/dlsig/'){
      path <- paste0(path, 'wes/')
  }
  if(!platform %in% c('impact','wes'))
    stop(paste0('Unknown platform: ',platform))
  
  if(is.na(model.path))
    model.path <- tempdir()

  m <- regmatches(path, regexec('^/repos/([^/]+/[^/]+)/contents/(.*)$', path))[[1]]
  if(length(m) != 3) stop('Unsupported repository path: ', path)
  repo <- m[2]
  subdir <- paste0(sub('/+$', '', m[3]), '/', version, '/', cancer.type)

  if(verbose) cat('Querying github for ',cancer.type,' models...\n',sep='')
  req <- httr2::request(url) |>
    httr2::req_url_path(paste0('/repos/', repo, '/git/trees/', ref, ':', subdir)) |>
    httr2::req_url_query(recursive = 1) |>
    httr2::req_error(is_error = function(resp) FALSE)
  token <- Sys.getenv('GITHUB_PAT', Sys.getenv('GITHUB_TOKEN'))
  if(nzchar(token)) req <- httr2::req_auth_bearer_token(req, token)
  resp <- httr2::req_perform(req)

  status <- httr2::resp_status(resp)
  if(status == 404)
    stop('No ', platform, ' ', version, ' model found for ', cancer.type, call. = FALSE)
  if(status %in% c(403, 429)){
    reset <- httr2::resp_header(resp, 'x-ratelimit-reset')
    when <- if(is.null(reset)) 'later' else
      format(as.POSIXct(as.numeric(reset), origin = '1970-01-01'), '%H:%M')
    stop('GitHub API rate limit exceeded (shared IP addresses hit this often). ',
         'Try again after ', when, ', or set GITHUB_PAT to a GitHub token.', call. = FALSE)
  }
  if(status >= 400) stop('GitHub API query for ', cancer.type, ' failed: HTTP ', status, call. = FALSE)

  z <- httr2::resp_body_json(resp)
  if(isTRUE(z$truncated)) stop('Model listing for ', cancer.type, ' is incomplete')
  files <- vapply(Filter(function(e) e$type == 'blob', z$tree), function(e) e$path, character(1))
  if(!length(files)) stop('No model files found for ', cancer.type)

  if(verbose) pb <- txtProgressBar(max = length(files), style = 3)
  for(i in seq_along(files)){
    dest <- file.path(model.path, files[i])
    dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
    encoded <- paste(vapply(strsplit(paste0(subdir, '/', files[i]), '/')[[1]],
                            utils::URLencode, character(1), reserved = TRUE), collapse = '/')
    furl <- paste(sub('/+$', '', raw.url), repo, ref, encoded, sep = '/')
    ok <- tryCatch(utils::download.file(furl, dest, mode = 'wb', quiet = TRUE) == 0,
                   error = function(e) FALSE, warning = function(w) FALSE)
    if(!ok) stop('Failed to download ', files[i], ' for ', cancer.type)
    if(verbose) setTxtProgressBar(pb, i)
  }
  if(verbose) close(pb)
  return(model.path)
}
