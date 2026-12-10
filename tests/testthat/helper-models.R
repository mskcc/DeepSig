write_test_model <- function(path, backend = 'keras') {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  signature <- matrix(1 / 96, nrow = 96, ncol = 1,
                      dimnames = list(paste0('context', seq_len(96)), 'SBS5'))
  write.table(signature, file.path(path, 'refsig.txt'), sep = '\t', quote = FALSE)
  if(backend == 'torch') {
    thresholds <- data.frame(signature = 'SBS5', threshold_precision = 0.8, threshold_npv = 0.3)
    write.table(thresholds, file.path(path, 'thresholds.tsv'), sep = '\t', row.names = FALSE)
  } else {
    thresholds <- data.frame(S = 'SBS5', measure = c('precision', 'npv'), threshold = c(1, 0))
    write.table(thresholds, file.path(path, 'threshold_npv.txt'), sep = '\t', row.names = FALSE)
  }
  file.create(file.path(path, if(backend == 'torch') 'model.pt2' else 'SBS5.keras'))
  invisible(path)
}

test_catalog <- function() {
  matrix(1, nrow = 2, ncol = 96,
         dimnames = list(c('sample1', 'sample2'), paste0('context', seq_len(96))))
}

prime_test_cache <- function(root, platform = 'impact', version = 'v1.0') {
  local_mocked_bindings(modelFetch = function(model.path, ...) write_test_model(model.path),
                         .package = 'DeepSig')
  modelCache(root, 'gct', platform, version, verbose = 0)
}

mock_python_models <- function(.env = parent.frame()) {
  loaded <- new.env(parent = emptyenv())
  loaded$paths <- character()
  local_mocked_bindings(
    import = function(module) {
      switch(module,
             tensorflow = list(keras.models = list(load_model = function(path) {
               loaded$paths <- c(loaded$paths, path)
               list(predict = function(x, verbose) matrix(2, nrow(x), 1))
             })),
             numpy = list(array = function(x) x),
             pandas = list())
    },
    .package = 'reticulate', .env = .env
  )
  loaded
}
