test_that('OncoTree aliases reuse the canonical germ-cell cache offline', {
  root <- tempfile('models with spaces ')
  withr::defer(unlink(root, recursive = TRUE))
  prime_test_cache(root)
  loaded <- mock_python_models()
  local_mocked_bindings(modelFetch = function(...) stop('Unexpected download'))
  for (code in c('SEM', 'sem', 'NSGCT', 'MGCT', 'gct', 'GCT')) {
    result <- DL.call(test_catalog(), cancer.type = code, model.path = root,
                      verbose = 0, progress.bar = FALSE)
    expect_identical(result$score$sid, c('sample1', 'sample2'))
    expect_identical(tail(loaded$paths, 1), file.path(root, 'impact', 'v1.0', 'gct', 'SBS5.keras'))
    expect_false(dir.exists(file.path(root, 'sem')))
  }
})

test_that('a missing OncoTree model is downloaded to its canonical cache', {
  root <- tempfile('models ')
  withr::defer(unlink(root, recursive = TRUE))
  loaded <- mock_python_models()
  downloads <- list()
  local_mocked_bindings(modelFetch = function(cancer.type, platform, verbose, model.path, ...) {
    downloads[[length(downloads) + 1]] <<- list(type = cancer.type, platform = platform, path = model.path)
    write_test_model(model.path)
  })
  DL.call(test_catalog(), cancer.type = 'NSGCT', model.path = root,
          platform = 'wes', verbose = 0, progress.bar = FALSE)
  DL.call(test_catalog(), cancer.type = 'SEM', model.path = root,
          platform = 'wes', verbose = 0, progress.bar = FALSE)
  expect_length(downloads, 1)
  expect_identical(downloads[[1]]$type, 'gct')
  expect_identical(downloads[[1]]$platform, 'wes')
  expect_identical(dirname(downloads[[1]]$path), file.path(root, 'wes', 'v1.0'))
  expect_true(all(loaded$paths == file.path(root, 'wes', 'v1.0', 'gct', 'SBS5.keras')))
  expect_false(dir.exists(file.path(root, 'nsgct')))
})

test_that('custom model directories work when explicitly selected', {
  root <- tempfile('custom models ')
  withr::defer(unlink(root, recursive = TRUE))
  loaded <- mock_python_models()
  local_mocked_bindings(modelFetch = function(...) stop('Unexpected download'))
  for (name in c('custom', 'sem')) {
    write_test_model(file.path(root, name))
    result <- DL.call(test_catalog(), cancer.type = name, model.dir = file.path(root, name),
                      verbose = 0, progress.bar = FALSE)
    expect_identical(tail(loaded$paths, 1), file.path(root, name, 'SBS5.keras'))
    expect_identical(result$score$sid, c('sample1', 'sample2'))
  }
})

test_that('torch models use a separate cache and fetch path', {
  root <- tempfile('torch models ')
  withr::defer(unlink(root, recursive = TRUE))
  fetched <- list()
  local_mocked_bindings(modelFetch = function(path, model.path, ...) {
    fetched[[length(fetched) + 1]] <<- path
    write_test_model(model.path, 'torch')
  })
  directory <- modelCache(root, 'gct', 'wes', 'v1.0', verbose = 0, backend = 'torch')
  expect_identical(directory, file.path(root, 'wes', 'v1.0', 'gct'))
  expect_identical(fetched[[1]], '/repos/mskcc/DeepSig/contents/inst/extdata/dlsig_torch/wes/')
  modelCache(root, 'gct', 'wes', 'v1.0', verbose = 0, backend = 'torch')
  expect_length(fetched, 1)
  expect_error(modelCache(root, 'gct', 'wes', 'v1.0', verbose = 0, backend = 'onnx'), 'Unknown backend')
  expect_false(dir.exists(file.path(root, 'torch')))
})

test_that('the torch backend scores through predict.py without loading tensorflow', {
  dir <- tempfile('torch model ')
  withr::defer(unlink(dir, recursive = TRUE))
  write_test_model(dir, 'torch')
  seen <- NULL
  local_mocked_bindings(dataTableLoaded = function() FALSE)
  local_mocked_bindings(
    import = function(module) stop('Unexpected import of ', module),
    import_from_path = function(module, path) {
      expect_identical(module, 'predict')
      expect_true(file.exists(file.path(path, 'predict.py')))
      list(predict_scores = function(model, counts) {
        seen <<- model
        matrix(0.9, nrow(counts), 1)
      })
    },
    .package = 'reticulate'
  )
  result <- DL.call(test_catalog(), model.dir = dir, backend = 'torch',
                    verbose = 0, progress.bar = FALSE)
  expect_identical(seen, file.path(dir, 'model.pt2'))
  expect_equal(result$score$SBS5, c(0.9, 0.9))
  expect_identical(result$ternary.call$SBS5, c('P', 'P'))
})

test_that('torch scores are called with thresholds.tsv', {
  dir <- tempfile('torch model ')
  withr::defer(unlink(dir, recursive = TRUE))
  write_test_model(dir, 'torch')
  local_mocked_bindings(dataTableLoaded = function() FALSE)
  local_mocked_bindings(
    import_from_path = function(...) list(predict_scores = function(model, counts) matrix(c(0.9, 0.5), 2, 1)),
    .package = 'reticulate')
  result <- DL.call(test_catalog(), model.dir = dir, backend = 'torch',
                    verbose = 0, progress.bar = FALSE)
  expect_identical(result$ternary.call$SBS5, c('P', 'I'))
  local_mocked_bindings(
    import_from_path = function(...) list(predict_scores = function(model, counts) matrix(c(0.1, 0.3), 2, 1)),
    .package = 'reticulate')
  result <- DL.call(test_catalog(), model.dir = dir, backend = 'torch',
                    verbose = 0, progress.bar = FALSE)
  expect_identical(result$ternary.call$SBS5, c('N', 'I'))
})

test_that('the torch backend explains missing torch and data.table conflicts', {
  dir <- tempfile('torch model ')
  withr::defer(unlink(dir, recursive = TRUE))
  write_test_model(dir, 'torch')
  local_mocked_bindings(dataTableLoaded = function() FALSE)
  local_mocked_bindings(import_from_path = function(...) stop('No module named torch'),
                        .package = 'reticulate')
  expect_error(DL.call(test_catalog(), model.dir = dir, backend = 'torch', verbose = 0),
               'needs the python module torch')
  skip_if_not(Sys.info()[['sysname']] == 'Darwin')
  local_mocked_bindings(dataTableLoaded = function() TRUE)
  expect_error(DL.call(test_catalog(), model.dir = dir, backend = 'torch', verbose = 0),
               'conflicts with python torch')
})

test_that('keras and torch backends refuse to share a python process', {
  dir <- tempfile('torch model ')
  withr::defer(unlink(dir, recursive = TRUE))
  write_test_model(dir, 'torch')
  local_mocked_bindings(dataTableLoaded = function() FALSE,
                        pythonModuleLoaded = function(module) module == 'tensorflow')
  expect_error(DL.call(test_catalog(), model.dir = dir, backend = 'torch', verbose = 0),
               'tensorflow is already loaded')
  keras <- tempfile('keras model ')
  withr::defer(unlink(keras, recursive = TRUE))
  write_test_model(keras)
  local_mocked_bindings(pythonModuleLoaded = function(module) module == 'torch')
  expect_error(DL.call(test_catalog(), model.dir = keras, verbose = 0),
               'torch is already loaded')
})

test_that('downloads default to a separate cache per backend', {
  withr::local_dir(withr::local_tempdir())
  local_mocked_bindings(modelFetch = function(model.path, ...) write_test_model(model.path, 'torch'),
                        dataTableLoaded = function() FALSE, pythonModuleLoaded = function(...) FALSE)
  local_mocked_bindings(
    import_from_path = function(...) list(predict_scores = function(model, counts) matrix(0.9, nrow(counts), 1)),
    .package = 'reticulate')
  DL.call(test_catalog(), cancer.type = 'gct', backend = 'torch', verbose = 0, progress.bar = FALSE)
  expect_true(dir.exists(file.path('.DeepSig_torch', 'impact', 'v1.0', 'gct')))
  expect_false(dir.exists(file.path('.DeepSig', 'impact')))
  local_mocked_bindings(modelFetch = function(model.path, ...) write_test_model(model.path))
  mock_python_models()
  DL.call(test_catalog(), cancer.type = 'gct', verbose = 0, progress.bar = FALSE)
  expect_true(dir.exists(file.path('.DeepSig', 'impact', 'v1.0', 'gct')))
  expect_error(modelCache('.DeepSig_torch', 'gct', 'impact', 'v1.0', verbose = 0, backend = 'keras'),
               'holds torch model files')
})
