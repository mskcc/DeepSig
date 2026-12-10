test_that('legacy caches are used only through an explicit model.dir', {
  root <- tempfile('legacy models ')
  withr::defer(unlink(root, recursive = TRUE))
  legacy <- write_test_model(file.path(root, 'gct'))
  checksum <- tools::md5sum(file.path(legacy, 'refsig.txt'))
  loaded <- mock_python_models()
  local_mocked_bindings(modelFetch = function(model.path, ...) write_test_model(model.path))
  DL.call(test_catalog(), cancer.type = 'gct', platform = 'wes', model.path = root,
          verbose = 0, progress.bar = FALSE)
  expect_identical(tail(loaded$paths, 1), file.path(root, 'wes', 'v1.0', 'gct', 'SBS5.keras'))
  expect_identical(tools::md5sum(file.path(legacy, 'refsig.txt')), checksum)
  local_mocked_bindings(modelFetch = function(...) stop('Unexpected download'))
  DL.call(test_catalog(), cancer.type = 'gct', platform = 'wes', model.dir = legacy,
          verbose = 0, progress.bar = FALSE)
  expect_identical(tail(loaded$paths, 1), file.path(legacy, 'SBS5.keras'))
})

test_that('managed provenance is checked even when the directory is explicit', {
  root <- tempfile('managed models ')
  withr::defer(unlink(root, recursive = TRUE))
  directory <- prime_test_cache(root, platform = 'impact')
  mock_python_models()
  expect_error(DL.call(test_catalog(), cancer.type = 'gct', platform = 'wes',
                       model.dir = directory, verbose = 0, progress.bar = FALSE),
               'mismatched model cache')
})

test_that('changed or missing model files fail cache validation', {
  root <- tempfile('integrity models ')
  withr::defer(unlink(root, recursive = TRUE))
  directory <- prime_test_cache(root)
  mock_python_models()
  local_mocked_bindings(modelFetch = function(...) stop('Unexpected download'))
  writeLines('changed weights', file.path(directory, 'SBS5.keras'))
  expect_error(DL.call(test_catalog(), cancer.type = 'gct', model.path = root,
                       verbose = 0, progress.bar = FALSE), 'Unverified')
  unlink(file.path(directory, 'SBS5.keras'))
  expect_error(DL.call(test_catalog(), cancer.type = 'gct', model.path = root,
                       verbose = 0, progress.bar = FALSE), 'Unverified')
})

test_that('untracked files cannot shadow verified nested model weights', {
  root <- tempfile('shadowed models ')
  withr::defer(unlink(root, recursive = TRUE))
  local_mocked_bindings(modelFetch = function(model.path, ...) {
    write_test_model(model.path)
    dir.create(file.path(model.path, 'SBS5'))
    file.rename(file.path(model.path, 'SBS5.keras'),
                file.path(model.path, 'SBS5', 'SBS5.keras'))
  })
  directory <- modelCache(root, 'gct', 'impact', 'v1.0', verbose = 0)
  expect_no_error(checkModelCache(directory, list(platform = 'impact')))
  writeLines('unverified replacement weights', file.path(directory, 'SBS5.keras'))
  loaded <- mock_python_models()
  expect_error(DL.call(test_catalog(), cancer.type = 'gct', model.path = root,
                       verbose = 0, progress.bar = FALSE), 'Unverified')
  expect_length(loaded$paths, 0)
  unlink(file.path(directory, 'SBS5.keras'))
  expect_no_error(checkModelCache(directory, list(platform = 'impact')))
})

test_that('missing or malformed cache manifests are rejected', {
  root <- tempfile('manifest models ')
  withr::defer(unlink(root, recursive = TRUE))
  directory <- prime_test_cache(root)
  metadata <- file.path(directory, '.deepsig-model.json')
  mock_python_models()
  local_mocked_bindings(modelFetch = function(...) stop('Unexpected download'))
  for (contents in c('not json', '{}', '{"format":1,"request":1,"files":1}')) {
    writeLines(contents, metadata)
    expect_error(DL.call(test_catalog(), cancer.type = 'gct', model.path = root,
                         verbose = 0, progress.bar = FALSE), 'Unverified')
  }
  unlink(metadata)
  expect_error(DL.call(test_catalog(), cancer.type = 'gct', model.path = root,
                       verbose = 0, progress.bar = FALSE), 'Unverified')
})

test_that('a failed or incomplete download is not published and can be retried', {
  root <- tempfile('partial models ')
  withr::defer(unlink(root, recursive = TRUE))
  mock_python_models()
  local_mocked_bindings(modelFetch = function(model.path, ...) {
    write_test_model(model.path)
    stop('Download interrupted')
  })
  expect_error(DL.call(test_catalog(), cancer.type = 'gct', model.path = root,
                       verbose = 0, progress.bar = FALSE), 'Download interrupted')
  expect_false(dir.exists(file.path(root, 'impact', 'v1.0', 'gct')))
  expect_length(list.files(file.path(root, 'impact', 'v1.0'), all.files = TRUE, no.. = TRUE), 0)
  local_mocked_bindings(modelFetch = function(model.path, ...) {
    write_test_model(model.path)
    unlink(file.path(model.path, 'SBS5.keras'))
  })
  expect_error(DL.call(test_catalog(), cancer.type = 'gct', model.path = root,
                       verbose = 0, progress.bar = FALSE), 'weights are missing')
  expect_false(dir.exists(file.path(root, 'impact', 'v1.0', 'gct')))
  local_mocked_bindings(modelFetch = function(model.path, ...) write_test_model(model.path))
  expect_no_error(DL.call(test_catalog(), cancer.type = 'gct', model.path = root,
                          verbose = 0, progress.bar = FALSE))
})

test_that('version directory names cannot escape the cache root', {
  root <- tempfile('invalid version ')
  withr::defer(unlink(root, recursive = TRUE))
  mock_python_models()
  local_mocked_bindings(modelFetch = function(...) stop('Unexpected download'))
  for (version in c('..', '../outside', '/absolute')) {
    expect_error(DL.call(test_catalog(), cancer.type = 'gct', model.path = root,
                         version = version, verbose = 0, progress.bar = FALSE), 'version must be')
  }
  expect_false(dir.exists(root))
})

test_that('NA model.path uses a platform-specific temporary cache', {
  root <- file.path(tempdir(), 'DeepSig')
  withr::defer(unlink(root, recursive = TRUE))
  local_mocked_bindings(modelFetch = function(model.path, ...) write_test_model(model.path))
  directory <- modelCache(NA, 'gct', 'wes', 'v1.0', verbose = 0)
  expect_identical(directory, file.path(root, 'wes', 'v1.0', 'gct'))
  expect_true(file.exists(file.path(directory, '.deepsig-model.json')))
})

test_that('manually placed models are used only after modelRegister', {
  root <- tempfile('manual models ')
  withr::defer(unlink(root, recursive = TRUE))
  directory <- write_test_model(file.path(root, 'impact', 'v1.0', 'gct'))
  loaded <- mock_python_models()
  local_mocked_bindings(modelFetch = function(...) stop('Unexpected download'))
  call <- function() DL.call(test_catalog(), cancer.type = 'gct', model.path = root,
                             verbose = 0, progress.bar = FALSE)
  expect_error(call(), 'modelRegister')
  expect_error(modelRegister('gct', model.path = file.path(root, 'missing')), 'does not exist')
  expect_identical(modelRegister('GCT', model.path = root), directory)
  expect_no_error(call())
  expect_identical(tail(loaded$paths, 1), file.path(directory, 'SBS5.keras'))
  expect_error(modelRegister('gct', model.path = root), 'already registered')
  writeLines('changed weights', file.path(directory, 'SBS5.keras'))
  expect_error(call(), 'Unverified')
  modelRegister('gct', model.path = root, overwrite = TRUE)
  expect_no_error(call())
})

test_that('modelRegister validates files and a registered cache is tied to its backend', {
  root <- tempfile('manual torch models ')
  withr::defer(unlink(root, recursive = TRUE))
  incomplete <- file.path(root, 'impact', 'v1.0', 'gct')
  dir.create(incomplete, recursive = TRUE)
  expect_error(modelRegister('gct', model.path = root), 'refsig.txt')
  expect_false(file.exists(file.path(incomplete, '.deepsig-model.json')))
  torch <- write_test_model(file.path(root, 'impact', 'v1.0', 'gct'), 'torch')
  expect_error(modelRegister('gct', model.path = root, backend = 'tensorflow'), 'Unknown backend')
  expect_identical(modelRegister('gct', model.path = root, backend = 'torch'), torch)
  local_mocked_bindings(modelFetch = function(...) stop('Unexpected download'))
  expect_identical(modelCache(root, 'gct', 'impact', 'v1.0', verbose = 0, backend = 'torch'), torch)
  expect_error(modelCache(root, 'gct', 'impact', 'v1.0', verbose = 0), 'Unverified')
})

test_that('torch models with a damaged reference or mismatched thresholds are rejected', {
  root <- tempfile('damaged torch models ')
  withr::defer(unlink(root, recursive = TRUE))
  directory <- write_test_model(file.path(root, 'impact', 'v1.0', 'gct'), 'torch')
  expect_no_error(checkModelFiles(directory, 'torch'))
  writeLines('../../survey2/gct/output/gct_gih_refsig.txt', file.path(directory, 'refsig.txt'))
  expect_error(suppressWarnings(modelRegister('gct', model.path = root, backend = 'torch')), '96 rows')
  write_test_model(directory, 'torch')
  write.table(data.frame(signature = 'SBS1', threshold_precision = 0.8, threshold_npv = 0.3),
              file.path(directory, 'thresholds.tsv'), sep = '\t', row.names = FALSE)
  expect_error(modelRegister('gct', model.path = root, backend = 'torch'), 'same signatures')
  expect_false(file.exists(file.path(directory, '.deepsig-model.json')))
})
