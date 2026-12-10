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
