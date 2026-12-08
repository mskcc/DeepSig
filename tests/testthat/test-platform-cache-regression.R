for (order in list(c('impact', 'wes'), c('wes', 'impact'))) {
  test_that(paste('switching platforms keeps both models:', paste(order, collapse = ' then ')), {
    root <- tempfile('platform models ')
    withr::defer(unlink(root, recursive = TRUE))
    loaded <- mock_python_models()
    downloads <- character()
    local_mocked_bindings(modelFetch = function(cancer.type, platform, model.path, ...) {
      downloads <<- c(downloads, platform)
      write_test_model(model.path)
    })
    for (platform in rep(order, 2)) {
      DL.call(test_catalog(), cancer.type = 'gct', platform = platform,
              model.path = root, verbose = 0, progress.bar = FALSE)
    }
    expect_identical(downloads, order)
    expect_identical(loaded$paths, file.path(root, rep(order, 2), 'v1.0', 'gct', 'SBS5.keras'))
  })
}

test_that('model versions have separate caches', {
  root <- tempfile('version models ')
  withr::defer(unlink(root, recursive = TRUE))
  loaded <- mock_python_models()
  downloads <- character()
  local_mocked_bindings(modelFetch = function(version, model.path, ...) {
    downloads <<- c(downloads, version)
    write_test_model(model.path)
  })
  for (version in c('v1.0', 'v2.0', 'v1.0')) {
    DL.call(test_catalog(), cancer.type = 'gct', version = version,
            model.path = root, verbose = 0, progress.bar = FALSE)
  }
  expect_identical(downloads, c('v1.0', 'v2.0'))
  expect_identical(loaded$paths, file.path(root, 'impact', c('v1.0', 'v2.0', 'v1.0'), 'gct', 'SBS5.keras'))
})

test_that('a cached model cannot bypass platform validation', {
  root <- tempfile('legacy cache ')
  withr::defer(unlink(root, recursive = TRUE))
  write_test_model(file.path(root, 'gct'))
  mock_python_models()
  expect_error(DL.call(test_catalog(), cancer.type = 'gct', platform = 'typo',
                       model.path = root, verbose = 0, progress.bar = FALSE), 'Unknown platform')
})

test_that('a cached model cannot bypass source validation', {
  root <- tempfile('source models ')
  withr::defer(unlink(root, recursive = TRUE))
  mock_python_models()
  local_mocked_bindings(modelFetch = function(model.path, ...) write_test_model(model.path))
  DL.call(test_catalog(), cancer.type = 'gct', model.path = root, verbose = 0, progress.bar = FALSE)
  expect_error(DL.call(test_catalog(), cancer.type = 'gct', model.path = root,
                       url = 'https://different.example', verbose = 0, progress.bar = FALSE),
               'mismatched model cache')
})
