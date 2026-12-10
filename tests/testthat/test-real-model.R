test_that('germ-cell aliases reproduce explicit gct inference with real models', {
  skip_if(Sys.getenv('DEEPSIG_TEST_INFERENCE') != 'true',
          'Set DEEPSIG_TEST_INFERENCE=true to run the TensorFlow integration test')
  source <- file.path(Sys.getenv('DEEPSIG_TEST_MODEL_PATH'), 'gct')
  expect_true(dir.exists(source))
  root <- tempfile('real cached models ')
  withr::defer(unlink(root, recursive = TRUE))
  local_mocked_bindings(modelFetch = function(model.path, ...) {
    file.copy(list.files(source, full.names = TRUE), model.path, recursive = TRUE)
  })
  reference <- read.table(file.path(source, 'refsig.txt'), header = TRUE, sep = '\t')
  catalog <- rbind(sample1 = round(reference[, 1] * 200),
                   sample2 = round(reference[, 2] * 200))
  colnames(catalog) <- rownames(reference)
  withr::local_seed(1)
  expected <- DL.call(catalog, cancer.type = 'gct', model.path = root,
                      verbose = 0, progress.bar = FALSE)
  expect_true(all(is.finite(as.matrix(expected$score[, -c(1, 2)]))))
  for (code in c('SEM', 'nsgct', 'MGCT')) {
    set.seed(1) # Use the same random initialization for exposure fitting.
    result <- DL.call(catalog, cancer.type = code, model.path = root,
                      verbose = 0, progress.bar = FALSE)
    expect_equal(result, expected, tolerance = 1e-6, info = code)
  }
})

test_that('real WES and IMPACT predictions stay separate in one cache', {
  skip_if(Sys.getenv('DEEPSIG_TEST_INFERENCE') != 'true',
          'Set DEEPSIG_TEST_INFERENCE=true to run the TensorFlow integration test')
  impact <- Sys.getenv('DEEPSIG_TEST_MODEL_PATH')
  wes <- Sys.getenv('DEEPSIG_TEST_WES_MODEL_PATH', file.path(dirname(impact), 'wes', 'v1.0'))
  sources <- c(impact = file.path(impact, 'gct'), wes = file.path(wes, 'gct'))
  expect_true(dir.exists(sources[['impact']]))
  expect_true(dir.exists(sources[['wes']]))
  root <- tempfile('real platform models ')
  withr::defer(unlink(root, recursive = TRUE))
  dir.create(file.path(root, 'gct'), recursive = TRUE)
  file.copy(list.files(sources[['impact']], full.names = TRUE), file.path(root, 'gct'))
  downloads <- character()
  local_mocked_bindings(modelFetch = function(platform, model.path, ...) {
    downloads <<- c(downloads, platform)
    file.copy(list.files(sources[[platform]], full.names = TRUE), model.path, recursive = TRUE)
  })
  reference <- read.table(file.path(sources[['impact']], 'refsig.txt'), header = TRUE, sep = '\t')
  catalog <- rbind(sample1 = round(reference[, 1] * 200), sample2 = round(reference[, 2] * 200))
  colnames(catalog) <- rownames(reference)
  withr::local_seed(1)
  expected <- lapply(names(sources), function(platform) {
    set.seed(1)
    DL.call(catalog, cancer.type = 'gct', platform = platform, model.dir = sources[[platform]],
            verbose = 0, progress.bar = FALSE)
  })
  names(expected) <- names(sources)
  expect_false(isTRUE(all.equal(expected$impact, expected$wes, tolerance = 1e-6)))
  for (platform in c('impact', 'wes', 'impact', 'wes')) {
    set.seed(1)
    actual <- DL.call(catalog, cancer.type = 'SEM', platform = platform, model.path = root,
                      verbose = 0, progress.bar = FALSE)
    expect_equal(actual, expected[[platform]], tolerance = 1e-6, info = platform)
  }
  expect_identical(downloads, c('impact', 'wes'))
})
