test_that('all low-count samples retain their IDs and counts without Python', {
  root <- tempfile('low-count models ')
  withr::defer(unlink(root, recursive = TRUE))
  write_test_model(file.path(root, 'gct'))
  write.table(data.frame(S = 'SBS5', Precision.cutoff = c(0.9, 0.95), Threshold = c(0.5, 0.8)),
              file.path(root, 'gct', 'threshold_cut.txt'), sep = '\t', row.names = FALSE)
  local_mocked_bindings(import = function(...) stop('Python must not be loaded'), .package = 'reticulate')
  catalog <- test_catalog() * 0
  catalog[2, 1] <- 2
  for(platform in c('impact', 'wes')) for(npv in c(TRUE, FALSE)) {
    result <- DL.call(catalog, cancer.type = 'SEM', model.dir = file.path(root, 'gct'),
                      platform = platform, npv = npv, min.M = 3, verbose = 0)
    expect_named(result, c('score', 'ternary.call', 'exposure', 'ref.sig', 'threshold'))
    for(name in c('score', 'ternary.call', 'exposure')) {
      expect_identical(result[[name]]$sid, rownames(catalog))
      expect_equal(result[[name]]$M, c(0, 2))
      expect_true(all(is.na(result[[name]][, 'SBS5'])))
    }
    expect_identical(names(result$score), c('sid', 'M', 'SBS5'))
    expect_identical(result$ref.sig, read.table(file.path(root, 'gct', 'refsig.txt'), header = TRUE, sep = '\t'))
  }
})

test_that('zero-row and unlabelled low-count catalogs have a defined result', {
  root <- tempfile('empty models ')
  withr::defer(unlink(root, recursive = TRUE))
  write_test_model(file.path(root, 'gct'))
  local_mocked_bindings(import = function(...) stop('Python must not be loaded'), .package = 'reticulate')
  result <- DL.call(test_catalog()[FALSE, , drop = FALSE], cancer.type = 'gct', model.dir = file.path(root, 'gct'), verbose = 0)
  for(name in c('score', 'ternary.call', 'exposure')) {
    expect_equal(nrow(result[[name]]), 0)
    expect_named(result[[name]], c('sid', 'M', 'SBS5'))
  }
  catalog <- unname(test_catalog() * 0)
  result <- DL.call(catalog, cancer.type = 'gct', model.dir = file.path(root, 'gct'), verbose = 0)
  expect_identical(result$score$sid, c('1', '2'))
  expect_equal(result$score$M, c(0, 0))
})

test_that('unassessed samples use the correct managed platform cache without Python', {
  root <- tempfile('managed low-count models ')
  withr::defer(unlink(root, recursive = TRUE))
  local_mocked_bindings(modelFetch = function(model.path, ...) write_test_model(model.path))
  local_mocked_bindings(import = function(...) stop('Python must not be loaded'), .package = 'reticulate')
  catalog <- test_catalog() * 0
  for(platform in c('impact', 'wes')) {
    result <- DL.call(catalog, cancer.type = 'SEM', model.path = root,
                      platform = platform, min.M = 3, verbose = 0)
    expect_identical(result$score$sid, rownames(catalog))
    expect_equal(result$score$M, c(0, 0))
    expect_true(all(is.na(result$score$SBS5)))
    expect_true(file.exists(file.path(root, platform, 'v1.0', 'gct', '.deepsig-model.json')))
    expect_equal(DL.call(catalog, cancer.type = 'SEM', model.path = root,
                         platform = platform, min.M = 3, verbose = 0), result)
  }
})

test_that('mixed inputs retain order and do not change eligible sample results', {
  root <- tempfile('mixed models ')
  withr::defer(unlink(root, recursive = TRUE))
  write_test_model(file.path(root, 'gct'))
  mock_python_models()
  eligible <- test_catalog()
  catalog <- rbind(low1 = eligible[1, ] * 0, eligible[1, ],
                   low2 = eligible[1, ] * 0, eligible[2, ])
  rownames(catalog) <- c('low1', 'sample1', 'low2', 'sample2')
  catalog['low2', 1] <- 2
  for(platform in c('impact', 'wes')) {
    set.seed(1)
    expected <- DL.call(eligible, cancer.type = 'gct', model.dir = file.path(root, 'gct'),
                        platform = platform, min.M = 3, verbose = 0, progress.bar = FALSE)
    set.seed(1)
    result <- DL.call(catalog, cancer.type = 'SEM', model.dir = file.path(root, 'gct'),
                      platform = platform, min.M = 3, verbose = 0, progress.bar = FALSE)
    for(name in c('score', 'ternary.call', 'exposure')) {
      expect_identical(result[[name]]$sid, rownames(catalog))
      expect_equal(result[[name]]$M, c(0, 96, 2, 96))
      expect_true(all(is.na(result[[name]][c('low1', 'low2'), 'SBS5'])))
      expect_equal(result[[name]][rownames(eligible), ], expected[[name]])
    }
  }
})
