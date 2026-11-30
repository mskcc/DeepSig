test_that('germ-cell aliases reproduce explicit gct inference with real models', {
  skip_if(Sys.getenv('DEEPSIG_TEST_INFERENCE') != 'true',
          'Set DEEPSIG_TEST_INFERENCE=true to run the TensorFlow integration test')
  root <- Sys.getenv('DEEPSIG_TEST_MODEL_PATH')
  expect_true(dir.exists(file.path(root, 'gct')))
  local_mocked_bindings(modelFetch = function(...) stop('Unexpected download'))
  reference <- read.table(file.path(root, 'gct', 'refsig.txt'), header = TRUE, sep = '\t')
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
