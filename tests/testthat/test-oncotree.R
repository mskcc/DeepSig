test_that('germ-cell OncoTree codes resolve to the gct model', {
  codes <- c('SEM', 'NSGCT', 'MGCT', 'GCTSTM', 'EMBCA', 'TYST', 'TCCA', 'TT',
             'EGCT', 'BGCT', 'BMGCT', 'GMN', 'OGCT', 'OMGCT', 'ODYS', 'VGCT', 'VMGCT')
  for (code in codes) {
    expect_identical(oncoTree(code), 'gct', info = code)
    expect_identical(oncoTree(tolower(code)), 'gct', info = tolower(code))
  }
})

test_that('ordinary tissue mappings return supported model identifiers', {
  expected <- c(IDC = 'breast', COAD = 'colorect', LUAD = 'nsclc',
                CSCLC = 'sclc', HGSOC = 'ovary', PRAD = 'prostate',
                TESTIS = 'pancancer', VULVA = 'pancancer', PLEURA = 'pancancer')
  for (code in names(expected)) {
    expect_identical(oncoTree(code), unname(expected[code]), info = code)
  }
})

test_that('unknown OncoTree codes fail with an actionable error', {
  expect_error(oncoTree('NOT_A_CODE'), 'not in Oncotree codes')
})
