context("compiled model output tables")

test_that("RS_tab is invariant to regressor order in z_name for pure change model", {
  data(nkpc)
  m1 <- dofix("inf", c("inflag", "ygap"), data = nkpc, fixn = 3, eps1 = 0.1)
  m2 <- dofix("inf", c("ygap", "inflag"), data = nkpc, fixn = 3, eps1 = 0.1)

  expect_equal(m1$date, m2$date)
  expect_equal(
    m1$tab$RS_tab[c("Const (SE)", "ygap (SE)", "inflag (SE)"), ],
    m2$tab$RS_tab
  )

  # Verify Regime 1 entries match direct OLS on the first regime rather than transposed beta
  r1_coef <- coef(lm(inf ~ inflag + ygap, data = nkpc[seq_len(m1$date[1, 1]), ]))
  expect_true(startsWith(m1$tab$RS_tab["Const (SE)", "Regime 1"], format(round(r1_coef[["(Intercept)"]], 3), nsmall = 3)))
  expect_true(startsWith(m1$tab$RS_tab["inflag (SE)", "Regime 1"], format(round(r1_coef[["inflag"]], 3), nsmall = 3)))
  expect_true(startsWith(m1$tab$RS_tab["ygap (SE)", "Regime 1"], format(round(r1_coef[["ygap"]], 3), nsmall = 3)))
})

test_that("RS_tab and FS_tab map coefficients accurately in partial change model", {
  data(nkpc)
  p1 <- dofix("inf", c("inflag", "ygap"), x_name = "lbs", data = nkpc, fixn = 1, eps1 = 0.1)
  p2 <- dofix("inf", c("ygap", "inflag"), x_name = "lbs", data = nkpc, fixn = 1, eps1 = 0.1)

  expect_equal(p1$date, p2$date)
  expect_equal(
    p1$tab$RS_tab[c("Const (SE)", "ygap (SE)", "inflag (SE)"), ],
    p2$tab$RS_tab
  )
  expect_equal(p1$tab$FS_tab, p2$tab$FS_tab)

  # Verify full-sample x coefficient is placed in FS_tab rather than shifted into RS_tab
  reg2 <- seq_len(nrow(nkpc)) > p1$date[1, 1]
  full_lm <- coef(lm(inf ~ lbs + inflag + ygap + reg2 + reg2:(inflag + ygap), data = nkpc))
  expect_true(startsWith(p1$tab$FS_tab["Full sample", "lbs (SE)"], format(round(full_lm[["lbs"]], 3), nsmall = 3)))
  expect_true(startsWith(p1$tab$RS_tab["Const (SE)", "Regime 1"], format(round(full_lm[["(Intercept)"]], 3), nsmall = 3)))
})
