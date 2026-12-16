# Most tests use small simulated samples; the sample-size warnings are tested
# explicitly in test-inference-warnings.R.
options(recurSurvTests.min_arm = 0, recurSurvTests.perm_warn_n = Inf,
        recurSurvTests.min_nu = 0)
