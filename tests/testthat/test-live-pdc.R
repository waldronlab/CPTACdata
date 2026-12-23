# Queries the live PDC, with no fallback, to catch outages and API changes.
# Skipped unless CPTACDATA_LIVE_TESTS=true, which .github/workflows/pdc-live.yml
# sets every week. That workflow also accepts the PDC Data Use Agreement.
skipUnlessLive <- function() {
    skip_if_not(
        identical(Sys.getenv("CPTACDATA_LIVE_TESTS"), "true"),
        "CPTACDATA_LIVE_TESTS is not 'true'"
    )
    # other test files leave recorded responses in the session cache
    rm(list = ls(.pdcCache, all.names = TRUE), envir = .pdcCache)
}

test_that("appendCPTAC() adds the BRCA proteome from the live PDC", {
    skipUnlessLive()
    mae <- appendCPTAC(mockMAE(brcaPatients, "brca"), fraction = "Proteome")
    expect_true("CPTAC_Proteome" %in% names(mae))
    proteome <- mae[["CPTAC_Proteome"]]
    expect_setequal(proteome[["case_submitter_id"]], brcaPatients)
    expect_true(
        all(c("TCGA-C8-A131-01A.1", "TCGA-C8-A131-01A.2") %in%
            colnames(proteome))
    )
    expect_gt(nrow(proteome), 5000L)
    values <- SummarizedExperiment::assay(proteome, "log2_ratio")
    expect_true(is.numeric(values))
    expect_lt(mean(is.na(values)), 0.5)
    expect_true(
        nzchar(S4Vectors::metadata(proteome)[["pdc_study_version"]])
    )
})

test_that("getCPTAC() finds the CCRCC studies in the live PDC", {
    skipUnlessLive()
    summary <- getCPTAC("CPTAC CCRCC Discovery Study", dry_run = TRUE)
    proteome <- summary[summary[["experiment"]] == "Proteome", ]
    expect_identical(nrow(proteome), 1L)
    expect_true(proteome[["quant_available"]])
    expect_gt(proteome[["patients"]], 50L)
})
