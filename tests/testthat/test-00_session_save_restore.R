### ============================================================================
### [00_session_save_restore] non-regression tests of the session save/restore
### ----------------------------------------------------------------------------
# Prototype tests: check that saving then loading a session gives back exactly
# the same RflomicsMAE, and that the interface rea.values derived from the MAE are
# correct. Fast (proteomics + metabolomics only, no coseq).

library(testthat)
library(RFLOMICS)

data(ecoseed.mae)

factorInfo <- data.frame(
    "factorName" = c("Repeat", "temperature", "imbibition"),
    "factorType" = c("batch", "Bio", "Bio")
)

MAE <- createRflomicsMAE(projectName = "Tests",
                         omicsData   = ecoseed.mae,
                         omicsTypes  = c("RNAseq", "proteomics", "metabolomics"),
                         factorInfo  = factorInfo)

# helper: save with the same format as the interface, then read it back
.saveAndRead <- function(object) {
    f <- tempfile(fileext = ".RData")
    on.exit(unlink(f))
    rflomics.MAE <- object
    save(rflomics.MAE, file = f)
    RFLOMICS:::.readSessionFile(f)
}

test_that("rea.values of a freshly loaded MAE are all FALSE", {
    rv <- RFLOMICS:::.reaValuesFromMAE(MAE, "protetest", "proteomics")
    expect_false(rv$process)
    expect_false(rv$diffAnal)
    expect_false(rv$diffValid)
    expect_false(rv$coExpAnal)
    expect_false(rv$DiffExp)
    expect_false(rv$CoExp)
    expect_null(rv$DiffValidContrast)
    expect_equal(rv$omicsType, "proteomics")
})

# ---- analyses ----
formulae <- generateModelFormulae(MAE)
MAE <- setModelFormula(MAE, modelFormula = formulae[[1]])
Contrasts.List <- generateExpressionContrast(MAE)
MAE <- setSelectedContrasts(MAE, contrastList = Contrasts.List$simple[1:3, ])

MAE <- MAE |>
    runDataProcessing(SE.name = "protetest", samples = NULL,
                      normalize = list(normMethod = "none"),
                      transform = list(transformMethod = "none")) |>
    runDataProcessing(SE.name = "metatest", samples = NULL,
                      normalize = list(normMethod = NULL),
                      transform = list(transformMethod = "log2")) |>
    runDiffAnalysis(SE.name = "protetest", p.adj.method = "BH",
                    method = "limmalmFit", p.adj.cutoff = 0.05,
                    logFC.cutoff = 0)

MAE[["protetest"]] <-
    setValidContrasts(MAE[["protetest"]],
                      contrastList = getSelectedContrasts(MAE[["protetest"]])[1:2, ])

test_that("rea.values are derived from the analyses stored in the MAE", {
    prot <- RFLOMICS:::.reaValuesFromMAE(MAE, "protetest", "proteomics")
    expect_true(prot$process)
    expect_true(prot$diffAnal)
    expect_true(prot$diffValid)
    expect_false(prot$coExpAnal)
    expect_equal(prot$DiffValidContrast$contrastName,
                 getValidContrasts(MAE[["protetest"]])$contrastName)

    meta <- RFLOMICS:::.reaValuesFromMAE(MAE, "metatest", "metabolomics")
    expect_true(meta$process)
    expect_false(meta$diffAnal)

    rna <- RFLOMICS:::.reaValuesFromMAE(MAE, "RNAtest", "RNAseq")
    expect_false(rna$process)
})

test_that("the session summary lists the analyses per dataset", {
    summ <- RFLOMICS:::.sessionSummaryTable(MAE)
    expect_equal(nrow(summ), length(names(MAE)))
    rownames(summ) <- summ$Dataset
    expect_match(summ["protetest", "Diff. analysis"], "^2 validated contrast")
    expect_equal(summ["metatest", "Diff. analysis"], "-")
    expect_equal(summ["RNAtest", "Pre-processing"], "-")
    expect_match(summ["protetest", "Pre-processing"], "^done")
    expect_match(summ["metatest", "Pre-processing"], "^done \\(log2")
    expect_false(grepl("DE features", summ["protetest", "Diff. analysis"]))
    expect_equal(RFLOMICS:::.sessionIntegrationSummary(MAE), "Integration: none.")
})

test_that("save -> load gives back the same MAE", {
    res <- .saveAndRead(MAE)
    expect_null(res$error)
    expect_null(res$warning)
    expect_equal(res$object, MAE)
})

test_that("save -> load -> save is idempotent", {
    res1 <- .saveAndRead(MAE)
    res2 <- .saveAndRead(res1$object)
    expect_identical(res2$object, res1$object)
})

test_that("a bare RflomicsMAE saved with saveRDS() is accepted", {
    f <- tempfile(fileext = ".rds")
    on.exit(unlink(f))
    saveRDS(MAE, f)
    res <- RFLOMICS:::.readSessionFile(f)
    expect_null(res$error)
    expect_equal(res$object, MAE)
})

test_that("the .MAE.RData of the results archive is accepted", {
    # same file as written by generateReport()
    d <- tempfile("archive_"); dir.create(file.path(d, "2026_12_08_Tests"),
                                          recursive = TRUE)
    on.exit(unlink(d, recursive = TRUE))
    rdata <- file.path(d, "2026_12_08_Tests", "Tests.MAE.RData")
    rflomics.MAE <- MAE
    save(rflomics.MAE, file = rdata)

    res <- RFLOMICS:::.readSessionFile(rdata)
    expect_null(res$error)
    expect_equal(res$object, MAE)

    # and the .tar.gz archive itself
    archive <- file.path(d, "results.tar.gz")
    owd <- setwd(d)
    utils::tar("results.tar.gz", files = "2026_12_08_Tests",
               compression = "gzip", tar = "internal")
    setwd(owd)
    res <- RFLOMICS:::.readSessionFile(archive)
    expect_null(res$error)
    expect_equal(res$object, MAE)
})

test_that("invalid files are rejected", {
    f <- tempfile(fileext = ".rds")
    on.exit(unlink(f))

    saveRDS(list(a = 1), f)
    expect_match(RFLOMICS:::.readSessionFile(f)$error, "RflomicsMAE")

    # list wrapping a MAE (old session format) is not accepted any more
    saveRDS(list(format = "RFLOMICS-session", object = MAE), f)
    expect_match(RFLOMICS:::.readSessionFile(f)$error, "RflomicsMAE")

    writeLines("not an rds", f)
    expect_match(RFLOMICS:::.readSessionFile(f)$error, "cannot be read")
})

test_that("a version mismatch gives a warning, not an error", {
    MAE2 <- MAE
    metadata(MAE2)$rflomicsVersion <- package_version("0.0.1")
    res <- .saveAndRead(MAE2)
    expect_null(res$error)
    expect_match(res$warning, "0.0.1")
})

# ---- two datasets of the same type, with a custom enrichment ----
# Fast: proteomics only (limma, 2 contrasts) and a small inline annotation.
# (warnings about dropped experiments and column order are expected here)
mae2 <- suppressWarnings(ecoseed.mae[, , "protetest"])
mae2 <- suppressWarnings(
    c(mae2, protB = ecoseed.mae[["protetest"]][seq_len(200), ],
      mapFrom = "protetest"))
names(mae2)[1] <- "protA"
MAE2 <- createRflomicsMAE(projectName = "TwoProt",
                          omicsData   = mae2,
                          omicsTypes  = c("proteomics", "proteomics"),
                          factorInfo  = factorInfo)
MAE2 <- setModelFormula(MAE2, modelFormula = generateModelFormulae(MAE2)[[1]])
MAE2 <- setSelectedContrasts(
    MAE2, contrastList = generateExpressionContrast(MAE2)$simple[1:2, ])
for (dataset in c("protA", "protB"))
    MAE2 <- MAE2 |>
        runDataProcessing(SE.name = dataset, samples = NULL,
                          normalize = list(normMethod = "none"),
                          transform = list(transformMethod = "none")) |>
        runDiffAnalysis(SE.name = dataset, p.adj.method = "BH",
                        method = "limmalmFit", p.adj.cutoff = 0.05,
                        logFC.cutoff = 0)
MAE2[["protA"]] <-
    setValidContrasts(MAE2[["protA"]],
                      contrastList = getSelectedContrasts(MAE2[["protA"]]))
customAnnot <- data.frame(gene = rownames(MAE2[["protA"]])[1:40],
                          term = rep(c("term1", "term2"), 20),
                          name = rep(c("Term 1", "Term 2"), 20))
MAE2 <- runAnnotationEnrichment(MAE2, SE.name = "protA", database = "custom",
                                annotation = customAnnot, pvalueCutoff = 1)

test_that("two datasets of the same type are restored separately", {
    res <- .saveAndRead(MAE2)
    expect_null(res$error)
    expect_equal(res$object, MAE2)
    omicList <- metadata(res$object)$omicList
    expect_equal(names(omicList), "proteomics")
    expect_equal(unname(unlist(omicList)), c("protA", "protB"))

    protA <- RFLOMICS:::.reaValuesFromMAE(res$object, "protA", "proteomics")
    expect_true(protA$diffValid)
    expect_true(protA$DiffExp)
    protB <- RFLOMICS:::.reaValuesFromMAE(res$object, "protB", "proteomics")
    expect_true(protB$diffAnal)
    expect_false(protB$diffValid)
    expect_false(protB$DiffExp)

    summ <- RFLOMICS:::.sessionSummaryTable(res$object)
    rownames(summ) <- summ$Dataset
    expect_equal(summ$Dataset, c("protA", "protB"))
    expect_equal(summ$Features, c(nrow(MAE2[["protA"]]), 200L))
    expect_match(summ["protA", "Diff. analysis"], "^2 validated contrast")
    expect_match(summ["protB", "Diff. analysis"], "^run, not validated")
    expect_equal(summ["protA", "Enrichment"], "DiffExp: custom")
    expect_equal(summ["protB", "Enrichment"], "-")
})

# ---- integration parameters pre-filled after a restore ----
# Fast: fake mixOmics settings, no integration is run.
test_that("integration selection and settings are restored", {
    contr <- getValidContrasts(MAE[["protetest"]])$contrastName[1]
    MAEint <- setMixOmics(MAE, list(
        temperature = list(),
        settings = list(
            scale_views = FALSE, ncomp = 3, sparsity = TRUE,
            cases_to_try = 4, selectedResponse = "temperature",
            selectData = c("protetest", "metatest"),
            selectionMethod = list(
                protetest = c(method = "diff", operation = "intersection"),
                metatest  = c(method = "CV", operation = "none")),
            selectionDetails = list(
                protetest = list(contrasts = contr),
                metatest  = list(numberFeat = 7)))))

    rea.values <- shiny::reactiveValues(datasetProcess = NULL,
                                        datasetDiff    = "protetest",
                                        restoreCounter = 0)
    server <- function(id) shiny::moduleServer(id, function(input, output, session) {
        session$userData$FlomicsMultiAssay <- MAEint
        RFLOMICS:::.modIntegrationAnalysis(input, output, session,
                                           rea.values = rea.values,
                                           method = "mixOmics")
    })
    shiny::testServer(server, {
        session$flushReact()
        rea.values$datasetProcess <- c("protetest", "metatest")
        rea.values$restoreCounter <- 1
        # the fake results give warnings in the result plots
        suppressWarnings(session$flushReact())

        selData <- output$selectDataUI$html
        expect_match(selData, 'value="protetest" checked')
        expect_match(selData, 'value="metatest" checked')

        session$setInputs(selectData = c("protetest", "metatest"))
        selVar <- as.character(output$selectVariablesUI$html)
        expect_match(selVar, 'value="diff" checked')
        expect_match(selVar, 'value="intersection" checked')
        expect_match(selVar, 'value="CV" checked')
        expect_match(selVar, 'value="7"')

        param <- as.character(output$ParamUI$html)
        expect_false(grepl("Select the data in the previous panel", param))
        expect_match(param, 'id="proxy1-MO_ncomp"[^>]*value="3"')

        # the prepared data are not saved: running again is refused
        session$setInputs(run_integration = 1)
        expect_false(is.null(getMixOmics(session$userData$FlomicsMultiAssay)))
    })
})

# ---- enrichment settings pre-filled after a restore ----
test_that("enrichment settings are pre-filled from the MAE", {
    SE <- MAE2[["protA"]]
    metadata(SE)$DiffExpEnrichAnal$KEGG <- list(
        settings = list(keyType = "kegg", organism = "ath", pvalueCutoff = 0.1))
    rea.values <- shiny::reactiveValues(
        protA = list(diffValid = TRUE, coExpAnal = FALSE))
    server <- function(id) shiny::moduleServer(id, function(input, output, session) {
        session$userData$FlomicsMultiAssay <- MAE2
        session$userData$FlomicsMultiAssay[["protA"]] <- SE
        RFLOMICS:::.modEnrichmentDB(input, output, session, dataset = "protA",
                                    database = database, rea.values = rea.values)
    })
    database <- "KEGG"
    shiny::testServer(server, {
        kegg <- as.character(output$AnnotParamKEGG_UI$html)
        expect_match(kegg, 'value="ath"')
        expect_match(kegg, '<option value="kegg" selected>')
        expect_match(kegg, 'value="0.1"')
    })
    database <- "custom"
    shiny::testServer(server, {
        custom <- as.character(output$AnnotParamCustom_UI$html)
        expect_match(custom, "Last annotation used: 40 rows")
        expect_match(custom, 'id="proxy1-pValue_custom"[^>]*value="1"')
    })
})

# ---- processing parameters pre-filled after a restore ----
test_that("processing parameters show the stored settings", {
    # unprocessed dataset: interface defaults, silently
    expect_silent(val <- RFLOMICS:::.processingParamValues(MAE[["RNAtest"]]))
    expect_equal(val$filterMethod, "filterByExpr")
    expect_equal(val$transform, "log2")

    SE <- MAE[["metatest"]]
    SE <- runDataProcessing(SE, samples = colnames(SE)[-1],
                            missingValueFilter = list(MVencoding = "NA",
                                                      method = "none"),
                            transform = list(transformMethod = "none",
                                             userTransMethod = "perseus"),
                            normalize = list(normMethod = "totalSum"),
                            impute = list(imputMethod = "none"))
    val <- RFLOMICS:::.processingParamValues(SE)
    expect_equal(val$transform, "none")
    expect_equal(val$userTransMethod, "perseus")
    expect_equal(val$normalization, "totalSum")
    expect_equal(val$imputation, "none")
    expect_equal(val$MVFiltering, "none")

    SE <- suppressMessages(runDataProcessing(
        MAE[["RNAtest"]], samples = NULL,
        lowCountFilter = list(filterMethod = "CPM", filterStrategy = "NbConditions",
                              cpmCutoff = 2),
        normalize = list(normMethod = "TMM")))
    val <- RFLOMICS:::.processingParamValues(SE)
    expect_equal(val[c("filterMethod", "filterStrategy", "cpmCutoff")],
                 list(filterMethod = "CPM", filterStrategy = "NbConditions",
                      cpmCutoff = 2))
})

# ---- co-expression parameters pre-filled after a restore ----
# Fast: fake stored settings, coseq is not run.
test_that("co-expression parameters show the stored settings", {
    SE <- MAE[["protetest"]]
    contr <- getValidContrasts(SE)$contrastName
    choices <- list(contrasts = contr, model = c("Normal", "kmeans"),
                    transfo = "none", norm = "none",
                    Gaussian = c("Gaussian_pk_Lk_Bk", "Gaussian_pk_Lk_Ck", "none"),
                    scale = TRUE)

    val <- RFLOMICS:::.coexpParamValues(SE, choices)
    expect_equal(val$contrasts, contr)
    expect_equal(val$K, c(2, 7))
    expect_equal(val$model, "Normal")

    metadata(SE)$CoExpAnal <- list(settings = list(
        method = "coseq", model = "kmeans", GaussianModel = "Gaussian_pk_Lk_Bk",
        transformation = "none", normFactors = "none", meanFilterCutoff = NULL,
        contrastNames = setNames(contr[2], contr[2]), merge = "intersection",
        replicates = 10, K = 3:9, scale = TRUE))
    val <- RFLOMICS:::.coexpParamValues(SE, choices)
    expect_equal(val$contrasts, contr[2])
    expect_equal(val$merge, "intersection")
    expect_equal(val$model, "kmeans")
    expect_equal(val$Gaussian, "Gaussian_pk_Lk_Bk")
    expect_equal(val$K, c(3, 9))
    expect_equal(val$iter, 10)

    # running again with the pre-filled values does not rerun coseq
    param.list <- list(method = "coseq", model = val$model,
                       contrastNames = val$contrasts, merge = val$merge,
                       K = val$K[1]:val$K[2], replicates = val$iter,
                       transformation = val$transfo, normFactors = val$norm,
                       GaussianModel = val$Gaussian, scale = val$scale)
    expect_false(RFLOMICS:::check_run_coseq_execution(SE, param.list))
})

# ---- save button help popover ----
test_that("the save button popover is attached to the page body", {
    rea.values <- shiny::reactiveValues(loadData = TRUE)
    server <- function(id) shiny::moduleServer(id, function(input, output, session)
        RFLOMICS:::.modSaveRestore(input, output, session, rea.values))
    shiny::testServer(server, {
        html <- as.character(output$saveUI$html)
        expect_match(html, "'container': 'body'", fixed = TRUE)
    })
})
