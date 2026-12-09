### ============================================================================
### [00_save_restore] save / restore a whole RFLOMICS session
### ----------------------------------------------------------------------------
# Strategy:
#  - the RflomicsMAE stores all the results and settings of every analysis step;
#  - SAVE  = save() of the RflomicsMAE alone as "rflomics.MAE" (.RData, same
#            file as in the results archive), nothing reactive;
#  - LOAD  = read the file, check, put the MAE back in session$userData, then derive
#            every value of rea.values from the MAE itself.
#  No analysis is re-run: tabs only *display* what is in the MAE
#  NEVER put rea.values (or any reactiveValues / function / session) in the
#  saved file: nested reactiveValues drag the whole Shiny session
#  (measured: 7.4 GB serialized for an "empty" rea.values on ecoseed).

# ---- rea.values of one dataset, derived from the MAE ----
# Used both at data loading (MAE without analyses -> everything FALSE, same as
# before) and after a restore (rea.values reflect what is stored in the MAE).
#' @noRd
#' @keywords internal
.reaValuesFromMAE <- function(object, dataset, omicsType) {

    SE <- object[[dataset]]
    # analyses are initialised to list() by RflomicsSE(), so getAnalysis()
    # does not stop() on a freshly loaded dataset
    analysis <- function(name)
        if (is.null(SE)) list() else getAnalysis(SE, name = name)

    # read directly: isProcessedData() prints messages and checks each step
    processDone <- isTRUE(analysis("DataProcessing")[["done"]])
    # TRUE as soon as a diff analysis was run
    diffAnal    <- processDone && length(analysis("DiffExpAnal")) > 0
    validContr  <- if (diffAnal) getValidContrasts(SE) else NULL
    if (!is.null(validContr) && nrow(validContr) == 0) validContr <- NULL
    diffValid   <- diffAnal && !is.null(validContr) && nrow(validContr) > 0
    coExp       <- analysis("CoExpAnal")
    coExpAnal   <- diffValid && length(coExp) > 0 && is.null(coExp[["errors"]])

    list(
        process    = processDone,
        diffAnal   = diffAnal,
        diffValid  = diffValid,
        coExpAnal  = coExpAnal,
        diffAnnot  = FALSE,  # kept for compatibility, not used by modules
        coExpAnnot = FALSE,
        DiffExp    = diffValid && length(analysis("DiffExpEnrichAnal")) > 0,
        CoExp      = coExpAnal && length(analysis("CoExpEnrichAnal")) > 0,

        compCheck  = TRUE,
        message    = "",

        DiffValidContrast = if (diffValid) validContr else NULL,
        CoExpClusterNames = if (coExpAnal)
            names(getCoexpClusters(SE)) else NULL,
        omicsType  = omicsType
    )
}

# ---- summary of a session: data and analyses per dataset ----
# One row per dataset. Shown on the "Load session" page and on the
# "Load Data" page after a restore, so the user sees what was loaded.
#' @noRd
#' @keywords internal
.sessionSummaryTable <- function(object) {

    if (is.null(object) || length(names(object)) == 0) return(NULL)
    omicsTypes <- getOmicsTypes(object)

    rows <- lapply(names(object), function(dataset) {
        SE <- object[[dataset]]
        rv <- .reaValuesFromMAE(object, dataset, omicsTypes[[dataset]])

        # transformation then normalization, "none" omitted
        methods <- if (rv$process)
            c(getTransSettings(SE)$method, getNormSettings(SE)$method)
        methods <- setdiff(methods, "none")
        process <- if (!rv$process) "-" else
            paste0("done", if (length(methods) > 0)
                paste0(" (", paste(methods, collapse = ", "), ")") else "")

        diffMethod <- getDiffSettings(SE)$method
        diff <- if (rv$diffValid)
            paste0(nrow(rv$DiffValidContrast), " validated contrast(s)")
        else if (rv$diffAnal) "run, not validated" else "-"
        if (rv$diffAnal && length(diffMethod) == 1)
            diff <- paste0(diff, " [", diffMethod, "]")

        coexp <- if (rv$coExpAnal)
            paste0(length(rv$CoExpClusterNames), " clusters") else "-"

        enrich <- c(
            if (rv$DiffExp) paste0("DiffExp: ", paste(
                names(getAnalysis(SE, name = "DiffExpEnrichAnal")), collapse = ", ")),
            if (rv$CoExp) paste0("CoExp: ", paste(
                names(getAnalysis(SE, name = "CoExpEnrichAnal")), collapse = ", ")))
        enrich <- if (length(enrich) == 0) "-" else paste(enrich, collapse = "; ")

        data.frame(
            Dataset           = dataset,
            Type              = omicsTypes[[dataset]],
            Features          = nrow(SE),
            Samples           = ncol(SE),
            `Pre-processing`  = process,
            `Diff. analysis`  = diff,
            `Co-expression`   = coexp,
            Enrichment        = enrich,
            check.names = FALSE, stringsAsFactors = FALSE)
    })
    do.call(rbind, rows)
}

# Integration analyses stored in the MAE (MOFA / mixOmics), as a sentence
#' @noRd
#' @keywords internal
.sessionIntegrationSummary <- function(object) {
    done <- c(
        if (length(tryCatch(getMOFA(object), error = function(e) NULL)) > 0)
            "MOFA",
        if (length(tryCatch(getMixOmics(object), error = function(e) NULL)) > 0)
            "mixOmics")
    if (length(done) == 0) "Integration: none." else
        paste0("Integration: ", paste(done, collapse = ", "), ".")
}

# ---- global rea.values, derived from the MAE ----
#' @noRd
#' @keywords internal
.restoreReaValues <- function(session, rea.values) {

    MAE <- session$userData$FlomicsMultiAssay

    rea.values$validate.status <- 0
    rea.values$exampleData     <- FALSE

    rea.values$model <- length(getModelFormula(MAE)) > 0 &&
        !identical(getModelFormula(MAE), "")
    contrastsSel <- getSelectedContrasts(MAE)
    rea.values$Contrasts.Sel <-
        if (is.null(contrastsSel) || nrow(contrastsSel) == 0) NULL else contrastsSel

    # reset first so that observers of datasetProcess always trigger once after a
    # restore, even if the same session is loaded twice (see module 07).
    rea.values$datasetProcess <- NULL
    rea.values$datasetProcess <-
        getAnalyzedDatasetNames(MAE, analyses = "DataProcessing")
    rea.values$datasetDiff <-
        getAnalyzedDatasetNames(MAE, analyses = "DiffExpAnal")
    rea.values$datasetDiffAnnot <-
        getAnalyzedDatasetNames(MAE, analyses = "DiffExpEnrichAnal")
    rea.values$datasetCoEx <-
        getAnalyzedDatasetNames(MAE, analyses = "CoExpAnal")
    rea.values$datasetCoExAnnot <-
        getAnalyzedDatasetNames(MAE, analyses = "CoExpEnrichAnal")

    # datasetList last: it triggers the server observer that (re)creates the
    # per-dataset rea.values with .reaValuesFromMAE() and instantiates modules.
    # (reset first so that it triggers even if the same session is loaded twice)
    rea.values$loadData    <- FALSE
    rea.values$datasetList <- NULL
    rea.values$datasetList <- metadata(MAE)$omicList
    rea.values$loadData    <- TRUE

    # signal to modules that need to refresh local state (choices, parameters)
    rea.values$restoreCounter <- (rea.values$restoreCounter %||% 0) + 1
}

# ---- read and check a session file ----
# Accepted inputs (detected from the file name):
#  - .RData / .rda : session file saved by the interface, or the
#              "<project>.MAE.RData" file of the results archive (object
#              "rflomics.MAE", written by generateReport()), or any .RData
#              holding a single RflomicsMAE;
#  - .rds    : RflomicsMAE saved with saveRDS() from the command line;
#  - .tar.gz : the results archive itself ("Report and Results" button); the
#              .MAE.RData file is extracted and read.
#' @noRd
#' @keywords internal
#' @importFrom utils untar packageVersion
.readSessionFile <- function(path, name = basename(path)) {

    ext   <- tolower(name)
    exdir <- tempfile("rflomics_archive_")
    on.exit(unlink(exdir, recursive = TRUE), add = TRUE)

    res <- tryCatch({
        if (grepl("\\.(tar\\.gz|tgz)$", ext)) {
            untar(path, exdir = exdir)
            rdata <- list.files(exdir, pattern = "\\.MAE\\.RData$",
                                recursive = TRUE, full.names = TRUE)
            if (length(rdata) != 1)
                stop("no (or several) '.MAE.RData' file in this archive.")
            .loadMAEfromRData(rdata)
        } else if (grepl("\\.rdata$|\\.rda$", ext)) {
            .loadMAEfromRData(path)
        } else {
            readRDS(path)
        }
    }, error = function(e) e)

    if (inherits(res, "error"))
        return(list(error = paste("This file cannot be read:",
                                  conditionMessage(res))))
    if (!is(res, "RflomicsMAE"))
        return(list(error = "This file does not contain an RflomicsMAE object."))

    # version: stored in the MAE itself by createRflomicsMAE()
    warn <- NULL
    saved   <- as.character(metadata(res)$rflomicsVersion %||% "unknown")
    current <- as.character(packageVersion("RFLOMICS"))
    if (!identical(saved, current))
        warn <- paste0("This session was created with RFLOMICS ", saved,
                       " (current version: ", current,
                       "). Some results may not be displayed correctly.") ##

    list(object = res, warning = warn)
}

#' @noRd
#' @keywords internal
.loadMAEfromRData <- function(file) {
    env <- new.env(parent = emptyenv())
    objNames <- load(file, envir = env)
    isMAE <- vapply(objNames, function(x) is(env[[x]], "RflomicsMAE"),
                    logical(1))
    if (sum(isMAE) != 1)
        stop("no (or several) RflomicsMAE object in this .RData file.")
    env[[objNames[isMAE]]]
}

# ---- UI ----
#' @noRd
#' @keywords internal
.modSaveRestoreUI <- function(id) {
    ns <- NS(id)

    tagList(
        # JS: after a restore, wait until the server stays idle for 1.5 s,
        # then notify the server (input "restoreDone") to close the modal.
        tags$script(HTML("
if (!window.rflomicsWaitIdle) {
  window.rflomicsWaitIdle = true;
  Shiny.addCustomMessageHandler('rflomics-wait-idle', function(msg) {
    var timer = null;
    var done = function() {
      $(document).off('shiny:busy.rflomics shiny:idle.rflomics');
      Shiny.setInputValue(msg.id, Date.now(), {priority: 'event'});
    };
    var arm = function() { clearTimeout(timer); timer = setTimeout(done, 1500); };
    $(document).on('shiny:busy.rflomics', function() { clearTimeout(timer); });
    $(document).on('shiny:idle.rflomics', arm);
    arm();
  });
}")),
        fluidRow(
            box(
                width = 12, status = "warning", solidHeader = TRUE,
                title = span(icon("upload"), " Load a saved session"),
                tags$i("Load a session file (.RData, or .rds) saved with RFLOMICS, or the
                       results archive (.tar.gz) downloaded with 'Report and
                       Results'. All results are restored at once; nothing is
                       recomputed."),
                br(), br(),
                fileInput(ns("sessionFile"), label = NULL,
                          accept = c(".RData", ".rda", ".rds", ".gz", ".tgz"),
                          placeholder = "session (.RData, .rds) or results archive (.tar.gz)"),
                uiOutput(ns("restoreStatus"))
            )
        )
    )
}

# ---- "Save session" button, displayed in the sidebar ----
# (next to "Report and Results"; same module id as the load page)
#' @noRd
#' @keywords internal
.modSaveSessionButtonUI <- function(id) {
    ns <- NS(id)
    uiOutput(ns("saveUI"))
}

# ---- SERVER ----
#' @noRd
#' @keywords internal
.modSaveRestore <- function(input, output, session, rea.values) {

    local.rea.values <- reactiveValues(status = NULL)

    # displayed once data are loaded (nothing to save before)
    output$saveUI <- renderUI({
        if (!isTRUE(rea.values$loadData)) return()
        column(
            width = 12,
            popify(
                downloadButton(session$ns("saveSession"), "Save session",
                               class = "butt"),
                title = "Save session",
                # no single quote here: shinyBS inserts it in a JS string
                content = paste("Save every analysis done so far in a single",
                                "file (.RData). Load it later with the Load",
                                "session menu to continue your work."),
                placement = "right", trigger = "hover",
                # attached to the page body: inside the sidebar the popover
                # inherits its white text and narrow width
                options = list(container = "body"))
        )
    })

    output$saveSession <- downloadHandler(
        filename = function() {
            projectName <- getProjectName(session$userData$FlomicsMultiAssay)
            paste0(format(Sys.time(), "%Y_%m_%d"), "_", projectName,
                   "_RFLOMICS_session.RData")
        },
        content = function(file) {
            withProgress(message = "Saving session...", value = 0.3, {
                # same object name as in the results archive (generateReport)
                rflomics.MAE <- session$userData$FlomicsMultiAssay
                # gzip by default compress = FALSE is
                # ~10x faster but the file is ~2x larger.
                save(rflomics.MAE, file = file)
                incProgress(0.7)
            })
        }
    )

    observeEvent(input$sessionFile, {

        # block the interface while the session is restored
        showModal(modalDialog(
            title = span(icon("hourglass-half"), " Restoring session..."),
            "Reading the file and restoring all analyses. Please wait.",
            footer = NULL, easyClose = FALSE))

        res <- .readSessionFile(input$sessionFile$datapath,
                                name = input$sessionFile$name)

        if (!is.null(res$error)) {
            removeModal()
            showModal(modalDialog(title = "Error message", res$error))
            return()
        }

        message("[RFLOMICS] # 00- Restore session: ",
                getProjectName(res$object))

        session$userData$FlomicsMultiAssay <- res$object
        .restoreReaValues(session, rea.values)

        local.rea.values$status <- getProjectName(res$object)

        # once the interface has been updated (menus, rea.values, visible outputs):
        # unblock it, then tells the user (and shows the version warning if any)
        # unblock only when the browser reports that the server has been idle
        # for 1.5 s (all outputs triggered by the restore have been rendered),
        # see the JS handler in .modSaveRestoreUI()
        local.rea.values$restoreWarning <- res$warning
        session$sendCustomMessage("rflomics-wait-idle",
                                  list(id = session$ns("restoreDone")))
    }, ignoreInit = TRUE)

    observeEvent(input$restoreDone, {
        removeModal()
        if (!is.null(local.rea.values$restoreWarning))
            showModal(modalDialog(title = "Warning",
                                  local.rea.values$restoreWarning))
        showNotification(
            paste0("Session '", local.rea.values$status, "' restored!"),
            type = "message", duration = 8)
    }, ignoreInit = TRUE)

    output$restoreStatus <- renderUI({
        rea.values$restoreCounter  # refresh on each restore
        if (is.null(local.rea.values$status)) return()
        tagList(
            tags$p(icon("check"), " Session '", local.rea.values$status,
                   "' restored. Use the menu on the left to browse the results."),
            tags$b("Content of the restored session"),
            tableOutput(session$ns("sessionSummary")),
            tags$p(.sessionIntegrationSummary(
                isolate(session$userData$FlomicsMultiAssay)))
        )
    })

    output$sessionSummary <- renderTable({
        rea.values$restoreCounter
        if (is.null(local.rea.values$status)) return()
        .sessionSummaryTable(isolate(session$userData$FlomicsMultiAssay))
    })
}
