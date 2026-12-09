### ============================================================================
### [03_data_processing] shiny modules
### ----------------------------------------------------------------------------
# N. Bessoltane,
# D. Charif,

### UI
QCNormalizationTabUI <- function(id) {
  #name space for id
  ns <- NS(id)
  tagList(fluidRow(
    box(
      title = span(
        tagList(
          icon("filter"),
          "Data exploration and pre-processing",
          tags$small("(Scroll down for instructions)")
        )
      ),
      width = 12,
      status = "warning",
      solidHeader = TRUE,
      collapsible = TRUE,
      collapsed = TRUE,
      data_explor_docs
    )
  ),
  fluidRow(
    column(
      width = 4,
      box(
        width = 14,
        title = span(tagList(icon("sliders-h"), "  ", "Setting")),
        status = "warning",
        uiOutput(ns("selectSamplesUI")),
        plotOutput(ns("completenessUI")),
        hr(),
        uiOutput(ns("paramUI"))
      ),
      fluidRow(uiOutput(ns(
        "filtSummary1UI"
      ))),
      fluidRow(uiOutput(ns(
        "filtSummary2UI"
      )))
    ),

    column(8, uiOutput(
      ns("tabPanelUI")
    ))))
}


### server
QCNormalizationTab <-
  function(input, output, session, dataset, rea.values) {

    #---- sample list----
    output$selectSamplesUI <- renderUI({

      sampleList <-
        colnames(session$userData$FlomicsMultiAssay[[dataset]])
      pickerInput(
        inputId  = session$ns("selectSamples"),
        label    =
          .addBSpopify(label = 'Samples list:',
                       content = "Select samples to include in further analyses"),
        choices  = sampleList,
        options  = list(
          `actions-box` = TRUE,
          size = 10,
          `selected-text-format` = "count > 3"
        ),
        multiple = TRUE,
        # restored session: samples used by the stored processing
        selected = isolate(
          getSelectedSamples(session$userData$FlomicsMultiAssay[[dataset]])
        ) %||% sampleList
      )
    })

    #---- Completeness----
    output$completenessUI <- renderPlot({
      plotExpDesignCompleteness(
        object = session$userData$FlomicsMultiAssay[[dataset]],
        sampleList = input$selectSamples
      )
    })

    #---- adapted parameters for each omics type ----
    output$paramUI <- renderUI({

      # defaults, or the settings of the stored processing (restored session)
      val <- .processingParamValues(session$userData$FlomicsMultiAssay[[dataset]])

      paramFeatureFilter <-
        switch (
          getOmicsTypes(session$userData$FlomicsMultiAssay[[dataset]]),
          "RNAseq" = {
            list(
              radioButtons(
                inputId  = session$ns("selectFilterMethod"),
                label    = .addBSpopify(
                  label = 'Low count filtering',
                  content = "Genes with low counts will be removed based on
                  count per million (cpm), accounting for the library size"),
                choices  =  list("filterByExpr (edgeR)" = "filterByExpr",
                                 "CPM" = "CPM"),
                selected = val$filterMethod
              ),
              conditionalPanel(
                condition =
                  paste0("input[\'",
                         session$ns("selectFilterMethod"),
                         "\'] == \'CPM\'"),
                selectInput(
                  inputId  = session$ns("Filter_Strategy"),
                  label    = .addBSpopify(
                    label = 'Strategy',
                    content = "Choose the strategy to filter genes based
                    on count per million (cpm). Keep genes if the
                    NbOfsample_over_cpm >= Strategy."),
                  choices  = c("NbConditions" = "NbConditions",
                               "NbReplicates" = "NbReplicates"),
                  selected = val$filterStrategy
                ),
                style="font-size:80%; font-family:Arial;"
              ),
              conditionalPanel(
                condition =
                  paste0("input[\'",
                         session$ns("selectFilterMethod"),
                         "\'] == \'CPM\'"),
                numericInput(
                  inputId = session$ns("FilterSeuil"),
                  label = .addBSpopify(
                    label = 'CPM cut-off',
                    content = "Choose the cpm cut-off"),
                  value = val$cpmCutoff, min = 1, max = 10, step = 1
                ),
                style="font-size:80%; font-family:Arial;"
              ),
              conditionalPanel(
                condition =
                  paste0("input[\'",
                         session$ns("selectFilterMethod"),
                         "\'] == \'filterByExpr\'"),
                selectInput(
                  inputId  = session$ns("Filter_groups"),
                  label    = .addBSpopify(
                    label = 'Conditions',
                    content = "It corresponds to the biological groups /
                    experimental conditions of your samples."),
                  choices  = c("groups" = "groups"),
                  selected = "groups"
                ),
                style="font-size:80%; font-family:Arial;"
              ),
              hr()
            )
          },
          {
            list(
              radioButtons(
                inputId   = session$ns("MVencoding"),
                label     = .addBSpopify(
                  label   = 'Missing value encoding',
                  content = "Missing values can be represented either
                    as NA or 0 depending on the data processing pipeline."),
                choices   =  list("NA" = "NA", "0" = "0"),
                selected  = val$MVencoding, inline = TRUE
              ),
              hr(),
              radioButtons(
                inputId   = session$ns("MVFiltering"),
                label     = .addBSpopify(
                  label   = 'Missing value filtering',
                  content = "..."),
                choices   =
                  list("Global filtering" = "GlobalFiltering",
                       "Condition-based filtering" = "ConditionFiltering",
                       "Already filtred/No" = "none"),
                selected  = val$MVFiltering
              ),
              conditionalPanel(
                condition =
                  paste0("input[\'",
                         session$ns("MVFiltering"),
                         "\'] == \'GlobalFiltering\'"),
                numericInput(
                  inputId  = session$ns("GlobalProp"),
                  label    = .addBSpopify(
                    label = 'GlobalProp %',
                    content = "..."),
                  value = val$globalProp, step = 1, min = 1, max   = 1
                ),
                style="font-size:80%; font-family:Arial;"
              ),
              conditionalPanel(
                condition =
                  paste0("input[\'",
                         session$ns("MVFiltering"),
                         "\'] == \'ConditionFiltering\'"),
                numericInput(
                  inputId  = session$ns("nbCondition"),
                  label    = .addBSpopify(
                    label = 'nbCondition',
                    content = "..."),
                  value = val$nbCondition, step  = 1, min = 1,
                  max   =
                    length(
                      unique(
                        getDesignMat(session$userData$FlomicsMultiAssay[[dataset]])$groups))
                ),
                numericInput(
                  inputId  = session$ns("PropPerCondition"),
                  label    = .addBSpopify(
                    label = 'PropPerCondition %',
                    content = "..."),
                  value = val$propPerCondition, step = 1, min = 1, max = 1
                ),
                style="font-size:80%; font-family:Arial;"
              ),
              hr()
            )
          }
        )

      paramTransform <-
        switch (
          getOmicsTypes(session$userData$FlomicsMultiAssay[[dataset]]),
          "RNAseq" = {},
          {
            list(
              radioButtons(
                inputId  = session$ns("dataTransform"),
                label    =
                  .addBSpopify(
                    label = 'Data Transformation',
                    content = paste0("Choose transformation method. ",
                                     "If the data is already transformed, ",
                                     "please specify the method, tool, or ",
                                     "platform used for the processing.")),
                choices  = c("log2" = "log2", "log10" = "log10",
                             "Already transformed" = "none"),
                selected = val$transform
              ),
              conditionalPanel(
                condition =
                  paste0("input[\'",
                         session$ns("dataTransform"),
                         "\'] == \'none\'"),
                textInput(inputId = session$ns("userTransMethod"),
                          label = "by:", value = val$userTransMethod),
                style="font-size:80%; font-family:Arial;"
              ),
              hr()
            )
          }
        )

      paramNormalization <-
        switch (
          getOmicsTypes(session$userData$FlomicsMultiAssay[[dataset]]),
          "RNAseq" = {
            list(
              radioButtons(
                inputId  = session$ns("selectNormMethod"),
                label    =
                  .addBSpopify(label = 'Data Normalization',
                               content = "Normalization method, cannot be changed for counts data."),
                choices  =  list("TMM (edgeR)" = "TMM"),
                selected = "TMM"
              ),
              hr()
            )
          },
          {
            list(
              radioButtons(
                inputId = session$ns("selectProtMetNormMethod"),
                label   =
                  .addBSpopify(label = 'Data Normalization',
                               content = paste0("Choose normalization method. ",
                                                "If the data is already normalized, ",
                                                "please specify the method, tool, or ",
                                                "platform used for the processing.")),
                choices  = c("median" = "median",
                             "totalSum" = "totalSum",
                             "Already normalized" = "none"),
                selected = val$normalization
              ),
              conditionalPanel(
                condition =
                  paste0("input[\'",
                         session$ns("selectProtMetNormMethod"),
                         "\'] == \'none\'"),
                textInput(inputId = session$ns("userNormMethod"),
                          label = "by:", value = val$userNormMethod)
              ),
              hr()
            )
          }
        )

      paramImputaion <-
        switch (
          getOmicsTypes(session$userData$FlomicsMultiAssay[[dataset]]),
          "RNAseq" = {},
          {
            list(
              radioButtons(
                inputId  = session$ns("selectImputMethod"),
                label    =
                  .addBSpopify(
                    label = 'Missing Value Imputation',
                    content = paste0("Imputation method, cannot be changed for ",
                                     getOmicsTypes(session$userData$FlomicsMultiAssay[[dataset]]),
                                     " data.")),
                choices  =  list("Within-feature imputation" = "minFeatureValue",
                                 "Already imputed/No" = "none"),
                selected = val$imputation
              ),
              hr()
            )
          }
        )

      fluidRow(
        column(
          width = 12,
          paramFeatureFilter,
          paramTransform,
          paramNormalization,
          paramImputaion,
          actionButton(session$ns("run"), "Run", class = "butt")
        )
      )
    })

    #### PCA axis for plot
    # update/adapt PCA axis
    callModule(UpdateRadioButtons, "factors")

    #### PCA for metadata axis for plot
    # update/adapt PCA axis
    callModule(UpdateRadioButtons, "meta")

    #---- dataset filtering summary----
    output$filtSummary1UI <- renderUI({
      SE.data  <-
        session$userData$FlomicsMultiAssay[[dataset]]

      tagList(
        box(
          title = length(names(SE.data)),
          width = 6,
          background = "maroon",
          paste0("Initial number of ", .omicsDic(SE.data)$variableName)
        ),
        box(
          title = length(colnames(SE.data)),
          width = 6,
          background = "light-blue",
          "Initial number of samples"
        )
      )

    })

    #---- Summary UI----
    output$filtSummary2UI <- renderUI({
      if (rea.values[[dataset]]$process == FALSE)
        return()

      SE.data  <- session$userData$FlomicsMultiAssay[[dataset]]

      tagList(
        box(
          title = length(names(getProcessedData(SE.data, filter = TRUE))),
          width = 6,
          background = "fuchsia",
          paste0("Number of filtered ",
                 .omicsDic(SE.data)$variableName)
        ),
        box(
          title = length(colnames(getProcessedData(SE.data, filter = TRUE))),
          width = 6,
          background = "purple",
          "Number of filtered samples"
        )
      )

    })


    #---- Exploratory of Biological and Technical variability----
    output$tabPanelUI <- renderUI({
      if (rea.values$loadData == FALSE)
        return()

      MAE.data <- session$userData$FlomicsMultiAssay
      SE.data <- MAE.data[[dataset]]

      tabPanel.default.list <- list(
        tabPanel(
          "missing Values",
          tags$br(),
          tags$i(
            "Missing values correspond to undetected or unquantified features,
            often due to technical limitations or low abundance."
          ),
          tags$br(),
          tags$hr(),
          if(sum(is.na(assay(session$userData$FlomicsMultiAssay[[dataset]]))) == 0){
            tags$div(
              tags$b("No missing values detected in the dataset."),
              tags$br(),
              "Missing value filtering is not required."
            )
          }
          else{
            uiOutput(session$ns("missingValueUI"))
          }
        ),
        tabPanel(
          "Distribution (boxplots)",
          tags$br(),
          tags$i(
            "It is expected to observe aligned boxplots/medians after running
                        the pre-processing steps. Samples with shifted median may
                        be outliers, consider removing them."
          ),
          tags$br(),
          tags$hr(),
          uiOutput(session$ns("boxplotUI"))
        ),
        tabPanel(
          "Distribution (density)",
          tags$br(),
          tags$i(
            "It is expected to have a gaussian-like density distribution
                      after running  the pre-processing steps.
                      If a second peak is observed at the beginning of the
                      curve, this could indicate that the low, uninformative
                      values, have not been correctly filtered.
                      In this case, you may
                      increase the filtering threshold."
          ),
          tags$br(),
          tags$hr(),
          uiOutput(session$ns("CountDistUI"))
        ),
        tabPanel(
          "Principal component analysis",
          tags$br(),
          tags$i(
            "To observe the variability associated to each biological factor,
               you can change the colour of samples according to
               experimental factor (Factor button).
               It will help you to interpret the PCA axes. You may identify
               outliers samples that drives the variability. Consider removing
               them from the analysis.
               In the best case scenario, biological replicates have to group
               together with superposed ellipses.
            If not, it may indicate a batch effect."
          ),
          tags$br(),
          tags$hr(),
          uiOutput(session$ns("PCAcoordUI"))
        ),
        ### boxplot DE ###
        tabPanel(
          title = paste0("Feature profiles (boxplots)"),
          tags$br(),
          tags$i(paste0("Boxplot showing the expression profile of a selected ",
                        .omicsDic(SE.data)$variableName),
                 " colored by experimental factor's levels."),

          tags$br(), tags$hr(), tags$br(),
          uiOutput(session$ns("FeatureBoxplot"))
        )
      )

      tabPanel.list <- list()

      switch(
        getOmicsTypes(SE.data),
        "RNAseq" = {
          tabPanel.list <- c(list(
            tabPanel(
              "Library size",
              tags$br(),
              tags$i(
                "It is expected that the library sizes are equals or at least
                close to each other after running the pre-processing steps."
              ),
              tags$br(),
              tags$hr(),
              uiOutput(session$ns("LibSizeUI"))
            )
          ), tabPanel.default.list)

        },
        "proteomics" = {
          tabPanel.list <- tabPanel.default.list
        },
        "metabolomics" = {
          tabPanel.list <- tabPanel.default.list
        }
      )

      # Exploratory of Biological and Technical variability
      box(
        width = 14,
        title = "Exploratory of Biological and Technical Variability",
        solidHeader = TRUE,
        status = "warning",
        do.call(what = tabsetPanel, args = tabPanel.list)
      )
    })

    #---- QC plot for raw/processed data----
    # library size plot only for RNAseq data
    output$LibSizeUI <- renderUI({
      plot <- renderPlot(
        plotLibrarySize(session$userData$FlomicsMultiAssay[[dataset]], raw = TRUE))

      if (rea.values[[dataset]]$process != FALSE) {
        plot <- list(renderPlot(
          plotLibrarySize(session$userData$FlomicsMultiAssay[[dataset]])
        ), plot)
      }

      return(plot)
    })

    # value (count/intensity) distribution (boxplot/density)
    output$missingValueUI <- renderUI({

      plot <- renderPlot(
        plotMissingValues(
          session$userData$FlomicsMultiAssay[[dataset]],
          raw = TRUE
        )
      )

      if (rea.values[[dataset]]$process != FALSE) {
        plot <- list(renderPlot(
          plotMissingValues(
            session$userData$FlomicsMultiAssay[[dataset]],
            raw = FALSE
          )
        ), plot)
      }

      return(plot)
    })

    # value (count/intensity) distribution (boxplot/density)
    output$boxplotUI <- renderUI({
      plot <- renderPlot(
        plotDataDistribution(
          session$userData$FlomicsMultiAssay[[dataset]],
          plot = "boxplot",
          raw = TRUE
        )
      )

      if (rea.values[[dataset]]$process != FALSE) {
        plot <- list(renderPlot(
          plotDataDistribution(
            session$userData$FlomicsMultiAssay[[dataset]],
            plot = "boxplot",
            raw = FALSE
          )
        ), plot)
      }

      return(plot)
    })

    output$CountDistUI <- renderUI({
      plot <- renderPlot(
        plotDataDistribution(
          session$userData$FlomicsMultiAssay[[dataset]],
          plot = "density",
          raw = TRUE
        )
      )

      if (rea.values[[dataset]]$process != FALSE) {
        plot <- list(renderPlot(
          plotDataDistribution(
            session$userData$FlomicsMultiAssay[[dataset]],
            plot = "density",
            raw = FALSE
          )
        ), plot)
      }

      return(plot)
    })

    # PCA plot
    output$PCAcoordUI <- renderUI({

      factors_type   <-
        getFactorTypes(session$userData$FlomicsMultiAssay[[dataset]])
      choices        <- names(factors_type)
      names(choices) <-
        paste(names(factors_type),  paste0("(", factors_type, ")"))

      ui <- list(
        fluidRow(
          tags$br(),
          column(
            width = 6,
            radioButtons(
              inputId = session$ns("PCA.factor.condition"),
              label = 'Factors:',
              choices = c("groups", choices),
              selected = "groups"
            )
          ),
          column(width = 6, UpdateRadioButtonsUI(session$ns("factors"))),
          tags$br(),
        ),
        renderPlot({

          plotOmicsPCA(
            session$userData$FlomicsMultiAssay[[dataset]],
            raw = TRUE,
            axes = c(as.numeric(input$`factors-Firstaxis`[1]),
                     as.numeric(input$`factors-Secondaxis`[1])),
            groupColor = input$PCA.factor.condition
          )

        })
      )

      if (rea.values[[dataset]]$process != FALSE) {
        ui <-
          list(
            renderPlot({
              plotOmicsPCA(
                session$userData$FlomicsMultiAssay[[dataset]],
                raw = FALSE,
                axes = c(as.numeric(input$`factors-Firstaxis`[1]),
                         as.numeric(input$`factors-Secondaxis`[1])),
                groupColor = input$PCA.factor.condition
              )
            }), ui)
      }
      return(ui)
    })

    # Boxplot
    output$FeatureBoxplot <- renderUI({

      SE.data <- session$userData$FlomicsMultiAssay[[dataset]]

      ui <- list(
        renderPlot({
          plotBoxplotDE(
            object=session$userData$FlomicsMultiAssay[[dataset]],
            featureName=input$DE,
            groupColor=input$DEcondition,
            raw = TRUE)
        })
      )

      if (rea.values[[dataset]]$process != FALSE) {
        ui <- list(
          renderPlot({
            plotBoxplotDE(
              object=session$userData$FlomicsMultiAssay[[dataset]],
              featureName=input$DE,
              groupColor=input$DEcondition,
              raw = FALSE)
          }), ui)
      }

      ui <- list(
        fluidRow(
          column(
            width = 6,
            selectizeInput(
              inputId = session$ns("DE"),
              label = paste0("Select ",.omicsDic(SE.data)$variableName,":"),
              multiple = FALSE,
              choices = names(SE.data),
              options = list(maxOptions = 1000)
            )
          ),
          column(
            width = 6,
            radioButtons(
              inputId = session$ns("DEcondition"),
              label = 'Levels:',
              choices = c("groups",getBioFactors(SE.data)),
              selected = getBioFactors(SE.data)[1]
            )
          )
        ), ui)
      return(ui)
    })

    #---- run preprocessing - Normalization/transformation, filtering...----
    observeEvent(input$run, {

      # check if input$selectSamples is empty
      if (is.null(input$selectSamples)) {
        showModal(modalDialog(title = "Error message",
                              "Please select some samples to run the analysis."))
      }
      validate({
        need(!is.null(input$selectSamples),
             message = "Please select some samples to run the analysis.")
      })

      # get parameters
      param.list <- switch(
        getOmicsTypes(session$userData$FlomicsMultiAssay[[dataset]]),
        "RNAseq" = {
          list(
            FilterMethod = input$selectFilterMethod,
            Filter_Strategy =
              switch (input$selectFilterMethod,
                      "CPM" = input$Filter_Strategy,
                      "filterByExpr" = input$Filter_groups
              ),
            CPM_Cutoff =
              switch (input$selectFilterMethod,
                      "CPM" = input$FilterSeuil,
                      "filterByExpr" = NULL
              ),
            NormMethod = input$selectNormMethod
          )
        },
        {
          list(
            MVencoding       = input$MVencoding,
            MVFilter         = input$MVFiltering,
            globalProp       = input$GlobalProp,
            nbCondition      = input$nbCondition,
            propPerCondition = input$PropPerCondition,
            transform_method = input$dataTransform,
            NormMethod       = input$selectProtMetNormMethod,
            userNormMethod   = input$userNormMethod,
            userTransMethod  = input$userTransMethod,
            ImputMethod      = input$selectImputMethod
          )
        })
      param.list <-
        c(param.list, list(samples = input$selectSamples))


      if (check_run_process_execution(
        session$userData$FlomicsMultiAssay,
        dataset = dataset,
        param.list = param.list
      ) == FALSE &&
      rea.values[[dataset]]$process == TRUE)
        return()

      # re-initialize reactive values
      rea.values[[dataset]]$process   <- FALSE
      rea.values[[dataset]]$diffAnal  <- FALSE
      rea.values[[dataset]]$coExpAnal <- FALSE
      rea.values[[dataset]]$DiffExp <- FALSE
      rea.values[[dataset]]$diffValid <- FALSE
      rea.values[[dataset]]$DiffValidContrast <- NULL

      message("[RFLOMICS] # 03- Data processing: ", dataset)

      catch.res <-
        .tryCatch_rflomics(runDataProcessing(
          object                  = session$userData$FlomicsMultiAssay,
          SE.name                 = dataset,
          samples                 = input$selectSamples,
          lowCountFilter =
            list(
              filterMethod        = param.list[["FilterMethod"]],
              filterStrategy      = param.list[["Filter_Strategy"]],
              cpmCutoff           = param.list[["CPM_Cutoff"]]),
          missingValueFilter =
            list(MVencoding       = param.list[["MVencoding"]],
                 method           = param.list[["MVFilter"]],
                 globalProp       = param.list[["globalProp"]],
                 nbCondition      = param.list[["nbCondition"]],
                 propPerCondition = param.list[["propPerCondition"]]),
          transform =
            list(transformMethod  = param.list[["transform_method"]],
                 userTransMethod  = param.list[["userTransMethod"]]),
          normalize =
            list(normMethod       = param.list[["NormMethod"]],
                 userNormMethod   = param.list[["userNormMethod"]]),
          impute =
            list(imputMethod = param.list[["ImputMethod"]],
                 factor = 0.001)
        ))

      #toto <<- session$userData$FlomicsMultiAssay

      if (!is.null(catch.res$error))
        showModal(
          modalDialog(title = "Error message", catch.res$error))

      validate({
        need(is.null(catch.res$error), message = catch.res$error)
      })

      session$userData$FlomicsMultiAssay <- catch.res$result
      message(gsub("\n$", "", paste(catch.res$messages, collapse = "")))
      if (length(catch.res$warnings) > 0) message(catch.res$warnings)

      rea.values[[dataset]]$process <- TRUE

      # re-initialize list of diff analized dataset
      rea.values$datasetProcess <-
        getAnalyzedDatasetNames(session$userData$FlomicsMultiAssay,
                                analyses = "DataProcessing")
      rea.values$datasetDiff <-
        getAnalyzedDatasetNames(session$userData$FlomicsMultiAssay,
                                analyses = "DiffExpAnal")
      rea.values$datasetDiffAnnot <-
        getAnalyzedDatasetNames(session$userData$FlomicsMultiAssay,
                                analyses = "DiffExpEnrichAnal")
      rea.values$datasetCoEx <-
        getAnalyzedDatasetNames(session$userData$FlomicsMultiAssay,
                                analyses = "CoExpAnal")
      rea.values$datasetCoExAnnot <-
        getAnalyzedDatasetNames(session$userData$FlomicsMultiAssay,
                                analyses = "CoExpEnrichAnal")

    }, ignoreInit = TRUE)

    return(input)

  }


############## functions ###############

# ----- values of the processing parameters ------
#' @title .processingParamValues
#' @description Values to display in the processing parameters of a dataset:
#' the interface defaults, replaced by the stored settings when the dataset
#' has already been processed (e.g. restored session).
#' @param object.SE a RflomicsSE
#' @return a named list, one element per parameter
#' @noRd
#' @keywords internal
.processingParamValues <- function(object.SE) {

    # stored value if valid, default otherwise
    keep <- function(x, default, choices = NULL) {
        if (is.null(x) || length(x) != 1 || is.na(x)) return(default)
        if (!is.null(choices) && !x %in% choices) return(default)
        x
    }

    filt  <- getFilterSettings(object.SE)
    trans <- getTransSettings(object.SE)
    norm  <- getNormSettings(object.SE)
    imput <- getImputSettings(object.SE)

    val <- list(
        filterMethod     = keep(filt$method, "filterByExpr",
                                c("filterByExpr", "CPM")),
        filterStrategy   = "NbReplicates",
        cpmCutoff        = 1,
        MVencoding       = keep(filt$MVencoding, "NA", c("NA", "0")),
        MVFiltering      = keep(filt$method, "GlobalFiltering",
                                c("GlobalFiltering", "ConditionFiltering", "none")),
        globalProp       = keep(filt$globalProp, 0.5),
        nbCondition      = keep(filt$nbCondition, 1),
        propPerCondition = keep(filt$propPerCondition, 0.5),
        transform        = keep(trans$method, "log2", c("log2", "log10", "none")),
        userTransMethod  = keep(trans$suppInfo, "unknown"),
        normalization    = keep(norm$method, "median",
                                c("median", "totalSum", "none")),
        userNormMethod   = keep(norm$suppInfo, "unknown"),
        imputation       = keep(imput$method, "minFeatureValue",
                                c("minFeatureValue", "none"))
    )

    if (val$filterMethod == "CPM") {
        val$filterStrategy <- keep(filt$filterStrategy, "NbReplicates",
                                   c("NbConditions", "NbReplicates"))
        val$cpmCutoff      <- keep(filt$cpmCutoff, 1)
    }

    return(val)
}

# ----- check run norm execution ------
check_run_process_execution <-
  function(object.MAE, dataset, param.list = NULL) {

    SE <- object.MAE[[dataset]]

    # check filtered samples
    if (!dplyr::setequal(getSelectedSamples(SE), param.list$samples))
      return(TRUE)

    switch(
      getOmicsTypes(SE),
      "RNAseq" = {
        # filtering setting
        if (is.null(getFilterSettings(SE)$method) ||
            param.list$FilterMethod != getFilterSettings(SE)$method)
          return(TRUE)
        if (is.null(getFilterSettings(SE)$filterStrategy) ||
            param.list$Filter_Strategy != getFilterSettings(SE)$filterStrategy)
          return(TRUE)
        if (getFilterSettings(SE)$method == "CPM" && (is.null(getFilterSettings(SE)$cpmCutoff) ||
            param.list$CPM_Cutoff != getFilterSettings(SE)$cpmCutoff))
          return(TRUE)
      },
      {
        if (is.null(getFilterSettings(SE)))
          return(TRUE)
        if(!identical(
          list(method = param.list$MVFilter,
               globalProp = param.list$globalProp,
               nbCondition = param.list$nbCondition,
               propPerCondition = param.list$propPerCondition),
          getFilterSettings(SE)))
            return(TRUE)
        if (is.null(getTransSettings(SE)$method) ||
            param.list$transform_method != getTransSettings(SE)$method)
          return(TRUE)
        if (getTransSettings(SE)$method == "none" &&
            (is.null(getTransSettings(SE)$suppInfo) ||
             param.list$userTransMethod != getTransSettings(SE)$suppInfo))
          return(TRUE)
      }
    )

    if (is.null(getNormSettings(SE)$method) ||
        param.list$NormMethod != getNormSettings(SE)$method)
      return(TRUE)
    if (getNormSettings(SE)$method == "none" &&
        (!is.null(getNormSettings(SE)$suppInfo) &&
         param.list$userNormMethod != getNormSettings(SE)$suppInfo))
      return(TRUE)

    return(FALSE)
  }
