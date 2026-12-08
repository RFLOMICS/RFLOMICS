### ============================================================================
### [shiny ui function]
### ----------------------------------------------------------------------------
# N. Bessoltane,

#' @title rflomicsUI
#' @keywords internal
#' @importFrom shinydashboard dashboardSidebar dashboardBody dashboardHeader dashboardPage
#' @rawNamespace import(shiny, except = renderDataTable)
#' @noRd
#' @return a user interface.
rflomicsUI <- function(){
  
  ui <- tagList(

    # thin bar at the top of the page while the server is busy (shiny >= 1.8.1).
    # No spinners on outputs: outputs whose renderer is created later or that
    # are hidden never receive a value and would spin forever.
    useBusyIndicators(spinners = FALSE, pulse = TRUE),

    tags$head(
      tags$link(
        rel = "stylesheet",
        type = "text/css",
        href = "www/style.css")
    ),
    
    dashboardPage(
      
      dashboardHeader(title = "RFLOMICS"),
      dashboardSidebar(
        
        uiOutput("mysidebar")
      ),
      dashboardBody({
        
        uiOutput("mycontent")
      })
    ))
  return(ui)
}

# rflomicsUI()

