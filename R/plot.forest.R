.forest_plot_choices<-function(){
  c("LeafAreaDensity", "RootDistribution", "FuelBulkDensity",
    "PARExtinction", "SWRExtinction", "WindExtinction")
}

#' Plot forest attributes
#'
#' Function for plotting vertical forest profiles.
#'
#' @param x An object of class \code{\link{forest}}.
#' @param SpParams A data frame with species parameters (see \code{\link{SpParamsMED}}).
#' @param type A string of the plot type: "LeafAreaDensity", "RootDistribution", "FuelBulkDensity", "PARExtinction", "SWRExtinction" or "WindExtinction". 
#' @param byCohorts A logical flag to separate profiles for each cohort.
#' @param bySpecies A logical flag to aggregate results by species.
#' @param includeHerbs A logical flag to include herbaceous layer in the profile.
#' @param includeMistletoes Include hemi-parasitic plants (mistletoes) in the profile.
#' @param \dots Additional parameters to vertical profiles
#' 
#' @return A ggplot or a shiny application, depending on the function.
#' 
#' @author Miquel De \enc{Cáceres}{Caceres} Ainsa, CREAF
#' 
#' @details
#' The function is a common wrapper to specialized internal functions (see \code{\link{vprofile_leafAreaDensity}}).
#' 
#' @seealso \code{\link{forest}}, \code{\link{summary.forest}}, \code{\link{vprofile_leafAreaDensity}}
#' 
#' @examples 
#' data(exampleforest)
#' data(SpParamsMED)
#' plot(exampleforest, SpParamsMED)
#' 
#' @name plot.forest
plot.forest<-function(x, SpParams, type = "LeafAreaDensity", byCohorts = FALSE, bySpecies = FALSE, includeHerbs = FALSE, includeMistletoes = FALSE, ...) {
  type = match.arg(type, .forest_plot_choices())
  if(type=="LeafAreaDensity") return(vprofile_leafAreaDensity(x, SpParams = SpParams, draw = TRUE, 
                                                              byCohorts = byCohorts, bySpecies = bySpecies,
                                                              includeHerbs = includeHerbs, includeMistletoes = includeMistletoes, ...))
  else if(type=="RootDistribution") return(vprofile_rootDistribution(x, SpParams = SpParams,  draw = TRUE, 
                                                                     bySpecies = bySpecies, ...))
  else if(type=="FuelBulkDensity") return(vprofile_fuelBulkDensity(x, SpParams = SpParams,  draw = TRUE, ...))
  else if(type=="PARExtinction") return(vprofile_PARExtinction(x, SpParams = SpParams,  draw = TRUE,
                                                               includeHerbs = includeHerbs, ...))
  else if(type=="SWRExtinction") return(vprofile_SWRExtinction(x, SpParams = SpParams,  draw = TRUE,
                                                               includeHerbs = includeHerbs, ...))
  else if(type=="WindExtinction") return(vprofile_windExtinction(x, SpParams = SpParams,  draw = TRUE,
                                                                 includeHerbs = includeHerbs, includeMistletoes = includeMistletoes, ...))
}


#' @rdname plot.forest
shinyplot.forest<-function(x, SpParams, ...){
  plot_main_choices = .forest_plot_choices()

  # Controls are shown only when they have an effect on the selected plot
  ui <- bslib::page_sidebar(
    title = "Forest plots",
    window_title = "Forest plots",
    theme = .shiny_theme(),
    sidebar = .shiny_sidebar(
      selectInput(
        inputId = "plot_main_type",
        label = "Category",
        choices = plot_main_choices,
        selected = plot_main_choices[1]
      ),
      conditionalPanel(
        condition = .shiny_input_in("plot_main_type", "LeafAreaDensity"),
        bslib::input_switch(
          id = "bycohort_check",
          label = "Distinguish cohorts",
          value = FALSE
        )
      ),
      conditionalPanel(
        condition = paste0(.shiny_input_in("plot_main_type", "RootDistribution"), " || (",
                           .shiny_input_in("plot_main_type", "LeafAreaDensity"), " && input.bycohort_check)"),
        bslib::input_switch(
          id = "byspecies_check",
          label = "Aggregate by species",
          value = FALSE
        )
      ),
      conditionalPanel(
        condition = .shiny_input_in("plot_main_type", c("LeafAreaDensity", "PARExtinction", "SWRExtinction", "WindExtinction")),
        bslib::input_switch(
          id = "includeherbs_check",
          label = "Include herbaceous layer",
          value = FALSE
        )
      ),
      conditionalPanel(
        condition = .shiny_input_in("plot_main_type", c("LeafAreaDensity", "WindExtinction")),
        bslib::input_switch(
          id = "includemist_check",
          label = "Include mistletoes",
          value = FALSE
        )
      )
    ),
    .shiny_plot_card("forest_plot"),
    bslib::card(
      bslib::card_header("Summary"),
      verbatimTextOutput("summary"),
      fill = FALSE,
      max_height = 280
    )
  )
  server <- function(input, output, session) {
    forest_ggplot <- reactive({
      plot(x, SpParams = SpParams, 
           type = input$plot_main_type, 
           byCohorts = input$bycohort_check,
           bySpecies = input$byspecies_check,
           includeHerbs = input$includeherbs_check,
           includeMistletoes = input$includemist_check)
    })
    output$forest_plot <- renderPlot(forest_ggplot(), res = .shiny_plot_res())
    output$forest_plot_download <- .shiny_download_handler(forest_ggplot, 
                                                           function() paste0(input$plot_main_type, ".png"),
                                                           session, "forest_plot")
    output$summary <- renderPrint({
      summary(x, SpParams)
    })
  }
  
  shinyApp(ui = ui, server = server)
}
