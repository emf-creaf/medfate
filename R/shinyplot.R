# Common interface elements of shiny apps (also used in shinyplot.forest)
.shiny_theme<-function() {
  theme <- bslib::bs_theme(version = 5, primary = "#2E6B3E")
  bslib::bs_add_rules(theme, c(
    # Olive green navigation bar with light text
    ".navbar {
      background-color: #556B2F !important;
      --bs-navbar-brand-color: #fff; --bs-navbar-brand-hover-color: #fff;
      --bs-navbar-color: rgba(255,255,255,.8); --bs-navbar-hover-color: #fff; --bs-navbar-active-color: #fff;
      --bs-nav-link-color: rgba(255,255,255,.8); --bs-nav-link-hover-color: #fff;
      --bs-navbar-toggler-border-color: rgba(255,255,255,.5);
      color: #fff;
    }",
    ".navbar .bslib-page-title, .navbar .navbar-brand {color: #fff !important;}",
    ".navbar .navbar-toggler-icon {filter: brightness(0) invert(1);}",
    # Light controls over the olive green sidebar
    ".sidebar .accordion {
      --bs-accordion-color: #fff; --bs-accordion-bg: transparent; --bs-accordion-border-color: rgba(255,255,255,.3);
      --bs-accordion-btn-color: #fff; --bs-accordion-btn-bg: transparent;
      --bs-accordion-active-color: #fff; --bs-accordion-active-bg: transparent;
    }",
    ".sidebar .accordion-button::after {filter: brightness(0) invert(1);}",
    ".sidebar a.action-button {color: #fff;}",
    ".sidebar .selectize-input, .sidebar .selectize-input input, .sidebar .selectize-dropdown {background-color: #fff; color: #212529;}",
    ".sidebar .form-check-input {border-color: #fff;}",
    ".sidebar .form-check-input:not(:checked) {background-color: transparent;}",
    ".sidebar .form-switch .form-check-input:not(:checked) {background-color: rgba(255,255,255,.35);}",
    ".sidebar .irs--shiny .irs-line {background: rgba(255,255,255,.35); border-color: transparent;}",
    ".sidebar .irs--shiny .irs-bar {background: #fff; border-color: #fff;}",
    ".sidebar .irs--shiny .irs-handle {background-color: #fff; border-color: #2E6B3E;}",
    ".sidebar .irs--shiny .irs-from, .sidebar .irs--shiny .irs-to, .sidebar .irs--shiny .irs-single {background-color: #fff; color: #212529;}",
    ".sidebar .irs--shiny .irs-grid-text {color: #fff;}",
    ".sidebar .irs--shiny .irs-grid-pol {background-color: #fff;}",
    # Space for the date labels at both ends of the slider
    ".sidebar .irs {margin-left: 1.5rem; margin-right: 1.5rem;}",
    # Keeps long cohort selections from pushing down the remaining controls
    ".selectize-control.multi .selectize-input {max-height: 14rem; overflow-y: auto;}"
  ))
}
.shiny_sidebar<-function(...) {
  bslib::sidebar(..., width = 320, bg = "#556B2F", fg = "#FFFFFF")
}
# Plot filling the available space, which can be expanded to full screen
.shiny_plot_card<-function(outputId) {
  bslib::card(
    plotOutput(outputId, height = "100%"),
    full_screen = TRUE,
    min_height = 350
  )
}
# Javascript condition: the value of an input is among a set of values
.shiny_input_in<-function(inputId, values) {
  paste0("[", paste0("'", values, "'", collapse = ", "), "].indexOf(input.", inputId, ") >= 0")
}
# Accordion panel shown only if a javascript condition is met. Equivalent to conditionalPanel(), 
# whose additional container would break the appearance of the accordion
.shiny_conditional_accordion_panel<-function(condition, ...) {
  tagAppendAttributes(bslib::accordion_panel(...), "data-display-if" = condition, "data-ns-prefix" = "")
}
# Resolution of plots (pixels per inch)
.shiny_plot_res<-function() 96

.shinyplot_day<-function(out){
  if(inherits(out, c("spwb_day", "pwb_day"))) {
    transpirationMode = out$spwbInput$control$transpirationMode
    cohorts_out = row.names(out$spwbInput$cohorts)
    cohorts_sp_out = paste0(row.names(out$spwbInput$cohorts), 
                            " (",out$spwbInput$cohorts$Name, ")")
  } else {
    transpirationMode = out$growthInput$control$transpirationMode
    cohorts_out = row.names(out$growthInput$cohorts)
    cohorts_sp_out = paste0(row.names(out$growthInput$cohorts), 
                            " (",out$growthInput$cohorts$Name, ")")
  }
  plot_main_choices = c("Soil", "Plants", "Sunlit/Shade", "Energy balance")
  if(inherits(out, c("growth_day"))) {
    plot_main_choices = c(plot_main_choices, 
                          "Labile carbon balance")
  }
  subdaily_soil_plot_choices = .getSubdailySoilPlotTypes()
  subdaily_plant_plot_choices = .getSubdailyPlantPlotTypes()
  subdaily_sunlitshade_plot_choices = .getSubdailySunlitShadePlotTypes()
  subdaily_energy_plot_choices = .getSubdailyEnergyBalancePlotTypes()
  subdaily_labile_plot_choices = .getSubdailyLabilePlotTypes()
  
  ui <- bslib::page_sidebar(
    title = "Interactive plots",
    window_title = "Interactive plots",
    theme = .shiny_theme(),
    sidebar = .shiny_sidebar(
      selectInput(
        inputId = "plot_main_type",
        label = "Category",
        choices = plot_main_choices,
        selected = plot_main_choices[1]
      ),
      selectInput(
        inputId = "plot_var",
        label = "Variable", 
        choices = subdaily_soil_plot_choices,
        selected = subdaily_soil_plot_choices[1]
      ),
      conditionalPanel(
        condition = .shiny_input_in("plot_main_type", c("Plants", "Sunlit/Shade")),
        bslib::input_switch(
          id = "byspecies_check",
          label = "Aggregate by species",
          value = FALSE
        )
      )
    ),
    .shiny_plot_card("spatial_plot")
  )
  server <- function(input, output, session) {
    plot_choices <- reactive(
      switch(input$plot_main_type,
             "Soil" = subdaily_soil_plot_choices,
             "Plants" = subdaily_plant_plot_choices,
             "Sunlit/Shade" = subdaily_sunlitshade_plot_choices,
             "Energy balance" = subdaily_energy_plot_choices,
             "Labile carbon balance" = subdaily_labile_plot_choices)
    )
    observe({
      updateSelectInput(session, "plot_var",
                        choices = plot_choices())
    })
    output$spatial_plot <- renderPlot({
      # Keep the previous plot until the variable list matches the selected category
      req(input$plot_var %in% plot_choices(), cancelOutput = TRUE)
      plot(out, type = input$plot_var, bySpecies = input$byspecies_check)
    }, res = .shiny_plot_res())
  }
  
  shinyApp(ui = ui, server = server)
}

.shinyplot_sim<-function(out, measuredData = NULL) {
  if(inherits(out, c("spwb_day", "pwb_day", "growth_day"))) return(.shinyplot_day(out))
  if(!inherits(out, c("aspwb","growth", "pwb" , "spwb", "fordyn"))) stop("Wrong class for 'out'. Should either be 'spwb', 'growth' or 'fordyn'.")
  type_out = class(out)[1] #growth, spwb, fordyn
  out_1 <- out
  if(type_out=="aspwb") {
    transpirationMode = NA
    subdaily_out = FALSE
    cohorts_out = character(0)
    cohorts_sp_out = character(0)
    dates_out = as.Date(row.names(out$WaterBalance))
  } else if(type_out %in% c("spwb", "pwb")) {
    transpirationMode = out$spwbInput$control$transpirationMode
    subdaily_out = out$spwbInput$control$subdailyResults
    cohorts_out = row.names(out$spwbInput$cohorts)
    cohorts_sp_out = paste0(row.names(out$spwbInput$cohorts), 
                            " (",out$spwbInput$cohorts$Name, ")")
    dates_out = as.Date(row.names(out$WaterBalance))
  } else if(type_out=="growth") {
    transpirationMode = out$growthInput$control$transpirationMode
    cohorts_out = row.names(out$growthInput$cohorts)
    cohorts_sp_out = paste0(row.names(out$growthInput$cohorts), 
                            " (",out$growthInput$cohorts$Name, ")")
    subdaily_out = out$growthInput$control$subdailyResults
    dates_out = as.Date(row.names(out$WaterBalance))
  } else { # fordyn
    out_1 = out$GrowthResults[[1]]
    transpirationMode = out_1$growthInput$control$transpirationMode
    cohorts_out = row.names(out_1$growthInput$cohorts)
    sp_out = out_1$growthInput$cohorts$Name
    if(length(out$GrowthResults)>1) {
      for(i in 2:length(out$GrowthResults)) {
        out_i = out$GrowthResults[[i]]
        cn = row.names(out_i$growthInput$cohorts)
        for(j in 1:length(cn)) {
          if(!(cn[j] %in% cohorts_out)) {
            cohorts_out = c(cohorts_out, cn[j])
            sp_out = c(sp_out, out_i$growthInput$cohorts$Name[j])
          }
        }
      }
    }
    cohorts_sp_out = paste0(cohorts_out, 
                            " (",sp_out, ")")
    subdaily_out = FALSE
    dates_out = NULL
    for(i in 1:length(out$GrowthResults)) {
      if(is.null(dates_out)) dates_out = as.Date(row.names(out$GrowthResults[[i]]$WaterBalance))
      else dates_out = c(dates_out, as.Date(row.names(out$GrowthResults[[i]]$WaterBalance)))
    }
  }
  subdaily_out = isTRUE(subdaily_out)
  cohort_choices = cohorts_out
  names(cohort_choices) = cohorts_sp_out
  
  if(!is.null(measuredData)) {
    if(type_out=="fordyn") {
      warning("Evaluation is not available for 'fordyn' results. 'measuredData' will be ignored.")
      measuredData = NULL
    } else {
      # Evaluation functions expect prefix 'LFMC_', but 'FMC_' is also accepted here (as in 'exampleobs')
      fmc_cols = which(names(measuredData) %in% paste0("FMC_", cohorts_out))
      fmc_cols = fmc_cols[!(paste0("L", names(measuredData)[fmc_cols]) %in% names(measuredData))]
      names(measuredData)[fmc_cols] = paste0("L", names(measuredData)[fmc_cols])
    }
  }
  
  weather_plot_choices = .getWeatherPlotTypes()
  wb_plot_choices = .getWaterBalancePlotTypes(type_out)
  stand_plot_choices = .getStandPlotTypes(type_out)
  soil_plot_choices = .getSoilPlotTypes(type_out) 
  
  if(type_out!="aspwb") {
    plant_plot_choices = .getPlantPlotTypes(transpirationMode)
    sunlitshade_plot_choices = .getSunlitShadePlotTypes(transpirationMode)
    energy_plot_choices = .getEnergyPlotTypes(transpirationMode)
    labile_plot_choices = .getLabileGROWTHPlotTypes(transpirationMode)
    plant_balance_plot_choices = .getCohortBiomassBalanceGROWTHPlotTypes(transpirationMode)
    plant_structure_plot_choices = .getStructuralGROWTHPlotTypes(transpirationMode)
    plant_growthmortality_plot_choices = .getGrowthMortalityGROWTHPlotTypes(transpirationMode)
    forest_dynamics_plot_choices = .getUniqueFORDYNPlotTypes(transpirationMode)
    fire_hazard_plot_choices = .getFireHazardPlotTypes()
  }
  
  plot_main_choices <- c("Weather","Water balance", "Soil")
  if(type_out=="pwb") plot_main_choices <- "Soil" # plot.pwb() does not support weather or water balance plots
  if(type_out!= "aspwb") {
    plot_main_choices <- c(plot_main_choices, "Stand", "Plants")
    if(transpirationMode %in% c("Sperry","Sureau")) {
      plot_main_choices = c(plot_main_choices,"Sunlit/Shade", "Energy balance")
    }
    if("FireHazard" %in% names(out) || "FireHazard" %in% names(out_1)) {
      plot_main_choices = c(plot_main_choices, "Fire hazard")
    }
    if(type_out %in% c("growth", "fordyn")) {
      plot_main_choices = c(plot_main_choices, 
                            "Labile carbon balance",
                            "Biomass balance",
                            "Plant structure",
                            "Growth & mortality")
    }
    if(type_out=="fordyn") {
      plot_main_choices = c(plot_main_choices, "Forest structure & composition")
    }
  }
  
  subdaily_soil_plot_choices = .getSubdailySoilPlotTypes()
  subdaily_plant_plot_choices = .getSubdailyPlantPlotTypes()
  subdaily_sunlitshade_plot_choices = .getSubdailySunlitShadePlotTypes()
  subdaily_labile_plot_choices = .getSubdailyLabilePlotTypes()
  subdaily_energy_plot_choices = .getSubdailyEnergyBalancePlotTypes()
  
  # Variables available for a given plot category (NULL if the category is not available)
  get_plot_choices <- function(main_plot, subdaily = FALSE) {
    if(subdaily) {
      return(switch(main_plot,
                    "Soil" = subdaily_soil_plot_choices,
                    "Plants" = subdaily_plant_plot_choices,
                    "Sunlit/Shade" = subdaily_sunlitshade_plot_choices,
                    "Energy balance" = subdaily_energy_plot_choices,
                    "Labile carbon balance" = subdaily_labile_plot_choices))
    }
    switch(main_plot,
           "Weather" = weather_plot_choices,
           "Water balance" = wb_plot_choices,
           "Soil" = soil_plot_choices,
           "Stand" = stand_plot_choices,
           "Plants" = plant_plot_choices,
           "Sunlit/Shade" = sunlitshade_plot_choices,
           "Energy balance" = energy_plot_choices,
           "Fire hazard" = fire_hazard_plot_choices,
           "Labile carbon balance" = labile_plot_choices,
           "Biomass balance" = plant_balance_plot_choices,
           "Plant structure" = plant_structure_plot_choices,
           "Growth & mortality" = plant_growthmortality_plot_choices,
           "Forest structure & composition" = forest_dynamics_plot_choices)
  }
  # Plot categories whose variables are defined for plant cohorts
  cohort_main_choices <- c("Plants", "Sunlit/Shade", "Labile carbon balance", 
                           "Biomass balance", "Plant structure", "Growth & mortality")
  plot_main_selected <- ifelse(type_out=="pwb", "Plants", "Water balance")
  plot_type_choices <- get_plot_choices(plot_main_selected)
  
  # Controls are shown only when they have an effect on the selected plot
  variable_panel <- bslib::accordion_panel(
    "Variable", 
    icon = icon("chart-line"),
    selectInput(
      inputId = "plot_main_type",
      label = "Category", 
      choices = plot_main_choices,
      selected = plot_main_selected
    ),
    selectInput(
      inputId = "plot_type",
      label = "Variable", 
      choices = plot_type_choices,
      selected = plot_type_choices[1]
    ),
    if(subdaily_out) bslib::input_switch(
      id = "subdaily_check",
      label = "Subdaily plots",
      value = FALSE
    )
  )
  # Forest structure plots are drawn by simulation step, not by date
  time_panel <- .shiny_conditional_accordion_panel(
    condition = paste0("!(", .shiny_input_in("plot_main_type", "Forest structure & composition"), ")"),
    "Time",
    icon = icon("calendar"),
    sliderInput(
      inputId = "date_range",
      label = "Date range",
      value = c(dates_out[1],dates_out[length(dates_out)]),
      min = dates_out[1],
      max = dates_out[length(dates_out)]
    ),
    conditionalPanel(
      condition = "!input.subdaily_check",
      selectInput(
        inputId = "summary_type",
        label = "Temporal aggregation", 
        choices = c("None" = "day", 
                    "By weeks" = "week", 
                    "By months" = "month", 
                    "By seasons" = "quarter", 
                    "By years" = "year"),
        selected = ifelse(type_out=="fordyn","year","day")
      )
    )
  )
  sidebar_panels <- list(variable_panel, time_panel)
  if(length(cohort_choices)>0) {
    plants_panel <- .shiny_conditional_accordion_panel(
      condition = .shiny_input_in("plot_main_type", cohort_main_choices),
      "Plants",
      icon = icon("leaf"),
      radioButtons(
        inputId = "plant_group_selection",
        label = "Plant group",
        choices = c("All" = "all", "Trees" = "trees", "Shrubs" = "shrubs"),
        selected = "all",
        inline = TRUE
      ),
      selectizeInput(
        inputId = "cohort_selection",
        label = "Plant cohorts",
        choices = cohort_choices,
        selected = cohort_choices,
        multiple = TRUE,
        options = list(plugins = list("remove_button"))
      ),
      div(
        class = "d-flex gap-3 mb-3",
        actionLink("cohorts_all", "Select all"),
        actionLink("cohorts_none", "Clear")
      ),
      bslib::input_switch(
        id = "byspecies_check",
        label = "Aggregate by species",
        value = FALSE
      )
    )
    sidebar_panels <- c(sidebar_panels, list(plants_panel))
  }
  results_sidebar <- .shiny_sidebar(do.call(bslib::accordion, c(sidebar_panels, list(open = TRUE))))
  results_card <- .shiny_plot_card("results_plot")
  
  eval_choices = c()
  if(!is.null(measuredData)) {
    if("SWC" %in% names(measuredData)) {
      eval_choices[["Soil water content"]] = "SWC"
    } 
    if("REW" %in% names(measuredData)) {
      eval_choices[["Relative extractable water"]] = "REW"
    }
    if("ETR" %in% names(measuredData)) {
      eval_choices[["Total evapotranspiration"]] = "ETR"
      eval_choices[["Total ET against modelled SE+TR"]] = "SE+TR"
    }
    if(any(paste0("E_", cohorts_out) %in% names(measuredData))) {
      eval_choices[["Transpiration per leaf area"]] = "E"
    }
    if(any(paste0("LFMC_", cohorts_out) %in% names(measuredData))) {
      eval_choices[["Live fuel moisture content"]] = "LFMC"
    }
    if(any(c(paste0("PD_", cohorts_out) %in% names(measuredData),
             paste0("MD_", cohorts_out) %in% names(measuredData)))) {
      eval_choices[["Leaf water potential"]] = "WP"
    }
    if(type_out=="growth" && any(paste0("BAI_", cohorts_out) %in% names(measuredData))) {
      eval_choices[["Basal area increment"]] = "BAI"
    }
    if(type_out=="growth" && any(paste0("DI_", cohorts_out) %in% names(measuredData))) {
      eval_choices[["Diameter increment"]] = "DI"
    }
    if(type_out=="growth" && any(paste0("DBH_", cohorts_out) %in% names(measuredData))) {
      eval_choices[["Diameter at breast height"]] = "DBH"
    }
    if(type_out=="growth" && any(paste0("Height_", cohorts_out) %in% names(measuredData))) {
      eval_choices[["Plant height"]] = "Height"
    }
  }
  # Evaluation types with one observed variable per plant cohort
  cohort_eval_choices <- c("E", "BAI", "DI", "DBH", "Height", "LFMC", "WP")
  
  if(is.null(measuredData)) {
    ui <- bslib::page_sidebar(
      title = "Interactive plots",
      window_title = "Interactive plots",
      theme = .shiny_theme(),
      sidebar = results_sidebar,
      results_card
    )
  } else {
    evaluation_sidebar <- .shiny_sidebar(
      selectInput(
        inputId = "eval_type",
        label = "Evaluation type", 
        choices = eval_choices,
        selected = eval_choices[1]
      ),
      conditionalPanel(
        condition = .shiny_input_in("eval_type", cohort_eval_choices),
        selectInput(
          inputId = "eval_cohort",
          label = "Plant cohort",
          choices = c()
        )
      ),
      selectInput(
        inputId = "eval_summary_type",
        label = "Temporal aggregation", 
        choices = c("By days" = "day", 
                    "By weeks" = "week", 
                    "By months" = "month", 
                    "By years" = "year"),
        selected = "day"
      )
    )
    evaluation_card <- bslib::navset_card_tab(
      full_screen = TRUE,
      bslib::nav_panel("Dynamic", plotOutput("dynamic_eval_plot", height = "100%")),
      bslib::nav_panel("Scatter", plotOutput("scatter_eval_plot", height = "100%")), 
      bslib::nav_panel("Stats", verbatimTextOutput("eval_stats"))
    )
    ui <- bslib::page_navbar(
      title = "Interactive plots",
      window_title = "Interactive plots",
      theme = .shiny_theme(),
      bslib::nav_panel("Results", 
                       bslib::layout_sidebar(sidebar = results_sidebar, results_card)),
      bslib::nav_panel("Evaluation", 
                       bslib::layout_sidebar(sidebar = evaluation_sidebar, evaluation_card))
    )
  }
  
  # Define server logic required to draw a histogram
  server <- function(input, output, session) {
    is_subdaily <- reactive(subdaily_out && isTRUE(input$subdaily_check))
    plot_choices <- reactive(get_plot_choices(req(input$plot_main_type), is_subdaily()))
    observe({
      main_choices <- plot_main_choices
      if(is_subdaily()) {
        main_choices <- main_choices[main_choices %in% c("Plants", "Sunlit/Shade","Labile carbon balance", "Soil", "Energy balance")]
      }
      # Keep current category if still available
      main_selected <- isolate(input$plot_main_type)
      if(!isTRUE(main_selected %in% main_choices)) main_selected <- main_choices[1]
      updateSelectInput(session, "plot_main_type",
                        choices = main_choices,
                        selected = main_selected)
    })
    observe({
      updateSelectInput(session, "plot_type",
                        choices = req(plot_choices()))
    })
    # Cohorts of the selected plant group
    group_choices <- reactive({
      switch(req(input$plant_group_selection),
             "trees" = cohort_choices[substr(cohorts_out,1,1)=="T"],
             "shrubs" = cohort_choices[substr(cohorts_out,1,1)=="S"],
             cohort_choices)
    })
    observe({
      updateSelectizeInput(session, "cohort_selection",
                           choices = group_choices(),
                           selected = group_choices())
    })
    observeEvent(input$cohorts_all, {
      updateSelectizeInput(session, "cohort_selection", selected = group_choices())
    })
    observeEvent(input$cohorts_none, {
      updateSelectizeInput(session, "cohort_selection", selected = character(0))
    })
    output$results_plot <- renderPlot({
      # Keep the previous plot until the variable list matches the selected category
      req(input$plot_type %in% plot_choices(), cancelOutput = TRUE)
      cohorts_sel = NULL
      if(input$plot_main_type %in% cohort_main_choices) {
        cohorts_sel = cohort_choices[cohort_choices %in% input$cohort_selection]
        validate(need(length(cohorts_sel)>0, "Select at least one plant cohort"))
      }
      date_lim = input$date_range
      date_range = dates_out[dates_out >= date_lim[1] & dates_out <= date_lim[2]]
      plot(out, type = input$plot_type, dates = date_range,
           summary.freq = input$summary_type, 
           subdaily = is_subdaily(),
           cohorts = cohorts_sel,
           bySpecies = isTRUE(input$byspecies_check))
    }, res = .shiny_plot_res())
    if(!is.null(measuredData)) {
      # Cohorts with observations for the selected evaluation type (NULL for stand-level variables)
      eval_cohort_choices <- reactive({
        eval_plot <- req(input$eval_type)
        if(!(eval_plot %in% cohort_eval_choices)) return(NULL)
        if(eval_plot == "WP") {
          sel = paste0("MD_", cohorts_out) %in% names(measuredData) | paste0("PD_", cohorts_out) %in% names(measuredData)
        } else {
          sel = paste0(eval_plot,"_", cohorts_out) %in% names(measuredData)
        }
        cohort_choices[sel]
      })
      observe({
        sub_choices <- eval_cohort_choices()
        if(is.null(sub_choices)) sub_choices <- character(0)
        updateSelectInput(session, "eval_cohort",
                          choices = sub_choices)
      })
      # Keep the previous output until the cohort list matches the evaluation type
      eval_cohort <- reactive({
        if(is.null(eval_cohort_choices())) return(NULL)
        req(input$eval_cohort %in% eval_cohort_choices(), cancelOutput = TRUE)
        input$eval_cohort
      })
      output$dynamic_eval_plot <- renderPlot(
        evaluation_plot(out, measuredData, 
                        type = req(input$eval_type),
                        temporalResolution = input$eval_summary_type,
                        cohort = eval_cohort(),
                        plotType = "dynamics"),
        res = .shiny_plot_res()
      )
      output$scatter_eval_plot <- renderPlot(
        evaluation_plot(out, measuredData, 
                        type = req(input$eval_type),
                        temporalResolution = input$eval_summary_type,
                        cohort = eval_cohort(),
                        plotType = "scatter"),
        res = .shiny_plot_res()
      )
      output$eval_stats <- renderPrint({
        evaluation_stats(out, measuredData, 
                         type = req(input$eval_type),
                         temporalResolution = input$eval_summary_type,
                         cohort = eval_cohort())
      })
    }
  }
  
  # Run the application 
  shinyApp(ui = ui, server = server)
}


#' Shiny app with interactive plots
#' 
#' Creates a shiny app with interactive plots for simulation results and evaluation
#' 
#' @param x An object of the right class.
#' @param measuredData A data frame with observed/measured values (see \code{\link{evaluation_plot}}).
#' @param ... Additional parameters.
#' 
#' @details Only run this function in interactive mode. When \code{measuredData} is not \code{NULL}, an additional panel is shown for evaluation plots.
#' 
#' @return An object that represents the shiny app
#' 
#' @author Miquel De \enc{Cáceres}{Caceres} Ainsa, CREAF
#' 
#' @seealso \code{\link{plot.spwb}}, \code{\link{evaluation_plot}}
#' 
#' @name shinyplot
shinyplot<-function(x, ...) {
  UseMethod("shinyplot", x)
}

#' @rdname shinyplot 
shinyplot.growth<-function(x, measuredData = NULL, ...) {
  .shinyplot_sim(x, measuredData = measuredData)
}

#' @rdname shinyplot
shinyplot.aspwb<-function(x, measuredData = NULL, ...) {
  .shinyplot_sim(x, measuredData = measuredData)
}


#' @rdname shinyplot
shinyplot.spwb<-function(x, measuredData = NULL, ...) {
  .shinyplot_sim(x, measuredData = measuredData)
}

#' @rdname shinyplot
shinyplot.pwb<-function(x, measuredData = NULL, ...) {
  .shinyplot_sim(x, measuredData = measuredData)
}

#' @rdname shinyplot
shinyplot.fordyn<-function(x, measuredData = NULL, ...) {
  .shinyplot_sim(x, measuredData = measuredData)
}

#' @rdname shinyplot
shinyplot.growth_day<-function(x, ...) {
  .shinyplot_day(x)
}

#' @rdname shinyplot
shinyplot.spwb_day<-function(x, ...) {
  .shinyplot_day(x)
}

#' @rdname shinyplot
shinyplot.pwb_day<-function(x, ...) {
  .shinyplot_day(x)
}



