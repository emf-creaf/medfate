library(medfate)

data(examplemeteo)
data(exampleforest)
data(SpParamsMED)
data(exampleobs)
examplesoil <- defaultSoilParams(4)
control <- defaultControl("Granier")
control$verbose <- FALSE
control_sub <- defaultControl("Sperry")
control_sub$verbose <- FALSE
control_sub$subdailyResults <- TRUE
meteo <- examplemeteo[120:150,]

x <- spwbInput(exampleforest, examplesoil, SpParamsMED, control)
S <- spwb(x, meteo, latitude = 41.82592, elevation = 100)
# P <- pwb(x, meteo, W = as.matrix(S$Soil$SWC[,1:4]), latitude = 41.82592, elevation = 100)
G <- growth(growthInput(exampleforest, examplesoil, SpParamsMED, control), 
            meteo, latitude = 41.82592, elevation = 100)
S_sub <- spwb(spwbInput(exampleforest, examplesoil, SpParamsMED, control_sub), 
              meteo[1:2,], latitude = 41.82592, elevation = 100)
A <- aspwb(aspwbInput(0.75, control, examplesoil), meteo, latitude = 41.82592, elevation = 100)
FD <- fordyn(exampleforest, examplesoil, SpParamsMED, examplemeteo, control,
             latitude = 41.82592, elevation = 100)

# Initial values that a browser would send
set_inputs <- function(session, ...) {
  inputs <- list(subdaily_check = FALSE, plot_main_type = "Plants", plot_type = "PlantTranspiration",
                 date_range = as.Date(c("2001-01-01", "2001-12-31")), summary_type = "day",
                 plant_group_selection = "all", byspecies_check = FALSE, 
                 cohort_selection = row.names(x$cohorts),
                 eval_summary_type = "day")
  do.call(session$setInputs, utils::modifyList(inputs, list(...), keep.null = TRUE))
}
app_html <- function(app) {
  ui <- environment(app$serverFuncSource)$ui
  as.character(ui)
}

test_that("plots are rendered for all result classes", {
  skip_on_cran()
  for(out in list(S, G, A, FD)) {
    main <- if(inherits(out, "aspwb")) "Soil" else "Plants"
    type <- if(inherits(out, "aspwb")) "SoilPsi" else "PlantTranspiration"
    app <- shinyplot(out)
    expect_s3_class(app, "shiny.appobj")
    shiny::testServer(app, {
      set_inputs(session, plot_main_type = main, plot_type = type)
      expect_type(output$results_plot$src, "character")
    })
  }
})

test_that("subdaily option depends on the availability of subdaily results", {
  skip_on_cran()
  expect_false(grepl('id="subdaily_check"', app_html(shinyplot(S))))
  expect_true(grepl('id="subdaily_check"', app_html(shinyplot(S_sub))))
  shiny::testServer(shinyplot(S), {
    set_inputs(session, subdaily_check = TRUE, plot_type = "PlantPsi")
    expect_type(output$results_plot$src, "character")
  })
  shiny::testServer(shinyplot(S_sub), {
    set_inputs(session, subdaily_check = TRUE, plot_type = "LeafPsiAverage")
    expect_type(output$results_plot$src, "character")
  })
})

test_that("empty cohort selection gives a message for cohort plots only", {
  skip_on_cran()
  shiny::testServer(shinyplot(S), {
    set_inputs(session, cohort_selection = NULL)
    expect_error(output$results_plot, "Select at least one plant cohort", class = "validation")
    session$setInputs(plot_main_type = "Soil", plot_type = "SoilPsi")
    expect_type(output$results_plot$src, "character")
  })
})

test_that("plot is not drawn while variable and category do not match", {
  skip_on_cran()
  shiny::testServer(shinyplot(S_sub), {
    set_inputs(session, subdaily_check = TRUE, plot_type = "PlantLAI")
    expect_error(output$results_plot, class = "shiny.silent.error")
  })
})

test_that("evaluation works for stand and cohort variables", {
  skip_on_cran()
  shiny::testServer(shinyplot(G, exampleobs), {
    set_inputs(session, eval_type = "SWC", eval_cohort = "")
    expect_type(output$dynamic_eval_plot$src, "character")
    for(type in c("E", "LFMC", "BAI")) {
      session$setInputs(eval_type = type, eval_cohort = "T1_158")
      expect_type(output$dynamic_eval_plot$src, "character")
      expect_type(output$scatter_eval_plot$src, "character")
      expect_match(output$eval_stats, "NSE")
    }
  })
  html <- app_html(shinyplot(G, exampleobs))
  expect_true(grepl('value="LFMC"', html))
  expect_false(grepl('value="REW"', html))
})

test_that("evaluation is not offered for fordyn", {
  skip_on_cran()
  expect_warning(app <- shinyplot(FD, exampleobs), "measuredData")
  expect_false(grepl("eval_type", app_html(app)))
})

test_that("apps for single-day and forest objects are rendered", {
  skip_on_cran()
  x_sub <- spwbInput(exampleforest, examplesoil, SpParamsMED, control_sub)
  D <- spwb_day(x_sub, as.Date("2001-05-01"), 
                c(MinTemperature = 8, MaxTemperature = 20, MinRelativeHumidity = 40, 
                  MaxRelativeHumidity = 90, Radiation = 20, WindSpeed = 2, Precipitation = 0), 
                latitude = 41.82592, elevation = 100, slope = 0, aspect = 0)
  shiny::testServer(shinyplot(D), {
    session$setInputs(plot_main_type = "Plants", plot_var = "LeafPsiAverage", byspecies_check = FALSE)
    expect_type(output$spatial_plot$src, "character")
    # Variable does not belong to the category yet
    session$setInputs(plot_main_type = "Energy balance")
    expect_error(output$spatial_plot, class = "shiny.silent.error")
  })
  shiny::testServer(shinyplot(exampleforest, SpParamsMED), {
    session$setInputs(plot_main_type = "LeafAreaDensity", bycohort_check = TRUE, byspecies_check = FALSE,
                      includeherbs_check = FALSE, includemist_check = FALSE)
    expect_type(output$forest_plot$src, "character")
  })
})

test_that("dates selected by dragging are converted, clamped and widened", {
  brush_dates <- medfate:::.shiny_brush_dates
  dates <- seq(as.Date("2001-01-01"), as.Date("2001-12-31"), by = "day")
  d <- function(x) as.numeric(as.Date(x))
  expect_null(brush_dates(NULL, dates))
  expect_equal(brush_dates(list(xmin = d("2001-03-01"), xmax = d("2001-04-10")), dates),
               as.Date(c("2001-03-01", "2001-04-10")))
  # Reversed and outside the simulation period
  expect_equal(brush_dates(list(xmin = d("2002-02-01"), xmax = d("2001-11-01")), dates),
               as.Date(c("2001-11-01", "2001-12-31")))
  # Less than two days
  expect_equal(brush_dates(list(xmin = d("2001-05-01") + 0.2, xmax = d("2001-05-01") + 0.4), dates),
               as.Date(c("2001-05-01", "2001-05-02")))
  expect_equal(brush_dates(list(xmin = d("2002-03-01"), xmax = d("2002-04-01")), dates),
               as.Date(c("2001-12-30", "2001-12-31")))
  # Subdaily plots (date-time axis, in seconds)
  t <- function(x) as.numeric(as.POSIXct(x, tz = "UTC"))
  expect_equal(brush_dates(list(xmin = t("2001-06-01 10:00"), xmax = t("2001-06-03 15:00")), dates, subdaily = TRUE),
               as.Date(c("2001-06-01", "2001-06-03")))
})

test_that("plots can be downloaded as PNG", {
  skip_on_cran()
  is_png <- function(file) identical(readBin(file, "raw", 8), as.raw(c(0x89, 0x50, 0x4e, 0x47, 0x0d, 0x0a, 0x1a, 0x0a)))
  shiny::testServer(shinyplot(G, exampleobs), {
    set_inputs(session, eval_type = "E", eval_cohort = "T1_158", eval_tabs = "Scatter")
    expect_true(is_png(output$results_plot_download))
    expect_true(is_png(output$eval_plot_download))
  })
  shiny::testServer(shinyplot(exampleforest, SpParamsMED), {
    session$setInputs(plot_main_type = "LeafAreaDensity", bycohort_check = FALSE, byspecies_check = FALSE,
                      includeherbs_check = FALSE, includemist_check = FALSE)
    expect_true(is_png(output$forest_plot_download))
  })
})
