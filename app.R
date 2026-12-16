
library(shiny)
library(plotly)
library(ggplot2)
library(dplyr)
library(denguedatahub)

# Load weekly dengue data
data("srilanka_weekly_data", package = "denguedatahub")

dengue_data <- srilanka_weekly_data %>%
  mutate(
    week_date = as.Date(start.date, format = "%m/%d/%Y")
  ) %>%
  arrange(district, week_date)

# Prepare PCA data with all features
feature_names <- features %>%
  select(where(is.numeric)) %>%
  names()

pca_display <- pca_scores %>%
  select(-any_of(feature_names)) %>%
  left_join(features, by = "district")

# UI
ui <- fluidPage(
  
  titlePanel("Dengue Time Series PCA Explorer"),
  
  fluidRow(
    
    column(
      5,
      
      selectInput(
        "colour_feature",
        "Colour PCA space according to:",
        choices = feature_names,
        selected = "trend_strength"
      ),
      
      plotlyOutput("pca_plot", height = "550px")
    ),
    
    column(
      7,
      
      h4(textOutput("selected_district")),
      
      plotOutput("ts_plot", height = "500px")
    )
  )
)

# Server
server <- function(input, output, session) {
  
  selected <- reactiveVal("Colombo")
  
  # PCA scatterplot
  output$pca_plot <- renderPlotly({
    
    req(input$colour_feature)
    
    colour_formula <- as.formula(
      paste0("~`", input$colour_feature, "`")
    )
    
    plot_ly(
      data = pca_display,
      x = ~PC1,
      y = ~PC2,
      type = "scatter",
      mode = "markers",
      key = ~district,
      source = "pca",
      color = colour_formula,
      colors = viridisLite::viridis(100),
      text = ~paste0(
        "District: ", district,
        "<br>", input$colour_feature, ": ",
        round(.data[[input$colour_feature]], 3),
        "<br>PC1: ", round(PC1, 3),
        "<br>PC2: ", round(PC2, 3)
      ),
      hoverinfo = "text",
      marker = list(size = 12, opacity = 0.85)
    ) %>%
      
      layout(
        xaxis = list(
          title = sprintf("PC1 (%.1f%%)", pve[1])
        ),
        yaxis = list(
          title = sprintf("PC2 (%.1f%%)", pve[2]),
          scaleanchor = "x",
          scaleratio = 1
        ),
        coloraxis = list(
          colorbar = list(
            title = input$colour_feature
          )
        ),
        showlegend = FALSE
      )
  })
  
  # Capture clicked district
  observeEvent(
    event_data("plotly_click", source = "pca"),
    {
      click <- event_data("plotly_click", source = "pca")
      selected(click$key)
    }
  )
  
  # Selected district
  output$selected_district <- renderText({
    paste("Weekly dengue cases:", selected())
  })
  
  # Original weekly time series
  output$ts_plot <- renderPlot({
    
    req(selected())
    
    ts_data <- dengue_data %>%
      filter(district == selected()) %>%
      arrange(week_date)
    
    ggplot(ts_data, aes(
      x = week_date,
      y = cases
    )) +
      
      geom_line(
        colour = "#7570B3",
        linewidth = 0.7
      ) +
      
      labs(
        title = selected(),
        x = "Year",
        y = "Weekly dengue cases"
      ) +
      
      theme_classic(base_size = 13)
    
  })
  
}

shinyApp(ui, server)
