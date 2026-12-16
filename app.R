
# ============================================================
# Dengue Time Series PCA Explorer
# ============================================================

library(shiny)
library(tidyverse)
library(plotly)
library(denguedatahub)
library(viridisLite)

# ------------------------------------------------------------
# 1. Load data
# ------------------------------------------------------------

data("srilanka_weekly_data", package = "denguedatahub")

features <- read_csv(
  "results/features.csv",
  show_col_types = FALSE
)

# ------------------------------------------------------------
# 2. Prepare PCA data
# ------------------------------------------------------------

pca_data <- features %>%
  select(district, where(is.numeric)) %>%
  filter(if_all(-district, ~ is.finite(.x)))

# Remove zero-variance features
pca_numeric <- pca_data %>%
  select(-district) %>%
  select(where(~ sd(.x, na.rm = TRUE) > 0))

# PCA
pca <- prcomp(
  pca_numeric,
  center = TRUE,
  scale. = TRUE
)

# Percentage variance explained
pve <- (pca$sdev^2 / sum(pca$sdev^2)) * 100

# PCA scores
pca_scores <- as_tibble(pca$x) %>%
  mutate(district = pca_data$district)

# ------------------------------------------------------------
# 3. Prepare PCA display data
# ------------------------------------------------------------

feature_names <- names(pca_numeric)

pca_display <- pca_scores %>%
  left_join(features, by = "district")

# ------------------------------------------------------------
# 4. Prepare weekly dengue data
# ------------------------------------------------------------

dengue_data <- srilanka_weekly_data %>%
  mutate(
    week_date = as.Date(
      start.date,
      tryFormats = c("%m/%d/%Y", "%Y-%m-%d")
    )
  ) %>%
  filter(
    !is.na(week_date),
    is.finite(cases)
  ) %>%
  arrange(district, week_date)

# ------------------------------------------------------------
# 5. UI
# ------------------------------------------------------------

ui <- fluidPage(
  
  titlePanel("Dengue Time Series PCA Explorer"),
  
  sidebarLayout(
    
    sidebarPanel(
      
      h4("PCA settings"),
      
      selectInput(
        "colour_feature",
        "Colour PCA space according to:",
        choices = feature_names,
        selected = if ("trend_strength" %in% feature_names) {
          "trend_strength"
        } else {
          feature_names[1]
        }
      ),
      
      hr(),
      
      h4("District selection"),
      
      textOutput("selected_district"),
      
      actionButton(
        "reset",
        "Reset to Colombo",
        icon = icon("refresh")
      ),
      
      width = 2
    ),
    
    mainPanel(
      
      fluidRow(
        
        # ----------------------------------------------------
        # PCA plot
        # ----------------------------------------------------
        
        column(
          
          width = 6,
          
          h4("PCA Feature Space"),
          
          plotlyOutput(
            "pca_plot",
            height = "600px"
          )
          
        ),
        
        # ----------------------------------------------------
        # Time series plot
        # ----------------------------------------------------
        
        column(
          
          width = 6,
          
          h4("Weekly Dengue Cases"),
          
          plotlyOutput(
            "ts_plot",
            height = "600px"
          )
          
        )
        
      ),
      
      width = 10
    )
  )
)

# ------------------------------------------------------------
# 6. Server
# ------------------------------------------------------------

server <- function(input, output, session) {
  
  # Default selection
  selected <- reactiveVal("Colombo")
  
  # ----------------------------------------------------------
  # PCA scatterplot
  # ----------------------------------------------------------
  
  output$pca_plot <- renderPlotly({
    
    req(input$colour_feature)
    
    plot_ly(
      
      data = pca_display,
      
      x = ~PC1,
      y = ~PC2,
      
      type = "scatter",
      mode = "markers",
      
      key = ~district,
      source = "pca",
      
      color = as.formula(
        paste0("~`", input$colour_feature, "`")
      ),
      
      colors = viridis(100),
      
      text = ~paste0(
        "<b>", district, "</b>",
        "<br>", input$colour_feature, ": ",
        round(.data[[input$colour_feature]], 3),
        "<br>PC1: ", round(PC1, 3),
        "<br>PC2: ", round(PC2, 3)
      ),
      
      hoverinfo = "text",
      
      marker = list(
        size = 12,
        opacity = 0.85,
        line = list(
          color = "white",
          width = 0.7
        )
      )
      
    ) %>%
      
      layout(
        
        xaxis = list(
          title = sprintf(
            "PC1 (%.1f%%)",
            pve[1]
          )
        ),
        
        yaxis = list(
          title = sprintf(
            "PC2 (%.1f%%)",
            pve[2]
          ),
          
          scaleanchor = "x",
          scaleratio = 1
        ),
        
        coloraxis = list(
          colorbar = list(
            title = input$colour_feature
          )
        ),
        
        showlegend = FALSE,
        
        margin = list(
          l = 65,
          r = 35,
          b = 65,
          t = 30
        )
      )
    
  })
  
  # ----------------------------------------------------------
  # Capture clicked district
  # ----------------------------------------------------------
  
  observeEvent(
    
    event_data(
      "plotly_click",
      source = "pca"
    ),
    
    {
      
      click <- event_data(
        "plotly_click",
        source = "pca"
      )
      
      if (!is.null(click$key)) {
        selected(as.character(click$key))
      }
      
    }
    
  )
  
  # ----------------------------------------------------------
  # Reset selection
  # ----------------------------------------------------------
  
  observeEvent(input$reset, {
    
    selected("Colombo")
    
  })
  
  # ----------------------------------------------------------
  # Selected district
  # ----------------------------------------------------------
  
  output$selected_district <- renderText({
    
    paste("Selected:", selected())
    
  })
  
  # ----------------------------------------------------------
  # Weekly dengue time series
  # ----------------------------------------------------------
  
  output$ts_plot <- renderPlotly({
    
    req(selected())
    
    ts_data <- dengue_data %>%
      filter(district == selected()) %>%
      arrange(week_date)
    
    validate(
      need(
        nrow(ts_data) > 0,
        "No weekly dengue data available."
      )
    )
    
    plot_ly(
      
      data = ts_data,
      
      x = ~week_date,
      y = ~cases,
      
      type = "scatter",
      mode = "lines",
      
      line = list(
        color = "#7570B3",
        width = 1.5
      ),
      
      text = ~paste0(
        "<b>", district, "</b>",
        "<br>Date: ", week_date,
        "<br>Cases: ", cases
      ),
      
      hoverinfo = "text"
      
    ) %>%
      
      layout(
        
        title = list(
          text = selected(),
          x = 0.02
        ),
        
        xaxis = list(
          title = "Year"
        ),
        
        yaxis = list(
          title = "Weekly dengue cases",
          rangemode = "tozero"
        ),
        
        margin = list(
          l = 65,
          r = 25,
          b = 65,
          t = 55
        )
        
      )
    
  })
  
}

# ------------------------------------------------------------
# 7. Run application
# ------------------------------------------------------------

shinyApp(ui = ui, server = server)

