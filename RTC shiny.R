
set.seed(101)


library(shiny)
library(bslib)
library(rTensor)
library(ggplot2)
library(dplyr)
library(tidyr)
library(DT)
library(mclust)

# goal layout: 

#     Title 
#
# -------------------
#
# for generated data (2D) choose 
# [ ] how many obs 
# [ ] how many outliers (cellwise)
# show data: 
#
#
#
# ---------------------
#
# ( ) choose method (decomposition): ROMPCA / MPCA 
# ( ) choose method (clustering): kmeans 
# 
# -----------------------
# 
# Show results: 
# show groups 

ui <- page_fluid(
  
  theme = bs_theme(
    version = 5,
    bootswatch = "flatly"
  ),
  
  titlePanel("Tensors"),
  
  # 1 ----- generate tensor 
  
  card(
    card_header("1. Generate a 3-way tensor"),
    
    layout_columns(
      sliderInput("ns", "how many slices?", min = 3, max = 10, value = 5),
      sliderInput("nc", "how many clusters?", min = 2, max = 5, value = 2),
      sliderInput("ncellout", "how many cellwise outliers?", min = 0, max = 50, value = 5)
    ), 
    
    sliderInput("noise_sd", "how much noise", min = 0, max = 2, value = 1),
    sliderInput("out_sd", "how much noise (outliers)", min = 1, max = 15, value = 10),
    
    actionButton("gen_tens", "Generate the 3-way tensor", 
                 class = "btn-primary")
  ),
  
  # 2 ----- look at tensor 
  
  card(
    card_header("2. Look at the tensor"),
    
    uiOutput("tensor_vis"),
    
    card(card_header("Tensor values"), verbatimTextOutput("tensor_values")),
    card(card_header("Slices heatmap"), plotOutput("heatmaps", height = "300px")), 
  ), 
  
  # 3 ------ decompose 
  
  card(
    card_header("3. MPCA decomposition"),
    
    radioButtons(
      "mpca_method",
      "Select decomposition method",
      choices = c(
        "Classical MPCA" = "classical",
        "Robust MPCA" = "robust"
      ),
      selected = "classical",
      inline = TRUE
    ),
    
    sliderInput(
      "ncomp",
      "Number of components per mode",
      min = 1, max = 5, value = 2
    ),
    
    actionButton(
      "decompose",
      "Run MPCA or ROMPCA",
      class = "btn-primary"
    )
  )
  
)


server <- function(input, output, session) {
  
  tensor_data <- reactiveVal(NULL)
  
  # gen_tensor <- function(n_clusters, # how many clusters 
  #                        n_slices,   # how many matrices 
  #                        n_cellwise, # how many cellwise outliers 
  #                        noise_sd,   # how 1 slice varies around center 
  #                        outlier_sd) # how far outliers are
  
  # Generate the tensor
  observeEvent(input$gen_tens, {
    result <- gen_tensor(
      n_clusters = input$nc,
      n_slices = input$ns,
      n_cellwise = input$ncellout,
      noise_sd = input$noise_sd,
      outlier_sd = input$out_sd
    )
    tensor_data(result)
  })
  
  # show the values 
  output$tensor_values <- renderPrint({
    req(tensor_data())
    print(tensor_data())
  })
  
  # Display slices
  output$heatmaps <- renderPlot({
    
    req(tensor_data())
    
    arr <- tensor_data()@data
    n <- dim(arr)[3]
    
    par(mfrow = c(1, n))
    
    zlim <- range(arr, na.rm = TRUE)
    
    for (i in seq_len(n)) {
      image(
        arr[, , i],
        col = hcl.colors(50, "viridis"),
        zlim = zlim,
        main = paste("Slice", i),
        xlab = "",
        ylab = "",
        axes = FALSE
      )
    }
    
  })
  
  # do MPCA / ROMPCA 
  
  decomposition <- reactiveVal(NULL)
  
  observeEvent(input$decompose, {
    
    req(tensor_data())
    
    X <- tensor_data()
    
    result <- if (input$mpca_method == "classical") {
      
      mpca_decomp <- mpca(X, rep(input$ncomp, length(dim(X)) - 1))
      
    } else {
      
      rompca_decomp <- 0
    }
    
    decomposition(result)
  })
  
}

shinyApp(ui, server)

