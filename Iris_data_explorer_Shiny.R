library(shiny)
library(tidyverse)
library(FactoMineR)
library(factoextra)
library(pheatmap)
library(plotly)

#Data preparation
data("iris")
vars <- names(iris)[1:4]

#Descriptive statistics
dat.summary <- iris %>% group_by(Species) %>%
  summarise(across(1:4, list(mean=mean, sd=sd)))

iris.long <- iris %>%
  pivot_longer(cols=1:4, names_to="Variable", values_to="Value")

#Correlation matrix
dat.cor <- cor(iris[,1:4])

#PCA
res.PCA <- PCA(iris[,1:4], graph=FALSE)

#CA
iris$Petal.Length.Group <- cut(
  iris$Petal.Length, breaks=3, labels=c("Short", "Medium", "Long"))
dat.CA <- table(iris$Species, iris$Petal.Length.Group)
res.CA <- CA(dat.CA, graph=FALSE)

#MCA
iris$Petal.Width.Group <- cut(
  iris$Petal.Width, breaks=3,
  labels=c("Narrow", "Medium.Width", "Wide"))
dat.MCA <- iris[,c("Species", "Petal.Length.Group", "Petal.Width.Group")]
res.mca <- MCA(dat.MCA, graph=FALSE)

#Heat map and hierarchical clustering
mydata <- iris[,1:4]
mydata <- scale(mydata)
res.hc <- hclust(dist(mydata), method="ward.D2")

#User interface
ui <- navbarPage("Iris Data Explorer",
                 
                 tabPanel("Descriptive analysis",
                          tabsetPanel(
                            tabPanel("Statistics", tableOutput("descriptive")),
                            tabPanel("Boxplot", plotOutput("boxplot", height="500px")),
                            tabPanel("Histogram", plotOutput("histogram", height="500px"))
                          )
                 ),
                 
                 tabPanel("Relationships",
                          selectInput("x", "X variable", choices=vars, selected="Petal.Length"),
                          selectInput("y", "Y variable", choices=vars, selected="Petal.Width"),
                          plotlyOutput("scatter"),
                          h3("Correlation matrix"),
                          tableOutput("correlation")
                 ),
                 
                 tabPanel("PCA",
                          tabsetPanel(
                            tabPanel("Scree plot", plotOutput("pca1", height="500px")),
                            tabPanel("Individual plot", plotOutput("pca2", height="500px")),
                            tabPanel("Biplot", plotOutput("pca3", height="500px"))
                          ),
                          tableOutput("pcaTable")
                 ),
                 
                 tabPanel("CA and MCA",
                          tabsetPanel(
                            tabPanel("CA scree plot", plotOutput("ca1", height="500px")),
                            tabPanel("CA biplot", plotOutput("ca2", height="500px"), tableOutput("caTable")),
                            tabPanel("MCA individuals", plotOutput("mca1", height="500px")),
                            tabPanel("MCA variables", plotOutput("mca2", height="500px")),
                            tabPanel("MCA biplot", plotOutput("mca3", height="500px"), tableOutput("mcaTable"))
                          )
                 ),
                 
                 tabPanel("Clustering",
                          sliderInput("k", "Number of clusters", min=2, max=6, value=3),
                          tabsetPanel(
                            tabPanel("Heatmap", plotOutput("heatmap", height="500px")),
                            tabPanel("Dendrogram", plotOutput("dendrogram", height="500px"))
                          ),
                          h3("Species and assigned clusters"),
                          tableOutput("clusterTable")
                 )
)

#Server
server <- function(input, output){
  
  #Descriptive statistics
  output$descriptive <- renderTable({dat.summary}, digits=2)
  
  #Boxplot
  output$boxplot <- renderPlot({
    ggplot(data=iris.long, aes(x=Species, y=Value, fill=Species)) +
      geom_boxplot() +
      facet_wrap(~Variable, scales="free_y") +
      labs(x="Species", y="Measurement (cm)") +
      theme_minimal()
  })
  
  #Histogram
  output$histogram <- renderPlot({
    ggplot(data=iris.long, aes(x=Value, fill=Species)) +
      geom_histogram(bins=20, alpha=0.5, position="identity") +
      facet_wrap(~Variable, scales="free_x") +
      labs(x="Measurement (cm)", y="Frequency") +
      theme_minimal()
  })
  
  #Interactive scatter plot
  output$scatter <- renderPlotly({
    df <- iris
    df$X <- df[[input$x]]
    df$Y <- df[[input$y]]
    p <- ggplot(data=df, aes(x=X, y=Y, color=Species)) +
      geom_point() +
      labs(x=paste(input$x, "(cm)"), y=paste(input$y, "(cm)"))
    ggplotly(p)
  })
  
  #Correlation matrix
  output$correlation <- renderTable({round(dat.cor, 2)}, rownames=TRUE, digits=2)
  
  #PCA
  output$pca1 <- renderPlot({fviz_eig(res.PCA)})
  output$pca2 <- renderPlot({
    fviz_pca_ind(res.PCA, label="none", repel=TRUE, habillage=iris$Species)
  })
  output$pca3 <- renderPlot({
    fviz_pca_biplot(res.PCA, label="var", repel=TRUE, habillage=iris$Species)
  })
  output$pcaTable <- renderTable({res.PCA$eig}, rownames=TRUE, digits=2)
  
  #CA
  output$ca1 <- renderPlot({fviz_eig(res.CA)})
  output$ca2 <- renderPlot({fviz_ca_biplot(res.CA, repel=TRUE)})
  output$caTable <- renderTable({as.data.frame.matrix(dat.CA)}, rownames=TRUE)
  
  #MCA
  output$mca1 <- renderPlot({
    fviz_mca_ind(res.mca, label="none", repel=TRUE, habillage=iris$Species)
  })
  output$mca2 <- renderPlot({fviz_mca_var(res.mca, repel=TRUE)})
  output$mca3 <- renderPlot({
    fviz_mca_biplot(res.mca, repel=TRUE, label="var",
                    ggtheme=ggplot2::theme_minimal())
  })
  output$mcaTable <- renderTable({
    as.data.frame.matrix(table(iris$Species, iris$Petal.Width.Group))
  }, rownames=TRUE)
  
  #Heat map and hierarchical clustering
  output$heatmap <- renderPlot({
    pheatmap(t(mydata), cuttree_cols=input$k,
             clustering_method="ward.D2", show_colnames=FALSE)
  })
  output$dendrogram <- renderPlot({
    fviz_dend(res.hc, cex=0.5, k=input$k, palette="jco", show_labels=FALSE)
  })
  output$clusterTable <- renderTable({
    dat.cluster <- cutree(res.hc, k=input$k)
    as.data.frame.matrix(table(iris$Species, dat.cluster))
  }, rownames=TRUE)
}

shinyApp(ui=ui, server=server)
