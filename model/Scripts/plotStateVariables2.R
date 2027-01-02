# header ####################################################
# 'plotStateVariables2.R'

# Title: - 
# Author: Kwang-Hyung Kim, Seoul National University
#         Peter Hobbelen, Wageningen Bioveterinary Research

# Description: plots the latent and infectious leaf area occupied by the
#   susceptible and resistant strains in time  

# Start date: 4/3/2023
# Last update: 10/25/2023

# R version: 4.2.1
# Script version: 1.2

# Dependencies:
# -> Downstream
#   none
# <- Upstream
#   <rootDir>/Scripts/createOutput.R

# Input: lists with user input and model output

# Output:
#   - a tiff file

# Please ensure directories are relative. Please comment code sufficiently.

# Script start #################################################

plotStateVariables2 = function(l_input,l_output) {

  # Extract model output
  m_out <- l_output$m_out
  
  # Set name to plot (included in output file)
  namePlot = paste("Fruit area - Ls Is Lr Ir ",l_input$nameAnalysis,sep="")
  titlePlot = "Fruit area - Ls Is Lr Ir"
  
  ## Create filename for plot
  filename = file.path(l_input$rootDir,l_input$nameDirFig,paste(namePlot,".tiff",sep=""))   
  
  ## Open output device (parameter res = dpi = ppi)
  tiff(filename, width = 175, height = 150,
       units = "mm", pointsize = 12,
       compression = c("none"),
       res = 200)
  
  ## Specify margins of subfigures
  ## The axes and tick labels are written into these margins 
  subfigmargins = c(5,5,6,3)
  
  ## Set graphics  parameters
  par(cex=0.9,font.axis=2, font.lab=2)
  par(mar=subfigmargins)
  
  # Set yMin and yMax
  yMax = max(c(m_out$Ls,m_out$Is,m_out$Lr,m_out$Ir), na.rm = TRUE)
  #tail(m_out$Is)
  yMin = 0
  
  ## Create the plot without axes and titles
  plot(m_out$t,m_out$Ls,
       type="l",
       ylab = "",
       xlab = "",
       lwd=2,
       col = "green",
       xlim=c(-5,max(m_out$t)+5),
       ylim=c(0.95*yMin,1.05*yMax),
       axes=FALSE)
  
  lines(m_out$t,m_out$Is,col="red")
  lines(m_out$t,m_out$Lr,col="brown")
  lines(m_out$t,m_out$Ir,col="black")
  
  # Specify axis ticks and labels
  v_xTicks = seq(0,1500,by=100) # xtick locations
  v_xLabels = v_xTicks # xtick labels
  v_yTicks = seq(0,(yMax%/%10 +1)*10,by=5)
  v_yLabels = v_yTicks # ytick labels
  
  # Add axes to the plot  
  axis(1,at=v_xTicks,labels=v_xLabels) # x-axis, at = vector with tick positions 
  axis(2,at=v_yTicks,labels=v_yLabels) #y-axis, at = vector with tick positions 
  box(lty="solid") #box around subfigure?
  
  # Add titles to the plot
  title(xlab = "Time counting from transplanting (degree-days)",line=3) # add axis label in margin subfigure
  title(ylab = "Fruit area (cm^2)",line=3) # add axis label in margin subfigure
  title(main=titlePlot,line=4)
  #title(main=paste("Scenario ",scenario,sep=""),line=1,cex.main=1,font.main=1)
  
  legend("topleft",legend=c("Latent - susceptible","Infectious - susceptible",
                             "Latent - resistant","Infectious - resistant"),
         lw=2,col=c("green","red","brown","black"))
  
  # CLOSE DEVICE
  while (!is.null(dev.list()))  dev.off()
    
}

  