# header ####################################################
# 'plotStateVariables1.R'

# Title: - 
# Author: Kwang-Hyung Kim, Seoul National University
#         Peter Hobbelen, Wageningen Bioveterinary Research

# Description: plots the healthy, infected, dead and total leaf area in time  

# Start date: 4/3/2023
# Last update: 10/25/2023

# R version: 4.2.1
# Script version: 1.1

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

plotStateVariables1 = function(l_input,l_output) {

  # Extract model output
  m_out <- l_output$m_out

  # Set name to plot (included in output file)
  namePlot = paste("Fruit area - H LI D A ",l_input$nameAnalysis,sep="")
  titlePlot = paste("Fruit area - H LI D A",sep="")
  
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
  yMax = l_input$Amax
  yMin = 0
  
  ## Create the plot without axes and titles
  plot(m_out$t,m_out$H,
       type="l",
       ylab = "",
       xlab = "",
       lwd=2,
       col = "green",
       xlim=c(-5,max(m_out$t)+250),
       ylim=c(0.95*yMin,1.05*yMax),
       axes=FALSE)
  
  lines(m_out$t,m_out$Ls+m_out$Is+m_out$Lr+m_out$Ir,col="red")
  lines(m_out$t,m_out$D,col="brown")
  lines(m_out$t,m_out$A,col="black")
  
  # Specify axis ticks and labels
  v_xTicks = seq(0,1500,by=100) # xtick locations
  v_xLabels = v_xTicks # xtick labels
  v_yTicks = seq(0,1800,by=100)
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
  
  legend("topright",legend=c("Healthy","Infected","Dead","Total"),lw=2,col=c("green","red","brown","black"))
  
  # CLOSE DEVICE
  while (!is.null(dev.list()))  dev.off()
    
}

  