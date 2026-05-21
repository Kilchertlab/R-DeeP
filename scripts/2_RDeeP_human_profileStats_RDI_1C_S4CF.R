if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("biomaRt")

library(viridis) ## color scales
library(ggplot2)
library(reshape2) ##  rearrange ("melt") correlation matrix for plotting
library(biomaRt)
library(tidyverse)
library(colorspace) ## scale_fill_continuous_diverging
library(ggalt) ## geom_xspline

#######################################################################################################################   
#### read in human data (Caudron-Herger, Mol Cell, 2019); calculate summary stats & normalize, then calculate amplitude, offset, and euclidean distance (RDI) 
#### input files: human_RDeeP_filtered.csv
#######################################################################################################################

              #### read in all fraction data from file and tidy up
              Hs.data.allFrax <- read.csv("data/human_RDeeP_filtered.csv", header = TRUE, stringsAsFactors = FALSE)
              colnames(Hs.data.allFrax)
              Hs.data.allFrax <- Hs.data.allFrax[ , c(1,2,4, 87:236)]
                        colnames(Hs.data.allFrax) <- gsub("channel1", "ctrl1", colnames(Hs.data.allFrax))
                        colnames(Hs.data.allFrax) <- gsub("channel2", "RNase1", colnames(Hs.data.allFrax))
                        colnames(Hs.data.allFrax) <- gsub("channel3", "ctrl2", colnames(Hs.data.allFrax))
                        colnames(Hs.data.allFrax) <- gsub("channel4", "RNase2", colnames(Hs.data.allFrax))
                        colnames(Hs.data.allFrax) <- gsub("channel5", "ctrl3", colnames(Hs.data.allFrax))
                        colnames(Hs.data.allFrax) <- gsub("channel6", "RNase3", colnames(Hs.data.allFrax))
                
                        #### calculate means
                            ### for ctrl gradients
                              col.coord <- matrix(c(seq(from = 4, by = 6, length.out = 25),seq(from = 6, by = 6, length.out = 25), seq(from = 8, by = 6, length.out = 25)), nrow = 25, ncol = 3)
                              col.coord <- col.coord[25:1, ] ### fractionated from top to bottom --> adjust order F1-F25
                              colnames(Hs.data.allFrax[col.coord[1, ]])
                              
                              for (i in 1:25) {
                                mean <- rowMeans(Hs.data.allFrax[col.coord[i, ]], na.rm = TRUE)
                                Hs.data.allFrax[ , paste("F",i,"_ctrl_mean", sep = "")] <- mean
                                sd <- apply(Hs.data.allFrax[col.coord[i, ]], 1, sd, na.rm = TRUE)
                                Hs.data.allFrax[, paste("F",i,"_ctrl_sd", sep = "")] <- sd
                              }
                        
                            ### for RNase gradients
                              col.coord <- matrix(c(seq(from = 5, by = 6, length.out = 25), seq(from = 7, by = 6, length.out = 25), seq(from = 9, by = 6, length.out = 25)), nrow = 25, ncol = 3)
                              col.coord <- col.coord[25:1, ] ### fractionated from top to bottom --> adjust order F1-F25
                              colnames(Hs.data.allFrax[ col.coord[1, ]])
                              for (i in 1:25) {
                                mean <- rowMeans(Hs.data.allFrax[col.coord[i, ]], na.rm = TRUE)
                                Hs.data.allFrax[ , paste("F",i,"_RNase_mean", sep = "")] <- mean
                                sd <- apply(Hs.data.allFrax[col.coord[i, ]], 1, sd, na.rm = TRUE)
                                Hs.data.allFrax[, paste("F",i,"_RNase_sd", sep = "")] <- sd
                              }
                              rm(mean, sd)
                        

                              #########################################################################################
                              #### Hs: plot gradient profiles for individual proteins (raw data, replicates separately)
                              ##########################################################################################
                                            col.coord <- matrix(c(seq(from = 4, by = 6, length.out = 25),seq(from = 6, by = 6, length.out = 25), seq(from = 8, by = 6, length.out = 25), 
                                                                seq(from = 5, by = 6, length.out = 25), seq(from = 7, by = 6, length.out = 25), seq(from = 9, by = 6, length.out = 25), 
                                                                seq(from = 154, by = 2, length.out = 25),seq(from = 204, by = 2, length.out = 25)), nrow = 25)
                                            colnames(Hs.data.allFrax[col.coord[ ,5]])
                                            Hs.data.allFrax$name
                                          
                                                gene.name <- "HNRPU_HUMAN"
                                                dummy <- data.frame(t(Hs.data.allFrax[which(Hs.data.allFrax$name %in% gene.name, arr.ind = TRUE), col.coord[25:1,1]]), 
                                                              t(Hs.data.allFrax[which(Hs.data.allFrax$name %in% gene.name, arr.ind = TRUE), col.coord[25:1 ,2]]),
                                                              t(Hs.data.allFrax[which(Hs.data.allFrax$name %in% gene.name, arr.ind = TRUE), col.coord[25:1 ,3]]),
                                                              t(Hs.data.allFrax[which(Hs.data.allFrax$name %in% gene.name, arr.ind = TRUE), col.coord[25:1 ,4]]),
                                                              t(Hs.data.allFrax[which(Hs.data.allFrax$name %in% gene.name, arr.ind = TRUE), col.coord[25:1 ,5]]),
                                                              t(Hs.data.allFrax[which(Hs.data.allFrax$name %in% gene.name, arr.ind = TRUE), col.coord[25:1 ,6]]),
                                                              t(Hs.data.allFrax[which(Hs.data.allFrax$name %in% gene.name, arr.ind = TRUE), col.coord[ ,7]]),
                                                              t(Hs.data.allFrax[which(Hs.data.allFrax$name %in% gene.name, arr.ind = TRUE), col.coord[ ,8]]))
                                                colnames(dummy) <- c("ctrl1", "ctrl2", "ctrl3", "RNase1", "RNase2",  "RNase3", "mean_ctrl", "mean_RNase")
                                          
                                                dummy$fraction <- 1:25
                                                row.names(dummy) <- NULL
                                                dummy <-  melt(dummy, id.vars=c("fraction"))
                                                
                                                    myPalette3 <- c( "blue", "blue", "blue",  "red", "red","red", "light blue", "magenta")
                                                    myShapes <- c(16, 16, 16, 17, 17,17, 16, 16)
                                                ggplot(data = dummy) + geom_point(aes(x= fraction, y = value, colour = variable, , shape = variable)) +
                                                  geom_xspline(aes(x= fraction, y = value, colour = variable, linetype = variable), size=0.5) + 
                                                  scale_color_manual(values=myPalette3) +
                                                  scale_shape_manual(values = myShapes) +
                                                  scale_linetype_manual(values = c(1,2,3,1,2,3,1,1)) +
                                                  labs(title = gene.name) +
                                                  theme_bw() + theme(aspect.ratio=0.5)
                                                
                                      #####################################################################           
                                      ### calculate normalized mean (to total signal in gradient)
                                      ####################################################################
                                                
                                            ### normalize to total protein amounts; add columns mean_norm and sd_norm
                                                col.coord <- matrix(c(seq(from = 154, by = 2, length.out = 25),seq(from = 204, by = 2, length.out = 25)), nrow = 25)
                                                colnames(Hs.data.allFrax[ ,col.coord[ ,2]])
                                                
                                                for (i in 1:length(Hs.data.allFrax$name)) {
                                                  mean_ctrl <- mean(as.numeric(Hs.data.allFrax[i,col.coord[ ,1]])) 
                                                  min_ctrl <- min(as.numeric(Hs.data.allFrax[i,col.coord[ ,1]]))
                                                  mean_RNase <- mean(as.numeric(Hs.data.allFrax[i,col.coord[ ,2]]))
                                                  min_RNase <- min(as.numeric(Hs.data.allFrax[i,col.coord[ ,2]]))
                                                  for (j in 1:25) {
                                                    meanNorm_ctrl <- (Hs.data.allFrax[i, col.coord[j,1]] - min_ctrl) / (mean_ctrl - min_ctrl) / 25
                                                    Hs.data.allFrax[i, paste("F",j,"_ctrl_meanNorm", sep = "")] <- meanNorm_ctrl
                                                    meanNorm_RNase <- (Hs.data.allFrax[i, col.coord[j,2]] - min_RNase) / (mean_RNase - min_RNase) / 25
                                                    Hs.data.allFrax[i, paste("F",j,"_RNase_meanNorm", sep = "")] <- meanNorm_RNase
                                                    sd_norm_ctrl <- (Hs.data.allFrax[i, col.coord[j,1]+1] - min_ctrl) / (mean_ctrl - min_ctrl) / 25
                                                    Hs.data.allFrax[i, paste("F",j,"_ctrl_sdNorm", sep = "")] <- sd_norm_ctrl
                                                    sd_norm_RNase <- (Hs.data.allFrax[i, col.coord[j,2]+1] - min_RNase) / (mean_RNase - min_RNase) / 25
                                                    Hs.data.allFrax[i, paste("F",j,"_RNase_sdNorm", sep = "")] <- sd_norm_RNase
                                                    
                                                  }
                                                }
                                                rm(mean_ctrl, min_ctrl, mean_RNase, min_RNase, meanNorm_ctrl, meanNorm_RNase, sd_norm_ctrl, sd_norm_RNase)

                                                
                                                
                                          #############################################################################################################
                                          #### Hs: plot gradient profiles for individual proteins (normalized mean data, including standard deviation)
                                          ##############################################################################################################
                                                              col.coord <- matrix(c(seq(from = 254, by = 4, length.out = 25),seq(from = 255, by = 4, length.out = 25)), nrow = 25)
                                                              colnames(Hs.data.allFrax[ ,col.coord[ ,2]])
                                                              
                                                              gene.name <- "PESC_HUMAN"
                                                              
                                                              ### use normalized sd values to calculate upper and lower bounds of geom_ribbon
                                                              dummy <- data.frame(t(Hs.data.allFrax[which(Hs.data.allFrax$name %in% gene.name, arr.ind = TRUE), col.coord[ ,1]]), 
                                                                                  t(Hs.data.allFrax[which(Hs.data.allFrax$name %in% gene.name, arr.ind = TRUE), col.coord[ ,2]]))
                                                              colnames(dummy) <- c("ctrl_meanNorm", "RNase_meanNorm")
                                                              dummy$ctrl_lower <- dummy[ ,1] - t(Hs.data.allFrax[which(Hs.data.allFrax$name %in% gene.name, arr.ind = TRUE), seq(from = 256, by = 4, length.out = 25)])   
                                                              dummy$ctrl_upper <- dummy[ ,1]+t(Hs.data.allFrax[which(Hs.data.allFrax$name %in% gene.name, arr.ind = TRUE), seq(from = 256, by = 4, length.out = 25)])             
                                                              dummy$RNase_lower <- dummy[ ,2] - t(Hs.data.allFrax[which(Hs.data.allFrax$name %in% gene.name, arr.ind = TRUE), seq(from = 257, by = 4, length.out = 25)])   
                                                              dummy$RNase_upper <- dummy[ ,2]+t(Hs.data.allFrax[which(Hs.data.allFrax$name %in% gene.name, arr.ind = TRUE), seq(from = 257, by = 4, length.out = 25)])             
                                                              
                                                              dummy$fraction <- 1:25
                                                              row.names(dummy) <- NULL

                                                              ylabel <- "normalized mean"
                                                              
                                                              ggplot(data = dummy) + 
                                                                geom_ribbon(aes(x = fraction, ymin = ctrl_lower, ymax = ctrl_upper), fill = "blue", alpha = 0.2) +
                                                                geom_point(aes(x= fraction, y = ctrl_meanNorm), colour = "blue", , shape = 16) +
                                                                geom_xspline(aes(x= fraction, y = ctrl_meanNorm), colour = "blue", linetype = 1, size=0.5) + 
                                                                geom_ribbon(aes(x = fraction, ymin = RNase_lower, ymax = RNase_upper), fill = "red", alpha = 0.2) +
                                                                geom_point(aes(x= fraction, y = RNase_meanNorm), colour = "red", , shape = 16) +
                                                                geom_xspline(aes(x= fraction, y = RNase_meanNorm), colour = "red", linetype = 1, size=0.5) + 
                                                                coord_cartesian(ylim = c(0, 1), xlim = c(1,25)) + 
                                                                labs(title = gene.name) +
                                                                theme_bw() + theme(aspect.ratio=0.4)
                                                              
                                #### add delta (difference RNase to control)
                                                      col.coord <- seq(from = 254, by = 4, length.out = 25)
                                                      colnames(Hs.data.allFrax[col.coord[2]])
                                                      colnames(Hs.data.allFrax[col.coord[2]+1])
                                                      for (j in 1:25) {
                                                        diff <- Hs.data.allFrax[, col.coord[j]] - Hs.data.allFrax[, col.coord[j]+1]
                                                        Hs.data.allFrax[, paste("F",j,"_diff", sep = "")] <- diff
                                                      }

                                ### calculate amplitude and offset
                                                      col.coord <- seq(from = 354, by = 1, length.out = 25)
                                                      colnames(Hs.data.allFrax[, col.coord])
                                                      for (i in 1:length(Hs.data.allFrax$name)) {
                                                                amp <- max(Hs.data.allFrax[i,col.coord]) - min(Hs.data.allFrax[i,col.coord])  
                                                                dist <- which(Hs.data.allFrax[i,col.coord] == min(Hs.data.allFrax[i,col.coord]), arr.ind = TRUE)[2] - which(Hs.data.allFrax[i,col.coord] == max(Hs.data.allFrax[i,col.coord]), arr.ind = TRUE)[2]
                                                                Hs.data.allFrax[i, "amp"] <- amp
                                                                Hs.data.allFrax[i, "dist"] <- dist
                                                      }
                                                       
                                #### calculate euclidean distances between ctrl and RNase gradients (RDI)
                                                      col.coord <- matrix(c(seq(from = 254, by = 4, length.out = 25),
                                                                            seq(from = 255, by = 4, length.out = 25)), nrow = 25)
                                                      colnames(Hs.data.allFrax[, col.coord[,2]])
                                                      for (i in 1:nrow(Hs.data.allFrax)) {
                                                        ED <- sqrt(sum((Hs.data.allFrax[i,col.coord[,1]] - Hs.data.allFrax[i,col.coord[,2]]) ^ 2))
                                                        Hs.data.allFrax[i, "ED"] <- ED # RDI
                                                      }
                                                      rm(diff, dist, amp, ED)
                                                      
                                  #########################################
                                  ### plot ctrl_mean, RNase_mean, and diff
                                  #########################################
                                                col.coord <- matrix(c(seq(from = 354, by = 1, length.out = 25),
                                                                    seq(from = 254, by = 4, length.out = 25),
                                                                    seq(from = 255, by = 4, length.out = 25)), nrow = 25)
                                                colnames(Hs.data.allFrax[col.coord[,3]])
                                                
                                                gene.name <- "HNRPU_HUMAN"
                                                
                                                dummy <- data.frame(t(Hs.data.allFrax[which(Hs.data.allFrax$name %in% gene.name, arr.ind = TRUE), col.coord[,1]]),
                                                                    t(Hs.data.allFrax[which(Hs.data.allFrax$name %in% gene.name, arr.ind = TRUE), col.coord[,2]]),
                                                                    t(Hs.data.allFrax[which(Hs.data.allFrax$name %in% gene.name, arr.ind = TRUE), col.coord[,3]]))
                                                colnames(dummy) <- c("diff", "ctrl_mean_norm", "RNase_mean_norm")
                                                amp <- Hs.data.allFrax[which(Hs.data.allFrax$name %in% gene.name, arr.ind = TRUE), "amp"]
                                                distance <- Hs.data.allFrax[which(Hs.data.allFrax$name %in% gene.name, arr.ind = TRUE), "dist"]
                                                
                                                dummy$fraction <- 1:25
                                                row.names(dummy) <- NULL
                                                dummy <-  melt(dummy, id.vars=c("fraction"))

                                                ggplot(data = dummy) + 
                                                  geom_point(aes(x= fraction, y = value, colour = variable), shape = 16) +#scale_color_manual(values=myPalette3) +
                                                  geom_xspline(aes(x= fraction, y = value, colour = variable), linetype = 1, size=0.5) + 
                                                  labs(title = paste(gene.name, " ", "amp =", round(amp, digits =2), "distance =", distance)) +
                                                  scale_y_continuous(limits = c(-1, 1)) +
                                                  theme_bw() + theme(aspect.ratio=0.4)   
                                                rm(amp, distance, gene.name, dummy)
                                                              
                                                             
                                  #### export complete dataset with derivative data
                                  write.csv(Hs.data.allFrax, file = "output/Hs_allFrax_profileStats_RDI.csv", row.names = FALSE)
                                                  
                                                  
                      ######################################################
                      ###### compare parameter validity: RDI to amp
                      ###### Figure S1L, S1M
                      ######################################################
                                            
                                            ###########################
                                            #### RNA-binding GO:0003723
                                            ###########################
                                                  Hs.data.allFrax$categories <- NA
                                                  go.term <- "GO:0003723"
                                                  
                                                  ensembl = useMart("ENSEMBL_MART_ENSEMBL", dataset="hsapiens_gene_ensembl") #, host = "https://dec2021.archive.ensembl.org/")
                                                  dummy <- listAttributes(ensembl)
                                                  dummy <- getBM(attributes = c('uniprotswissprot'),
                                                                 filters = "go_parent_term", values = go.term,
                                                                 mart = ensembl)
                                                  
                                                  Hs.data.allFrax[Hs.data.allFrax$accession %in% dummy$uniprotswissprot, "categories"] <- "RBP"
                                                  Hs.data.allFrax[which(is.na(Hs.data.allFrax$categories)), "categories"] <- "no RBP"
                                                  table(Hs.data.allFrax$categories)
                                                  # no RBP    RBP 
                                                  # 3855   1113 

                                                  ###################################################################################
                                                  #### calculating exact p-values (using Wilcoxon two-sided)
                                                  sample.1 <- "RBP" ## select name of sample 1
                                                  sample.2 <- "no RBP" ## select name of sample 2
                                                  test.value <- "ED" 
                                                  results.test <- wilcox.test(Hs.data.allFrax[which(Hs.data.allFrax$categories == sample.1), test.value], y = Hs.data.allFrax[which(Hs.data.allFrax$categories == sample.2), test.value])
                                                  paste("p = ", results.test$p.value, " for comparison of ", sample.1, " and ",sample.2, sep = "")
                                                  ####################################################################################
                                                  
                                                  table(Hs.data.allFrax$categories)
                                                  plot1 <- ggplot(data = Hs.data.allFrax, aes(x=categories, y=ED)) +
                                                    geom_violin(fill = "steel blue") +
                                                    ggtitle(paste("p = ", results.test$p.value, " H. sapiens", sep = "")) +
                                                    xlab(label = "") + ylim(c(0,2)) +
                                                    theme_bw() + theme(aspect.ratio=2) 
                                                  plot1
                                                  
                                                  ###################################################################################
                                                  #### calculating exact p-values (using Wilcoxon two-sided)
                                                  sample.1 <- "RBP" ## select name of sample 1
                                                  sample.2 <- "no RBP" ## select name of sample 2
                                                  test.value <- "amp" 
                                                  results.test <- wilcox.test(Hs.data.allFrax[which(Hs.data.allFrax$categories == sample.1), test.value], y = Hs.data.allFrax[which(Hs.data.allFrax$categories == sample.2), test.value])
                                                  paste("p = ", results.test$p.value, " for comparison of ", sample.1, " and ",sample.2, sep = "")
                                                  ####################################################################################
                                                  
                                                  plot2 <- ggplot(data = Hs.data.allFrax, aes(x=categories, y=amp)) +
                                                    geom_violin(fill = "steel blue") +
                                                    ggtitle(paste("p = ", results.test$p.value, " H. sapiens", sep = "")) +
                                                    xlab(label = "") + ylim(c(0,2)) +
                                                    theme_bw() + theme(aspect.ratio=2) 
                                                  plot2
                                                  
                                                  ggarrange(plot1, plot2)
                                                  rm(plot1, plot2, sample.1, sample.2, test.value, results.test)
                                                  

                                    ##########################################
                                    #### ribonucleoprotein complex GO:1990904
                                    ##########################################
                                              Hs.data.allFrax$categories <- NA
                                              go.term <- "GO:1990904" # "GO:1990904"
                                              
                                              ensembl = useMart("ENSEMBL_MART_ENSEMBL", dataset="hsapiens_gene_ensembl") #, host = "https://dec2021.archive.ensembl.org/")
                                              dummy <- getBM(attributes = c('uniprotswissprot'),
                                                             filters = "go_parent_term", values = go.term,
                                                             mart = ensembl)
                                                  
                                                  Hs.data.allFrax[Hs.data.allFrax$accession %in% dummy$uniprotswissprot, "categories"] <- "RNP"
                                                  Hs.data.allFrax[which(is.na(Hs.data.allFrax$categories)), "categories"] <- "no RNP"
                                                  table(Hs.data.allFrax$categories)
                                                  # no RNP    RNP 
                                                  # 4486    482
                                                  
                                                  ###################################################################################
                                                  #### calculating exact p-values (using Wilcoxon two-sided)
                                                  sample.1 <- "RNP" ## select name of sample 1
                                                  sample.2 <- "no RNP" ## select name of sample 2
                                                  test.value <- "ED" 
                                                  results.test <- wilcox.test(Hs.data.allFrax[which(Hs.data.allFrax$categories == sample.1), test.value], y = Hs.data.allFrax[which(Hs.data.allFrax$categories == sample.2), test.value])
                                                  paste("p = ", results.test$p.value, " for comparison of ", sample.1, " and ",sample.2, sep = "")
                                                  ####################################################################################
                                                  
                                                  plot1 <- ggplot(data = Hs.data.allFrax, aes(x=categories, y=ED)) +
                                                    geom_violin(fill = "steel blue") +
                                                    ggtitle(paste("p = ", results.test$p.value, " H. sapiens", sep = "")) +
                                                    xlab(label = go.term) + ylim(c(0,2)) +
                                                    theme_bw() + theme(aspect.ratio=2) 
                                                  plot1
                                                  
                                                  ###################################################################################
                                                  #### calculating exact p-values (using Wilcoxon two-sided)
                                                  sample.1 <- "RNP" ## select name of sample 1
                                                  sample.2 <- "no RNP" ## select name of sample 2
                                                  test.value <- "amp" 
                                                  results.test <- wilcox.test(Hs.data.allFrax[which(Hs.data.allFrax$categories == sample.1), test.value], y = Hs.data.allFrax[which(Hs.data.allFrax$categories == sample.2), test.value])
                                                  paste("p = ", results.test$p.value, " for comparison of ", sample.1, " and ",sample.2, sep = "")
                                                  ####################################################################################
                                                  
                                                  plot2 <- ggplot(data = Hs.data.allFrax, aes(x=categories, y=amp)) +
                                                    geom_violin(fill = "steel blue") +
                                                    ggtitle(paste("p = ", results.test$p.value, " H. sapiens", sep = "")) +
                                                    xlab(label = "") + ylim(c(0,2)) +
                                                    theme_bw() + theme(aspect.ratio=2) 
                                                  plot2
                                                  
                                                  ggarrange(plot1, plot2)
                                                  rm(plot1, plot2, sample.1, sample.2, test.value, results.test)

                                                            
########################################################################              
                                                              
        
      
           ###########################################################################################################      
           ############### other figures ############################################################################7
           ###########################################################################################################
                                      

                                      
                              ######################################################
                              ### density plots for RDIs depending on categories
                              ### Figure 1G,6B 
                              #####################################################
                                      
                                      ### GO:1990904 ribonucleoprotein complex  (Figure 1G)
                                      ### GO:0003723 RNA binding (Figure 6B)
                                      ### GO:0003677 DNA binding (Figure 6B)
                                                  
                                      ### import gene list from Ensembl based on go.term
                                      go.term <- "GO:0003723"
                                                  
                                      ensembl = useMart("ENSEMBL_MART_ENSEMBL", dataset="hsapiens_gene_ensembl") #, host = "https://dec2021.archive.ensembl.org/")
                                      gene.list <- getBM(attributes = c('uniprotswissprot'),
                                                     filters = "go_parent_term", values = go.term,
                                                     mart = ensembl)

                                      RBP.Hs <- Hs.data.allFrax[Hs.data.allFrax$accession %in% gene.list$uniprotswissprot, c("accession", "ED")]
                                      RBP.Hs <- RBP.Hs[!(is.na(RBP.Hs$ED)), ]
                                      RBP.Hs$category <- "RBP.Hs"
                                      RBP.Hs$organism <- "human"
                                      no.RBP.Hs <- Hs.data.allFrax[!(Hs.data.allFrax$accession %in% gene.list$uniprotswissprot), c("accession", "ED")]
                                      no.RBP.Hs <- no.RBP.Hs[!(is.na(no.RBP.Hs$ED)), ]
                                      no.RBP.Hs$category <- "no.RBP.Hs"
                                      no.RBP.Hs$organism <- "human"
                                      
                                      go.term <- "GO:0003677"
                                      ensembl = useMart("ENSEMBL_MART_ENSEMBL", dataset="hsapiens_gene_ensembl") #, host = "https://dec2021.archive.ensembl.org/")
                                      gene.list <- getBM(attributes = c('uniprotswissprot'),
                                                         filters = "go_parent_term", values = go.term,
                                                         mart = ensembl)
                                      DBP.Hs <- Hs.data.allFrax[Hs.data.allFrax$accession %in% gene.list$uniprotswissprot, c("accession", "ED")]
                                      DBP.Hs <- DBP.Hs[!(is.na(DBP.Hs$ED)), ]
                                      DBP.Hs$category <- "DBP.Hs"
                                      DBP.Hs$organism <- "human"
                                      
                                  ### density plot (Figure 6B)
                                      dummy <- rbind(RBP.Hs[ c(2,3,4)], DBP.Hs[ c(2,3,4)], no.RBP.Hs[ c(2,3,4)])
                                      
                                      x.coord <- 0.258 ### Hs_ED, GO:1990904

                                      ggplot(data = dummy[dummy$organism == "human", ]) + 
                                        geom_density(aes(x = ED, colour = category, linetype = category)) +
                                        scale_colour_manual(values = c("blue",  "black",  "red")) +
                                        scale_linetype_manual(values = c(3,2,1)) +
                                        xlim(limits = c(0,1.5))+
                                        geom_vline(xintercept = x.coord) +
                                        labs(title = paste("human x-coord = ", x.coord)) +
                                        #ylim(limits = c(0,4.2))+
                                        theme_bw() + theme(aspect.ratio=0.4)   
                                      
                                      rm(DBP.Hs, RBP.Hs, no.RBP.Hs, ensembl, go.term, gene.list)
                                      
                                      
                ##################################################################################
                ##### heatmaps for complexes #####################################################
                ##### Figure 1C, S1F
                ##################################################################################
                 
                                  #### assign categories and drop all others    
                                                  ### Figure S4C: heatmap mRNA splicing
                                                          go.term <- "GO:0022626" ###  cytosolic ribosome 
                                                          gene.data.test <- Hs.data.allFrax
                                                          gene.data.test$categories <- NA 
                                                          ensembl = useMart("ENSEMBL_MART_ENSEMBL", dataset="hsapiens_gene_ensembl") #, host = "https://dec2021.archive.ensembl.org/")
                                                          gene.list <- getBM(attributes = c('uniprotswissprot'),
                                                                             filters = "go_parent_term", values = go.term,
                                                                             mart = ensembl)
                                                          gene.data.test[gene.data.test$accession %in% gene.list$uniprotswissprot, "categories"] <- go.term
                                                          table(gene.data.test$categories)

                                                  
                                                  ### Figure 1C: heatmap PeBoW
                                                          gene.data.test$categories <- NA 
                                                          gene.list <- c("PESC_HUMAN", "BOP1_HUMAN", "WDR12_HUMAN")
                                                          gene.data.test[gene.data.test$name %in% gene.list, "categories"] <- go.term
                                                          table(gene.data.test$categories)
                                    

                                      
                                      ### drop all other   
                                          gene.data.test <- gene.data.test[!(is.na(gene.data.test$categories)), ]
                                          scale.factor <- length(gene.data.test$name)
                                      
                                              ### annotation RNA binding as extra label (Figure 5A)
                                              gene.list <- getBM(attributes = c('uniprotswissprot'),
                                                                 filters = "go_parent_term", values = "GO:0003723",
                                                                 mart = ensembl)
                                              gene.data.test$RBP <- FALSE
                                              gene.data.test[gene.data.test$accession %in% gene.list$uniprotswissprot, "RBP"] <- TRUE
                                              table(gene.data.test$RBP)
                                              
                                              ### sorting on signal in fraction of interest (Figure S4C)
                                              gene.data.test <- gene.data.test %>% arrange(F7_ctrl_meanNorm)
                                              gene.data.test$order <- 1:nrow(gene.data.test)

                                      ########################################
                                      # plot heatmaps ctrl / +RNase
                                      ########################################
                                      
                                      ### pivot longer --> choose coordinates ctrl / +RNase
                                          col.coord.diff <- c(1, seq(from = 254, by = 4, length.out = 25), which(colnames(gene.data.test) %in% c("order", "categories")))  ### meanNorm ctrl + categories + order
                                            sample.ID <- "ctrl"
                                          col.coord.diff <- c(1, seq(from = 255, by = 4, length.out = 25), which(colnames(gene.data.test) %in% c("order", "categories")))  ### meanNorm RNase + categories + order
                                            sample.ID <- "+RNase"
                                      gene.data.test.melted <- melt(gene.data.test[ , c(col.coord.diff)], id.vars = c("order", "name", "categories"))
                                      #colnames(gene.data.test[c(col.coord.diff)]) 
                                      
                                      
                                      ggplot(gene.data.test.melted, aes(-order, variable)) + geom_tile(aes(fill = value)) + 
                                        scale_fill_viridis(option = "inferno", direction = -1, na.value = "white", limits = c(0,1)) + ### for fraction data
                                        #scale_fill_continuous_diverging(palette = "Blue-Red", limits = c(-0.6,0.6)) + ### for diff data
                                        xlab(label=paste(go.term, sample.ID, sep=" ")) + 
                                        ylab(label="human") +
                                        #geom_rect(aes(xmin=-1,xmax=-0.5,ymin=-order+0.5,ymax=-order-0.5, colour = categories), alpha = 1, fill = NA, size = 1) + ### adds category labels
                                        theme(panel.grid.major = element_blank(),
                                              panel.grid.minor = element_blank(),
                                              panel.border = element_blank(),
                                              panel.background = element_blank(),
                                              #axis.text.y = element_blank(),
                                              axis.text.x = element_blank(),
                                              axis.ticks.x = element_blank()) + 
                                        scale_y_discrete(labels = c(1:25)) +
                                        scale_alpha_manual(values = c("TRUE" = 1, "FALSE" = 0.1)) +
                                        geom_tile(data = gene.data.test, aes(x = -order, y = 0, alpha = RBP), fill = "blue") +
                                        #geom_text(data = gene.data.test.melted[1:(nrow(gene.data.test.melted)/25), ], aes(x = 0, y = order, label = paste(name)), hjust = 0) + coord_cartesian(clip = 'off') + ### adds gene labels
                                        theme(aspect.ratio = 100 / scale.factor)
                                      
                                      ########################################
                                      # plot heatmaps delta (difference plot)
                                      ########################################        
                                      
                                              col.coord.diff <- c(1, seq(from = 354, by = 1, length.out = 25), which(colnames(gene.data.test) %in% c("order", "categories")))  ### diff + categories + order
                                              gene.data.test.melted <- melt(gene.data.test[ , c(col.coord.diff)], id.vars = c("order", "name", "categories"))
                                              colnames(gene.data.test[c(col.coord.diff)]) 
                                              
                                              ### plot
                                              ggplot(gene.data.test.melted, aes(-order, variable)) + geom_tile(aes(fill = -value)) + 
                                                scale_fill_continuous_diverging(palette = "Blue-Red", limits = c(-0.75,0.75)) + ### for diff data
                                                xlab(label=paste(go.term, sample.ID, sep=" ")) + 
                                                ylab(label="human") +
                                                #geom_rect(aes(xmin=-1,xmax=-0.5,ymin=-order+0.5,ymax=-order-0.5, colour = categories), alpha = 1, fill = NA, size = 1) + ### adds category labels
                                                theme(panel.grid.major = element_blank(),
                                                      panel.grid.minor = element_blank(),
                                                      panel.border = element_blank(),
                                                      panel.background = element_blank(),
                                                      #axis.text.y = element_blank(),
                                                      axis.text.x = element_blank(),
                                                      axis.ticks.x = element_blank()) + 
                                                scale_y_discrete(labels = c(1:25)) +
                                                scale_alpha_manual(values = c("TRUE" = 1, "FALSE" = 0.1)) +
                                                geom_tile(data = gene.data.test, aes(x = -order, y = 0, alpha = RBP), fill = "blue") +
                                                #geom_text(data = gene.data.test.melted[1:(nrow(gene.data.test.melted)/25), ], aes(x = 0, y = order, label = paste(name)), hjust = 0) + coord_cartesian(clip = 'off') + ### adds gene labels
                                                theme(aspect.ratio = 100 / scale.factor)
                                              
                                              rm(ensembl, gene.data.test, scale.factor, gene.data.test.melted, col.coord.diff, sample.ID, go.term, gene.list)
                                      
                                              
                        ##############################################################################################                     
                        ### heatmaps for fractions, including hierarchical clustering (for spliceosome) - Figure S4F       
                        ##############################################################################################                     
                                              
                                              go.term <- "GO:0000398"
                                              
                                              gene.data.test <- Hs.data.allFrax
                                              gene.data.test$categories <- NA 
                                              
                                              ensembl = useMart("ENSEMBL_MART_ENSEMBL", dataset="hsapiens_gene_ensembl") #, host = "https://dec2021.archive.ensembl.org/")
                                              gene.list <- getBM(attributes = c('uniprotswissprot'),
                                                                 filters = "go_parent_term", values = go.term,
                                                                 mart = ensembl)
                                              gene.data.test[gene.data.test$accession %in% gene.list$uniprotswissprot, "categories"] <- go.term
                                              table(gene.data.test$categories)

                                              ### drop all other   
                                              gene.data.test <- gene.data.test[!(is.na(gene.data.test$categories)), ]
                                              
                                                #mean(gene.data.test$ED) #[1] 0.3872861
                                              
                                              ### prepare data
                                              colnames(gene.data.test)
                                              col.coord <- seq(from = 254, by = 4, length.out = 25) ### ctrl meanNorm
                                              #col.coord <- seq(from = 152, by = 2, length.out = 25) ### ctrl mean
                                              #col.coord <- seq(from = 253, by = 4, length.out = 25) ### RNase meanNorm
                                              #col.coord <- seq(from = 352, by = 1, length.out = 25) ### diff
                                              df <- gene.data.test[ ,c(1, col.coord)] ## label column + fractions columns
                                              colnames(df)
                                              row.names(df) <- df$name
                                              df <- df[ ,2:26] ### remove gene_id column
                                              fraction.label <- data.frame(label=1:25)
                                              fraction.label$label <- sub("^","fxn",fraction.label$label) 
                                              colnames(df) <- fraction.label$label
                                              #### if clustering on meanNorm control - exclude if clustering on diff
                                              df<- df[apply(df, 1, mean) > 0, ] #### remove proteins with all zeros
                                              ############
                                              df$label <- row.names(df) ### plot has to many proteins to read labels
                                              df <- drop_na(df)
                                              
                                              

                                              ### hierarchical clustering with hclust()          
                                              ### labels() will return labels in dendrogram order after hierarchical clustering with hclust 
                                              ### --> append to gene.data.extended to be able to plot in same order with ggplot
                                              my_hclust_gene <- hclust(dist(df[ ,1:25]), method = "complete")
                                              dummy <- as.data.frame(cbind(labels(as.dendrogram(my_hclust_gene)), 1:nrow(df)))
                                              
                                              ### order dendrogram according to hierarchical clustering                                      #dummy$order_ribosomes <- 1:nrow(dummy)
                                              colnames(dummy) <- c("name", "order_dendrogram")
                                              gene.data.test$order_dendrogram <- NULL ### if repeated
                                              gene.data.test <- merge(gene.data.test, dummy, by = "name", all = FALSE)
                                              gene.data.test$order_dendrogram <- as.numeric(gene.data.test$order_dendrogram)
                                              
                                                              ###### plot
                                                                        ### pivot longer
                                                                        col.coord.diff <- c(1, seq(from = 254, by = 4, length.out = 25), which(colnames(gene.data.extended) %in% c("order_dendrogram", "categories")))  ### meanNorm ctrl + categories + order
                                                                          sample.ID <- "ctrl"
                                                                        col.coord.diff <- c(1, seq(from = 255, by = 4, length.out = 25), which(colnames(gene.data.extended) %in% c("order_dendrogram", "categories")))  ### meanNorm RNase + categories + order
                                                                          sample.ID <- "+RNase"
                                                                        gene.data.test.melted <- melt(gene.data.test[ , c(col.coord.diff)], id.vars = c("order_dendrogram", "name", "categories"))

                                                                        ggplot(gene.data.test.melted, aes(variable, -order_dendrogram)) + geom_tile(aes(fill = value)) + 
                                                                          scale_fill_viridis(option = "inferno", direction = -1, na.value = "white", limits = c(0,1)) + ### for fraction data
                                                                          xlab(label=paste(go.term, sample.ID, sep=" ")) + 
                                                                          ylab(label="human") +
                                                                          theme(panel.grid.major = element_blank(),
                                                                                panel.grid.minor = element_blank(),
                                                                                panel.border = element_blank(),
                                                                                panel.background = element_blank(),
                                                                                #axis.text.y = element_blank(),
                                                                                axis.text.x = element_blank(),
                                                                                axis.ticks.x = element_blank()) + 
                                                                          scale_y_discrete(labels = fraction.label) +
                                                                          scale_alpha_manual(values = c("TRUE" = 1, "FALSE" = 0.1)) +
                                                                          #geom_text(data = gene.data.test.melted[1:(nrow(gene.data.test.melted)/25), ], aes(x = 0, y = order, label = paste(name)), hjust = 0) + coord_cartesian(clip = 'off') + ### adds gene labels
                                                                          theme(aspect.ratio = 0.5)
                                                        
                                              
                                                    #####  retrieve clusters for further analysis and sorting                      
                                                    ### use cutree to derive cluster assignments --> append to test
                                                        my_gene_col <- cutree(my_hclust_gene, k = 15) %>% as.data.frame()
                                                        my_gene_col$name <- row.names(my_gene_col)
                                                        colnames(my_gene_col) <- c("cluster", "name")
                                                        gene.data.test <- merge(gene.data.test, my_gene_col, by = "name", all = FALSE)
                                                        colnames(gene.data.test)
                                                        ### order of clusters does not correspond to dendrogram --> adjust
                                                        dummy <- gene.data.test[order(gene.data.test$order_dendrogram), ] 
                                                        dummy[ ,c("order_dendrogram", "cluster")]
                                                        dummy <- unique(dummy$cluster) %>% as.data.frame()
                                                        dummy$new <- c(1:15)
                                                        colnames(dummy) <- c("cluster", "new")
                                                        cluster.key <- dummy
                                                        
                                                        
                                                        ### add new cluster names to gene.data.tet          
                                                        gene.data.test$cluster_sorted <- NA
                                                        for (i in 1:15) {
                                                          gene.data.test[gene.data.test$cluster == cluster.key$cluster[i] ,"cluster_sorted"] <- cluster.key$new[i]
                                                        }
                                                        
                                                        
                                              ##################################################################################################################                                                                               
                                              ### order clusters based on list
                                              cluster.key
                                              target <- c(5, 4, 13, 15, 2, #### splicesome_human
                                                          3, 9,
                                                          1, 14, 7,
                                                          8, 6, 11,
                                                          12, 10, NA)
                                              gene.data.test <- gene.data.test %>% arrange(factor(cluster_sorted, levels = target), order_dendrogram)
                                              gene.data.test$cluster_sorted
                                                            #### if desired, sort within clusters based on peak heights within cluster
                                                            #### spliceosome, clustered
                                                            colnames(gene.data.test)
                                                            cluster.key$sortBy <- c("F13_ctrl_meanNorm", "F17_ctrl_meanNorm", "F17_ctrl_meanNorm", 
                                                                                     "F21_ctrl_meanNorm", "F22_ctrl_meanNorm","F9_ctrl_meanNorm",
                                                                                    "F10_ctrl_meanNorm","F9_ctrl_meanNorm","F16_ctrl_meanNorm",
                                                                                    "F5_ctrl_meanNorm", "F7_ctrl_meanNorm", "F7_ctrl_meanNorm",
                                                                                     "F20_ctrl_meanNorm","F13_ctrl_meanNorm" , "F19_ctrl_meanNorm")
                                                            idx <- cluster.key$new[1:15]
                                                            for (i in idx){
                                                              gene.data.test[which(gene.data.test$cluster_sorted == i), ] <- gene.data.test[which(gene.data.test$cluster_sorted == i), ] %>% arrange(desc(across(all_of(cluster.key$sortBy[i])))) 
                                                            }
                                              gene.data.test$order <- c(1:nrow(gene.data.test))

                                              #### plot heatmaps with ggplot (fractions / diff)
                                              #### prepare data
                                              colnames(gene.data.test)
                                              
                                              # pick one (ctrl / RNase / diff)
                                              col.coord.diff <- c(1, seq(from = 254, by = 4, length.out = 25), which(colnames(gene.data.test) %in% c("order_dendrogram", "cluster_sorted", "ED")))    ### meanNorm ctrl + order_XY + cluster_sorted
                                                  col.coord.diff <- c(1, seq(from = 255, by = 4, length.out = 25), which(colnames(gene.data.test) %in% c("order_dendrogram", "cluster_sorted", "ED")))    ### meanNorm RNase + order_dendrogram
                                                  #col.coord.diff <- c(1, seq(from = 352, by = 1, length.out = 25), 379, 381)   ### differential data + order_dendrogram
                                              ### melt data for heatmap
                                              colnames(gene.data.test[col.coord.diff])
                                              gene.data.test.melted <- melt(gene.data.test[ , c(col.coord.diff, which(colnames(gene.data.test) == "order"))], id.vars = c("order", "name", "cluster_sorted", "order_dendrogram", "ED"))
                                              
                                              #################################
                                              ### plot heatmap
                                              ### Figure S4F
                                              ##################################
                                              ggplot(gene.data.test.melted, aes(-order, variable)) + geom_tile(aes(fill = value)) + 
                                                scale_fill_viridis(option = "inferno", direction = -1, na.value = "white", limits = c(0, 1)) + ### for fraction data
                                                #scale_fill_continuous_diverging(palette = "Blue-Red", limits = c(-0.7, 0.7), na.value = "white") + #### for diff data
                                                xlab(label="") + ylab(label="") +
                                                geom_text(data = gene.data.test.melted[1:(nrow(gene.data.test.melted)/25), ], aes(y = -1, x = -order, label = cluster_sorted), hjust = 0, size = 2) + coord_cartesian(clip = 'off') + ### adds gene labels
                                                theme(panel.grid.major = element_blank(),
                                                      panel.grid.minor = element_blank(),
                                                      panel.border = element_blank(),
                                                      panel.background = element_blank(),
                                                      axis.text.y = element_blank(),
                                                      axis.text.x = element_text(angle=90),
                                                      axis.ticks.y = element_blank()) + 
                                                scale_x_discrete(labels = fraction.label) +
                                                theme(aspect.ratio=0.5)
                                              
                                              
                                              #### ED only
                                              ggplot(gene.data.test.melted, aes(-order, variable)) + geom_tile(aes(fill = ED)) + 
                                                scale_fill_viridis(option = "viridis", direction = -1, na.value = "white", limits = c(0, 1.5)) + ### for fraction data
                                                #scale_fill_continuous_diverging(palette = "Blue-Red", limits = c(-0.7, 1.5), na.value = "white") + #### for diff data
                                                xlab(label="") + ylab(label="") +
                                                theme(panel.grid.major = element_blank(),
                                                      panel.grid.minor = element_blank(),
                                                      panel.border = element_blank(),
                                                      panel.background = element_blank(),
                                                      axis.text.y = element_blank(),
                                                      axis.text.x = element_text(angle=90),
                                                      axis.ticks.y = element_blank()) + 
                                                geom_text(data = gene.data.test.melted[1:(nrow(gene.data.test.melted)/25), ], aes(y = -1, x = -order, label = cluster_sorted), hjust = 0, size = 3) + coord_cartesian(clip = 'off') + ### adds gene labels
                                                scale_x_discrete(labels = fraction.label) +
                                                theme(aspect.ratio=0.5)
                                              

                                      
                                              
                                  #######################################################
                                  ### for spliceosome (Figure S4F): assign categories ###
                                  #######################################################
                                              
                                              
                                              #### based on GO terms
                                              ensembl = useMart("ENSEMBL_MART_ENSEMBL", dataset="hsapiens_gene_ensembl") #, host = "https://dec2021.archive.ensembl.org/")

                                              gene.data.test$categories <- NA
                                              go.term <- "GO:0000974" # Prp19 complex
                                              gene.list <- getBM(attributes = c('uniprotswissprot'),
                                                                 filters = "go_parent_term", values = go.term,
                                                                 mart = ensembl)
                                              gene.data.test[gene.data.test$accession %in% gene.list$uniprotswissprot, "categories"] <- go.term
                                              table(gene.data.test$categories)
                                              
                                              
                                              gene.data.test$categories2 <- NA
                                              go.term <- "GO:0005686" # U2 snRPN
                                              gene.list <- getBM(attributes = c('uniprotswissprot'),
                                                                 filters = "go_parent_term", values = go.term,
                                                                 mart = ensembl)
                                              gene.data.test[gene.data.test$accession %in% gene.list$uniprotswissprot, "categories2"] <- go.term
                                              table(gene.data.test$categories2)
                                              
                                              gene.data.test$categories3 <- NA
                                              go.term <- "GO:0005685" # U1 snRNP
                                              gene.list <- getBM(attributes = c('uniprotswissprot'),
                                                                 filters = "go_parent_term", values = go.term,
                                                                 mart = ensembl)
                                              gene.data.test[gene.data.test$accession %in% gene.list$uniprotswissprot, "categories3"] <- go.term
                                              table(gene.data.test$categories3)
                                              
                                              gene.data.test$categories4 <- NA
                                              gene.data.test[gene.data.test$name %in% gene.data.test[grep("LSM", gene.data.test$name), "name"], "categories4"] <- "LSM"
                                              table(gene.data.test$categories4)

                                              ### pivot longer
                                              colnames(gene.data.test)
                                              all.categories <- c("categories", "categories2", "categories3", "categories4")
                                              col.coord.diff <- c(1, seq(from = 254, by = 4, length.out = 25), which(colnames(gene.data.test) %in% c("order", all.categories, "cluster_sorted")))  ### meanNorm ctrl + categories + order
                                              #col.coord.diff <- c(1, seq(from = 255, by = 4, length.out = 25), which(colnames(gene.data.test) %in% c("order", all.categories, "cluster_sorted")))  ### meanNorm RNase + categories + order
                                              #col.coord.diff <- c(1, seq(from = 354, by = 1, length.out = 25), which(colnames(gene.data.test) %in% c("order", all.categories, "cluster_sorted")))  ### diff + categories + order
                                              colnames(gene.data.test[col.coord.diff]) 
                                              gene.data.test.melted <- melt(gene.data.test[ , c(col.coord.diff)], id.vars = c("order", "name", all.categories, "cluster_sorted")) ### "external_gene_name", 
                                              
                                              ggplot(gene.data.test.melted, aes(-order, variable)) + geom_tile(aes(fill = value)) + 
                                                scale_fill_viridis(option = "inferno", direction = -1, na.value = "white", limits = c(0,1)) + ### for fraction data
                                                xlab(label="") + ylab(label="") +
                                                scale_shape_manual(values = c(19, 19, 19, 19, 19, 19)) +
                                                geom_point(aes(y =2,x = -order, shape = categories), colour = "#91D17D", size = 2) + ### adds category labels
                                                geom_point(aes(y = 1,x = -order,shape = categories2), colour = "#317EC2", size = 2) + ### adds category labels
                                                geom_point(aes(y = 3,x = -order,shape = categories3), colour = "#B0236A", size = 2) + ### adds category labels
                                                geom_point(aes(y = 0,x = -order,shape = categories4), colour = "black", size = 2) + ### adds category labels
                                                theme(panel.grid.major = element_blank(),
                                                      panel.grid.minor = element_blank(),
                                                      panel.border = element_blank(),
                                                      panel.background = element_blank(),
                                                      axis.text.y = element_blank(),
                                                      axis.text.x = element_text(angle=90),
                                                      axis.ticks.y = element_blank()) + 
                                                scale_x_discrete(labels = fraction.label) +
                                              theme(aspect.ratio = 0.2)
                                              
                                              rm(ensembl, gene.data.test, scale.factor, gene.data.test.melted, col.coord.diff, sample.ID, go.term, gene.list)
                                              rm(all.categories, idx, my_gene_col, target, cluster.key, fraction.label)
                 
                                              
                                              
                             
    
     