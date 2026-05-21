if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("biomaRt")

install.packages(c('proj4', 'ash', 'maps', 'extrafont', 'plotly'))
install.packages("R/ggalt_0.4.0.tar.gz", repos = NULL, type = "source")
#install.packages("renv")

library(viridis) ## color scales
library(ggplot2)
library(reshape2) ##  rearrange ("melt") correlation matrix for plotting
library(biomaRt)
library(tidyverse)
library(colorspace)
library(ggpubr) ## ggarrange
library(ggalt) ## geom_xspline
#library(renv) ## R environment snapshot
 #renv::init()


#######################################################################################################################   
#### read in MS intensities; calculate summary stats & normalize, then calculate amplitude, offset, and euclidean distance (RDI) 
#### input files: pombe_allFrax_norm.csv / cerevisiae_allFrax_norm.csv
#######################################################################################################################

  ############
  #### Sp ####
  ############
              ### read in all fraction data from file and tidy up
              Sp.data.allFrax <- read.csv("data/pombe_allFrax_norm.csv", header = TRUE, stringsAsFactors = FALSE)
              Sp.data.allFrax <- separate(Sp.data.allFrax, col = Accession, into = c("ensembl_gene_id", "pep"), sep = ":")
              Sp.data.allFrax$pep <- NULL
              Sp.data.allFrax$ensembl_gene_id <- substr(Sp.data.allFrax$ensembl_gene_id, 1, nchar(Sp.data.allFrax$ensembl_gene_id)-2)
              for (i in 2:151) {
                Sp.data.allFrax[ , i] <- as.numeric(Sp.data.allFrax[ , i])
              }
              #### calculate means
                        ### for ctrl gradients
                        col.coord <- matrix(c(seq(from = 2, by = 6, length.out = 25),seq(from = 4, by = 6, length.out = 25), seq(from = 6, by = 6, length.out = 25)), nrow = 25, ncol = 3)
                        colnames(Sp.data.allFrax[col.coord[1, ]])
                        
                        for (i in 1:25) {
                          mean <- rowMeans(Sp.data.allFrax[col.coord[i, ]], na.rm = TRUE)
                          Sp.data.allFrax[ , paste("F",i,"_ctrl_mean", sep = "")] <- mean
                          sd <- apply(Sp.data.allFrax[col.coord[i, ]], 1, sd, na.rm = TRUE)
                          Sp.data.allFrax[, paste("F",i,"_ctrl_sd", sep = "")] <- sd
                        }
                                ### for fraction 10, recalculate means without ctrl3 (empty)
                                  col.coord[10,] ### 56,58,60
                                  Sp.data.allFrax$F10_ctrl_mean <- rowMeans(Sp.data.allFrax[c(56,58)], na.rm = TRUE)
                                  Sp.data.allFrax$F10_ctrl_sd <- apply(Sp.data.allFrax[c(56,58)], 1, sd, na.rm = TRUE)
                        
                        
                        ### for RNase gradients
                        col.coord <- matrix(c(seq(from = 3, by = 6, to = 147), seq(from = 5, by = 6, to = 149), seq(from = 7, by = 6, to = 151)), nrow = 25, ncol = 3)
                        colnames(Sp.data.allFrax[ col.coord[1, ]])
                        for (i in 1:25) {
                          mean <- rowMeans(Sp.data.allFrax[col.coord[i, ]], na.rm = TRUE)
                          Sp.data.allFrax[ , paste("F",i,"_RNase_mean", sep = "")] <- mean
                          sd <- apply(Sp.data.allFrax[col.coord[i, ]], 1, sd, na.rm = TRUE)
                          Sp.data.allFrax[, paste("F",i,"_RNase_sd", sep = "")] <- sd
                        }
                        rm(mean, sd)
                        
              #### remove flatliners (input file contains some proteins without signal in any of the fractions)
                        col.coord <- seq(from = 152, by = 2, length.out = 50) ## selects all ctrl_means
                        colnames(Sp.data.allFrax[ , col.coord])
                        Sp.data.allFrax <- Sp.data.allFrax[which(rowMeans(Sp.data.allFrax[ , col.coord]) != 0, arr.ind = TRUE), ]
                        ### 1991 entries left
                        
                                  #########################################################################################
                                  #### Sp: plot gradient profiles for individual proteins (raw data, replicates separately)
                                  #### Figure S1E
                                  ##########################################################################################
                                  colnames(Sp.data.allFrax)
                                          ### raw gradient data of individual replicates, with mean
                                          col.coord <- matrix(c(seq(from = 2, by = 6, length.out = 25),seq(from = 3, by = 6, length.out = 25), seq(from = 4, by = 6, length.out = 25), 
                                                                seq(from = 5, by = 6, length.out = 25), seq(from = 6, by = 6, length.out = 25), seq(from = 7, by = 6, length.out = 25), 
                                                                seq(from = 152, by = 2, length.out = 25),seq(from = 202, by = 2, length.out = 25)), nrow = 25)
                                            colnames(Sp.data.allFrax[col.coord[ ,1]])
                                            
                                                gene.name <- "SPAC2C4.16c" #  rpl3001 / SPAC9G1.03c (S1E) # tef101 / SPCC794.09c (S1E) # dbp2 / SPBP8B7.16c # rps801 / SPAC2C4.16c
                                                dummy <- data.frame(t(Sp.data.allFrax[which(Sp.data.allFrax$ensembl_gene_id %in% gene.name, arr.ind = TRUE), col.coord[ ,1]]), 
                                                              t(Sp.data.allFrax[which(Sp.data.allFrax$ensembl_gene_id %in% gene.name, arr.ind = TRUE), col.coord[ ,3]]),
                                                              t(Sp.data.allFrax[which(Sp.data.allFrax$ensembl_gene_id %in% gene.name, arr.ind = TRUE), col.coord[ ,5]]),
                                                              t(Sp.data.allFrax[which(Sp.data.allFrax$ensembl_gene_id %in% gene.name, arr.ind = TRUE), col.coord[ ,2]]),
                                                              t(Sp.data.allFrax[which(Sp.data.allFrax$ensembl_gene_id %in% gene.name, arr.ind = TRUE), col.coord[ ,4]]),
                                                              t(Sp.data.allFrax[which(Sp.data.allFrax$ensembl_gene_id %in% gene.name, arr.ind = TRUE), col.coord[ ,6]]),
                                                              t(Sp.data.allFrax[which(Sp.data.allFrax$ensembl_gene_id %in% gene.name, arr.ind = TRUE), col.coord[ ,7]]),
                                                              t(Sp.data.allFrax[which(Sp.data.allFrax$ensembl_gene_id %in% gene.name, arr.ind = TRUE), col.coord[ ,8]]))
                                                colnames(dummy) <- c("ctrl1", "ctrl2", "ctrl3", "RNase1", "RNase2",  "RNase3", "mean_ctrl", "mean_RNase")
                                          
                                                dummy$fraction <- 1:25
                                                row.names(dummy) <- NULL
                                                dummy <-  melt(dummy, id.vars=c("fraction"))
                                                
                                                myPalette3 <- c("blue", "blue", "blue",  "red", "red","red", "light blue", "magenta")
                                                myShapes <- c(16, 16, 16, 17, 17,17, 16, 16)
                                                ggplot(data = dummy) + 
                                                  #geom_point(aes(x= fraction, y = value, colour = variable, , shape = variable)) +
                                                  geom_xspline(aes(x= fraction, y = value, colour = variable, linetype = variable)) + 
                                                  scale_color_manual(values=myPalette3) +
                                                  scale_shape_manual(values = myShapes) +
                                                  scale_linetype_manual(values = c(1,2,3,1,2,3,1,1)) +
                                                  labs(title = gene.name) +
                                                  theme_bw() + theme(aspect.ratio=0.5)
                                                
                            #####################################################################           
                            ### calculate normalized mean (to total signal in gradient)
                            ####################################################################
                                      
                                    ### normalize to total protein amounts; add columns mean_norm and sd_norm
                                      colnames(Sp.data.allFrax)
                                      col.coord <- matrix(c(seq(from = 152, by = 2, length.out = 25),seq(from = 202, by = 2, length.out = 25)), nrow = 25)
                                      colnames(Sp.data.allFrax[ ,col.coord[ ,2]])
                                      for (i in 1:length(Sp.data.allFrax$ensembl_gene_id)) {
                                            mean_ctrl <- mean(as.numeric(Sp.data.allFrax[i,col.coord[ ,1]])) 
                                            min_ctrl <- min(as.numeric(Sp.data.allFrax[i,col.coord[ ,1]]))
                                            mean_RNase <- mean(as.numeric(Sp.data.allFrax[i,col.coord[ ,2]]))
                                            min_RNase <- min(as.numeric(Sp.data.allFrax[i,col.coord[ ,2]]))
                                          for (j in 1:25) {
                                                  meanNorm_ctrl <- (Sp.data.allFrax[i, col.coord[j,1]] - min_ctrl) / (mean_ctrl - min_ctrl) / 25
                                                  Sp.data.allFrax[i, paste("F",j,"_ctrl_meanNorm", sep = "")] <- meanNorm_ctrl
                                                  meanNorm_RNase <- (Sp.data.allFrax[i, col.coord[j,2]] - min_RNase) / (mean_RNase - min_RNase) / 25
                                                  Sp.data.allFrax[i, paste("F",j,"_RNase_meanNorm", sep = "")] <- meanNorm_RNase
                                                  sd_norm_ctrl <- (Sp.data.allFrax[i, col.coord[j,1]+1] - min_ctrl) / (mean_ctrl - min_ctrl) / 25
                                                  Sp.data.allFrax[i, paste("F",j,"_ctrl_sdNorm", sep = "")] <- sd_norm_ctrl
                                                  sd_norm_RNase <- (Sp.data.allFrax[i, col.coord[j,2]+1] - min_RNase) / (mean_RNase - min_RNase) / 25
                                                  Sp.data.allFrax[i, paste("F",j,"_RNase_sdNorm", sep = "")] <- sd_norm_RNase
                                                  
                                          }
                                      }
                                      colnames(Sp.data.allFrax)
                                      rrm(mean_ctrl, min_ctrl, mean_RNase, min_RNase, meanNorm_ctrl, meanNorm_RNase, sd_norm_ctrl, sd_norm_RNase)
                                      
                                      
                                                    
                                      #############################################################################################################
                                      #### Sp: plot gradient profiles for individual proteins (normalized mean data, including standard deviation)
                                      #### Figure 1D and S1I
                                      ##############################################################################################################
                                                    col.coord <- matrix(c(seq(from = 252, by = 4, length.out = 25),seq(from = 253, by = 4, length.out = 25)), nrow = 25)
                                                    colnames(Sp.data.allFrax[ ,col.coord[ ,2]])
                                            
                                                    gene.name <- "SPBC725.11c" ### php2 / SPBC725.11c (1D); dbp2 / SPBP8B7.16c (S1I); rps801 / SPAC2C4.16c (S1I)
                                                    
                                                    ### use normalized sd values to calculate upper and lower bounds of geom_ribbon
                                                    dummy <- data.frame(t(Sp.data.allFrax[which(Sp.data.allFrax$ensembl_gene_id %in% gene.name, arr.ind = TRUE), col.coord[ ,1]]), 
                                                                        t(Sp.data.allFrax[which(Sp.data.allFrax$ensembl_gene_id %in% gene.name, arr.ind = TRUE), col.coord[ ,2]]))
                                                    colnames(dummy) <- c("ctrl_meanNorm", "RNase_meanNorm")
                                                      dummy$ctrl_lower <- dummy[ ,1] - t(Sp.data.allFrax[which(Sp.data.allFrax$ensembl_gene_id %in% gene.name, arr.ind = TRUE), seq(from = 254, by = 4, length.out = 25)])   
                                                      dummy$ctrl_upper <- dummy[ ,1]+t(Sp.data.allFrax[which(Sp.data.allFrax$ensembl_gene_id %in% gene.name, arr.ind = TRUE), seq(from = 254, by = 4, length.out = 25)])             
                                                      dummy$RNase_lower <- dummy[ ,2] - t(Sp.data.allFrax[which(Sp.data.allFrax$ensembl_gene_id %in% gene.name, arr.ind = TRUE), seq(from = 255, by = 4, length.out = 25)])   
                                                      dummy$RNase_upper <- dummy[ ,2]+t(Sp.data.allFrax[which(Sp.data.allFrax$ensembl_gene_id %in% gene.name, arr.ind = TRUE), seq(from = 255, by = 4, length.out = 25)])             
                                                    
                                                    dummy$fraction <- 1:25
                                                    row.names(dummy) <- NULL

                                                    ylabel <- "normalized mean"
                                                    ylimit <- c(0,1) # adjust 
                                                    
                                                    ggplot(data = dummy) + 
                                                      geom_ribbon(aes(x = fraction, ymin = ctrl_lower, ymax = ctrl_upper), fill = "blue", alpha = 0.2) +
                                                      #geom_point(aes(x= fraction, y = ctrl_meanNorm), colour = "blue", , shape = 16) +
                                                      geom_xspline(aes(x= fraction, y = ctrl_meanNorm), colour = "blue", linetype = 1, size=0.5) + 
                                                      geom_ribbon(aes(x = fraction, ymin = RNase_lower, ymax = RNase_upper), fill = "red", alpha = 0.2) +
                                                      #geom_point(aes(x= fraction, y = RNase_meanNorm), colour = "red", , shape = 16) +
                                                      geom_xspline(aes(x= fraction, y = RNase_meanNorm), colour = "red", linetype = 1, size=0.5) + 
                                                      coord_cartesian(ylim = ylimit, xlim = c(1,25)) + 
                                                      labs(title = gene.name) +
                                                      theme_bw() + theme(aspect.ratio=0.4)
                                                    rm(ylabel, ylimit)
                                                    

                                #### add delta (diff = difference RNase to control)
                                                              col.coord <- seq(from = 252, by = 4, length.out = 25)
                                                              colnames(Sp.data.allFrax[col.coord[2]])
                                                              for (j in 1:25) {
                                                                diff <- Sp.data.allFrax[, col.coord[j]] - Sp.data.allFrax[, col.coord[j]+1]
                                                                Sp.data.allFrax[, paste("F",j,"_diff", sep = "")] <- diff
                                                              }

                                ### calculate amplitude and offset (dist)
                                                              col.coord <- seq(from = 352, by = 1, length.out = 25)
                                                              colnames(Sp.data.allFrax[, col.coord])
                                                              for (i in 1:length(Sp.data.allFrax$ensembl_gene_id)) {
                                                                        amp <- max(Sp.data.allFrax[i,col.coord]) - min(Sp.data.allFrax[i,col.coord])  
                                                                        dist <- which(Sp.data.allFrax[i,col.coord] == min(Sp.data.allFrax[i,col.coord]), arr.ind = TRUE)[2] - which(Sp.data.allFrax[i,col.coord] == max(Sp.data.allFrax[i,col.coord]), arr.ind = TRUE)[2]
                                                                        Sp.data.allFrax[i, "amp"] <- amp
                                                                        Sp.data.allFrax[i, "dist"] <- dist
                                                              }
                                                              
                                #### calculate euclidean distances between ctrl and RNase gradients
                                                  colnames(Sp.data.allFrax)
                                                  col.coord <- matrix(c(seq(from = 252, by = 4, length.out = 25),
                                                                        seq(from = 253, by = 4, length.out = 25)), nrow = 25)
                                                  colnames(Sp.data.allFrax[, col.coord[,2]])
                                                  for (i in 1:nrow(Sp.data.allFrax)) {
                                                    ED <- sqrt(sum((Sp.data.allFrax[i,col.coord[,1]] - Sp.data.allFrax[i,col.coord[,2]]) ^ 2))
                                                    Sp.data.allFrax[i, "ED"] <- ED
                                                  }
                                                  rm(amp, dist, ED)
                                                  
                                                  
                                        #########################################
                                        ### plot ctrl_mean, RNase_mean, and diff
                                        ### Figure 6C
                                        #########################################
                                                  col.coord <- matrix(c(seq(from = 352, by = 1, length.out = 25),
                                                                        seq(from = 252, by = 4, length.out = 25),
                                                                        seq(from = 253, by = 4, length.out = 25)), nrow = 25)
                                                  colnames(Sp.data.allFrax[col.coord[,3]])
                                                  
                                                  gene.name <- "SPAC57A10.09c" ## SPAC57A10.09c Nhp6
                                                  
                                                  dummy <- data.frame(t(Sp.data.allFrax[which(Sp.data.allFrax$ensembl_gene_id %in% gene.name, arr.ind = TRUE), col.coord[,1]]),
                                                                      t(Sp.data.allFrax[which(Sp.data.allFrax$ensembl_gene_id %in% gene.name, arr.ind = TRUE), col.coord[,2]]),
                                                                      t(Sp.data.allFrax[which(Sp.data.allFrax$ensembl_gene_id %in% gene.name, arr.ind = TRUE), col.coord[,3]]))
                                                  colnames(dummy) <- c("diff", "ctrl_mean_norm", "RNase_mean_norm")
                                                  amp <- Sp.data.allFrax[which(Sp.data.allFrax$ensembl_gene_id %in% gene.name, arr.ind = TRUE), "amp"]
                                                  distance <- Sp.data.allFrax[which(Sp.data.allFrax$ensembl_gene_id %in% gene.name, arr.ind = TRUE), "dist"]
                                                  RDI <- Sp.data.allFrax[which(Sp.data.allFrax$ensembl_gene_id %in% gene.name, arr.ind = TRUE), "ED"]
                                                  
                                                  
                                                  dummy$fraction <- 1:25
                                                  row.names(dummy) <- NULL
                                                  dummy <-  melt(dummy, id.vars=c("fraction"))
                                                  
                                                  ggplot(data = dummy) + 
                                                    #geom_point(aes(x= fraction, y = value, colour = variable), shape = 16) +#scale_color_manual(values=myPalette3) +
                                                    geom_xspline(aes(x= fraction, y = value, colour = variable), linetype = 1, size=0.5) + 
                                                    labs(title = paste(gene.name," ", Sp.data.allFrax[which(Sp.data.allFrax$ensembl_gene_id %in% gene.name, arr.ind = TRUE), "external_gene_name"]," amp =", round(amp, digits =2), " RDI =", round(RDI, digits =2), "distance =", distance)) +
                                                    scale_y_continuous(limits = c(-1, 1)) +
                                                    theme_bw() + theme(aspect.ratio=0.4)
                                                  rm(amp, distance, RDI, gene.name)

                                      ######################################################
                                      ###### compare parameter validity: RDI to amp
                                      ###### Figure S1L, S1M
                                      ######################################################
                                        
                                          ###########################
                                          #### RNA-binding GO:0003723
                                          ###########################
                                                  Sp.data.allFrax$categories <- NA
                                                  go.term <- "GO:0003723" # RNA binding
                                                  mart = useMart("fungi_mart", host="https://fungi.ensembl.org", dataset="spombe_eg_gene")
                                                  gene.list <- getBM(attributes = c('ensembl_gene_id'),
                                                                     filters = "go_parent_term", values = go.term,
                                                                     mart = mart)
                                                  Sp.data.allFrax[Sp.data.allFrax$ensembl_gene_id %in% gene.list$ensembl_gene_id, "categories"] <- "RBP"
                                                  Sp.data.allFrax[which(is.na(Sp.data.allFrax$categories)), "categories"] <- "no RBP"
                                                  table(Sp.data.allFrax$categories)
                                                          # no RBP    RBP 
                                                          # 1653    338 
                                                  

                                                  ###################################################################################
                                                  #### calculating exact p-values (using Wilcoxon two-sided)
                                                  sample.1 <- "RBP" ## select name of sample 1
                                                  sample.2 <- "no RBP" ## select name of sample 2
                                                  test.value <- "ED" # "amp"
                                                  results.test <- wilcox.test(Sp.data.allFrax[which(Sp.data.allFrax$categories == sample.1), test.value], y = Sp.data.allFrax[which(Sp.data.allFrax$categories == sample.2), test.value])
                                                  paste("p = ", results.test$p.value, " for comparison of ", sample.1, " and ",sample.2, " EDs",sep = "")
                                                  ####################################################################################
                                                  
                                                  plot1 <- ggplot(data = Sp.data.allFrax, aes(x=categories, y=ED)) +
                                                    geom_violin(fill = "steel blue") +
                                                    ggtitle(paste("p = ", results.test$p.value, " S. pombe", sep = "")) +
                                                    xlab(label = "") + ylim(c(0,2)) +
                                                    theme_bw() + theme(aspect.ratio=2) 
                                                  plot1
                                                  
                                                  ###################################################################################
                                                  #### calculating exact p-values (using Wilcoxon two-sided)
                                                  sample.1 <- "RBP" ## select name of sample 1
                                                  sample.2 <- "no RBP" ## select name of sample 2
                                                  test.value <- "amp" # "amp"
                                                  results.test <- wilcox.test(Sp.data.allFrax[which(Sp.data.allFrax$categories == sample.1), test.value], y = Sp.data.allFrax[which(Sp.data.allFrax$categories == sample.2), test.value])
                                                  paste("p = ", results.test$p.value, " for comparison of ", sample.1, " and ",sample.2, " amps", sep = "")
                                                  ####################################################################################
                                                  
                                                  plot2 <- ggplot(data = Sp.data.allFrax, aes(x=categories, y=amp)) +
                                                    geom_violin(fill = "steel blue") +
                                                    ggtitle(paste("p = ", results.test$p.value, " S. pombe", sep = "")) +
                                                    xlab(label = "")  + ylim(c(0,2)) +
                                                    theme_bw() + theme(aspect.ratio=2) 
                                                  plot2
                                                  
                                                  ggarrange(plot1, plot2) # Figure S1M
                                                  rm(plot1, plot2, sample.1, sample.2, test.value, results.test)
                                                  
                            
           
                                        ##########################################
                                        #### ribonucleoprotein complex GO:1990904
                                        ##########################################
                                                  Sp.data.allFrax$categories <- NA
                                                  go.term <-"GO:1990904"  # "GO:1990904"
                                                  mart = useMart("fungi_mart", host="https://fungi.ensembl.org", dataset="spombe_eg_gene")
                                                  gene.list <- getBM(attributes = c('ensembl_gene_id'),
                                                                     filters = "go_parent_term", values = go.term,
                                                                     mart = mart)
                                                  Sp.data.allFrax[Sp.data.allFrax$ensembl_gene_id %in% gene.list$ensembl_gene_id, "categories"] <- "RNP"
                                                  Sp.data.allFrax[which(is.na(Sp.data.allFrax$categories)), "categories"] <- "no RNP"
                                                  table(Sp.data.allFrax$categories)
                                                    # no RNP    RNP 
                                                    # 1635    356 
                                                  
                                                  ###################################################################################
                                                  #### calculating exact p-values (using Wilcoxon two-sided)
                                                  sample.1 <- "RNP" ## select name of sample 1
                                                  sample.2 <- "no RNP" ## select name of sample 2
                                                  test.value <- "ED" # RDI
                                                  results.test <- wilcox.test(Sp.data.allFrax[which(Sp.data.allFrax$categories == sample.1), test.value], y = Sp.data.allFrax[which(Sp.data.allFrax$categories == sample.2), test.value])
                                                  paste("p = ", results.test$p.value, " for comparison of ", sample.1, " and ",sample.2, " EDs",sep = "")
                                                  ####################################################################################
                                                  
                                                  table(Sp.data.allFrax$categories)
                                                  plot1 <- ggplot(data = Sp.data.allFrax, aes(x=categories, y=ED)) +
                                                    geom_violin(fill = "steel blue") +
                                                    ggtitle(paste("p = ", results.test$p.value, " S. pombe", sep = "")) +
                                                    xlab(label = go.term) + ylim(c(0,2)) +
                                                    theme_bw() + theme(aspect.ratio=2) 
                                                  plot1
                                                  
                                                  ###################################################################################
                                                  #### calculating exact p-values (using Wilcoxon two-sided)
                                                  sample.1 <- "RNP" ## select name of sample 1
                                                  sample.2 <- "no RNP" ## select name of sample 2
                                                  test.value <- "amp" 
                                                  results.test <- wilcox.test(Sp.data.allFrax[which(Sp.data.allFrax$categories == sample.1), test.value], y = Sp.data.allFrax[which(Sp.data.allFrax$categories == sample.2), test.value])
                                                  paste("p = ", results.test$p.value, " for comparison of ", sample.1, " and ",sample.2, " amps", sep = "")
                                                  ####################################################################################
                                                  
                                                  plot2 <- ggplot(data = Sp.data.allFrax, aes(x=categories, y=amp)) +
                                                    geom_violin(fill = "steel blue") +
                                                    ggtitle(paste("p = ", results.test$p.value, " S. pombe", sep = "")) +
                                                    xlab(label = "") + ylim(c(0,2)) +
                                                    theme_bw() + theme(aspect.ratio=2) 
                                                  plot2
                                                  
                                                  ggarrange(plot1, plot2) #### Figure S1L
                                                  rm(plot1, plot2, sample.1, sample.2, test.value, results.test)
                                                  
                                                  
                                      ################################################################################            
                                      ### from biomart, retrieve external_gene_name and description, and add to data
                                      ################################################################################
                                                  
                                                  ### download all gene info S. pombe
                                                  mart = useMart("fungi_mart", host="https://fungi.ensembl.org", dataset="spombe_eg_gene")
                                                  gene.data <- getBM(attributes = c('ensembl_gene_id', "external_gene_name", "description"),
                                                                     mart = mart)
                                                  #### fill empty slots in external_gene_name with ensembl_gene_id
                                                        gene.data[gene.data$external_gene_name == "", "external_gene_name"  ]  <- gene.data[ gene.data$external_gene_name == "", "ensembl_gene_id" ]

                                                  ### merge with table
                                                  colnames(Sp.data.allFrax)
                                                  Sp.data.allFrax <- merge(Sp.data.allFrax, gene.data, by = "ensembl_gene_id", all.x = TRUE, all.y = FALSE)
                                                  rm(mart, gene.data)
                                                  
                                    #### export complete dataset
                                    write.csv(Sp.data.allFrax, file = "output/Sp_allFrax_profileStats_RDI.csv", row.names = FALSE)
                                                  
 ##########################################################################################################################################                                                 
 #####################################################################################################################################################                                               
  ############
  #### Sc ####
  ############                                                  
              ### read in all fraction data from file and tidy up
              Sc.data.allFrax <- read.csv("data/cerevisiae_allFrax_norm.csv", header = TRUE, stringsAsFactors = FALSE, sep = ";")
                    Sc.data.allFrax <- data.frame(lapply(Sc.data.allFrax, function(x) {gsub(",", ".", x)}))
                    Sc.data.allFrax[is.na(Sc.data.allFrax)] <- 0
                    for (i in 2:151) {
                      Sc.data.allFrax[ , i] <- as.numeric(Sc.data.allFrax[ , i])
                    }
                    colnames(Sc.data.allFrax)[1] <- "uniprotswissprot"
              
                      #### calculate means
                            ### for ctrl gradients
                            col.coord <- matrix(c(seq(from = 2, by = 6, length.out = 25),seq(from = 4, by = 6, length.out = 25), seq(from = 6, by = 6, length.out = 25)), nrow = 25, ncol = 3)
                            colnames(Sc.data.allFrax[col.coord[ 1, ]])
                            
                            for (i in 1:25) {
                              mean <- rowMeans(Sc.data.allFrax[col.coord[i, ]], na.rm = TRUE)
                              Sc.data.allFrax[ , paste("F",i,"_ctrl_mean", sep = "")] <- mean
                              sd <- apply(Sc.data.allFrax[col.coord[i, ]], 1, sd, na.rm = TRUE)
                              Sc.data.allFrax[, paste("F",i,"_ctrl_sd", sep = "")] <- sd
                            }
                      ### for RNase gradients
                            col.coord <- matrix(c(seq(from = 3, by = 6, to = 147), seq(from = 5, by = 6, to = 149), seq(from = 7, by = 6, to = 151)), nrow = 25, ncol = 3)
                            colnames(Sc.data.allFrax[ col.coord[1, ]])
                            for (i in 1:25) {
                              mean <- rowMeans(Sc.data.allFrax[col.coord[i, ]], na.rm = TRUE)
                              Sc.data.allFrax[ , paste("F",i,"_RNase_mean", sep = "")] <- mean
                              sd <- apply(Sc.data.allFrax[col.coord[i, ]], 1, sd, na.rm = TRUE)
                              Sc.data.allFrax[, paste("F",i,"_RNase_sd", sep = "")] <- sd
                            }
                            rm(sd, mean)
                            
                      #### remove flatliners (input file contains some proteins without signal in any of the fractions)
                            nrow(Sc.data.allFrax)
                            col.coord <- seq(from = 152, by = 2, length.out = 50)
                            colnames(Sc.data.allFrax[ , col.coord])
                            Sc.data.allFrax <- Sc.data.allFrax[which(rowMeans(Sc.data.allFrax[ , col.coord]) != 0, arr.ind = TRUE), ]
                            ### 2315 entries left
                            
                            #########################################################################################
                            #### Sc: plot gradient profiles for individual proteins (raw data, replicates separately)
                            #### Figure S1E
                            ##########################################################################################
                            colnames(Sp.data.allFrax)
                                    ### raw gradient data of individual replicates, with mean
                                    col.coord <- matrix(c(seq(from = 2, by = 6, length.out = 25),seq(from = 3, by = 6, length.out = 25), seq(from = 4, by = 6, length.out = 25), 
                                                          seq(from = 5, by = 6, length.out = 25), seq(from = 6, by = 6, length.out = 25), seq(from = 7, by = 6, length.out = 25), 
                                                          seq(from = 152, by = 2, length.out = 25),seq(from = 202, by = 2, length.out = 25)), nrow = 25)
                                    colnames(Sc.data.allFrax[col.coord[ ,7]])

                                                        ### harvest Sc names
                                                              mart = useMart("fungi_mart", host="https://fungi.ensembl.org", dataset="scerevisiae_eg_gene")
                                                              Sc.names <- getBM(attributes = c('uniprotswissprot', "ensembl_gene_id", 'external_gene_name','description'),
                                                                                mart = mart)
                                                        
                                              #### use external gene name to set gene.name to corresponding uniprotswissprot 
                                              gene.name <- "RPL30" # "RPL30" "TEF1" 
                                              gene.name <- Sc.names[which(Sc.names$external_gene_name == gene.name, arr.ind = TRUE), "uniprotswissprot"] 
                                    
                                      dummy <- data.frame(t(Sc.data.allFrax[which(Sc.data.allFrax$uniprotswissprot %in% gene.name, arr.ind = TRUE), col.coord[ ,1]]), 
                                                        t(Sc.data.allFrax[which(Sc.data.allFrax$uniprotswissprot %in% gene.name, arr.ind = TRUE), col.coord[ ,3]]),
                                                        t(Sc.data.allFrax[which(Sc.data.allFrax$uniprotswissprot %in% gene.name, arr.ind = TRUE), col.coord[ ,5]]),
                                                        t(Sc.data.allFrax[which(Sc.data.allFrax$uniprotswissprot %in% gene.name, arr.ind = TRUE), col.coord[ ,2]]),
                                                        t(Sc.data.allFrax[which(Sc.data.allFrax$uniprotswissprot %in% gene.name, arr.ind = TRUE), col.coord[ ,4]]),
                                                        t(Sc.data.allFrax[which(Sc.data.allFrax$uniprotswissprot %in% gene.name, arr.ind = TRUE), col.coord[ ,6]]),
                                                        t(Sc.data.allFrax[which(Sc.data.allFrax$uniprotswissprot %in% gene.name, arr.ind = TRUE), col.coord[ ,7]]),
                                                        t(Sc.data.allFrax[which(Sc.data.allFrax$uniprotswissprot %in% gene.name, arr.ind = TRUE), col.coord[ ,8]]))
                                      colnames(dummy) <- c("ctrl1", "ctrl2", "ctrl3", "RNase1", "RNase2",  "RNase3", "mean_ctrl", "mean_RNase")
                                    
                                          dummy$fraction <- 1:25
                                          row.names(dummy) <- NULL
                                          dummy <-  melt(dummy, id.vars=c("fraction"))
                                            
                                            myPalette3 <- c( "blue", "blue", "blue",  "red", "red","red", "light blue", "magenta")
                                            myShapes <- c(16, 16, 16, 17, 17,17, 16, 16)
                                            ggplot(data = dummy) + 
                                                #geom_point(aes(x= fraction, y = value, colour = variable, , shape = variable)) +
                                                geom_xspline(aes(x= fraction, y = value, colour = variable, linetype = variable), size=0.5) + 
                                                scale_color_manual(values=myPalette3) +
                                                scale_shape_manual(values = myShapes) +
                                                scale_linetype_manual(values = c(1,2,3,1,2,3,1,1)) +
                                                labs(title = paste(gene.name, " ", Sc.names[Sc.names$uniprotswissprot == gene.name, "external_gene_name"])) +
                                                theme_bw() + theme(aspect.ratio=0.5)
                                            rm(gene.name)
                                    
                              #####################################################################           
                              ### calculate normalized mean (to total signal in gradient)
                              ####################################################################
                                  
                                  ### normalize to total protein amounts; add columns mean_norm and sd_norm
                                      col.coord <- matrix(c(seq(from = 152, by = 2, length.out = 25),seq(from = 202, by = 2, length.out = 25)), nrow = 25)
                                      colnames(Sc.data.allFrax[ ,col.coord[ ,2]])

                                      for (i in 1:length(Sc.data.allFrax$uniprotswissprot)) {
                                        mean_ctrl <- mean(as.numeric(Sc.data.allFrax[i,col.coord[ ,1]])) 
                                        min_ctrl <- min(as.numeric(Sc.data.allFrax[i,col.coord[ ,1]]))
                                        mean_RNase <- mean(as.numeric(Sc.data.allFrax[i,col.coord[ ,2]]))
                                        min_RNase <- min(as.numeric(Sc.data.allFrax[i,col.coord[ ,2]]))
                                        for (j in 1:25) {
                                          meanNorm_ctrl <- (Sc.data.allFrax[i, col.coord[j,1]] - min_ctrl) / (mean_ctrl - min_ctrl) / 25
                                          Sc.data.allFrax[i, paste("F",j,"_ctrl_meanNorm", sep = "")] <- meanNorm_ctrl
                                          meanNorm_RNase <- (Sc.data.allFrax[i, col.coord[j,2]] - min_RNase) / (mean_RNase - min_RNase) / 25
                                          Sc.data.allFrax[i, paste("F",j,"_RNase_meanNorm", sep = "")] <- meanNorm_RNase
                                          sd_norm_ctrl <- (Sc.data.allFrax[i, col.coord[j,1]+1] - min_ctrl) / (mean_ctrl - min_ctrl) / 25
                                          Sc.data.allFrax[i, paste("F",j,"_ctrl_sdNorm", sep = "")] <- sd_norm_ctrl
                                          sd_norm_RNase <- (Sc.data.allFrax[i, col.coord[j,2]+1] - min_RNase) / (mean_RNase - min_RNase) / 25
                                          Sc.data.allFrax[i, paste("F",j,"_RNase_sdNorm", sep = "")] <- sd_norm_RNase
                                        }
                                      }
                                      rm(mean_ctrl, min_ctrl, mean_RNase, min_RNase, meanNorm_ctrl, meanNorm_RNase, sd_norm_ctrl, sd_norm_RNase)
                                      
                          #############################################################################################################
                          #### Sc: plot gradient profiles for individual proteins (normalized mean data, including standard deviation)
                          #### Figure 1C, 1D and S1I; 6C
                          ##############################################################################################################
                                      col.coord <- matrix(c(seq(from = 252, by = 4, length.out = 25),
                                                            seq(from = 253, by = 4, length.out = 25),
                                                            seq(from = 254, by = 4, length.out = 25),
                                                            seq(from = 255, by = 4, length.out = 25)), nrow = 25)
                                      colnames(Sc.data.allFrax[ ,col.coord[ ,3]])
                                      
                                      gene.name <- "HPR1"   ### "HPR1" (1C), "RRP6" (1C), "LYS20"(1C), "HXT1"(1C), "PHO23" (1D), "NAB2" (S1I), "NHP6A" (6C), "NHP6B" (6C)
                                      gene.name <- Sc.names[which(Sc.names$external_gene_name == gene.name, arr.ind = TRUE), "uniprotswissprot"] 
                                      
                                      ### use normalized sd values to calculate upper and lower bounds of geom_ribbon
                                            dummy <- data.frame(t(Sc.data.allFrax[which(Sc.data.allFrax$uniprotswissprot %in% gene.name, arr.ind = TRUE), col.coord[ ,1]]), 
                                                                t(Sc.data.allFrax[which(Sc.data.allFrax$uniprotswissprot %in% gene.name, arr.ind = TRUE), col.coord[ ,2]]))
                                            colnames(dummy) <- c("ctrl_meanNorm", "RNase_meanNorm")
                                            dummy$ctrl_lower <- dummy[ ,1] - t(Sc.data.allFrax[which(Sc.data.allFrax$uniprotswissprot %in% gene.name, arr.ind = TRUE), col.coord[ ,3]])  
                                            dummy$ctrl_upper <- dummy[ ,1]+t(Sc.data.allFrax[which(Sc.data.allFrax$uniprotswissprot %in% gene.name, arr.ind = TRUE), col.coord[ ,3]])             
                                            dummy$RNase_lower <- dummy[ ,2] - t(Sc.data.allFrax[which(Sc.data.allFrax$uniprotswissprot %in% gene.name, arr.ind = TRUE), col.coord[ ,4]])   
                                            dummy$RNase_upper <- dummy[ ,2]+t(Sc.data.allFrax[which(Sc.data.allFrax$uniprotswissprot %in% gene.name, arr.ind = TRUE), col.coord[ ,4]])   
                                            
                                            dummy$fraction <- 1:25
                                            row.names(dummy) <- NULL
                                            
                                            ylabel <- "normalized mean"
                                            ylimit <- c(0, 1) ## adjust as necessary
                                            
                                            ggplot(data = dummy) + 
                                              geom_ribbon(aes(x = fraction, ymin = ctrl_lower, ymax = ctrl_upper), fill = "blue", alpha = 0.2) +
                                              #geom_point(aes(x= fraction, y = ctrl_meanNorm), colour = "blue", , shape = 16) +
                                              geom_xspline(aes(x= fraction, y = ctrl_meanNorm), colour = "blue", linetype = 1, size=0.5) + 
                                              geom_ribbon(aes(x = fraction, ymin = RNase_lower, ymax = RNase_upper), fill = "red", alpha = 0.2) +
                                              #geom_point(aes(x= fraction, y = RNase_meanNorm), colour = "red", , shape = 16) +
                                              geom_xspline(aes(x= fraction, y = RNase_meanNorm), colour = "red", linetype = 1, size=0.5) + 
                                              coord_cartesian(ylim = ylimit, xlim = c(1,25)) + 
                                              labs(title = gene.name) +
                                              theme_bw() + theme(aspect.ratio=0.4)
                                            rm(ylabel, ylimit)
                                      

                                  #### add delta (difference RNase to control)
                                      col.coord <- seq(from = 252, by = 4, length.out = 25)
                                      colnames(Sc.data.allFrax[col.coord[1]])
                                      colnames(Sc.data.allFrax[col.coord[1]+1])
                                      for (j in 1:25) {
                                        diff <- Sc.data.allFrax[, col.coord[j]] - Sc.data.allFrax[, col.coord[j]+1]
                                        Sc.data.allFrax[, paste("F",j,"_diff", sep = "")] <- diff
                                      }
                                      
                                  #### calculate amplitude and offset (dist)
                                      col.coord <- seq(from = 352, by = 1, length.out = 25)
                                      colnames(Sc.data.allFrax[, col.coord])
                                      for (i in 1:length(Sc.data.allFrax$uniprotswissprot)) {
                                        amp <- max(Sc.data.allFrax[i,col.coord]) - min(Sc.data.allFrax[i,col.coord])  
                                        dist <- which(Sc.data.allFrax[i,col.coord] == min(Sc.data.allFrax[i,col.coord]), arr.ind = TRUE)[2] - which(Sc.data.allFrax[i,col.coord] == max(Sc.data.allFrax[i,col.coord]), arr.ind = TRUE)[2]
                                        Sc.data.allFrax[i, "amp"] <- amp
                                        Sc.data.allFrax[i, "dist"] <- dist
                                      }
                                      
                              ### calculate euclidean distances between ctrl and RNase gradients (RDI)
                                      col.coord <- matrix(c(seq(from = 252, by = 4, length.out = 25),
                                                            seq(from = 253, by = 4, length.out = 25)), nrow = 25)
                                      colnames(Sc.data.allFrax[, col.coord[,2]])
                                      for (i in 1:nrow(Sc.data.allFrax)) {
                                        ED <- sqrt(sum((Sc.data.allFrax[i,col.coord[,1]] - Sc.data.allFrax[i,col.coord[,2]]) ^ 2))
                                        Sc.data.allFrax[i, "ED"] <- ED
                                      }
                                      rm(diff, amp, dist, ED)

                          #########################################
                          ### plot ctrl_mean, RNase_mean, and diff
                          ### Figure 1C, right panels
                          #########################################
                                      col.coord <- matrix(c(seq(from = 352, by = 1, length.out = 25),
                                                            seq(from = 252, by = 4, length.out = 25),
                                                            seq(from = 253, by = 4, length.out = 25)), nrow = 25)
                                      
                                      gene.name <- "HPR1"   ### "HPR1" (1C), "RRP6" (1C), "LYS20"(1C), "HXT1"(1C)
                                      gene.name <- Sc.names[which(Sc.names$external_gene_name == gene.name, arr.ind = TRUE), "uniprotswissprot"] 
                                      
                                      dummy <- data.frame(t(Sc.data.allFrax[which(Sc.data.allFrax$uniprotswissprot %in% gene.name, arr.ind = TRUE), col.coord[,1]]),
                                                          t(Sc.data.allFrax[which(Sc.data.allFrax$uniprotswissprot %in% gene.name, arr.ind = TRUE), col.coord[,2]]),
                                                          t(Sc.data.allFrax[which(Sc.data.allFrax$uniprotswissprot %in% gene.name, arr.ind = TRUE), col.coord[,3]]))
                                      colnames(dummy) <- c("diff", "ctrl_mean_norm", "RNase_mean_norm")
                                      amp <- Sc.data.allFrax[which(Sc.data.allFrax$uniprotswissprot %in% gene.name, arr.ind = TRUE), "amp"]
                                      distance <- Sc.data.allFrax[which(Sc.data.allFrax$uniprotswissprot %in% gene.name, arr.ind = TRUE), "dist"]
                                      RDI <- Sc.data.allFrax[which(Sc.data.allFrax$uniprotswissprot %in% gene.name, arr.ind = TRUE), "ED"]
                                      
                                      dummy$fraction <- 1:25
                                      row.names(dummy) <- NULL
                                      dummy <-  melt(dummy, id.vars=c("fraction"))

                                      ggplot(data = dummy) + 
                                        #geom_point(aes(x= fraction, y = value, colour = variable), shape = 16) +#scale_color_manual(values=myPalette3) +
                                        geom_xspline(aes(x= fraction, y = value, colour = variable), linetype = 1, size=0.5) + 
                                        labs(title = paste(gene.name, " ", Sc.names[Sc.names$uniprotswissprot == gene.name, "external_gene_name"], "amp =", round(amp, digits = 2), "ED =", round(RDI, digits = 2), "distance =", distance)) +
                                        scale_y_continuous(limits = c(-1, 1)) +
                                        theme_bw() + theme(aspect.ratio=0.4)  
                                      rm(amp, distance, RDI)


                          ######################################################
                          ###### compare parameter validity: RDI to amp
                          ###### Figure S1L and S1M
                          ######################################################
                                      
                                      ###########################
                                      #### RNA-binding GO:0003723
                                      ###########################
                                      Sc.data.allFrax$categories <- NA
                                      go.term <- "GO:0003723" # "GO:0003723" = RNA binding - "GO:0003677" = DNA binding  - "GO:0000785" = chromatin
                                      mart = useMart("fungi_mart", host="https://fungi.ensembl.org", dataset="scerevisiae_eg_gene")
                                      gene.list <- getBM(attributes = c('uniprotswissprot'),
                                                         filters = "go_parent_term", values = go.term,
                                                         mart = mart)
                                      Sc.data.allFrax[Sc.data.allFrax$uniprotswissprot %in% gene.list$uniprotswissprot, "categories"] <- "RBP"
                                      Sc.data.allFrax[which(is.na(Sc.data.allFrax$categories)), "categories"] <- "no RBP"
                                      table(Sc.data.allFrax$categories)
                                      # no RBP    RBP 
                                      # 1949    390 
                                      
                                                ###################################################################################
                                                #### calculating exact p-values (using Wilcoxon two-sided) for +/- RNA binding, ED
                                                sample.1 <- "RBP" ## select name of sample 1
                                                sample.2 <- "no RBP" ## select name of sample 2
                                                test.value <- "ED" #RDI
                                                results.test <- wilcox.test(Sc.data.allFrax[which(Sc.data.allFrax$categories == sample.1), test.value], y = Sc.data.allFrax[which(Sc.data.allFrax$categories == sample.2), test.value])
                                                paste("p = ", results.test$p.value, " for comparison of ", sample.1, " and ",sample.2, " RDI", sep = "")
                                                ####################################################################################
                                                
                                                table(Sc.data.allFrax$categories)
                                                plot1 <- ggplot(data = Sc.data.allFrax, aes(x=categories, y=ED)) +
                                                  geom_violin(fill = "steel blue") +
                                                  ggtitle(paste("p = ", results.test$p.value, " S. cerevisiae", sep = "")) +
                                                  xlab(label = go.term) + ylim(c(0,2)) +
                                                  theme_bw() + theme(aspect.ratio=2) 
                                                plot1
                                                
                                                ###################################################################################
                                                #### calculating exact p-values (using Wilcoxon two-sided) for +/- RNA binding, amp
                                                sample.1 <- "RBP" ## select name of sample 1
                                                sample.2 <- "no RBP" ## select name of sample 2
                                                test.value <- "amp" # "amp"
                                                results.test <- wilcox.test(Sc.data.allFrax[which(Sc.data.allFrax$categories == sample.1), test.value], y = Sc.data.allFrax[which(Sc.data.allFrax$categories == sample.2), test.value])
                                                paste("p = ", results.test$p.value, " for comparison of ", sample.1, " and ",sample.2, "amps", sep = "")
                                                ####################################################################################
                                                
                                                plot2 <- ggplot(data = Sc.data.allFrax, aes(x=categories, y=amp)) +
                                                  geom_violin(fill = "steel blue") +
                                                  ggtitle(paste("p = ", results.test$p.value, " S. cerevisiae", sep = "")) +
                                                  xlab(label = "") + ylim(c(0,2)) +
                                                  theme_bw() + theme(aspect.ratio=2) 
                                                plot2
                                                
                                                ggarrange(plot1, plot2)
                                                rm(plot1, plot2, sample.1, sample.2, test.value, results.test)
                                                
                                            
                                      ###########################
                                      #### ribonucleoprotein complex GO:1990904
                                      ###########################
                                            Sc.data.allFrax$categories <- NA
                                            go.term <- "GO:1990904"
                                            mart = useMart("fungi_mart", host="https://fungi.ensembl.org", dataset="scerevisiae_eg_gene")
                                            gene.list <- getBM(attributes = c('uniprotswissprot'),
                                                               filters = "go_parent_term", values = go.term,
                                                               mart = mart)
                                            Sc.data.allFrax[Sc.data.allFrax$uniprotswissprot %in% gene.list$uniprotswissprot, "categories"] <- "RNP"
                                            Sc.data.allFrax[which(is.na(Sc.data.allFrax$categories)), "categories"] <- "no RNP"
                                            table(Sc.data.allFrax$categories)
                                            # no RNP    RNP 
                                            # 1995    344 

                                                ###################################################################################
                                                #### calculating exact p-values (using Wilcoxon two-sided) for +/- RNA binding, ED
                                                sample.1 <- "RNP" ## select name of sample 1
                                                sample.2 <- "no RNP" ## select name of sample 2
                                                test.value <- "ED" 
                                                results.test <- wilcox.test(Sc.data.allFrax[which(Sc.data.allFrax$categories == sample.1), test.value], y = Sc.data.allFrax[which(Sc.data.allFrax$categories == sample.2), test.value])
                                                paste("p = ", results.test$p.value, " for comparison of ", sample.1, " and ",sample.2, sep = "")
                                                ####################################################################################
                                                
                                                table(Sc.data.allFrax$categories)
                                                plot1 <- ggplot(data = Sc.data.allFrax, aes(x=categories, y=ED)) +
                                                  geom_violin(fill = "steel blue") +
                                                  ggtitle(paste("p = ", results.test$p.value, " S. cerevisiae", sep = "")) +
                                                  xlab(label = "") + ylim(c(0,2)) +
                                                  theme_bw() + theme(aspect.ratio=2) 
                                                plot1
                                                
                                                ###################################################################################
                                                #### calculating exact p-values (using Wilcoxon two-sided) for +/- RNA binding, amp
                                                sample.1 <- "RNP" ## select name of sample 1
                                                sample.2 <- "no RNP" ## select name of sample 2
                                                test.value <- "amp" # "amp"
                                                results.test <- wilcox.test(Sc.data.allFrax[which(Sc.data.allFrax$categories == sample.1), test.value], y = Sc.data.allFrax[which(Sc.data.allFrax$categories == sample.2), test.value])
                                                paste("p = ", results.test$p.value, " for comparison of ", sample.1, " and ",sample.2, sep = "")
                                                ####################################################################################
                                                
                                                plot2 <- ggplot(data = Sc.data.allFrax, aes(x=categories, y=amp)) +
                                                  geom_violin(fill = "steel blue") +
                                                  ggtitle(paste("p = ", results.test$p.value, " S. cerevisiae", sep = "")) +
                                                  xlab(label = "") + ylim(c(0,2)) +
                                                  theme_bw() + theme(aspect.ratio=2) 
                                                plot2
                                                
                                                ggarrange(plot1, plot2)
                                                rm(plot1, plot2, sample.1, sample.2, test.value, results.test)
                                                
                                      ################################################################################            
                                      ### from biomart, retrieve external_gene_name and description, and add to data
                                      ################################################################################
                                                
                                              ### download all gene info S. cerevisiae
                                                mart = useMart("fungi_mart", host="https://fungi.ensembl.org", dataset="scerevisiae_eg_gene")
                                                gene.data <- getBM(attributes = c('uniprotswissprot', "ensembl_gene_id", 'external_gene_name','description'),
                                                                   mart = mart)
                                              #### fill empty slots in external_gene_name with ensembl_gene_id
                                                gene.data[gene.data$external_gene_name == "", "external_gene_name"  ]  <- gene.data[ gene.data$external_gene_name == "", "ensembl_gene_id" ]
                                                rm(mart)
                                                
                                              ### merge with table
                                                colnames(Sc.data.allFrax)
                                                Sc.data.allFrax <- merge(Sc.data.allFrax, gene.data, by = "uniprotswissprot", all.x = TRUE, all.y = FALSE)
                                                rm(mart, gene.data)
                                                
                                    #### export complete dataset
                                    write.csv(Sc.data.allFrax, file = "output/Sc_allFrax_profileStats_RDI.csv", row.names = FALSE)

      
           ###########################################################################################################      
           ############### additional figures ########################################################################
           ###########################################################################################################
                                      
                    ######################################################
                    ### density plots for RDIs depending on categories
                    ### Figure 1G,6B 
                    #####################################################
                                      
                                      ### GO:1990904 ribonucleoprotein complex  (Figure 1G)
                                      ### GO:0003723 RNA binding (Figure 6B)
                                      ### GO:0003677 DNA binding (Figure 6B)

                                      ### import gene list from Fungi Ensembl based on go.term (S. pombe)
                                            go.term <- "GO:0003723"
                                            mart = useMart("fungi_mart", host="https://fungi.ensembl.org", dataset="spombe_eg_gene")
                                            gene.list <- getBM(attributes = c('ensembl_gene_id'),
                                                               filters = "go_parent_term", values = go.term,
                                                               mart = mart)
                                            RBP.Sp <- Sp.data.allFrax[Sp.data.allFrax$ensembl_gene_id %in% gene.list$ensembl_gene_id, c("ensembl_gene_id", "ED")]
                                            RBP.Sp <- RBP.Sp[!(is.na(RBP.Sp$ED)), ]
                                            RBP.Sp$category <- "RBP.Sp"
                                            RBP.Sp$organism <- "pombe"
                                            no.RBP.Sp <- Sp.data.allFrax[!(Sp.data.allFrax$ensembl_gene_id %in% gene.list$ensembl_gene_id), c("ensembl_gene_id", "ED")]
                                            no.RBP.Sp <- no.RBP.Sp[!(is.na(no.RBP.Sp$ED)), ]
                                            no.RBP.Sp$category <- "no.RBP.Sp"
                                            no.RBP.Sp$organism <- "pombe"
                                            
                                            go.term <- "GO:0003677"
                                            mart = useMart("fungi_mart", host="https://fungi.ensembl.org", dataset="spombe_eg_gene")
                                            gene.list <- getBM(attributes = c('ensembl_gene_id'),
                                                               filters = "go_parent_term", values = go.term,
                                                               mart = mart)
                                            DBP.Sp <- Sp.data.allFrax[Sp.data.allFrax$ensembl_gene_id %in% gene.list$ensembl_gene_id, c("ensembl_gene_id", "ED")]
                                            DBP.Sp <- DBP.Sp[!(is.na(DBP.Sp$ED)), ]
                                            DBP.Sp$category <- "DBP.Sp"
                                            DBP.Sp$organism <- "pombe"
                                      
                                      ### import gene list from Fungi Ensembl based on go.term (S. cerevisiae)
                                              go.term <- "GO:0003723"
                                              mart = useMart("fungi_mart", host="https://fungi.ensembl.org", dataset="scerevisiae_eg_gene")
                                              gene.list <- getBM(attributes = c('uniprotswissprot'),
                                                                 filters = "go_parent_term", values = go.term,
                                                                 mart = mart)
                                              RBP.Sc <- Sc.data.allFrax[Sc.data.allFrax$uniprotswissprot %in% gene.list$uniprotswissprot, c("uniprotswissprot", "ED")]
                                              RBP.Sc <- RBP.Sc[!(is.na(RBP.Sc$ED)), ]
                                              RBP.Sc$category <- "RBP.Sc"
                                              RBP.Sc$organism <- "cerevisiae"
                                              no.RBP.Sc <- Sc.data.allFrax[!(Sc.data.allFrax$uniprotswissprot %in% gene.list$uniprotswissprot), c("uniprotswissprot", "ED")]
                                              no.RBP.Sc <- no.RBP.Sc[!(is.na(no.RBP.Sc$ED)), ]
                                              no.RBP.Sc$category <- "no.RBP.Sc"
                                              no.RBP.Sc$organism <- "cerevisiae"
                                              
                                              ### import gene list from Fungi Ensembl based on go.term
                                              go.term <- "GO:0003677"
                                              mart = useMart("fungi_mart", host="https://fungi.ensembl.org", dataset="scerevisiae_eg_gene")
                                              gene.list <- getBM(attributes = c('uniprotswissprot'),
                                                                 filters = "go_parent_term", values = go.term,
                                                                 mart = mart)
                                              DBP.Sc <- Sc.data.allFrax[Sc.data.allFrax$uniprotswissprot %in% gene.list$uniprotswissprot, c("uniprotswissprot", "ED")]
                                              DBP.Sc <- DBP.Sc[!(is.na(DBP.Sc$ED)), ]
                                              DBP.Sc$category <- "DBP.Sc"
                                              DBP.Sc$organism <- "cerevisiae"
                                      
                                      
                                      ### density plots (Figure 6B)
                                              dummy <- rbind(RBP.Sc[ c(2,3,4)], DBP.Sc[ c(2,3,4)], RBP.Sp[ c(2,3,4)], DBP.Sp[ c(2,3,4)], no.RBP.Sp[ c(2,3,4)], no.RBP.Sc[ c(2,3,4)])
                                              
                                              y.coord <- 0.28 ### Sp_ED RBP 
                                              y.coord <- 0.298 ### Sp_ED RNP --> cut-off for GO term analysis
                                              x.coord <- 0.17 ### Sc_ED RBP
                                              x.coord <- 0.163 ### Sc_ED RNP --> cut-off for GO term analysis
        
                                              ### Sp
                                              ggplot(data = dummy[dummy$organism == "pombe", ]) + 
                                                geom_density(aes(x = ED, colour = category, linetype = category)) +
                                                scale_colour_manual(values = c("blue",  "black",  "red")) +
                                                scale_linetype_manual(values = c(3,2,1)) +
                                                xlim(limits = c(0,1.5))+
                                                geom_vline(xintercept = y.coord) +
                                                theme_bw() + theme(aspect.ratio=0.4)   
                                              
                                              ### Sc
                                              ggplot(data = dummy[dummy$organism == "cerevisiae", ]) + 
                                                geom_density(aes(x = ED, colour = category, linetype = category)) +
                                                scale_colour_manual(values = c("blue",  "black",  "red")) +
                                                scale_linetype_manual(values = c(3,2,1)) +
                                                geom_vline(xintercept = x.coord) +
                                                xlim(limits = c(0,1.5))+
                                                theme_bw() + theme(aspect.ratio=0.4) 
                                              
                                              rm(DBP.Sc, DBP.Sp, RBP.Sc, RBP.Sp, no.RBP.Sc, no.RBP.Sp, gene.list, go.term)
                                      
              ################################################################################
              ### Figure 3D - ctrl_mean and RNase_mean for ribosomal proteins
              ###############################################################################
                              
                              gene.list <- matrix(c(c("SPCP31B10.08c", "SPAC11E3.15", "SPCC576.09", "SPBC1685.09", "SPAC8C9.08", "SPAC806.03c", "SPCC1322.15", "SPAC144.11", "SPBC16G5.14c"),
                                                    c("L35A", "L22", "S20", "S29", "S5", "S26", "L34", "S11", "S3"),
                                                    c("P05744", "P05749","P38701", "P41057",  "P26783", "P39938", "P40525", "P0CX47", "P05750"), 
                                                    c("L33A", "L22A", "S20", "S29A", "S5" , "S26A", "L34B", "S11", "S3"),
                                                    c(0.6, 0.6, 0.6, 0.6, 0.6, 0.6, 1, 0.6, 0.6), ### ymax for pombe protein
                                                    c(0.6, 0.6, 0.6, 0.6, 0.6, 0.6, 0.6, 0.6, 0.6)), nrow = 9) ### ymax for cerevisiae protein
                                      ### Sp plots
                                      
                                      organism <- 1 ### pombe = 1
                                      col.coord <- matrix(c(seq(from = 252, by = 4, length.out = 25),
                                                            seq(from = 253, by = 4, length.out = 25)), 
                                                          nrow = 25)
                                      colnames(Sp.data.allFrax[ ,col.coord[ ,2]])
                                      
                                      protein <- 4 ### 1 to 9
                                      gene.name <- gene.list[protein,organism]

                                      
                                      ### use normalized sd values to calculate upper and lower bounds of geom_ribbon
                                      dummy <- data.frame(t(Sp.data.allFrax[which(Sp.data.allFrax$ensembl_gene_id %in% gene.name, arr.ind = TRUE), col.coord[ ,1]]), 
                                                          t(Sp.data.allFrax[which(Sp.data.allFrax$ensembl_gene_id %in% gene.name, arr.ind = TRUE), col.coord[ ,2]]))
                                      colnames(dummy) <- c("ctrl_meanNorm", "RNase_meanNorm")
                                      dummy$ctrl_lower <- dummy[ ,1] - t(Sp.data.allFrax[which(Sp.data.allFrax$ensembl_gene_id %in% gene.name, arr.ind = TRUE), seq(from = 254, by = 4, length.out = 25)])   
                                      dummy$ctrl_upper <- dummy[ ,1]+t(Sp.data.allFrax[which(Sp.data.allFrax$ensembl_gene_id %in% gene.name, arr.ind = TRUE), seq(from = 254, by = 4, length.out = 25)])             
                                      dummy$RNase_lower <- dummy[ ,2] - t(Sp.data.allFrax[which(Sp.data.allFrax$ensembl_gene_id %in% gene.name, arr.ind = TRUE), seq(from = 255, by = 4, length.out = 25)])   
                                      dummy$RNase_upper <- dummy[ ,2]+t(Sp.data.allFrax[which(Sp.data.allFrax$ensembl_gene_id %in% gene.name, arr.ind = TRUE), seq(from = 255, by = 4, length.out = 25)])             
                                      
                                      dummy$fraction <- 1:25
                                      row.names(dummy) <- NULL
                                      
                                      ylabel <- "normalized mean"
                                      
                                      
                                      plot <- ggplot(data = dummy) + 
                                        geom_ribbon(aes(x = fraction, ymin = ctrl_lower, ymax = ctrl_upper), fill = "blue", alpha = 0.2) +
                                        #geom_point(aes(x= fraction, y = ctrl_meanNorm), colour = "blue", , shape = 16) +
                                        geom_xspline(aes(x= fraction, y = ctrl_meanNorm), colour = "blue", linetype = 1, size=0.5) + 
                                        geom_ribbon(aes(x = fraction, ymin = RNase_lower, ymax = RNase_upper), fill = "red", alpha = 0.2) +
                                        #geom_point(aes(x= fraction, y = RNase_meanNorm), colour = "red", , shape = 16) +
                                        geom_xspline(aes(x= fraction, y = RNase_meanNorm), colour = "red", linetype = 1, size=0.5) + 
                                        coord_cartesian(ylim = c(0, as.numeric(gene.list[protein, 5])), xlim = c(1,25)) + 
                                        labs(title = paste(gene.name, " ",gene.list[protein, organism + 1])) +
                                        theme_bw() + theme(aspect.ratio=0.4)
                                      plot

                                      ### Sc plots
                                      organism <- 3 ### cerevisiae = 3
                                      col.coord <- matrix(c(seq(from = 252, by = 4, length.out = 25),
                                                            seq(from = 253, by = 4, length.out = 25)), 
                                                          nrow = 25)
                                      colnames(Sc.data.allFrax[ ,col.coord[ ,2]])
                                      
                                      protein <- 1 ### 1 to 9
                                      gene.name <- gene.list[protein,organism]
                                      
                                      ### use normalized sd values to calculate upper and lower bounds of geom_ribbon
                                      dummy <- data.frame(t(Sc.data.allFrax[which(Sc.data.allFrax$uniprotswissprot %in% gene.name, arr.ind = TRUE), col.coord[ ,1]]), 
                                                          t(Sc.data.allFrax[which(Sc.data.allFrax$uniprotswissprot %in% gene.name, arr.ind = TRUE), col.coord[ ,2]]))
                                      colnames(dummy) <- c("ctrl_meanNorm", "RNase_meanNorm")
                                      dummy$ctrl_lower <- dummy[ ,1] - t(Sc.data.allFrax[which(Sc.data.allFrax$uniprotswissprot %in% gene.name, arr.ind = TRUE), seq(from = 254, by = 4, length.out = 25)])   
                                      dummy$ctrl_upper <- dummy[ ,1]+t(Sc.data.allFrax[which(Sc.data.allFrax$uniprotswissprot %in% gene.name, arr.ind = TRUE), seq(from = 254, by = 4, length.out = 25)])             
                                      dummy$RNase_lower <- dummy[ ,2] - t(Sc.data.allFrax[which(Sc.data.allFrax$uniprotswissprot %in% gene.name, arr.ind = TRUE), seq(from = 255, by = 4, length.out = 25)])   
                                      dummy$RNase_upper <- dummy[ ,2]+t(Sc.data.allFrax[which(Sc.data.allFrax$uniprotswissprot %in% gene.name, arr.ind = TRUE), seq(from = 255, by = 4, length.out = 25)])             
                                      
                                      dummy$fraction <- 1:25
                                      row.names(dummy) <- NULL
                                      
                                      ylabel <- "normalized mean"
                                      
                                      plot <- ggplot(data = dummy) + 
                                        geom_ribbon(aes(x = fraction, ymin = ctrl_lower, ymax = ctrl_upper), fill = "blue", alpha = 0.2) +
                                        #geom_point(aes(x= fraction, y = ctrl_meanNorm), colour = "blue", , shape = 16) +
                                        geom_xspline(aes(x= fraction, y = ctrl_meanNorm), colour = "blue", linetype = 1, size=0.5) + 
                                        geom_ribbon(aes(x = fraction, ymin = RNase_lower, ymax = RNase_upper), fill = "red", alpha = 0.2) +
                                        #geom_point(aes(x= fraction, y = RNase_meanNorm), colour = "red", , shape = 16) +
                                        geom_xspline(aes(x= fraction, y = RNase_meanNorm), colour = "red", linetype = 1, size=0.5) + 
                                        coord_cartesian(ylim = c(0, as.numeric(gene.list[protein, 6])), xlim = c(1,25)) + 
                                        labs(title = paste(gene.name, " ",gene.list[protein, organism + 1])) +
                                        theme_bw() + theme(aspect.ratio=0.4)
                                      plot
                                      
                                      rm(gene.list, protein, organism, ylabel, dummy, plot)
