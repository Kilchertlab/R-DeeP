if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("biomaRt")

library(viridis) ## color scales
library(ggplot2)
library(reshape2) ##  rearrange ("melt") correlation matrix for plotting
library(biomaRt)
library(tidyverse)

#######################################################################################################################
#### input files: 
####  from RDeeP_profileStats_RDI.R: Sp_allFrax_profileStats_RDI.csv / Sc_allFrax_profileStats_RDI.csv
####  from Caudron-Herger script: RDeeP_Shifts_pombe.csv / RDeeP_Shifts_cerevisiae.csv / RDeeP_Shifts_human.csv
#######################################################################################################################



######################################################################
###### prepare data S. pombe
######################################################################

    ### read in RDeeP data with meanNorm and derivatives for Sp 
    RDeeP.Sp.data.diff <- read.csv("output/Sp_allFrax_profileStats_RDI.csv", header = TRUE, stringsAsFactors = FALSE)
    colnames(RDeeP.Sp.data.diff) # 1991

    ### read in output from Caudron-Herger (2019) analysis script for Sp (includes number of peaks called / annotation shifting / non-shifting)
          RDeeP.Sp.data <- read.csv("data/RDeeP_Shifts_pombe.csv", header = TRUE, stringsAsFactors = FALSE)
          RDeeP.Sp.data$ensembl_gene_id = substr(RDeeP.Sp.data$ensembl_gene_id,1,nchar(RDeeP.Sp.data$ensembl_gene_id)-2)
          RDeeP.Sp.data <- RDeeP.Sp.data[!duplicated(RDeeP.Sp.data$ensembl_gene_id), ]
          RDeeP.Sp.data.diff <- merge(RDeeP.Sp.data.diff, RDeeP.Sp.data[ ,c("ensembl_gene_id", "nb_shift", "nb_max_ctrl")], all.x = TRUE, all.y = FALSE)
          ### add shift yes/no
          RDeeP.Sp.data.diff$shift <- RDeeP.Sp.data.diff$nb_shift > 0
          table(RDeeP.Sp.data.diff$shift)
          ### for 472 proteins, a shift could be detected
          length(RDeeP.Sp.data.diff[RDeeP.Sp.data.diff$nb_max_ctrl > 0, "ensembl_gene_id"])
          ### for 1958 proteins, a protein peak could be detected
          write.csv(RDeeP.Sp.data.diff[RDeeP.Sp.data.diff$nb_max_ctrl > 0, "ensembl_gene_id"], file = "output/gene_list_all-Sp-detected.csv", row.names = FALSE)
          rm(RDeeP.Sp.data) 

      ### retrieve annotations for known RNA-binding domains    
          #### domain ID (Pfam) - from Aino's list
          ### Kilchert et al. Genome Research 2020
          Pfam.data <- read.csv("data/pfam.domains.RBD.classification.csv", header = TRUE, stringsAsFactors = FALSE)
          row.coord <- which(Pfam.data[ ,"RBD.classification"] == "classical", arr.ind = TRUE)
          Pfam.classical <- Pfam.data[row.coord , "id"]
          rm(Pfam.data)

               mart = useMart("fungi_mart", host="https://fungi.ensembl.org", dataset="spombe_eg_gene")
               dummy <- getBM(attributes = c('ensembl_gene_id', "pfam"),
                              filters = "pfam", values = c(Pfam.classical),
                              mart = mart)
               ### add RBD classifier
               RDeeP.Sp.data.diff$RBD <- RDeeP.Sp.data.diff$ensembl_gene_id %in% dummy[dummy$pfam %in% Pfam.classical, "ensembl_gene_id"]
                table(RDeeP.Sp.data.diff[ ,c("shift", "RBD")])#[1]

                ### add GO term GO:0003723 RNA binding
                     go.term <- "GO:0003723"
                     dummy <- getBM(attributes = c('ensembl_gene_id'),
                                    filters = "go_parent_term", values = go.term,
                                    mart = mart)
                    RDeeP.Sp.data.diff$GO <- RDeeP.Sp.data.diff$ensembl_gene_id %in% dummy$ensembl_gene_id
                    table(RDeeP.Sp.data.diff[ ,c("shift", "GO")])#[1]

               ### add GO term GO:0016070 RNA metabolic process
                     go.term <- "GO:0016070"
                     dummy <- getBM(attributes = c('ensembl_gene_id'),
                                    filters = "go_parent_term", values = go.term,
                                    mart = mart)
                     RDeeP.Sp.data.diff$GOBP <- RDeeP.Sp.data.diff$ensembl_gene_id %in% dummy$ensembl_gene_id
                     table(RDeeP.Sp.data.diff[ ,c("shift", "GOBP")])#[1]
                         
        

   ######################################################################
   ###### prepare data S. cerevisiae
   ######################################################################
                                                      

                  #### Read in RDeeP data for S. cerevisiae
                      RDeeP.Sc.data.diff <-  read.csv("output/Sc_allFrax_profileStats_RDI.csv", header = TRUE, stringsAsFactors = FALSE)
                      RDeeP.Sc.data.diff <- RDeeP.Sc.data.diff[!(is.na(RDeeP.Sc.data.diff$ensembl_gene_id)), ]
                      colnames(RDeeP.Sc.data.diff) # 2238

                          ### read in output from Caudron-Herger (2019) analysis script for Sc (includes number of peaks called / annotation shifting / non-shifting)
                            RDeeP.Sc.data  <- read.csv("data/RDeeP_Shifts_cerevisiae.csv", header = TRUE, stringsAsFactors = FALSE)
                            colnames(RDeeP.Sc.data) #3186
                            RDeeP.Sc.data.diff <- merge(RDeeP.Sc.data.diff, RDeeP.Sc.data[ ,c("protein_name", "nb_shift", "nb_max_ctrl")], by.x = "uniprotswissprot", by.y = "protein_name", all.x = TRUE, all.y = FALSE)
                            ### add shift yes/no
                            RDeeP.Sc.data.diff$shift <- RDeeP.Sc.data.diff$nb_shift > 0
                            table(RDeeP.Sc.data.diff$shift)
                            ### for 658 proteins, a shift could be detected
                            length(RDeeP.Sc.data.diff[RDeeP.Sc.data.diff$nb_max_ctrl > 0, "ensembl_gene_id"])
                            ### for 2194 proteins, a protein peak could be detected
                            write.csv(RDeeP.Sc.data.diff[RDeeP.Sc.data.diff$nb_max_ctrl > 0, "ensembl_gene_id"], file = "output/gene_list_all-Sc-detected.csv", row.names = FALSE)
                            rm(RDeeP.Sc.data) 
                            
                            
                      ### retrieve annotations for known RNA-binding domains    
                      mart = useMart("fungi_mart", host="https://fungi.ensembl.org", dataset="scerevisiae_eg_gene")
                      dummy <- getBM(attributes = c('uniprotswissprot', "pfam"),
                                     filters = "pfam", values = c(Pfam.classical),
                                     mart = mart)
                          ### add RBD classifier
                          RDeeP.Sc.data.diff$RBD <- RDeeP.Sc.data.diff$uniprotswissprot %in% dummy[dummy$pfam %in% Pfam.classical, "uniprotswissprot"]
                          table(RDeeP.Sc.data.diff[ ,c("shift", "RBD")])#[1]
                      
                      ### add GO term GO:0003723 RNA binding
                        go.term <- "GO:0003723"
                        dummy <- getBM(attributes = c('uniprotswissprot'),
                                     filters = "go_parent_term", values = go.term,
                                     mart = mart)
                        RDeeP.Sc.data.diff$GO <- RDeeP.Sc.data.diff$uniprotswissprot %in% dummy$uniprotswissprot
                        table(RDeeP.Sc.data.diff[ ,c("shift", "GO")])#[1]
                        
                      ### add GO term GO:0016070 RNA metabolic process
                        go.term <- "GO:0016070"
                        dummy <- getBM(attributes = c('uniprotswissprot'),
                                       filters = "go_parent_term", values = go.term,
                                       mart = mart)
                        RDeeP.Sc.data.diff$GOBP <- RDeeP.Sc.data.diff$uniprotswissprot %in% dummy$uniprotswissprot
                        table(RDeeP.Sc.data.diff[ ,c("shift", "GOBP")])#[1]
                        
  ######################################################################
  ###### prepare data human (Caudron-Herger et al. 2019)
  ######################################################################

                        rdeep.human <- read.csv("data/RDeeP_Shift_human.csv", header = TRUE, stringsAsFactors = FALSE)
                        ## retrieve uniprot for human proteins annotated with non-classical RBDs
                              ?useEnsembl
                              ensembl = useMart("ENSEMBL_MART_ENSEMBL", dataset="hsapiens_gene_ensembl") #, host = "https://dec2021.archive.ensembl.org/")
                              dummy <- getBM(attributes = c('uniprotswissprot', "pfam"),
                                       filters = "pfam", values = c(Pfam.classical),
                                       mart = ensembl)
                              ### drop lines without uniswissprot info; add RBD classifier
                                dummy <- dummy[dummy$uniprotswissprot != "", ]
                                rdeep.human$RBD <- rdeep.human$uniprotswissprot %in% dummy[dummy$pfam %in% Pfam.classical, "uniprotswissprot"]
                                table(rdeep.human[ ,c("shift", "RBD")])#[1]

                            ### add GO term GO:0003723 RNA binding
                                go.term <- "GO:0003723"
                                dummy <- getBM(attributes = c('uniprotswissprot'),
                                               filters = "go_parent_term", values = go.term,
                                               mart = ensembl)
                                rdeep.human$GO <- rdeep.human$uniprotswissprot %in% dummy$uniprotswissprot
                                table(rdeep.human[ ,c("shift", "GO")])
                                
                                
                            ### add GO term GO:0016070 RNA metabolic process
                                go.term <- "GO:0016070"
                                dummy <- getBM(attributes = c('uniprotswissprot'),
                                               filters = "go_parent_term", values = go.term,
                                               mart = ensembl)
                                rdeep.human$GOBP <- rdeep.human$uniprotswissprot %in% dummy$uniprotswissprot
                                table(rdeep.human[ ,c("shift", "GOBP")])#[1]
                                

              ###################################################        
              ### generate spineplots - Fig 1B, S1C, S1K
              ####################################################
                      
                      #### combine counts for plotting 
                              ### plot for RBD - S1C         
                                dat <- rbind(table(RDeeP.Sc.data.diff[ ,c("shift", "RBD")]),
                                               table(RDeeP.Sp.data.diff[ ,c("shift", "RBD")]),
                                             table(rdeep.human[ ,c("shift", "RBD"),]))
                                dat <- dat[, 2:1]
                                colnames(dat) <- c("Yes", "No")
                                row.names(dat) <- c("Sc_no", "Sc_yes","Sp_no", "Sp_yes", "Hs_no", "Hs_yes")
                                spineplot(dat, col = c("light grey", "grey"), ylab = "classical RBD")
                            
  
                              ### GO RNA-binding activity - 1B upper part
                                dat <- rbind(table(RDeeP.Sc.data.diff[ ,c("shift", "GO")]),
                                             table(RDeeP.Sp.data.diff[ ,c("shift", "GO")]),
                                             table(rdeep.human[ ,c("shift", "GO"),]))
                                dat <- dat[, 2:1]
                                colnames(dat) <- c("Yes", "No")
                                row.names(dat) <- c("Sc_no", "Sc_yes","Sp_no", "Sp_yes", "Hs_no", "Hs_yes")
                                spineplot(dat, col = c("light grey", "grey"), ylab = "GO:0003723")
                                
                              ### GOBP RNA metabolic activity - 1B lower part
                                dat <- rbind(table(RDeeP.Sc.data.diff[ ,c("shift", "GOBP")]),
                                             table(RDeeP.Sp.data.diff[ ,c("shift", "GOBP")]),
                                             table(rdeep.human[ ,c("shift", "GOBP"),]))
                                dat <- dat[, 2:1]
                                colnames(dat) <- c("Yes", "No")
                                row.names(dat) <- c("Sc_no", "Sc_yes","Sp_no", "Sp_yes", "Hs_no", "Hs_yes")
                                spineplot(dat, col = c("light grey", "grey"), ylab = "GO:0016070")
                   
                  ### plot for shift yes / no dep on nb_max_ctrl - Figure S1K
                      dat <- rbind(rbind(table(RDeeP.Sc.data.diff[ RDeeP.Sc.data.diff$nb_max_ctrl == 1 ,c("nb_max_ctrl", "shift")]),
                                   apply(table(RDeeP.Sc.data.diff[RDeeP.Sc.data.diff$nb_max_ctrl > 1 ,c("nb_max_ctrl", "shift")]), 2, sum)),
                                   rbind(table(RDeeP.Sp.data.diff[ RDeeP.Sp.data.diff$nb_max_ctrl == 1 ,c("nb_max_ctrl", "shift")]),
                                   apply(table(RDeeP.Sp.data.diff[RDeeP.Sp.data.diff$nb_max_ctrl > 1 ,c("nb_max_ctrl", "shift")]), 2, sum))
                        )
                      dat <- dat[, 2:1]
                      colnames(dat) <- c("Yes", "No")
                      row.names(dat) <- c("one_Sc", "greater_one_Sc", "one_Sp", "greater_one_Sp")
                      
                      spineplot(dat, col = c("light grey", "grey"), ylab = "shift", xlab = "")
                      
                ###################################################################################################  
                #### determine statistical significance for spine plots using the chi-squared test for independence
                ####################################################################################################
                      
                  ###### Figure 1B ##################
                      #### 1B lower part, GOBP ##########
                         ### Sc shift, GOBP 
                          dat <- table(RDeeP.Sc.data.diff[ ,c("shift", "GOBP")])
                          dat <- dat[2:1, 2:1]
                          rownames(dat) <- c("shift", "no_shift")
                          colnames(dat) <- c("yes", "no")
                          chisq.test(dat) # X-squared = 74.423, df = 1, p-value < 2.2e-16
                          
                          ### Sp shift, GOBP 
                          dat <- table(RDeeP.Sp.data.diff[ ,c("shift", "GOBP")])
                          dat <- dat[2:1, 2:1]
                          rownames(dat) <- c("shift", "no_shift")
                          colnames(dat) <- c("yes", "no")
                          chisq.test(dat) # X-squared = 13.4, df = 1, p-value = 0.0002516
                          
                          ### human shift, GOBP 
                          dat <- table(rdeep.human[ ,c("shift", "GOBP")])
                          dat <- dat[2:1, 2:1]
                          rownames(dat) <- c("shift", "no_shift")
                          colnames(dat) <- c("yes", "no")
                          chisq.test(dat) # X-squared = 96.388, df = 1, p-value < 2.2e-16
                      
                      #### 1B upper part, GO ##########
                            ### Sc shift, GO 
                            dat <- table(RDeeP.Sc.data.diff[ ,c("shift", "GO")])
                            dat <- dat[2:1, 2:1]
                            rownames(dat) <- c("shift", "no_shift")
                            colnames(dat) <- c("yes", "no")
                            chisq.test(dat) # X-squared = 86.034, df = 1, p-value < 2.2e-16
                            
                            ### Sp shift, GO 
                            dat <- table(RDeeP.Sp.data.diff[ ,c("shift", "GO")])
                            dat <- dat[2:1, 2:1]
                            rownames(dat) <- c("shift", "no_shift")
                            colnames(dat) <- c("yes", "no")
                            chisq.test(dat) # X-squared = 92.103, df = 1, p-value < 2.2e-16
                            
                            ### human shift, GO 
                            dat <- table(rdeep.human[ ,c("shift", "GO")])
                            dat <- dat[2:1, 2:1]
                            rownames(dat) <- c("shift", "no_shift")
                            colnames(dat) <- c("yes", "no")
                            chisq.test(dat) # X-squared = 100.32, df = 1, p-value < 2.2e-16
                      
                      #### Figure S1C RBD ##########
                            ### Sc shift, RBD 
                            dat <- table(RDeeP.Sc.data.diff[ ,c("shift", "RBD")])
                            dat <- dat[2:1, 2:1]
                            rownames(dat) <- c("shift", "no_shift")
                            colnames(dat) <- c("yes", "no")
                            chisq.test(dat) # X-squared = 21.947, df = 1, p-value = 2.803e-06
                            
                            ### Sp shift, RBD 
                            dat <- table(RDeeP.Sp.data.diff[ ,c("shift", "RBD")])
                            dat <- dat[2:1, 2:1]
                            rownames(dat) <- c("shift", "no_shift")
                            colnames(dat) <- c("yes", "no")
                            chisq.test(dat) # X-squared = 8.9409, df = 1, p-value = 0.002788
                            
                            ### human shift, RBD 
                            dat <- table(rdeep.human[ ,c("shift", "RBD")])
                            dat <- dat[2:1, 2:1]
                            rownames(dat) <- c("shift", "no_shift")
                            colnames(dat) <- c("yes", "no")
                            chisq.test(dat) # X-squared = 46.461, df = 1, p-value = 9.346e-12
           

                ###### Figure S1K ##################      
                      ### Sc nb_max, shift
                      dat <- rbind(rbind(table(RDeeP.Sc.data.diff[ RDeeP.Sc.data.diff$nb_max_ctrl == 1 ,c("nb_max_ctrl", "shift")]),
                                  apply(table(RDeeP.Sc.data.diff[RDeeP.Sc.data.diff$nb_max_ctrl > 1 ,c("nb_max_ctrl", "shift")]), 2, sum)))
                      dat <- dat[, 2:1]
                      colnames(dat) <- c("yes", "no")
                      rownames(dat) <- c("one", "greater_one")
                      chisq.test(dat) # X-squared = 555.34, df = 1, p-value < 2.2e-16
                      
                      ### Sp nb_max, shift
                      dat <- rbind(rbind(table(RDeeP.Sp.data.diff[ RDeeP.Sp.data.diff$nb_max_ctrl == 1 ,c("nb_max_ctrl", "shift")]),
                                         apply(table(RDeeP.Sp.data.diff[RDeeP.Sp.data.diff$nb_max_ctrl > 1 ,c("nb_max_ctrl", "shift")]), 2, sum)))
                      dat <- dat[, 2:1]
                      colnames(dat) <- c("yes", "no")
                      rownames(dat) <- c("one", "greater_one")
                      chisq.test(dat) # X-squared = 773.82, df = 1, p-value < 2.2e-16
                      

################################################################################################
#### Figure 1F - Scatterplots for peak location ctrl vs. RNase; Sc & Sp
################################################################################################
#### number and position of maxima are called using the orginal Caudron-Herger 2019 script 
#### from Caudron-Herger script: RDeeP_Shifts_pombe.csv / RDeeP_Shifts_cerevisiae.csv
################################################################################################
                      
                      ################
                      ### S. pombe
                      ################
                    
                      ##### merge additional columns to dataset: max_ctrl & max_rnase
                      ### read in output from Caudron-Herger (2019) analysis script for Sp (includes positions of maxima for ctrl and RNase gradeitns)
                      RDeeP.Sp.data <- read.csv("data/RDeeP_Shifts_pombe.csv", header = TRUE, stringsAsFactors = FALSE)
                      RDeeP.Sp.data$ensembl_gene_id = substr(RDeeP.Sp.data$ensembl_gene_id,1,nchar(RDeeP.Sp.data$ensembl_gene_id)-2)
                      RDeeP.Sp.data <- RDeeP.Sp.data[!duplicated(RDeeP.Sp.data$ensembl_gene_id), ]
                      colnames(RDeeP.Sp.data)
                      RDeeP.Sp.data.diff <- merge(RDeeP.Sp.data.diff, RDeeP.Sp.data[ ,c("ensembl_gene_id", "max_ctrl", "max_rnase")], all.x = TRUE, all.y = FALSE)
                      
                      ##### position of maxima are listed in one column separated by commas
                      ### -> generate row for each maximum (ctrl and rnase; all individual combinations)
                      dat <- separate_rows(RDeeP.Sp.data.diff,max_rnase ,sep=",\\s+")
                      dat <- separate_rows(dat,max_ctrl ,sep=",\\s+")
                      dat$max_rnase <- as.numeric(dat$max_rnase)
                      dat$max_ctrl <- as.numeric(dat$max_ctrl)
                      dat$nb_max_ctrl <- as.factor(dat$nb_max_ctrl)
                      levels(dat$nb_max_ctrl)
                      
                      ##### plot scatter
                      myPalette3 <- c( "#CC6633","blue", "blue", "blue", "blue")
                      xlabel <- "peak location (fraction) (ctrl)"
                      ylabel <- "peak loaction (fraction) (RNase-treated)"

                      ## plotting dependency of number of maxima /// S pombe
                      ggplot(dat[which(dat$nb_max_ctrl != 0, arr.ind = TRUE), ]) + geom_point(aes(x = max_ctrl, y = max_rnase, colour = nb_max_ctrl), alpha = 0.4) + 
                        xlab(xlabel) + ylab(ylabel) + 
                        xlim(1, 25) + ylim(1, 25) + 
                        scale_color_manual(values=myPalette3) +
                        labs(title = expression(italic("S. pombe"))) +
                        theme_bw() + theme(aspect.ratio=1)
                      
                      #################
                      ### S. cerevisiae
                      #################
                      
                      ##### merge additional columns to dataset: max_ctrl & max_rnase
                      ### read in output from Caudron-Herger (2019) analysis script for Sp (includes positions of maxima for ctrl and RNase gradeitns)
                      RDeeP.Sc.data  <- read.csv("data/RDeeP_Shifts_cerevisiae.csv", header = TRUE, stringsAsFactors = FALSE)
                      colnames(RDeeP.Sc.data) #3186
                      RDeeP.Sc.data.diff <- merge(RDeeP.Sc.data.diff, RDeeP.Sc.data[ ,c("protein_name", "max_ctrl", "max_rnase")], by.x = "uniprotswissprot", by.y = "protein_name", all.x = TRUE, all.y = FALSE)
                      colnames(RDeeP.Sc.data.diff)

                      ##### position of maxima are listed in one column separated by commas
                      ### -> generate row for each maximum (ctrl and rnase; all individual combinations)
                      dat <- separate_rows(RDeeP.Sc.data.diff, max_rnase, sep=",\\s+")
                      dat <- separate_rows(dat, max_ctrl, sep=",\\s+")
                      dat$max_rnase <- as.numeric(dat$max_rnase)
                      dat$max_ctrl <- as.numeric(dat$max_ctrl)
                      dat$nb_max_ctrl <- as.factor(dat$nb_max_ctrl)
                      levels(dat$nb_max_ctrl)
                      
                      ##### plot scatter
                      myPalette3 <- c( "#CC6633","blue", "blue", "blue", "blue")
                      xlabel <- "peak location (fraction) (ctrl)"
                      ylabel <- "peak loaction (fraction) (RNase-treated)"
                      
                      ## plotting dependency of number of maxima /// S pombe
                      ggplot(dat[which(dat$nb_max_ctrl != 0, arr.ind = TRUE), ]) + geom_point(aes(x = max_ctrl, y = max_rnase, colour = nb_max_ctrl), alpha = 0.4) + 
                        xlab(xlabel) + ylab(ylabel) + 
                        xlim(1, 25) + ylim(1, 25) + 
                        scale_color_manual(values=myPalette3) +
                        labs(title = expression(italic("S. cerevisiae"))) +
                        theme_bw() + theme(aspect.ratio=1)
                      
                      rm(xlabel, ylabel, dat, RDeeP.Sc.data.diff, RDeeP.Sp.data.diff, rdeep.human, mart, ensembl)
                      rm(go.term, dummy, myPalette3)
                      
                      
      
