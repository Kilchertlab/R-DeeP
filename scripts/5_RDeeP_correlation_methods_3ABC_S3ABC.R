library(viridis) ## color scales
library(ggplot2)
library(reshape2) ##  rearrange ("melt") correlation matrix for plotting
library(biomaRt)
library(tidyverse)
library(ggpubr) ###stat_cor
library(UpSetR) ## upset plots

############################################################################################
### combine Sp gradient data with published Sp RIC data (Kilchert et al., 2020)
############################################################################################

        #######################################################################################################################
        #### input files:
        #### from RDeeP_profileStats_RDI.R: Sp_allFrax_profileStats_RDI.csv
        #### RIC enrichment data (from Kilchert et al., 2020): WT-RIC_allDiff.csv
        #### GO enrichment analysis (from geneontology.org): 
        ####    3C_GO_component_lowerRight_vsAll3B_GOsep.csv / 3C_GO_process_lowerRight_vsAll3B_GOsep.csv / 3C_GO_function_lowerRight_vsAll3B_GOsep.csv
        ####    3C_GO_component_upperLeft_vsAll3B_GOsep.csv / 3C_GO_process_upperLeft_vsAll3B_GOsep.csv / 3C_GO_function_upperLeft_vsAll3B_GOsep.csv
        #### annotation file (from PomBase): gene_list_Sp_allProteinCoding.tsv
        #######################################################################################################################
            
            ##########################################################
            ### read in Sp gradient data
            ##########################################################
                    Sp.data.allFrax <- read.csv("output/Sp_allFrax_profileStats_RDI.csv", header = TRUE, stringsAsFactors = FALSE)
                    colnames(Sp.data.allFrax)

            ##########################################################
            ### read in Sp RIC data
            ##########################################################        
                    Sp.data.RIC <- read.csv("data/WT-RIC_allDiff.csv", header = TRUE, stringsAsFactors = FALSE)
                    colnames(Sp.data.RIC)
                    Sp.data.RIC$categories <- NULL
                    RIC.to.RDeeP.comp <- merge(Sp.data.allFrax, Sp.data.RIC[ ,c("ensembl_gene_id", "diff_WTboth_3J_Lys")], by = "ensembl_gene_id")
                    colnames(RIC.to.RDeeP.comp)

                ### visualisation
                ggplot(RIC.to.RDeeP.comp[RIC.to.RDeeP.comp$ED > 0, ], aes(diff_WTboth_3J_Lys, ED))+geom_point(shape = 20)+ 
                  labs(y = "Interactome capture [log2-scale]", x = "RNA dependence index (S. pombe)")+
                  stat_cor(label.x = 1)+
                  theme_bw() + theme(aspect.ratio=1)

        ###################################################################################################
        #### Figure 3B and S3A: scatter plots comparing RDeeP RDI vs RIC enrichment, with GO annotations
        ###################################################################################################
                ### add go term assignments
                RIC.to.RDeeP.comp$categories <- NA
                go.term <- "GO:1990904" ### various
                            ## GO:1990904 ribonucleoprotein complex - Figure 3B
                            ## GO:0003723 RNA binding - Figure S3A

                        ### retrieve go term annotations from Fungi Ensembl and add
                              mart = useMart("fungi_mart", host="https://fungi.ensembl.org", dataset="spombe_eg_gene")
                              gene.list <- getBM(attributes = c('ensembl_gene_id'),
                                                 filters = "go_parent_term", values = go.term,
                                                 mart = mart)
                                RIC.to.RDeeP.comp[RIC.to.RDeeP.comp$ensembl_gene_id %in% gene.list$ensembl_gene_id, "categories"] <- go.term
                                table(RIC.to.RDeeP.comp$categories)
                          
                          
                          myPalette3 <- c( "blue", "red","green","blue", "blue",  "red", "red","red", "light blue", "magenta", 
                                           "#56B4E9", "#F0E442", "#FFCC00", "#FF9900")
                          
                          x.coord2 <- 0
                          y.coord2 <- 0.28 ### intercept of trendline with x = 0

                          
                          ggplot(RIC.to.RDeeP.comp, aes(diff_WTboth_3J_Lys, ED))+
                            labs(x = "Interactome capture [log2-scale]", y = "RDI (S. pombe)")+
                            stat_smooth(method = "lm", formula = y ~ x, geom = "smooth", se = T) + 
                            geom_density_2d(aes(x = diff_WTboth_3J_Lys, y = ED, colour = categories), show.legend = FALSE) + 
                            geom_point(data = RIC.to.RDeeP.comp[is.na(RIC.to.RDeeP.comp$categories), ], aes(x = diff_WTboth_3J_Lys, y = ED), colour = "grey", alpha = 0.2, show.legend = FALSE) + 
                            geom_point(data = RIC.to.RDeeP.comp[!(is.na(RIC.to.RDeeP.comp$categories)), ], aes(x = diff_WTboth_3J_Lys, y = ED, colour = categories), alpha = 0.8) + #, show.legend = FALSE
                            geom_point(data = RIC.to.RDeeP.comp[RIC.to.RDeeP.comp$external_gene_name %in% c("erb1", "ytm1", "ppp1"), ], aes(x = diff_WTboth_3J_Lys, y = ED), colour = "red") + # add PeBoW components
                            stat_cor(label.x = 1) +
                            stat_regline_equation(label.x = 1, label.y = 1.25) +
                            geom_hline(yintercept = y.coord2) +
                            geom_vline(xintercept = x.coord2) +
                            labs(title = go.term)+
                            scale_color_manual(values=myPalette3) +
                            theme_bw() + theme(aspect.ratio=1)
                  
      #####################################################################################################################################   
      ### Figure 3C and S3C: plotting GO term enrichment analysis results for RNA-dependent / RIC-negative // RNA-dependent / RIC-positive
      #####################################################################################################################################
                          
                          #### retrieve protein accessions
                          ### retrieve background proteome: all Sp proteins detected in both RIC and R-DeeP
                              colnames(RIC.to.RDeeP.comp)
                              dummy <- RIC.to.RDeeP.comp[which(!(is.na(RIC.to.RDeeP.comp$ED))  & !(is.na(RIC.to.RDeeP.comp$diff_WTboth_3J_Lys))), "ensembl_gene_id"]
                                length(dummy)
                                  ### 1838 proteins with calculated scores from both methods
                              write.table(dummy, file = "output/gene_list_4B_all.txt", row.names = FALSE, col.names = FALSE, sep = "\t", quote = FALSE)
                          #### retrieve proteins in upper left and lower right quadrant (corresponding to Figure 3B)
                              ### upper left quadrant (3B): RNA-dependent, RIC-negative
                              dummy <- RIC.to.RDeeP.comp[which(RIC.to.RDeeP.comp$ED < y.coord2 & RIC.to.RDeeP.comp$diff_WTboth_3J_Lys > x.coord2), "ensembl_gene_id"]
                              write.table(dummy, file = "output/gene_list_lowerRight_0_0-28.csv", row.names = FALSE, col.names = FALSE, sep = ",")
                              ### lower right quadrant (3B): RNA-independent, RIC-positive
                              dummy <- RIC.to.RDeeP.comp[which(RIC.to.RDeeP.comp$ED > y.coord2 & RIC.to.RDeeP.comp$diff_WTboth_3J_Lys < x.coord2), "ensembl_gene_id"]
                              write.table(dummy, file = "output/gene_list_upperLeft_0_0-28.csv", row.names = FALSE, col.names = FALSE, sep = ",")

                              
                    ###################################################################################################
                    #### visualisation of results of GO term enrichment analysis, downloaded from geneontology.org
                    ###################################################################################################
                              #### assemble data from geneontology.org, retrieved separately for GOBP, GOMF and GOCC
                              #### input files: 
                              #### Figure 3B: 3C_GO_process_upperLeft_vsAll3B_GOsep.csv / 3C_GO_function_upperLeft_vsAll3B_GOsep.csv / 3C_GO_component_upperLeft_vsAll3B_GOsep.csv
                              #### Figure S3C: 3C_GO_process_lowerRight_vsAll3B_GOsep.csv / 3C_GO_function_lowerRight_vsAll3B_GOsep.csv / 3C_GO_component_lowerRight_vsAll3B_GOsep.csv
                               
                              
                              ############################################################################                             
                              ### plot Figure 3C (upper left quadrant of 3B: RNA-dependent, RIC-negative)
                              ############################################################################
                                GO.3C <- read.csv("data/3C_GO_process_upperLeft_vsAll3B_GOsep.csv", header = TRUE, stringsAsFactors = FALSE)
                                GO.3C$annotation <- "process"
                                dummy <- read.csv("data/3C_GO_function_upperLeft_vsAll3B_GOsep.csv", header = TRUE, stringsAsFactors = FALSE)
                                dummy$annotation <- "function"
                                GO.3C <- rbind(GO.3C, dummy)
                                dummy <- read.csv("data/3C_GO_component_upperLeft_vsAll3B_GOsep.csv", header = TRUE, stringsAsFactors = FALSE)
                                dummy$annotation <- "component"
                                GO.3C <- rbind(GO.3C, dummy)
                                #### process input data
                                  GO.3C[GO.3C$upload_direction == "+", "upload_direction"] <- 1
                                  GO.3C[GO.3C$upload_direction == "-", "upload_direction"] <- -1
                                  GO.3C$upload_direction <- as.numeric(GO.3C$upload_direction)
                                  GO.3C[GO.3C$upload_foldEnrichment == " < 0.01", "upload_foldEnrichment"] <- 0.01
                                  GO.3C$upload_foldEnrichment_log2 <- log2(as.numeric(GO.3C$upload_foldEnrichment)) ### < 0.01 replaced by NAs
                                  GO.3C$upload_FDR_log10 <- -log10(GO.3C$upload_FDR) * GO.3C$upload_direction
                                  GO.3C <- GO.3C[order(-GO.3C[ ,"upload_FDR_log10"]), ] 
                                  GO.3C <- GO.3C[order(-GO.3C[ ,"upload_direction"]), ] 

                                      
                                      ### plotting
                                          ### Figure 3C: (upper left quadrant of 3B: RNA-dependent, RIC-negative)
                                           data.key <- c("ribosome ","cytoplasmic translation ",
                                                         "gene expression ",
                                                        "membraneless organelle ", "ribonucleoprotein complex ",
                                                        "mitochondrial membrane ", "respiratory chain complex ",
                                                        "5'-3' RNA polymerase activity ", "transcription by RNA polymerase I ",
                                                        "transcription by RNA polymerase III ","nucleus ", "catalytic activity ",
                                                        "amino acid biosynthetic process ",
                                                        "small molecule metabolic process ")
              
                                            dat <- GO.3C[GO.3C$GO_term %in% data.key, ]
                                            dat$GO_term <- factor(dat$GO_term, levels = rev(data.key))        
                                            
                                            myPalette3 <- c("#D4C5E0", "#F0C59E", "#C3E0DD")
                                            
                                            #### plot bargraph - colour = GO class
                                            ggplot(data = dat) +  
                                              geom_bar(aes(x = 1, y = GO_term, fill = annotation), stat="identity") + 
                                              scale_fill_manual(values=myPalette3) +
                                              theme_bw() + theme(aspect.ratio=(0.5/17*length(data.key)))
                                            
                                            #### plot bargraph - colour = log2FC
                                            ggplot(data = dat) +  
                                              geom_bar(aes(x = -upload_FDR_log10, y = GO_term, fill = upload_foldEnrichment_log2), stat="identity") + 
                                              scale_fill_gradient2(low = "blue",midpoint = 0,mid = "white",high = "red", name = "foldEnrichment", limits = c(-7, 5)) +  #
                                              theme_bw() + theme(aspect.ratio=(0.5/17*length(data.key)))
                                   
                      ####################################################################################                             
                      ### plot Figure S3C (lower right quadrant of 3B: RNA-independent, RIC-positive)
                      ####################################################################################
                                    GO.3C <- read.csv("data/3C_GO_process_lowerRight_vsAll3B_GOsep.csv", header = TRUE, stringsAsFactors = FALSE)
                                    GO.3C$annotation <- "process"
                                    dummy <- read.csv("data/3C_GO_function_lowerRight_vsAll3B_GOsep.csv", header = TRUE, stringsAsFactors = FALSE)
                                    dummy$annotation <- "function"
                                    GO.3C <- rbind(GO.3C, dummy)
                                    dummy <- read.csv("data/3C_GO_component_lowerRight_vsAll3B_GOsep.csv", header = TRUE, stringsAsFactors = FALSE)
                                    dummy$annotation <- "component"
                                    GO.3C <- rbind(GO.3C, dummy)
                                    #### process input data
                                    GO.3C[GO.3C$upload_direction == "+", "upload_direction"] <- 1
                                    GO.3C[GO.3C$upload_direction == "-", "upload_direction"] <- -1
                                    GO.3C$upload_direction <- as.numeric(GO.3C$upload_direction)
                                    GO.3C[GO.3C$upload_foldEnrichment == " < 0.01", "upload_foldEnrichment"] <- 0.01
                                    GO.3C$upload_foldEnrichment_log2 <- log2(as.numeric(GO.3C$upload_foldEnrichment)) ### < 0.01 replaced by NAs
                                    GO.3C$upload_FDR_log10 <- -log10(GO.3C$upload_FDR) * GO.3C$upload_direction
                                    GO.3C <- GO.3C[order(-GO.3C[ ,"upload_FDR_log10"]), ] 
                                    GO.3C <- GO.3C[order(-GO.3C[ ,"upload_direction"]), ]  
                                    ### lower right quadrant (4B): RNA-independent, RIC-positive
                                    data.key <- c("RNA metabolic process ", "RNA binding ",
                                                  "RNA splicing ", "ribonucleoprotein complex ",
                                                  "spliceosomal complex ", "ribonucleoprotein granule ",
                                                  "nucleus ", "nuclear RNA surveillance ",
                                                  "catalytic activity, acting on RNA ", 
                                                  "RNA helicase activity ", "cytoplasmic stress granule ",
                                                  "telomerase holoenzyme complex ", "Lsm1-7-Pat1 complex ",
                                                  "RNA 3'-end processing ", "regulation of RNA stability ",
                                                  "RNA cap binding complex ", "protein folding ",
                                                  "cytosolic ribosome ",
                                                  "membrane protein complex ", "amino acid metabolic process ",
                                                  "organic acid metabolic process ",
                                                  "cytoplasm ", "small molecule metabolic process ")

                                    
                                    dat <- GO.3C[GO.3C$GO_term %in% data.key, ]
                                    dat$GO_term <- factor(dat$GO_term, levels = rev(data.key))        
                                    
                                    myPalette3 <- c("#D4C5E0", "#F0C59E", "#C3E0DD")
                                    
                                    #### plot bargraph - colour = GO class
                                    ggplot(data = dat) +  
                                      geom_bar(aes(x = 1, y = GO_term, fill = annotation), stat="identity") + 
                                      scale_fill_manual(values=myPalette3) +
                                      theme_bw() + theme(aspect.ratio=(0.5/17*length(data.key)))
                                    
                                    #### plot bargraph - colour = log2FC
                                    ggplot(data = dat) +  
                                      geom_bar(aes(x = -upload_FDR_log10, y = GO_term, fill = upload_foldEnrichment_log2), stat="identity") + 
                                      scale_fill_gradient2(low = "blue",midpoint = 0,mid = "white",high = "red", name = "foldEnrichment", limits = c(-7, 5)) +  #
                                      
                                      theme_bw() + theme(aspect.ratio=(0.5/17*length(data.key)))
                                    
                                    rm(Go.3C, data.key, dummy, x.coord2, y.coord2)
                          
          ##############################################################            
          #### Figure 3A: upset plot method comparison
          ##############################################################
                      ### read in gene_list from PomBase
                          ### all protein-coding
                          gene.list <- as.data.frame(read.table("data/gene_list_Sp_allProteinCoding.tsv", sep="\t", header=TRUE))

                      myGeneSets <- list(
                        all = gene.list$Systematic.ID,
                        RDeeP = Sp.data.allFrax$ensembl_gene_id,
                        RIC = Sp.data.RIC$ensembl_gene_id
                      )
                      upset(fromList(myGeneSets), order.by = "freq")
                      rm(myGeneSets, genelist)

          #######################################################################        
          ### Figure S3B: violin plots & statistical signficance / predictive value
          #######################################################################            
                      ### add go term assignments
                              RIC.to.RDeeP.comp$categories <- NA
                              go.term <- "GO:1990904" ### various
                                      ## GO:1990904 ribonucleoprotein complex - Figure S3B right
                                      ## GO:0003723 RNA binding - Figure S3B left
                      
                      ### retrieve go term annotations from Fungi Ensembl and add
                      mart = useMart("fungi_mart", host="https://fungi.ensembl.org", dataset="spombe_eg_gene")
                      gene.list <- getBM(attributes = c('ensembl_gene_id'),
                                         filters = "go_parent_term", values = go.term,
                                         mart = mart)
                      RIC.to.RDeeP.comp[RIC.to.RDeeP.comp$ensembl_gene_id %in% gene.list$ensembl_gene_id, "categories"] <- go.term
                      table(RIC.to.RDeeP.comp$categories)
                      
                          ### R-DeeP (not included) - duplicated from S1L (but dataset reduced) 
                          ggplot(RIC.to.RDeeP.comp) +
                            geom_jitter(aes(x = categories, y = ED), alpha = 0.2, colour = "grey", size = 1) +
                            geom_violin(aes(x = categories, y = ED)) +
                            labs(title = go.term)+ ylim(0, 2) + 
                            theme_bw() + theme(aspect.ratio=2)
                  
                          ### RIC (Figure S3B)
                          ggplot(RIC.to.RDeeP.comp) +
                            geom_jitter(aes(x = categories, y = diff_WTboth_3J_Lys), alpha = 0.2, colour = "grey", size = 1) +
                            geom_violin(aes(x = categories, y = diff_WTboth_3J_Lys)) +
                            labs(title = go.term)+ ylim(-15, 18) + 
                            theme_bw() + theme(aspect.ratio=2)
                  
                      ### calculating exact p-values - Wilcoxon rank sum test with continuity correction
                          ### R-DeeP (not included)
                          dummy1 <- RIC.to.RDeeP.comp[which(RIC.to.RDeeP.comp$categories == go.term), "ED"]
                          dummy2 <- RIC.to.RDeeP.comp[which(is.na(RIC.to.RDeeP.comp$categories)), "ED"]
                          results.test <- wilcox.test(dummy1, y = dummy2)
                          results.test$p.value ### ## 7.774178e-29 (RNP) R-DeeP
                          results.test$p.value ### 1.304817e-22 (RBP) R-DeeP
                          
                          ### RIC (figure S3B)
                          dummy1 <- RIC.to.RDeeP.comp[which(RIC.to.RDeeP.comp$categories == go.term), "diff_WTboth_3J_Lys"]
                          dummy2 <- RIC.to.RDeeP.comp[which(is.na(RIC.to.RDeeP.comp$categories)), "diff_WTboth_3J_Lys"]
                          results.test <- wilcox.test(dummy1, y = dummy2)
                          results.test$p.value ### 5.35547e-104 (RBP) RIC
                          results.test$p.value ### 1.271375e-68 (RNP) RIC
                          
                          rm(dummy1, dummy2, results.test, mart, gene.list, go.term, myPalette3)
                          rm(RIC.to.RDeeP.comp)
                        

                        

                        