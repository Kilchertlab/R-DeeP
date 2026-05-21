library(viridis) ## color scales
library(ggplot2)
library(reshape2) ##  rearrange ("melt") correlation matrix for plotting
library(biomaRt)
library(tidyverse)
library(colorspace) ## scale_fill_continuous_diverging

################################################################################################################
### basic heatmaps for complexes
### Figures
###  from RDeeP_profileStats_RDI.R: Sp_allFrax_profileStats_RDI.csv / Sc_allFrax_profileStats_RDI.csv / Hs_allFrax_profileStats_RDI.csv
################################################################################################################

### import datasets
Sp.data.allFrax <- read.csv("output/Sp_allFrax_profileStats_RDI.csv", header = TRUE, stringsAsFactors = FALSE)
Sc.data.allFrax <- read.csv("output/Sc_allFrax_profileStats_RDI.csv", header = TRUE, stringsAsFactors = FALSE)


###################################################
###### S. pombe ###################################
###################################################

      ###############################################################################
      ### data retrieval for functional gene analysis with g:profiler
      ### export ranked order lists for individual fractions; analogous for Sc
      ###############################################################################
      
                    #### ctrl - example for fraction 9
                    dat <- Sp.data.allFrax %>% arrange(-F9_ctrl_meanNorm) 
                    dat <- dat[dat$F9_ctrl_meanNorm > 0, c("ensembl_gene_id", "F9_ctrl_meanNorm")]
                    write.csv(dat, file = "output/Sp_F9_ranked_ctrl_meanNorm.csv", row.names = FALSE)
                    
                    #### RNase-treated - example for fraction 16
                    dat <- Sp.data.allFrax %>% arrange(-F16_RNase_meanNorm) 
                    dat <- dat[dat$F16_RNase_meanNorm > 0, c("ensembl_gene_id", "F16_RNase_meanNorm")]
                    write.csv(dat, file = "output/Sp_F16_ranked_RNase_meanNorm.csv", row.names = FALSE)
                    
                    #### ranked order all ED > 
                    dat <- Sp.data.allFrax %>% arrange(-ED) 
                    dat <- dat[dat$ED > 0.298, c("ensembl_gene_id", "ED")]
                    write.csv(dat, file = "output/Sp_ED_ranked_e0-298.csv", row.names = FALSE)
                    
                ## run ordered query with output file on g:Profiler @ https://biit.cs.ut.ee/gprofiler/gost
                    #### stable
                      # fraction 5: box C/D RNP complex GO:0170049;  PeBoW complex GO:0070545; 
                      # fraction 6: large ribosomal subunit
                      # fraction 8:  Prp19 complex (GO:0000974)
                      # fraction 11: RNA polymerase III complex GO:0005666
                      # fraction 12  GO:0005839 proteasome core complex
                      # fraction 15: Ski complex GO:0055087; ribonuclease P complex GO:0030677; mediator complex GO:0016592; proteasome regulatory particle, base subcomplex (GO:0008540) 
                      # fraction 16: exosome (RNase complex) GO:0000178
                      # fraction 17: signal recognition particle GO:0048500; 
                      # fraction 18: Cdc73/Paf1 complex GO:0016593; chaperonin-containing T-complex (GO:0005832) 
                    #### RNA-repelled
                      # GO:0033588 elongator
                      # GO:0000445 THO complex, part of transcription export complex
                      # GO:0017101 aminoacyl-tRNA synthetase multienzyme complex
                      # GO:0005850 eukaryotic translation initiation factor 2 complex
                    #### high RDI not RNA-related
                      # GO:0031391 Elg1 RFC-like complex
                      # GO:0031389 Red17 RFC-like complex
                      # GO:0005663 DNA replication factor C complex
                      # GO:0031390 Ctf18 RFC-like complex
                      # GO:0030894 replisome
                      # GO:0000786 nucleosome
        

########################################################################################################## 
##### Sp - basic heatmaps for complexes 
##########################################################################################################

      ### read in RDeeP data with meanNorm and derivatives for Sp      
      gene.data.test <- read.csv("output/Sp_allFrax_profileStats_RDI.csv", header = TRUE, stringsAsFactors = FALSE)
      gene.data.test$categories <- NA 

          go.term <- "GO:0008540" # e.g., proteasome regulatory particle, base subcomplex
          
          #### retrieve annotations from biomart based on GO term
              mart = useMart("fungi_mart", host="https://fungi.ensembl.org", dataset="spombe_eg_gene")
              gene.list <- getBM(attributes = c("ensembl_gene_id"),
                                 filters = "go_parent_term", values = go.term,
                                 mart = mart)
              gene.data.test[gene.data.test$ensembl_gene_id %in% gene.list$ensembl_gene_id, "categories"] <- go.term
              table(gene.data.test$categories)

              ### drop all other   
              gene.data.test <- gene.data.test[!(is.na(gene.data.test$categories)), ]
              scale.factor <- length(gene.data.test$ensembl_gene_id)

                    ### annotation RNA binding as extra label (Figure 5A)
                    mart = useMart("fungi_mart", host="https://fungi.ensembl.org", dataset="spombe_eg_gene")
                    gene.list <- getBM(attributes = c('ensembl_gene_id'),
                                       filters = "go_parent_term", values = "GO:0003723",
                                       mart = mart)
                    gene.data.test$RBP <- FALSE
                    gene.data.test[gene.data.test$ensembl_gene_id %in% gene.list$ensembl_gene_id, "RBP"] <- TRUE
                    table(gene.data.test$RBP)

                    ### sorting on signal in fraction of interest
                    gene.data.test <- gene.data.test %>% arrange(F13_ctrl_meanNorm)
                    gene.data.test$order <- 1:nrow(gene.data.test)

          ### select range for plotting:
          ### choose sample ID (set of coordinates)
              ### ctrl gradient
              col.coord.diff <- c(1, seq(from = 252, by = 4, length.out = 25), which(colnames(gene.data.test) %in% c("order", "categories", "external_gene_name")))  ### meanNorm ctrl + categories + order + external_gene_name
                sample.ID <- "ctrl"
              ### +RNase gradient
              col.coord.diff <- c(1, seq(from = 253, by = 4, length.out = 25), which(colnames(gene.data.test) %in% c("order", "categories", "external_gene_name")))  ### meanNorm RNase + categories + order  + external_gene_name
                sample.ID <- "+RNase"
              ### delta (difference)
              col.coord.diff <- c(1, seq(from = 352, by = 1, length.out = 25), which(colnames(gene.data.test) %in% c("order", "categories", "external_gene_name")))  ### diff + categories + order  + external_gene_name
                sample.ID <- "diff"
      
          ### pivot longer
          gene.data.test.melted <- melt(gene.data.test[ , c(col.coord.diff)], id.vars = c("order", "ensembl_gene_id", "categories", "external_gene_name"))
    
              ### plot heatmap - adjust colour scales (inferno for fraction data, Blue-Red for difference)
              ggplot(gene.data.test.melted, aes(-order, variable)) + geom_tile(aes(fill = value)) + 
                scale_fill_viridis(option = "inferno", direction = -1, na.value = "white", limits = c(0,1)) + ### for fraction data
                #scale_fill_continuous_diverging(palette = "Blue-Red", limits = c(-0.6,0.6)) + ### for diff data
                xlab(label=paste(go.term, sample.ID, sep=" ")) + 
                ylab(label="S. pombe") +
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
                #geom_text(data = gene.data.test.melted[1:(nrow(gene.data.test.melted)/25), ], aes(x = -12, y = -order, label = paste(ensembl_gene_id, " ", external_gene_name)), hjust = 0) + coord_cartesian(clip = 'off') + ### adds gene labels
                theme(aspect.ratio = 100 / scale.factor)
              rm(gene.data.test, gene.data.test.melted, col.coord.diff, sample.ID, mart, scale.factor, gene.list, go.term)


########################################################################################################## 
##### Sc - basic heatmaps for complexes 
##########################################################################################################
               
        ### read in RDeeP data with meanNorm and derivatives for Sc      
          gene.data.test <- read.csv("output/Sc_allFrax_profileStats_RDI.csv", header = TRUE, stringsAsFactors = FALSE)
          gene.data.test$categories <- NA 
              
              go.term <- "GO:0008540" # e.g., proteasome regulatory particle, base subcomplex
              
              #### retrieve annotations from biomart based on GO term
                mart = useMart("fungi_mart", host="https://fungi.ensembl.org", dataset="scerevisiae_eg_gene")
                gene.list <- getBM(attributes = c('ensembl_gene_id'),
                                   filters = "go_parent_term", values = go.term,
                                   mart = mart)
                gene.data.test[gene.data.test$ensembl_gene_id %in% gene.list$ensembl_gene_id, "categories"] <- go.term
                table(gene.data.test$categories)
                
                ### drop all other   
                gene.data.test <- gene.data.test[!(is.na(gene.data.test$categories)), ]
                scale.factor <- length(gene.data.test$ensembl_gene_id)
                

                              ### annotation RNA binding as extra label (Figure 5A)
                              gene.list <- getBM(attributes = c('uniprotswissprot'),
                                                 filters = "go_parent_term", values = "GO:0003723",
                                                 mart = mart)
                              gene.data.test$RBP <- FALSE
                              gene.data.test[gene.data.test$uniprotswissprot %in% gene.list$uniprotswissprot, "RBP"] <- TRUE
                              table(gene.data.test$RBP)
                              
                ### sorting on signal in fraction of interest
                gene.data.test <- gene.data.test %>% arrange(F11_ctrl_meanNorm)
                gene.data.test$order <- 1:nrow(gene.data.test)

                ### select range for plotting
                ### choose sample ID (set of coordinates)
                        ### ctrl gradient
                        col.coord.diff <- c(381, seq(from = 252, by = 4, length.out = 25), which(colnames(gene.data.test) %in% c("order", "categories", "external_gene_name")))  ### meanNorm ctrl + categories + order + external_gene_name
                            sample.ID <- "ctrl"
                        ### +RNase gradient
                          col.coord.diff <- c(381, seq(from = 253, by = 4, length.out = 25), which(colnames(gene.data.test) %in% c("order", "categories", "external_gene_name")))  ### meanNorm RNase + categories + order  + external_gene_name
                            sample.ID <- "+RNase"
                        ### delta (difference)
                          col.coord.diff <- c(381, seq(from = 352, by = 1, length.out = 25), which(colnames(gene.data.test) %in% c("order", "categories", "external_gene_name")))  ### diff + categories + order  + external_gene_name
                            sample.ID <- "diff"
                        #colnames(gene.data.test[c(col.coord.diff)]) 

                      #### pivot longer      
                      gene.data.test.melted <- melt(gene.data.test[ , c(col.coord.diff)], id.vars = c("order", "ensembl_gene_id", "categories", "external_gene_name"))
                      
                ### plot heatmap - adjust colour scales (inferno for fraction data, Blue-Red for difference)
                ggplot(gene.data.test.melted, aes(-order, variable)) + geom_tile(aes(fill = value)) + 
                  scale_fill_viridis(option = "inferno", direction = -1, na.value = "white", limits = c(0,1)) + ### for fraction data
                  #scale_fill_continuous_diverging(palette = "Blue-Red", limits = c(-0.6,0.6)) + ### for diff data
                  xlab(label=paste(go.term, sample.ID, sep=" ")) + 
                  ylab(label="S. cerevisiae") +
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
                  #geom_text(data = gene.data.test.melted[1:(nrow(gene.data.test.melted)/25), ], aes(x = 00, y = order, label = paste(external_gene_name)), hjust = 0) + coord_cartesian(clip = 'off') + ### adds gene labels
                  theme(aspect.ratio = 100 / scale.factor)
                
                rm(gene.data.test, gene.data.test.melted, col.coord.diff, sample.ID, mart, scale.factor, gene.list, go.term)
                
                

  ##############################################################
  ##### simple RDI plots by organism / by complex    
  ################################################################
          
                ### import datasets
                Sp.data.allFrax <- read.csv("output/Sp_allFrax_profileStats_RDI.csv", header = TRUE, stringsAsFactors = FALSE)
                Sc.data.allFrax <- read.csv("output/Sc_allFrax_profileStats_RDI.csv", header = TRUE, stringsAsFactors = FALSE)
                Hs.data.allFrax <- read.csv("output/Hs_allFrax_profileStats_RDI.csv", header = TRUE, stringsAsFactors = FALSE) 
                
                ###################################
                #### Figure 2C - RDIs for PeBow
                ###################################
                
                      ### create reduced table with ED data for all three organisms
                        gene.list <- c("PESC_HUMAN", "BOP1_HUMAN", "WDR12_HUMAN")
                        dummy <- Hs.data.allFrax[Hs.data.allFrax$name %in% gene.list, c("name", "ED")]
                        dummy$organism <- "Hs"
                        names(dummy) <- c("external_gene_name", "ED", "organism")
                        dat <- dummy
                        gene.list <- c("erb1", "ppp1", "SPAC890.04c")
                        dummy <- Sp.data.allFrax[Sp.data.allFrax$external_gene_name %in% gene.list, c("external_gene_name", "ED")]
                        dummy$organism <- "Sp"
                        dat <- rbind(dat, dummy)
                        gene.list <- c("ERB1", "NOP7", "YTM1")
                        dummy <- Sc.data.allFrax[Sc.data.allFrax$external_gene_name %in% gene.list, c("external_gene_name", "ED")]
                        dummy$organism <- "Sc"
                        dat <- rbind(dat, dummy)
                        dat$organism <- factor(dat$organism, levels <- c("Sc", "Sp", "Hs"))
                        
                                ### harvest median ED values
                                dummy <- as.data.frame(matrix(c(c("Hs", "Sc", "Sp"),
                                             c(median(Hs.data.allFrax$ED, na.rm = TRUE), median(Sc.data.allFrax$ED, na.rm = TRUE), median(Sp.data.allFrax$ED, na.rm = TRUE))), 
                                              nrow = 3), stringsAsFactors = FALSE)
                                names(dummy) <- c("organism", "median")
                                dummy$median <- as.numeric(dummy$median)
                                
                    #############
                    ggplot(dat) +
                      geom_point(aes(y = organism, x = ED), size = 4, colour = "blue") +
                      geom_point(data = dummy, aes(y = organism, x = median), size = 4, shape = 5) +
                      xlim(c(0,1)) +
                      theme_bw() + theme(aspect.ratio=1) 
                    

                #############################################
                #### Figure 3E - RDIs for Sc RNAP complexes
                ##############################################
                    
                    #################### Sc ################   
                                              ### IDs retrieved via biomart - loop through GO terms
                                                  go.term <- "GO:0001054" ##  RNA polymerase I activity
                                                  go.term <- "GO:0001055" ##  RNA polymerase II activity
                                                  go.term <- "GO:0001056" ##  RNA polymerase III activity
                                                  
                                                   
                                                  mart = useMart("fungi_mart", host="https://fungi.ensembl.org", dataset="scerevisiae_eg_gene")
                                                  gene.list <- getBM(attributes = c('uniprotswissprot','ensembl_gene_id', "external_gene_name", 'description'),
                                                                          filters = "go", values = go.term,
                                                                          mart = mart)
                                                      
                                                                  PolI.IDs.Sc <- gene.list$uniprotswissprot  # "GO:0001054"
                                                                  PolII.IDs.Sc <- gene.list$uniprotswissprot #"GO:0001055"
                                                                  PolIII.IDs.Sc <- gene.list$uniprotswissprot #"GO:0001056"
                                                                  ### identify shared subunits
                                                                  allPol.shared.Sc <- intersect(intersect(PolI.IDs.Sc, PolII.IDs.Sc), PolIII.IDs.Sc)
                                                                  IandIII.shared.Sc <- intersect(PolI.IDs.Sc, PolIII.IDs.Sc)[!(intersect(PolI.IDs.Sc, PolIII.IDs.Sc) %in% allPol.shared.Sc)]
                                    
                                          ###### assign to data table      
                                                gene.data.test <- Sc.data.allFrax
                                                gene.data.test$categories <- NA 
                                                gene.data.test[gene.data.test$uniprotswissprot %in% PolI.IDs.Sc, "categories"] <- "RNAP I"
                                                gene.data.test[gene.data.test$uniprotswissprot %in% PolII.IDs.Sc, "categories"] <- "RNAP II"
                                                gene.data.test[gene.data.test$uniprotswissprot %in% PolIII.IDs.Sc, "categories"] <- "RNAP III"
                                                gene.data.test[gene.data.test$uniprotswissprot %in% allPol.shared.Sc, "categories"] <- "shared" # "I, II & III shared"
                                                gene.data.test[gene.data.test$uniprotswissprot %in% IandIII.shared.Sc, "categories"] <- "shared" # "I & III shared"
                                                table(gene.data.test$categories)
                    
                                ### create reduced table with RDI data for all three organisms
                                dummy <- gene.data.test[!(is.na(gene.data.test$categories)), c("ED", "categories")]
                                dummy$organism <- "Sc"
                                dat <- dummy
                    
                    #################### Sp ################    
                                              
                                         ### IDs retrieved via biomart - loop through GO terms
                                              go.term <- "GO:0001054" ##  RNA polymerase I activity #
                                              go.term <- "GO:0001055" ##  RNA polymerase II activity
                                              go.term <- "GO:0001056" ##  RNA polymerase III activity

                                              mart = useMart("fungi_mart", host="https://fungi.ensembl.org", dataset="spombe_eg_gene")
                                              gene.list <- getBM(attributes = c("ensembl_gene_id"),
                                                                 filters = "go_parent_term", values = go.term,
                                                                 #filters = "go", values = go.term,
                                                                 mart = mart)
                      
                                                      PolI.IDs.Sp <- gene.list$ensembl_gene_id  # "GO:0001054"
                                                      PolII.IDs.Sp <- gene.list$ensembl_gene_id #"GO:0001055"
                                                      PolIII.IDs.Sp <- gene.list$ensembl_gene_id #"GO:0001056"
                                                      ### identify shared subunits
                                                      allPol.shared.Sp <- intersect(intersect(PolI.IDs.Sp, PolII.IDs.Sp), PolIII.IDs.Sp)
                                                      IandIII.shared.Sp <- intersect(PolI.IDs.Sp, PolIII.IDs.Sp)[!(intersect(PolI.IDs.Sp, PolIII.IDs.Sp) %in% allPol.shared.Sp)]
                                              
                                      ###### assign to data table      
                                          gene.data.test <- Sp.data.allFrax
                                          gene.data.test$categories <- NA 
                                          gene.data.test[gene.data.test$ensembl_gene_id %in% PolI.IDs.Sp, "categories"] <- "RNAP I"
                                          gene.data.test[gene.data.test$ensembl_gene_id %in% PolII.IDs.Sp, "categories"] <- "RNAP II"
                                          gene.data.test[gene.data.test$ensembl_gene_id %in% PolIII.IDs.Sp, "categories"] <- "RNAP III"
                                          gene.data.test[gene.data.test$ensembl_gene_id %in% allPol.shared.Sp, "categories"] <- "shared" # "I, II & III shared"
                                          gene.data.test[gene.data.test$ensembl_gene_id %in% IandIII.shared.Sp, "categories"] <-  "shared" #"I & III shared"
                                          table(gene.data.test$categories)
                                          
                                      ### add data to reduced table
                                      dummy <- gene.data.test[!(is.na(gene.data.test$categories)), c("ED", "categories")]
                                      dummy$organism <- "Sp"
                                      dat <- rbind(dat, dummy)

                    
                      ################# human ##############################
                                
                                      ### IDs retrieved via biomart - loop through GO terms
                                            go.term <-  "GO:0005736" ## RNA polymerase I complex
                                            go.term <-  "GO:0005665" ## RNA polymerase II, core complex 
                                            go.term <-  "GO:0005666" ## RNA polymerase III complex 
                                
                                          
                                          ensembl = useMart("ENSEMBL_MART_ENSEMBL", dataset="hsapiens_gene_ensembl") #, host = "https://dec2021.archive.ensembl.org/")
                                          gene.list <- getBM(attributes = c('uniprotswissprot'),
                                                         filters = "go_parent_term", values = go.term,
                                                         mart = ensembl)
                                          
                                          PolI.IDs.Hs <- gene.list$uniprotswissprot 
                                          PolII.IDs.Hs <- gene.list$uniprotswissprot 
                                          PolIII.IDs.Hs <- gene.list$uniprotswissprot
                                          ### identify shared subunits
                                          allPol.shared.Hs <- intersect(intersect(PolI.IDs.Hs, PolII.IDs.Hs), PolIII.IDs.Hs)
                                          IandIII.shared.Hs <- intersect(PolI.IDs.Hs, PolIII.IDs.Hs)[!(intersect(PolI.IDs.Hs, PolIII.IDs.Hs) %in% allPol.shared.Hs)]
                                
                                ###### assign to data table      
                                    gene.data.test <- Hs.data.allFrax
                                    gene.data.test$categories <- NA 
                                    gene.data.test[gene.data.test$accession %in% PolI.IDs.Hs, "categories"] <- "RNAP I"
                                    gene.data.test[gene.data.test$accession %in% PolII.IDs.Hs, "categories"] <- "RNAP II"
                                    gene.data.test[gene.data.test$accession %in% PolIII.IDs.Hs, "categories"] <- "RNAP III"
                                    gene.data.test[gene.data.test$accession %in% allPol.shared.Hs, "categories"] <- "shared" # "I, II & III shared"
                                    gene.data.test[gene.data.test$accession %in% IandIII.shared.Hs, "categories"] <- "shared"  # "I & III shared"
                                    table(gene.data.test$categories)
                                
                                ### add data to reduced table
                                dummy <- gene.data.test[!(is.na(gene.data.test$categories)), c("ED", "categories")]
                                dummy$organism <- "Hs"
                                dat <- rbind(dat, dummy)

                                
                                dat$categories  <- factor(dat$categories, levels <- rev(c("RNAP I", "RNAP II", "RNAP III","shared")))  # "I & III shared", "I, II & III shared")))
                                
                                      ########
                                      ggplot(dat) +
                                        geom_point(aes(y = categories, x = ED, colour = organism), size = 4, alpha = 0.5, position=position_dodge(width = 0.5)) +
                                        xlim(c(0,1)) + 
                                        theme_bw() + theme(aspect.ratio=1) 
                                      
                                      ggplot(dat) +
                                        geom_point(aes(y = organism, x = ED, colour = categories), size = 5, alpha = 0.5, position=position_dodge(width = 0.5)) +
                                        xlim(c(0,1)) + 
                                        theme_bw() + theme(aspect.ratio=1) 
                                      
            
                              dat$categories  <- factor(dat$categories, levels <- c("RNAP I", "RNAP II", "RNAP III","shared"))  # "I & III shared", "I, II & III shared")))
                                      
                                      ggplot(dat) +
                                        geom_point(aes(colour = organism, x = ED, y = organism), size = 4, alpha = 0.5, position=position_jitterdodge(dodge.width = 0.5, jitter.width = 0.1)) +
                                        xlim(c(0,1)) + facet_wrap(~categories) +
                                        theme_bw() + theme(aspect.ratio=0.5) 
                                      
                                 rm(PolIII.IDs.Hs, PolII.IDs.Hs, PolI.IDs.Hs, PolIII.IDs.Sp, PolII.IDs.Sp, PolI.IDs.Sp, PolIII.IDs.Sc, PolII.IDs.Sc, PolI.IDs.Sc)
                                 rm(allPol.shared.Hs, allPol.shared.Sp, allPol.shared.Sc, IandIII.shared.Hs, IandIII.shared.Sp, IandIII.shared.Sc)
                          
                          
                      ####################################################################################################                                         
                      #### Figure 6A - simple RDI plots for RFC-like complex / nucleosome for all three organisms
                      ####################################################################################################
                          
                        ### create reduced table with ED data for all three organisms
                          go.term <-  "GO:0031390" #RFC
                          go.term <-  "GO:0000786"# nucleosome (GO:0000786) 
                          
                          ensembl = useMart("ENSEMBL_MART_ENSEMBL", dataset="hsapiens_gene_ensembl") #, host = "https://dec2021.archive.ensembl.org/")
                          gene.list <- getBM(attributes = c('uniprotswissprot'),
                                             filters = "go_parent_term", values = go.term,
                                             mart = ensembl)
                          dummy <- Hs.data.allFrax[Hs.data.allFrax$accession %in% gene.list$uniprotswissprot, c("name", "ED")]
                          dummy$organism <- "Hs"
                          names(dummy) <- c("external_gene_name", "ED", "organism")
                          dat <- dummy
                          
                          mart = useMart("fungi_mart", host="https://fungi.ensembl.org", dataset="spombe_eg_gene")
                          gene.list <- getBM(attributes = c("ensembl_gene_id"),
                                             filters = "go_parent_term", values = go.term,
                                             mart = mart)
                          dummy <- Sp.data.allFrax[Sp.data.allFrax$ensembl_gene_id %in% gene.list$ensembl_gene_id, c("external_gene_name", "ED")]
                          dummy$organism <- "Sp"
                          dat <- rbind(dat, dummy)
                          
                          mart = useMart("fungi_mart", host="https://fungi.ensembl.org", dataset="scerevisiae_eg_gene")
                          gene.list <- getBM(attributes = c('uniprotswissprot','ensembl_gene_id', "external_gene_name", 'description'),
                                             filters = "go_parent_term", values = go.term,
                                             mart = mart)
                          dummy <- Sc.data.allFrax[Sc.data.allFrax$external_gene_name %in% gene.list$external_gene_name, c("external_gene_name", "ED")]
                          dummy$organism <- "Sc"
                          dat <- rbind(dat, dummy)
                          dat$organism <- factor(dat$organism, levels <- c("Sc", "Sp", "Hs"))
                          
                                  ### for nucleosome data, filter out non-histone proteins to only keep histones
                                          dat <- dat %>%
                                            filter(grepl("^[hH]", external_gene_name))
                          
                          ### harvest median ED values
                          dummy <- as.data.frame(matrix(c(c("Hs", "Sc", "Sp"),
                                                          c(median(Hs.data.allFrax$ED, na.rm = TRUE), median(Sc.data.allFrax$ED, na.rm = TRUE), median(Sp.data.allFrax$ED, na.rm = TRUE))), 
                                                        nrow = 3), stringsAsFactors = FALSE)
                          names(dummy) <- c("organism", "median")
                          dummy$median <- as.numeric(dummy$median)
                          
                          
                          ggplot(dat) +
                            geom_point(aes(y = organism, x = ED), size = 4, colour = "blue") +
                            geom_point(data = dummy, aes(y = organism, x = median), size = 4, shape = 5) +
                            xlim(c(0,1)) + xlab(label=go.term) +
                            theme_bw() + theme(aspect.ratio=1) 
                          
                          rm(dummy, dat, ensembl, mart, gene.list, go.term)
                          
                          

                          
                          


                    
                    
                

                
