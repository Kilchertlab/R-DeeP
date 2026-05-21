if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("biomaRt")

library(viridis) ## color scales
library(ggplot2)
library(reshape2) ##  rearrange ("melt") correlation matrix for plotting
library(biomaRt)
library(tidyverse)
library("gridExtra") ### arrange plots in grid

############################################################################################
### retrieve orthologous protein pairs S. pombe / S. cerevisiae; plot comparisons
############################################################################################

#######################################################################################################################
#### input files:
#### from RDeeP_profileStats_RDI.R: Sp_allFrax_profileStats_RDI.csv / Sc_allFrax_profileStats_RDI.csv
#### annotation files (from PomBase): gene_list_GO0005761.tsv - mRPs
#### GO enrichment analysis (from geneontology.org): 2B_GO_process_0298_0163_complete_vsAll2A_GOsep.csv / 2B_GO_function_0298_0163_complete_vsAll2A_GOsep.csv / 2B_GO_component_0298_0163_complete_vsAll2A_GOsep.csv
#######################################################################################################################

      ##########################################################
      ### read in Sp data; drop irrelevant columns
      ##########################################################
        Sp.diffs <- read.csv("output/Sp_allFrax_profileStats_RDI.csv", header = TRUE, stringsAsFactors = FALSE)
        colnames(Sp.diffs)
        Sp.diffs <- Sp.diffs[ ,c(1,352:382)]
        colnames(Sp.diffs) <- paste("Sp_", colnames(Sp.diffs), sep = "")
        
      ##########################################################
      ### read in Sc data; drop irrelevant columns
      ##########################################################
        Sc.diffs <- read.csv("output/Sc_allFrax_profileStats_RDI.csv", header = TRUE, stringsAsFactors = FALSE)
        colnames(Sc.diffs)
        Sc.diffs <- Sc.diffs[ ,c(1, 352:379, 381, 382)]
        colnames(Sc.diffs) <- paste("Sc_", colnames(Sc.diffs), sep = "")
               
                  ##############################################################  
                  # retrieve Sc homolog gene identifiers and add to Sp data
                  ##############################################################
                          mart = useMart("fungi_mart", host="https://fungi.ensembl.org", dataset="spombe_eg_gene")
                          gene.list <- getBM(attributes = c('ensembl_gene_id', 'scerevisiae_eg_homolog_ensembl_gene', 'scerevisiae_eg_homolog_orthology_confidence'), #filters = "go_parent_term", 
                                             mart = mart)
                      
                  Sc.Sp.homology <- merge(Sp.diffs, gene.list, by.x = "Sp_ensembl_gene_id", 
                                          by.y = "ensembl_gene_id", all.x = FALSE, all.y = FALSE)

            ####################################################################################################
            # Join Sp and Sc data based on retrieved homologous protein pairs
            ####################################################################################################
                  Sc.Sp.homology <- merge(Sc.Sp.homology, Sc.diffs, by.x = "scerevisiae_eg_homolog_ensembl_gene", 
                                       by.y = "Sc_ensembl_gene_id", all.x = TRUE, all.y = TRUE)

                
              ### derive counts and percentages
                  colnames(Sc.Sp.homology)
                  length(unique(Sc.Sp.homology[which(!(is.na(Sc.Sp.homology$scerevisiae_eg_homolog_ensembl_gene)) & !(is.na(Sc.Sp.homology$Sp_ED)), arr.ind = TRUE), "Sp_ensembl_gene_id"]))
                  ### 1978 Sp proteins have at least one homolog and a pombe score
                  length(unique(Sc.Sp.homology[which(!(is.na(Sc.Sp.homology$scerevisiae_eg_homolog_ensembl_gene)) & !(is.na(Sc.Sp.homology$Sc_ED)), arr.ind = TRUE), "Sp_ensembl_gene_id"]))
                  ### 1181 Sp proteins have at least one homolog with a cerevisiae score
                  length(unique(Sc.Sp.homology[which(!(is.na(Sc.Sp.homology$Sc_ED)) & !(is.na(Sc.Sp.homology$Sp_ED)), arr.ind = TRUE), "Sp_ensembl_gene_id"]))
                  ### 1175 Sp proteins have at least one homolog with both a pombe and a cerevisiae score
                  rm(Sp.diffs, Sc.diffs)
                  
 #######################################################################################
 ##### scatter plots comparing RDI / offsets for Sp & Sc, with annotations  
 #######################################################################################                  
            
              ###################################################
              ### read in gene.list from PomBase based on annotations
              ###################################################
                  ### mitoRPs - Figure S4A
                  Sc.Sp.homology$categories <- NA
                  gene.list <- as.data.frame(read.table("data/gene_list_GO0005761.tsv", sep="\t", header=TRUE))
                  colnames(gene.list) <- "ensembl_gene_id"
                  Sc.Sp.homology[Sc.Sp.homology$Sp_ensembl_gene_id %in% gene.list$ensembl_gene_id, "categories"] <- "mito"
                  table(Sc.Sp.homology$categories)

              ####################################################################
              ### retrieve functional annotations from biomart for plotting
              ####################################################################
                  
                  Sc.Sp.homology$categories <- NA
                  go.term <- "GO:1990904" ### various
                                    #### Figure 2A
                                    ## "GO:1990904" ribonucleoprotein complex
                                    #### Figure S2A
                                    ## "GO:0003723" RNA binding
                                    #### Figure S2B
                                    ## GO:0019843 rRNA binding
                                    ## GO:0003729 mRNA binding
                                    ## GO:0000049 tRNA binding
                                    ## GO:0030515 snoRNA binding
                                    #### Figure S2C & S2D
                                    ## GO:0006396 RNA processing
                                    ## GO:0022618 protein-RNA complex assembly
                                    ## GO:0002181 cytoplasmic translation
                                    ## GO:0012505 endomembrane system
                                    ## GO:0007165 signal transduction
                                    ## GO:0007010 cytoskeleton organization
                                    #### Figure S3E
                                    ## GO:0001054 RNA polymerase I activity
                                    ## GO:0001055 RNA polymerase II activity
                                    ## GO:0001056 RNA polymerase III activity
                                    #### Figure 4A & 4B
                                    ## GO:0022625 large ribosomal subunit
                                    ## GO:0022627 small ribosomal subunit

                  
                          ### import gene list from Fungi Ensembl based on go.term using S.pombe identifiers
                                mart = useMart("fungi_mart", host="https://fungi.ensembl.org", dataset="spombe_eg_gene")
                                gene.list <- getBM(attributes = c('ensembl_gene_id'),
                                               filters = "go_parent_term", values = go.term,
                                               mart = mart)
                                
                                Sc.Sp.homology[Sc.Sp.homology$Sp_ensembl_gene_id %in% gene.list$ensembl_gene_id, "categories"] <- go.term
                                table(Sc.Sp.homology$categories)

              #Sc_Sp_final <- Sc_Sp_final[!(is.na(Sc_Sp_final$Sp_ensembl_gene_id)),]
        
      ############################################################################# 
      #### combiplots Sp vs Sc (RDI and offset) with categories
      #############################################################################                          
                                ### cut-offs based on density plots
                                        y.coord <- 0.298 ### Sp_ED RNP
                                        x.coord <- 0.163 ### Sc_ED RNP
                                        
                                ### colour scale for Figure 4A and 4B
                                myPalette3 <- c( "#fdb42f", "#5c01a6", "green","blue", "blue",  "red","red", 
                                                 "#56B4E9", "#F0E442", "#FFCC00", "#FF9900") 
                                
                                ### colour scale all other figures
                                myPalette3 <- c( "blue", "blue", "blue",  "red", "red","red", "light blue", "magenta", 
                                                 "#56B4E9", "#F0E442", "#FFCC00", "#FF9900")
                    
                    ### RDI plot
                    xlabel <- expression(paste("RDI (", italic("S. cerevisiae"), ")"))
                    ylabel <- expression(paste("RDI (", italic("S. pombe"), ")"))
                    plot.ED <- 
                    ggplot(data = Sc.Sp.homology) + 
                      geom_point(data = Sc.Sp.homology[is.na(Sc.Sp.homology$categories), ], aes(x = Sc_ED, y = Sp_ED), colour = "grey", alpha = 0.1, show.legend = FALSE) + 
                      geom_point(data = Sc.Sp.homology[!(is.na(Sc.Sp.homology$categories)), ], aes(x = Sc_ED, y = Sp_ED, colour = categories), alpha = 0.2, show.legend = FALSE) + 
                      geom_density_2d(aes(x = Sc_ED, y = Sp_ED, colour = categories), show.legend = FALSE) + 
                      xlab(xlabel) + ylab(ylabel) + 
                      xlim(0, 1) + ylim(0, 1.25) + 
                      scale_color_manual(values=myPalette3) +
                      geom_hline(yintercept = y.coord) +
                      geom_vline(xintercept = x.coord) +
                      labs(title = go.term)+
                      theme_bw() + theme(aspect.ratio=1)
                    
                    ### offset plot
                    xlabel <- expression(paste("offset (", italic("S. cerevisiae"), ")"))
                    ylabel <- expression(paste("offset (", italic("S. pombe"), ")"))
                    plot.dist <- ggplot(data = Sc.Sp.homology) + 
                      geom_point(aes(x = Sc_dist, y = Sp_dist, colour = categories), alpha = 0.1, show.legend = FALSE) + 
                      geom_density_2d(aes(x = Sc_dist, y = Sp_dist, colour = categories), show.legend = FALSE) + 
                      xlab(xlabel) + ylab(ylabel) + 
                      xlim(-25, 25) + ylim(-25, 25) + 
                      scale_color_manual(values=myPalette3) +
                      labs(title = go.term)+
                      theme_bw() + theme(aspect.ratio=1)
            
                  grid.arrange(plot.ED, plot.dist, ncol = 2)
                  rm(plot.ED, plot.dist, y.coord, xcoord, go.term, mart, gene.list)


         
      ########################################################################################################################   
      ### Figure 2B: plotting GO term enrichment analysis results for conserved RNA-dependent
      ##########################################################################################################################
         
        #### retrieve protein accessions
                 ### retrieve background proteome: all Sp proteins with at least one Sc homolog for which data was detected in both species
                        length(unique(Sc.Sp.homology[which(!(is.na(Sc.Sp.homology$Sc_ED)) & !(is.na(Sc.Sp.homology$Sp_ED)), arr.ind = TRUE), "Sp_ensembl_gene_id"]))
                        ### 1175 Sp proteins have at least one homolog with both a pombe and a cerevisiae score
                        dummy <- unique(Sc.Sp.homology[which(!(is.na(Sc.Sp.homology$Sc_ED)) & !(is.na(Sc.Sp.homology$Sp_ED)), arr.ind = TRUE), "Sp_ensembl_gene_id"])
                        write.table(dummy$Sp_ensembl_gene_id, file = "output/gene_list_2A_all.txt", row.names = FALSE, col.names = FALSE, sep = "\t", quote = FALSE)
                #### retrieve conserved RNA-dependent: upper right quadrant (2A), cut-offs based on density plots (Figure 1G)
                        y.coord <- 0.298 ### Sp_ED RNP
                        x.coord <- 0.163 ### Sc_ED RNP
                        dummy <- Sc.Sp.homology[which(Sc.Sp.homology$Sp_ED > y.coord & Sc.Sp.homology$Sc_ED > x.coord), c("Sp_ensembl_gene_id", "scerevisiae_eg_homolog_ensembl_gene", "Sp_ED", "Sc_ED")]
                        write.table(unique(dummy$Sp_ensembl_gene_id), file = "output/gene_list_2A_upperRight_RNP.csv", row.names = FALSE, col.names = FALSE, sep = ",")

         ###################################################################################################
         #### visualisation of results of GO term enrichment analysis, downloaded from geneontology.org
         ###################################################################################################
                     #### assemble data from geneontology.org, retrieved separately for GOBP, GOMF and GOCC
                     #### input files: 2B_GO_process_0298_0163_complete_vsAll2A_GOsep.csv / 2B_GO_function_0298_0163_complete_vsAll2A_GOsep.csv / 2B_GO_component_0298_0163_complete_vsAll2A_GOsep.csv
                           GO.2B <- read.csv("data/2B_GO_process_0298_0163_complete_vsAll2A_GOsep.csv", header = TRUE, stringsAsFactors = FALSE)
                           GO.2B$annotation <- "process"
                           dummy <- read.csv("data/2B_GO_function_0298_0163_complete_vsAll2A_GOsep.csv", header = TRUE, stringsAsFactors = FALSE)
                           dummy$annotation <- "function"
                           GO.2B <- rbind(GO.2B, dummy)
                           dummy <- read.csv("data/2B_GO_component_0298_0163_complete_vsAll2A_GOsep.csv", header = TRUE, stringsAsFactors = FALSE)
                           dummy$annotation <- "component"
                           GO.2B <- rbind(GO.2B, dummy)
                           #### process input data
                               GO.2B[GO.2B$upload_direction == "+", "upload_direction"] <- 1
                               GO.2B[GO.2B$upload_direction == "-", "upload_direction"] <- -1
                               GO.2B$upload_direction <- as.numeric(GO.2B$upload_direction)
                               GO.2B[GO.2B$upload_foldEnrichment == " < 0.01", "upload_foldEnrichment"] <- 0.01
                               GO.2B$upload_foldEnrichment_log2 <- log2(as.numeric(GO.2B$upload_foldEnrichment)) ### < 0.01 replaced by NAs
                               GO.2B$upload_FDR_log10 <- -log10(GO.2B$upload_FDR) * GO.2B$upload_direction
                               GO.2B <- GO.2B[order(-GO.2B[ ,"upload_FDR_log10"]), ] 
                               GO.2B <- GO.2B[order(-GO.2B[ ,"upload_direction"]), ] 
                               data.key <- c("ribonucleoprotein complex ", "membraneless organelle ","gene expression ", "cytoplasmic translation ", 
                                             "RNA binding ", "ribosome biogenesis ",
                                             "nucleic acid metabolic process ", 
                                             "RNA processing ", #"membraneless organelle assembly ", 
                                             #"protein-RNA complex assembly ",
                                             "catalytic activity, acting on RNA ",
                                             "catalytic activity, acting on a protein ",
                                             "generation of precursor metabolites and energy ",
                                             "cytoskeleton organization ",
                                             "amino acid biosynthetic process ",
                                             "carbohydrate derivative metabolic process ",
                                             "nucleotide metabolic process ",
                                             "endomembrane system ",
                                             "small molecule metabolic process ")
                               dat <- GO.2B[GO.2B$GO_term %in% data.key, ]
                               dat$GO_term <- factor(dat$GO_term, levels = rev(data.key))        

                          #### plot bargraph - colour = log2FC
                           ggplot(data = dat) +  
                             geom_bar(aes(x = -upload_FDR_log10, y = GO_term, fill = upload_foldEnrichment_log2), stat="identity") + 
                             scale_fill_gradient2(low = "blue",midpoint = 0,mid = "white",high = "red", name = "foldEnrichment", limits = c(-7, 5)) +  #
                             theme_bw() + theme(aspect.ratio=0.5)
                           
                         #### plot bargraph - colour = GO class
                           ggplot(data = dat) +  
                             geom_bar(aes(x = 1, y = GO_term, fill = annotation), stat="identity") + 
                             scale_fill_manual(values=myPalette3) +
                             theme_bw() + theme(aspect.ratio=0.5)
                           
                           rm(GO.2B, dummy, dat, xcoord, ycoord, myPalette3)
                           
