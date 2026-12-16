############################################################################################
# Script from Pauline Misson
# Created on: 16 July 2026
# Goal: UpSet_Plot_NAPs.R
########################################################################################################################################################################################

# Goal:
  # Build an UpSet plot to see whether some phages from the phage database encode only one or several type of NAPs

# PARAMETERS
########################################################################################################################################################################################

rm(list=ls())

# Libraries
  library(UpSetR)

# Input_Files
  JGLRI_All_NAPs=read.csv(file="/Users/pmisson/Documents/Bioinformatics/HMMSEARCH_RESULTS/JGLRI_All/NAPs_JGLRI_HMMsearch_summary.csv", header = TRUE) # Summary table of HMMsearch outputs

# Outputs
  JGLRI_NAPs_UpSetPlot_Output="/Users/pmisson/Documents/Bioinformatics/HMMSEARCH_RESULTS/JGLRI_All/Abundancy/JGLRI_clean_NAPs_UpSetPlot.pdf"
    # assembly of 2 graphs, cf below

########################################################################################################################################################################################    

# Reduce JGLRI_All_NAPs df to Genomes and NAPs
  JGLRI_All_NAPs_short=JGLRI_All_NAPs[which(JGLRI_All_NAPs$Final_DBPhage_clean=="Yes"), ]
  JGLRI_All_NAPs_short=JGLRI_All_NAPs_short[, c(2, 3)]
  JGLRI_All_NAPs_short=unique(JGLRI_All_NAPs_short)
  
# Create vector for the UpSet plot
    # For each NAP
    # Count the number of genomes encoding this NAP
    # Then
    # Identify genomes encoding several NAPs
    # Find all categories 'several NAPs encoded by the same genome'
    # Count the number of genomes per 'several NAPs encoded by the same genome' category
  # All NAPs and combination of NAPs
    NAPs=unique(JGLRI_All_NAPs_short$NAP)
    Combinations=unlist(lapply(1:length(NAPs), function(k) {
      apply(combn(NAPs, k), 2, paste, collapse = "&")
    }))
    
  # Find all the other categories (when phages encode several NAPs)
    NAPs_counts=integer()
    for(i in 1:length(Combinations)){
      print(i)
      NAPs_in_combinations=unlist(strsplit(Combinations[i], "&"))
    # For each NAP in Combination or not, find Phages encoding all NAPs in Combinations
      if(length(NAPs_in_combinations)>1){
        JGLRI_All_NAPs_reduced_list=list()
        for (j in seq_along(NAPs_in_combinations)) {
          JGLRI_All_NAPs_reduced_list[[j]]=unique(JGLRI_All_NAPs_short$Genome[which(JGLRI_All_NAPs_short$NAP == NAPs_in_combinations[j])])
        }
        phages_of_interest=Reduce(intersect, JGLRI_All_NAPs_reduced_list)
        rm(JGLRI_All_NAPs_reduced_list)
      }else{
        phages_of_interest=unique(JGLRI_All_NAPs_short$Genome[which(JGLRI_All_NAPs_short$NAP==NAPs_in_combinations)])
      }
    # Check whether this phages encode other NAPs
      JGLRI_All_NAPs_short_2=JGLRI_All_NAPs_short[which(JGLRI_All_NAPs_short$Genome%in%phages_of_interest), ]
      phages_to_remove=unique(JGLRI_All_NAPs_short_2$Genome[which(!JGLRI_All_NAPs_short_2$NAP%in%NAPs_in_combinations)])
      phages_of_interest=phages_of_interest[which(!phages_of_interest%in%phages_to_remove)]
    # Counts
      Count=length(unique(phages_of_interest))
      names(Count)=Combinations[i]
      NAPs_counts=c(NAPs_counts, Count)
    # Clean
      rm(Count, phages_of_interest, phages_to_remove, JGLRI_All_NAPs_short_2, NAPs_in_combinations)
    }
  
# UpSet Plot
  upset(fromExpression(NAPs_counts), 
        nintersects = 40, 
        nsets = length(NAPs), 
        order.by = "freq", 
        decreasing = T, 
        mb.ratio = c(0.6, 0.4),
        number.angles = 0, 
        text.scale = 1.1, 
        point.size = 2.8, 
        line.size = 1
  )

# Because it is not possible to modify the graph using the function upset() from ggplot2
# Redo the 'intersection size' plot to introduce a break in the y axis and make a nice graph

# INTERSECTION SIZE BAR PLOT
  # Modify NAPs_counts
    # Remove 0
      NAPs_counts_short=NAPs_counts[which(NAPs_counts>0)]
    # Transform in dataframe
      NAPs_counts_short=data.frame(NAP=names(NAPs_counts_short), Count=NAPs_counts_short)
    # Arrange NAPs_counts_short from the most to the less abundant
      NAPs_counts_short=NAPs_counts_short[order(NAPs_counts_short$Count, decreasing = TRUE), ]
      NAPs_counts_short$NAP=factor(NAPs_counts_short$NAP, levels = NAPs_counts_short$NAP)
  # Bar plot
    library(ggplot2)
    library(ggbreak)
    ggplot(NAPs_counts_short, aes(x = NAP, y = Count)) +
      geom_col(fill="black", width = 0.6) +
      ylim(0, 4200) +
      scale_y_break(
        breaks=c(140, 3500),
        scales = c(0.4, 0.6),
        space = 0.5
      ) +
      scale_y_continuous(
        breaks = c(seq(0, 140, by = 20), seq(3500, 4200, by = 100))
      ) +
      geom_text(aes(label = Count), vjust = -0.3, size = 3.5) +
      ylab("Intersection size") +
      theme(
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.y = element_line(size = 0.5),
        panel.border = element_blank(),
        axis.ticks.x = element_line(size = 0.5, color = "black"),
        axis.line = element_line(color = "black", size = 0.3),
        axis.text.x = element_text(angle = 90, hjust = 1),
        text = element_text(family="sans", size=14),
        # Suppress axis on the right of the graph
        axis.title.y.right = element_blank(),
        axis.text.y.right = element_blank(),
        axis.ticks.y.right = element_blank()
      )
 

