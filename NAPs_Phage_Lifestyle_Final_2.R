###############################################################################
# Script from Pauline Misson
# Created on: 16 November 2023
# Title: NAPs_Phage_Lifestyle_Final_2.R
###############################################################################

# Goal:
  # After HMMSearch to identify NAPs proteins in bacteriophage databases + after Annotations of the protein trees that summarize lifestyle and proteins from NAPs-phages
  # Build a dataframe to be used to make the heatmap for NAPs phage lifestyles
  # Lifestyle_Dataframe summarizing lifestyle of phages encoding NAPs (counts + percentages)
    # Percentages: ex Temperate phages encoding NAP_i
      # Numb_Temp_NAPi/(Numb_Temp_NAPi+Numb_Vir_NAPi)
      # Phages with no lifestyle predicted have been removed from this analysis
  # Fisher test made on contingency table (NAP_Temperate VS (JGLRI-NAP) ; NAP_Virulent VS (JGLRI-NAP))


# PARAMETERS
###############################################################################

rm(list=ls())

# Libraries
  library(dplyr)
  library(ggplot2)
  library(hrbrthemes)
  library(Biostrings)

# Inputs
  # NAPs genomes
    HU_Phages=Biostrings::readDNAStringSet(filepath = "/Users/pmisson/Documents/Bioinformatics/SEQUENCE_DB/JGLRI/FINAL_DB/NAP_Phages/HU_Phages_Genomes.fna", format = "fasta")
    Hc1_Phages=Biostrings::readDNAStringSet(filepath = "/Users/pmisson/Documents/Bioinformatics/SEQUENCE_DB/JGLRI/FINAL_DB/NAP_Phages/Hc1_Phages_Genomes.fna", format = "fasta")
    HNS_Phages=Biostrings::readDNAStringSet(filepath = "/Users/pmisson/Documents/Bioinformatics/SEQUENCE_DB/JGLRI/FINAL_DB/NAP_Phages/HNS_Phages_Genomes.fna", format = "fasta")
    Lsr2_Phages=Biostrings::readDNAStringSet(filepath = "/Users/pmisson/Documents/Bioinformatics/SEQUENCE_DB/JGLRI/FINAL_DB/NAP_Phages/Lsr2_Phages_Genomes.fna", format = "fasta")
    NoNAP_Phages=Biostrings::readDNAStringSet(filepath = "/Users/pmisson/Documents/Bioinformatics/SEQUENCE_DB/JGLRI/FINAL_DB/NAP_Phages/NoNAP_Phages_Genomes.fna", format = "fasta")
    
    All_Phages=list("HU"=HU_Phages, "Hc1"=Hc1_Phages, "HNS"=HNS_Phages, "Lsr2"=Lsr2_Phages, "NoNAP"=NoNAP_Phages)

  # JGLRI phage lifestyles
    JGLRI_Lifestyle=read.csv(file="/Users/pmisson/Documents/Bioinformatics/PHAGE_TYPE/JGLRI/FINAL_DB/JGLRI_Lifestyle_clean.csv", header = TRUE)
  
# Output
  Lifestyle_NAPs_Phages_Output="/Users/pmisson/Documents/Bioinformatics/PHAGE_TYPE/JGLRI/FINAL_DB/JGLRI_NAPsPhages_Lifestyle_vs_NoNAP.csv"

###############################################################################
  
# Dataframe Lifestyle  
  
  Temperates=vector("integer", length(All_Phages))
  Virulents=vector("integer", length(All_Phages))
  Nb_phages=vector("integer", length(All_Phages))
    
  for (i in 1:length(All_Phages)) {
    print(names(All_Phages)[i])
    # Extract phages names
      Phage_names=names(All_Phages[[i]])
      print(paste0("Number of phages for ", names(All_Phages)[i], ": ", length(Phage_names)))
    # Lifestyle of these phages
      print("All phages are found in JGLRI_Lifestyle?")
      print(table(Phage_names%in%JGLRI_Lifestyle$Contig))
      NAP_JGLRI_Lifestyle=JGLRI_Lifestyle[which(JGLRI_Lifestyle$Contig%in%Phage_names), ]
    # Number of phages per lifestyle
      Temperates[i]=length(unique(NAP_JGLRI_Lifestyle$Contig[which(NAP_JGLRI_Lifestyle$Pred=="temperate")]))
      Virulents[i]=length(unique(NAP_JGLRI_Lifestyle$Contig[which(NAP_JGLRI_Lifestyle$Pred=="virulent")]))
      Nb_phages[i]=length(Phage_names)
  }
  # Dataframe with counts and percentages
    Lifestyle_Dataframe=data.frame(NAPs=rep(names(All_Phages), 2), Number_Phages=Nb_phages, Lifestyle=rep(c("Temperate", "Virulent"), each=length(All_Phages)), Counts=c(Temperates, Virulents))
    Lifestyle_Dataframe=cbind(Lifestyle_Dataframe, Percentages=(Lifestyle_Dataframe$Counts/Lifestyle_Dataframe$Number_Phages)*100)
  
  
# Fisher test
  # Comparison of lifestyle distribution among phage encoding NAPs vs lifestyle over the all database
  
  # Dataframe lifestyle NAPs-Phages
    Lifestyle_NAPs_Phages=data.frame(NAPs=names(All_Phages), Number_of_phages=Nb_phages, Temperate_counts=Temperates, Temperate_percentages=(Lifestyle_Dataframe$Counts[which(Lifestyle_Dataframe$Lifestyle=="Temperate")]/Lifestyle_Dataframe$Number_Phages[which(Lifestyle_Dataframe$Lifestyle=="Temperate")])*100, Virulent_counts=Virulents, Virulent_percentages=(Lifestyle_Dataframe$Counts[which(Lifestyle_Dataframe$Lifestyle=="Virulent")]/Lifestyle_Dataframe$Number_Phages[which(Lifestyle_Dataframe$Lifestyle=="Virulent")])*100)
  # Total number of Temperate and Virulent phages over the JGLRI database
  # Compare the number of temperate and virulent phages for each NAPs-phages to the all database
    PValues=numeric()
    OddsRatios=numeric()
    ConfLevels=numeric()
    ConfIntervals_start=numeric()
    ConfIntervals_end=numeric()
    for(i in 1:length(Lifestyle_NAPs_Phages$NAPs)){
      print(i)
      nap=Lifestyle_NAPs_Phages$NAPs[i]
      Temperate_Phage_NAP=Lifestyle_NAPs_Phages$Temperate_counts[i]
      Virulent_Phage_NAP=Lifestyle_NAPs_Phages$Virulent_counts[i]
      No4MainNAP_temperate=Lifestyle_NAPs_Phages$Temperate_counts[which(Lifestyle_NAPs_Phages$NAPs=="NoNAP")]
      No4MainNAP_virulent=Lifestyle_NAPs_Phages$Virulent_counts[which(Lifestyle_NAPs_Phages$NAPs=="NoNAP")]
      Contingency_table=as.matrix(rbind(NAP=c(Temperate_Phage_NAP, Virulent_Phage_NAP), JGLRI=c(No4MainNAP_temperate, No4MainNAP_virulent)))
      colnames(Contingency_table)=c("Temperate", "Virulent")
      Fisher_test=fisher.test(Contingency_table)
      PValues[[nap]]=Fisher_test$p.value
      OddsRatios[[nap]]=Fisher_test$estimate
      ConfLevels[[nap]]=attr(Fisher_test$conf.int, "conf.level")
      ConfIntervals_start[[nap]]=Fisher_test$conf.int[1]
      ConfIntervals_end[[nap]]=Fisher_test$conf.int[2]
    }
  # Add Fisher test results to Lifestyle_NAPs_Phages
    Lifestyle_NAPs_Phages=cbind(Lifestyle_NAPs_Phages, Fisher_pvalue=PValues, Fisher_odds_ratio=OddsRatios, Fisher_confidence_level=ConfLevels, Fisher_confidence_interval_start=ConfIntervals_start, Fisher_confidence_interval_end=ConfIntervals_end)
  # Rearrange Lifestyle_NAPs_Phages
    Lifestyle_NAPs_Phages=Lifestyle_NAPs_Phages[order(Lifestyle_NAPs_Phages$Number_of_phages, decreasing = TRUE), ]
  # Export Lifestyle_NAPs_Phages
    write.csv(Lifestyle_NAPs_Phages, file = Lifestyle_NAPs_Phages_Output, row.names = FALSE)
  