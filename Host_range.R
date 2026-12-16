###############################################################################
# Script from Pauline Misson
# Created on: 27 August 2026
# Title: Host_range.R
###############################################################################

# Goal:
  # Build a dataframe for PRISM
  # to make a graphic representation of host range for phages encoding HU / Hc1 / Lsr2 or none of the studied NAPs
  # NB: NoNAPs phages = phages that encode none of the following
    # CbpA, Dps, Fis, Hc1, Hfp, Histone, HMF, HNS, HU, IHFA, IHFB, Lsr2, MvaT


# PARAMETERS
###############################################################################

rm(list = ls())

# Libraries
  library(dplyr)
  library(tidyr)
  library(stringr)

# Inputs
  # Phage genomes
    HU_Phages=Biostrings::readDNAStringSet(filepath = "/Users/pmisson/Documents/Bioinformatics/SEQUENCE_DB/JGLRI/FINAL_DB/NAP_Phages/HU_Phages_Genomes.fna", format = "fasta")
    Hc1_Phages=Biostrings::readDNAStringSet(filepath = "/Users/pmisson/Documents/Bioinformatics/SEQUENCE_DB/JGLRI/FINAL_DB/NAP_Phages/Hc1_Phages_Genomes.fna", format = "fasta")
    Lsr2_Phages=Biostrings::readDNAStringSet(filepath = "/Users/pmisson/Documents/Bioinformatics/SEQUENCE_DB/JGLRI/FINAL_DB/NAP_Phages/Lsr2_Phages_Genomes.fna", format = "fasta")
    NoNAPs_Phages=Biostrings::readDNAStringSet(filepath = "/Users/pmisson/Documents/Bioinformatics/SEQUENCE_DB/JGLRI/FINAL_DB/NAP_Phages/NoNAP_Phages_Genomes.fna", format = "fasta")
  # Host prediction summary
    Host_Prediction=read.csv(file = "/Users/pmisson/Documents/Bioinformatics/HOST_PREDICTION/JGLRI/FINAL_DB/JGLRI_All_Host_Genus_updated_phylo_v214.csv", header = TRUE)

# Output
  Host_Phyla_counts_Output="/Users/pmisson/Documents/Bioinformatics/HOST_PREDICTION/JGLRI/FINAL_DB/JGLRI_All_Host_Phyla_Summary_updatedPhylo.csv"
  HU_Phages_Host_Phyla_Output="/Users/pmisson/Documents/Bioinformatics/HOST_PREDICTION/JGLRI/FINAL_DB/HU_JGLRI_Host_Phyla_Fisher_updatedPhylo.csv"
  Hc1_Phages_Host_Phyla_Output="/Users/pmisson/Documents/Bioinformatics/HOST_PREDICTION/JGLRI/FINAL_DB/Hc1_JGLRI_Host_Phyla_Fisher_updatedPhylo.csv"
  Lsr2_Phages_Host_Phyla_Output="/Users/pmisson/Documents/Bioinformatics/HOST_PREDICTION/JGLRI/FINAL_DB/Lsr2_JGLRI_Host_Phyla_Fisher_updatedPhylo.csv"
  
###############################################################################
    
# Check that all phages are found in the host prediction file   
  table(names(HU_Phages)%in%Host_Prediction$Virus)
    # TRUE 
    # 3938
  table(names(Hc1_Phages)%in%Host_Prediction$Virus)
    # TRUE 
    # 138
  table(names(Lsr2_Phages)%in%Host_Prediction$Virus)
    # TRUE 
    # 113
  table(names(NoNAPs_Phages)%in%Host_Prediction$Virus)
    # TRUE 
    # 158623
  
# All phages of interest
  All_Phages_interest=c(HU_Phages, Hc1_Phages, Lsr2_Phages, NoNAPs_Phages)
  All_Phages_interest=All_Phages_interest[!duplicated(names(All_Phages_interest))]

# Modify host prediction data frame to keep only information needed
  # Keep only information about phages that are in the final DB
    Host_Prediction2=Host_Prediction[which(Host_Prediction$Virus%in%names(All_Phages_interest)), ]
  # Remove line that don't correspond to Bacteria (Archaea and NA)
    Host_Prediction2=Host_Prediction2[grep(pattern="d__Bacteria", Host_Prediction2$Host.genus), ]
  # Split the phylogeny into columns
    Host_Prediction2=Host_Prediction2 %>%
      mutate(
        Host.genus.clean = if_else(
          is.na(Host.genus),
          NA_character_,
          str_replace_all(Host.genus, "[a-z]__", "")
        )
      ) %>%
      separate_wider_delim(
        Host.genus.clean,
        delim = ";",
        names = c("Domain", "Phylum", "Class", "Order", "Family", "Genus"),
        too_few = "align_start"
      )
  # Reduce the dataframe to Phyla
    Host_Prediction2=as.data.frame(cbind(Virus=Host_Prediction2$Virus, Phylum=Host_Prediction2$Phylum))
    Host_Prediction2=unique(Host_Prediction2)

# Count the number of phages encoding HU / Hc1 / Lsr2 or None of the studied NAPs, and that infect each of these bacterial phyla
  Host_Phyla_counts=data.frame(Phylum=unique(Host_Prediction2$Phylum))
  Counts=vector("list", length(Host_Phyla_counts$Phylum))
  for(i in 1:length(Host_Phyla_counts$Phylum)){
    print(i)
    Phages=unique(Host_Prediction2$Virus[which(Host_Prediction2$Phylum==Host_Phyla_counts$Phylum[i])])
    Counts[[i]]=data.frame(
      "No_NAP"=length(Phages[which(Phages%in%names(NoNAPs_Phages))]),
      "HU"=length(Phages[which(Phages%in%names(HU_Phages))]),
      "Hc1"=length(Phages[which(Phages%in%names(Hc1_Phages))]),
      "Lsr2"=length(Phages[which(Phages%in%names(Lsr2_Phages))])
    )
    rm(Phages)
  }
  Counts_Tab=do.call(rbind, Counts)
  Host_Phyla_counts=cbind(Host_Phyla_counts, Counts_Tab)
  rm(Counts_Tab)
  
# Order from the most abundant phyla to the less abundant
  Host_Phyla_counts=Host_Phyla_counts[order(Host_Phyla_counts$No_NAP, decreasing = TRUE), ]

# Calculate odds ratios NAP vs NoNAP datasets using Fisher test
  # Total number of phages
    total_NoNAP=sum(Host_Phyla_counts$No_NAP)
    total_HU=sum(Host_Phyla_counts$HU)
    total_Hc1=sum(Host_Phyla_counts$Hc1)
    total_Lsr2=sum(Host_Phyla_counts$Lsr2)
  # Calculate odds ratios: 1 data frame to sum up information for each NAP dataset
    calc_or=function(count_cat, count_nonap, total_cat, total_nonap){
      tab=matrix(
        c(count_cat,
          count_nonap,
          total_cat - count_cat,
          total_nonap - count_nonap),
        nrow = 2,
        byrow = TRUE
      )
      ft=fisher.test(tab)
      data.frame(
        OddsRatios = ft$estimate,
        ConfIntervals_start = ft$conf.int[1],
        ConfIntervals_end = ft$conf.int[2],
        pvalue = ft$p.value
      )
    }
  
    HU_Phages_Host_Phyla=Host_Phyla_counts %>%
      rowwise() %>%
      do(
        cbind(
          Phylum = .$Phylum,
          calc_or(
            count_cat = .$HU,
            count_nonap = .$No_NAP,
            total_cat = total_HU,
            total_nonap = total_NoNAP
          )
        )
      )
    
    Hc1_Phages_Host_Phyla=Host_Phyla_counts %>%
      rowwise() %>%
      do(
        cbind(
          Phylum = .$Phylum,
          calc_or(
            count_cat = .$Hc1,
            count_nonap = .$No_NAP,
            total_cat = total_Hc1,
            total_nonap = total_NoNAP
          )
        )
      )
    
    Lsr2_Phages_Host_Phyla=Host_Phyla_counts %>%
      rowwise() %>%
      do(
        cbind(
          Phylum = .$Phylum,
          calc_or(
            count_cat = .$Lsr2,
            count_nonap = .$No_NAP,
            total_cat = total_Lsr2,
            total_nonap = total_NoNAP
          )
        )
      )
  
# Export counts and fisher tests information
  write.csv(Host_Phyla_counts, file = Host_Phyla_counts_Output, row.names = FALSE)
  write.csv(HU_Phages_Host_Phyla, file = HU_Phages_Host_Phyla_Output, row.names = FALSE)
  write.csv(Hc1_Phages_Host_Phyla, file = Hc1_Phages_Host_Phyla_Output, row.names = FALSE)
  write.csv(Lsr2_Phages_Host_Phyla, file = Lsr2_Phages_Host_Phyla_Output, row.names = FALSE)

  

