###############################################################################
# Script from Pauline Misson
# Created on: 7 August 2026
# Title: Genome_length_final.R
###############################################################################

# Goal:
  # Compare genome length of phages encoding or encoding no NAP genes

# PARAMETERS
###############################################################################

rm(list=ls())

# Libraries
  library(Biostrings)

# Domain abundancy
  Abundances=read.csv(file = "/Users/pmisson/Documents/Bioinformatics/HMMSEARCH_RESULTS/JGLRI_All/Abundancy/JGLRI_NAPs_PFAMA_Abundancy.csv", header = TRUE)
  
# PFAMA HMMsearch summary
  PFAMA_HMMsearch_Summary=read.csv(file = "/Users/pmisson/Documents/Bioinformatics/HMMSEARCH_RESULTS/JGLRI_All/PFAMA_no9NAPs/PFAMA_no9NAPs_JGLRI_HMMsearch_summary.csv", header = TRUE)
  PFAMA_HMMsearch_Summary=PFAMA_HMMsearch_Summary[which(PFAMA_HMMsearch_Summary$Final_DBPhage_clean=="Yes"), ]

# Phage genomes
  HU_Phages=Biostrings::readDNAStringSet(filepath = "/Users/pmisson/Documents/Bioinformatics/SEQUENCE_DB/JGLRI/FINAL_DB/NAP_Phages/HU_Phages_Genomes.fna", format = "fasta")
  Hc1_Phages=Biostrings::readDNAStringSet(filepath = "/Users/pmisson/Documents/Bioinformatics/SEQUENCE_DB/JGLRI/FINAL_DB/NAP_Phages/Hc1_Phages_Genomes.fna", format = "fasta")
  HNS_Phages=Biostrings::readDNAStringSet(filepath = "/Users/pmisson/Documents/Bioinformatics/SEQUENCE_DB/JGLRI/FINAL_DB/NAP_Phages/HNS_Phages_Genomes.fna", format = "fasta")
  Lsr2_Phages=Biostrings::readDNAStringSet(filepath = "/Users/pmisson/Documents/Bioinformatics/SEQUENCE_DB/JGLRI/FINAL_DB/NAP_Phages/Lsr2_Phages_Genomes.fna", format = "fasta")
  NoNAP_Phages=Biostrings::readDNAStringSet(filepath = "/Users/pmisson/Documents/Bioinformatics/SEQUENCE_DB/JGLRI/FINAL_DB/NAP_Phages/NoNAP_Phages_Genomes.fna", format = "fasta")
  
  All_Main_NAPs_Genomes=DNAStringSetList("HU"=HU_Phages, "Hc1"=Hc1_Phages, "Lsr2"=Lsr2_Phages, "HNS"=HNS_Phages)
  
# NAPs
  NAP=c("HU", "Hc1", "Lsr2", "HNS")

# Outputs
  Output_Dir="/Users/pmisson/Documents/Bioinformatics/GENOME_LENGTH/FINAL"
  
###############################################################################

# Calculate genome length for genomes encoding each of the main NAPs and their control domains
  # Control domains = 10 domains that are not NAPs and that are as abundant or almost as the NAP itself in the phage DB
  # Phages encoding control domains = phages that do not encode any of the studied NAPs (CbpA, Dps, Fis, Hc1, Hfp, Histone, HMF, HNS, HU, IHFA, IHFB, Lsr2, MvaT)
  
  Genomes_length=list()
  Genomes_length_summary=list()
  for (i in 1:length(NAP)) {
    print(i)
    # Genomes encoding NAP of interest
    NAP_Genomes=unlist(All_Main_NAPs_Genomes[which(names(All_Main_NAPs_Genomes)==NAP[i])])
    # Control domains for this NAP
    target_value=Abundances$Genomes_percentage[which(Abundances$Domain == NAP[i])]
    filtered_data=Abundances[which(Abundances$NAP=="No"), ]
    filtered_data$distance_to_target=abs(filtered_data$Genomes_percentage - target_value)
    Control_domains=filtered_data[order(filtered_data$distance_to_target), ][1:10, 1]
    # Max number of rows
    PFAMA_HMMsearch_Summary_short=PFAMA_HMMsearch_Summary[which(PFAMA_HMMsearch_Summary$HMM_model_name%in%Control_domains), ]
    PFAMA_HMMsearch_Summary_short=PFAMA_HMMsearch_Summary_short[which(PFAMA_HMMsearch_Summary_short$Genome%in%names(NoNAP_Phages)), ]
    Nb_rows=max(length(NAP_Genomes), max(table(PFAMA_HMMsearch_Summary_short$HMM_model_name)))
    Nb_rows_summary=max(length(NAP_Genomes), length(unique(PFAMA_HMMsearch_Summary_short$Genome)))
    # Data saved
    Genomes_length[[NAP[i]]]=data.frame(
      "NAP"=c(width(NAP_Genomes), rep(NA, Nb_rows-length(NAP_Genomes))),
      "Control_dom_1"=c(width(NoNAP_Phages[which(names(NoNAP_Phages)%in%PFAMA_HMMsearch_Summary_short$Genome[which(PFAMA_HMMsearch_Summary_short$HMM_model_name==Control_domains[1])])]), rep(NA, Nb_rows-length(NoNAP_Phages[which(names(NoNAP_Phages)%in%PFAMA_HMMsearch_Summary_short$Genome[which(PFAMA_HMMsearch_Summary_short$HMM_model_name==Control_domains[1])])]))),
      "Control_dom_2"=c(width(NoNAP_Phages[which(names(NoNAP_Phages)%in%PFAMA_HMMsearch_Summary_short$Genome[which(PFAMA_HMMsearch_Summary_short$HMM_model_name==Control_domains[2])])]), rep(NA, Nb_rows-length(NoNAP_Phages[which(names(NoNAP_Phages)%in%PFAMA_HMMsearch_Summary_short$Genome[which(PFAMA_HMMsearch_Summary_short$HMM_model_name==Control_domains[2])])]))),
      "Control_dom_3"=c(width(NoNAP_Phages[which(names(NoNAP_Phages)%in%PFAMA_HMMsearch_Summary_short$Genome[which(PFAMA_HMMsearch_Summary_short$HMM_model_name==Control_domains[3])])]), rep(NA, Nb_rows-length(NoNAP_Phages[which(names(NoNAP_Phages)%in%PFAMA_HMMsearch_Summary_short$Genome[which(PFAMA_HMMsearch_Summary_short$HMM_model_name==Control_domains[3])])]))),
      "Control_dom_4"=c(width(NoNAP_Phages[which(names(NoNAP_Phages)%in%PFAMA_HMMsearch_Summary_short$Genome[which(PFAMA_HMMsearch_Summary_short$HMM_model_name==Control_domains[4])])]), rep(NA, Nb_rows-length(NoNAP_Phages[which(names(NoNAP_Phages)%in%PFAMA_HMMsearch_Summary_short$Genome[which(PFAMA_HMMsearch_Summary_short$HMM_model_name==Control_domains[4])])]))),
      "Control_dom_5"=c(width(NoNAP_Phages[which(names(NoNAP_Phages)%in%PFAMA_HMMsearch_Summary_short$Genome[which(PFAMA_HMMsearch_Summary_short$HMM_model_name==Control_domains[5])])]), rep(NA, Nb_rows-length(NoNAP_Phages[which(names(NoNAP_Phages)%in%PFAMA_HMMsearch_Summary_short$Genome[which(PFAMA_HMMsearch_Summary_short$HMM_model_name==Control_domains[5])])]))),
      "Control_dom_6"=c(width(NoNAP_Phages[which(names(NoNAP_Phages)%in%PFAMA_HMMsearch_Summary_short$Genome[which(PFAMA_HMMsearch_Summary_short$HMM_model_name==Control_domains[6])])]), rep(NA, Nb_rows-length(NoNAP_Phages[which(names(NoNAP_Phages)%in%PFAMA_HMMsearch_Summary_short$Genome[which(PFAMA_HMMsearch_Summary_short$HMM_model_name==Control_domains[6])])]))),
      "Control_dom_7"=c(width(NoNAP_Phages[which(names(NoNAP_Phages)%in%PFAMA_HMMsearch_Summary_short$Genome[which(PFAMA_HMMsearch_Summary_short$HMM_model_name==Control_domains[7])])]), rep(NA, Nb_rows-length(NoNAP_Phages[which(names(NoNAP_Phages)%in%PFAMA_HMMsearch_Summary_short$Genome[which(PFAMA_HMMsearch_Summary_short$HMM_model_name==Control_domains[7])])]))),
      "Control_dom_8"=c(width(NoNAP_Phages[which(names(NoNAP_Phages)%in%PFAMA_HMMsearch_Summary_short$Genome[which(PFAMA_HMMsearch_Summary_short$HMM_model_name==Control_domains[8])])]), rep(NA, Nb_rows-length(NoNAP_Phages[which(names(NoNAP_Phages)%in%PFAMA_HMMsearch_Summary_short$Genome[which(PFAMA_HMMsearch_Summary_short$HMM_model_name==Control_domains[8])])]))),
      "Control_dom_9"=c(width(NoNAP_Phages[which(names(NoNAP_Phages)%in%PFAMA_HMMsearch_Summary_short$Genome[which(PFAMA_HMMsearch_Summary_short$HMM_model_name==Control_domains[9])])]), rep(NA, Nb_rows-length(NoNAP_Phages[which(names(NoNAP_Phages)%in%PFAMA_HMMsearch_Summary_short$Genome[which(PFAMA_HMMsearch_Summary_short$HMM_model_name==Control_domains[9])])]))),
      "Control_dom_10"=c(width(NoNAP_Phages[which(names(NoNAP_Phages)%in%PFAMA_HMMsearch_Summary_short$Genome[which(PFAMA_HMMsearch_Summary_short$HMM_model_name==Control_domains[10])])]), rep(NA, Nb_rows-length(NoNAP_Phages[which(names(NoNAP_Phages)%in%PFAMA_HMMsearch_Summary_short$Genome[which(PFAMA_HMMsearch_Summary_short$HMM_model_name==Control_domains[10])])])))
    )
    names(Genomes_length[[NAP[i]]])=c(NAP[i], Control_domains)
    
    Genomes_length_summary[[NAP[i]]]=data.frame(
      "NAP"=c(width(NAP_Genomes), rep(NA, Nb_rows_summary-length(NAP_Genomes))),
      "Control_Domains"=c(width(NoNAP_Phages[which(names(NoNAP_Phages)%in%unique(PFAMA_HMMsearch_Summary_short$Genome))]), rep(NA, Nb_rows_summary-length(NoNAP_Phages[which(names(NoNAP_Phages)%in%PFAMA_HMMsearch_Summary_short$Genome)])))
    )
    names(Genomes_length_summary[[NAP[i]]])=c(NAP[i], "Control_Domains")
    
    rm(NAP_Genomes, Nb_rows, Nb_rows_summary, target_value, filtered_data, Control_domains, PFAMA_HMMsearch_Summary_short)
  }
  
# Export
  # dataframes with all NAPs and control domains genome lengths
  # summary df with NAP genome length and all control domains genomes lengths in one column
  # Mann-whitney statistics
  Statistics=list()
  for (i in 1:length(Genomes_length)) {
    print(i)
    Df=do.call(cbind, Genomes_length[[i]])
    Df_summary=do.call(cbind, Genomes_length_summary[[i]])
    write.csv(Df, file = paste0(Output_Dir, "/", NAP[i], "_and_Ctrldom_JGLRI_Genomelength_details.csv"), row.names = FALSE)
    write.csv(Df_summary, file = paste0(Output_Dir, "/", NAP[i], "_and_Ctrldom_JGLRI_Genomelength_summary.csv"), row.names = FALSE)
    # Mann-Whitney test: NAP phages VS NoNAP CtrlDom phages
    Statistics[[NAP[i]]]=wilcox.test(Df_summary[, 1], Df_summary[, 2], exact = FALSE, conf.int = TRUE)
    rm(Df, Df_summary)
  }
  sink(file = paste0(Output_Dir, "/NAPs_and_Ctrldom_JGLRI_Genomelength_MannWhitney.txt"))
  for (i in seq_along(Statistics)) {
    cat("========================================\n")
    cat("Comparaison :", names(Statistics)[i], "\n")
    cat("========================================\n")
    print(Statistics[[i]])
    cat("\n\n")
  }
  sink()
  