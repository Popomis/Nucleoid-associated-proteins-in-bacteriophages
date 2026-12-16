###############################################################################
# Script from Pauline Misson
# Created on: 10 August 2026
# Title: GC_content.R
###############################################################################

# Goal:
  # Violin plots to compare the GC content of phages genomes encoding NAPs vs phage encoding 1 of the 10 control domains (domains close in abundance to the NAP in the phage database)
  # Scatterplot to compare the GC content of phages genomes encoding NAPs vs phage genomes encoding none of the studied NAP genes (15 proteins). Takes into account the GC content of the predicted bacterial host.

# Plots
  # Violin plots: GC content (Host-Phage)
  # Scatterplots: GC content Host VS GC content Phages

# PARAMETERS
###############################################################################

rm(list=ls())

# Libraries
  library(Biostrings)
  library(data.table)
  library(ggplot2)
  library(ggpmisc)

# Domain abundancy
  Abundances=read.csv(file = "/Users/pmisson/Documents/Bioinformatics/HMMSEARCH_RESULTS/JGLRI_All/Abundancy/JGLRI_NAPs_PFAMA_Abundancy.csv", header = TRUE) # For all PFAM-A domains + NAPs, dataframe with the percentages of phage genomes encoding at least one
  
# PFAMA HMMsearch summary: HMMsearch results after running on the phage database with PFAM-A HMM models (PFAM-A HMM models corresponding to NAPs were removed here)
  PFAMA_HMMsearch_Summary=read.csv(file = "/Users/pmisson/Documents/Bioinformatics/HMMSEARCH_RESULTS/JGLRI_All/PFAMA_no9NAPs/PFAMA_no9NAPs_JGLRI_HMMsearch_summary.csv", header = TRUE)
  PFAMA_HMMsearch_Summary=PFAMA_HMMsearch_Summary[which(PFAMA_HMMsearch_Summary$Final_DBPhage_clean=="Yes"), ]
  
# Host Prediction
  Host_prediction=read.csv(file = "/Users/pmisson/Documents/Bioinformatics/HOST_PREDICTION/JGLRI/FINAL_DB/JGLRI_All_Host_Genome.csv", header = TRUE)
  # Reduce Host_prediction to bacterial hosts predictions, remove archaea and NA
    Host_prediction_bacteria=Host_prediction[grep(pattern = "d__Bacteria", Host_prediction$Host.taxonomy), 1:2]
  rm(Host_prediction)

# GTDB metadata
  GTDB_v214_Metadata_bacteria=fread("/Users/pmisson/Documents/Bioinformatics/GTDB/v214.1_2023.06.09/bac120_metadata_r214.tsv")
  GTDB_v214_Metadata_bacteria_short=GTDB_v214_Metadata_bacteria[ , c(1, 13)]
  # Reduce GTDB_v214_Metadata to keep only genomes of interest
    GTDB_v214_Metadata_bacteria_short=GTDB_v214_Metadata_bacteria_short[which(GTDB_v214_Metadata_bacteria_short$accession%in%Host_prediction_bacteria$Host.genome), ]
  rm(GTDB_v214_Metadata_bacteria)

# Phage genomes
  JGLRI_Phages=Biostrings::readDNAStringSet(filepath = "/Users/pmisson/Documents/Bioinformatics/SEQUENCE_DB/JGLRI/FINAL_DB/JGLRI_Genomes_clean_3.fna", format = "fasta")
  HU_Phages=Biostrings::readDNAStringSet(filepath = "/Users/pmisson/Documents/Bioinformatics/SEQUENCE_DB/JGLRI/FINAL_DB/NAP_Phages/HU_Phages_Genomes.fna", format = "fasta")
  Hc1_Phages=Biostrings::readDNAStringSet(filepath = "/Users/pmisson/Documents/Bioinformatics/SEQUENCE_DB/JGLRI/FINAL_DB/NAP_Phages/Hc1_Phages_Genomes.fna", format = "fasta")
  Lsr2_Phages=Biostrings::readDNAStringSet(filepath = "/Users/pmisson/Documents/Bioinformatics/SEQUENCE_DB/JGLRI/FINAL_DB/NAP_Phages/Lsr2_Phages_Genomes.fna", format = "fasta")
  NoNAP_Phages=Biostrings::readDNAStringSet(filepath = "/Users/pmisson/Documents/Bioinformatics/SEQUENCE_DB/JGLRI/FINAL_DB/NAP_Phages/NoNAP_Phages_Genomes.fna", format = "fasta")  # bacteriophage genomes encoding none of the NAPs studied here (15 protiens in total)
  
  All_Main_NAPs_Genomes=DNAStringSetList("HU"=HU_Phages, "Hc1"=Hc1_Phages, "Lsr2"=Lsr2_Phages)
  
# NAPs
  NAP=c("HU", "Hc1", "Lsr2")

# Outputs
  Output_Dir="/Users/pmisson/Documents/Bioinformatics/GC_CONTENT/FINAL"
  
###############################################################################
# Comparison NAP vs control pop made of NoNAP phages encoding at least 1 of the 10 control domains
###############################################################################
  
# Calculate GC content for all phages from the JGLRI database and their bacterial hosts
  # col1: Phage_Genome_name
  # col2: Bacterial_host_accession_number
  # col3: Phage_GC_percentage
  # col4: Bacterial_Host_GC_percentage
  # col5: Bacterial_Host_GC_std_dev
  
  # Check that all phages from JGLRI are found in Host_prediction_bacteria after cleaning the data
    table(names(JGLRI_Phages)%in%Host_prediction_bacteria$Virus)
      # FALSE   TRUE 
      # 19336 143528
  # Check that all bacteria from Host_prediction are in GTDB_v214_Metadata_bacteria_short
    table(unique(Host_prediction_bacteria$Host.genome)%in%GTDB_v214_Metadata_bacteria_short$accession)
      # FALSE  TRUE 
      # 30 14427
      # 30 not found

  # Calculate GC for each bacteriophage and their bacterial hosts
    Calculate_GC_content=function(x){
      gc_content=letterFrequency(x, letters = c("G", "C"), as.prob = TRUE)
      gc_percentage=sum(gc_content) * 100
      gc_percentage
    }
    GC_content_Phages=sapply(JGLRI_Phages, Calculate_GC_content)
    phage_summary=data.table(
      Phage_Genome_name=names(JGLRI_Phages),
      Phage_GC_percentage=GC_content_Phages
    )
    rm(GC_content_Phages)
    
    GTDB_v214_Metadata_bacteria_short_phages=merge(Host_prediction_bacteria, GTDB_v214_Metadata_bacteria_short, by.x = "Host.genome", by.y = "accession", all.x = TRUE)
    GTDB_v214_Metadata_bacteria_short_phages=GTDB_v214_Metadata_bacteria_short_phages[which(!is.na(GTDB_v214_Metadata_bacteria_short_phages$gc_percentage)), ]
    GTDB_v214_Metadata_bacteria_short_phages=as.data.table(GTDB_v214_Metadata_bacteria_short_phages)
    host_summary=GTDB_v214_Metadata_bacteria_short_phages[ , .(
      Bacterial_host_accession_number=paste0(Host.genome, collapse=" / "),
      Bacterial_Host_GC_percentage=mean(gc_percentage, na.rm=TRUE),
      Bacterial_Host_GC_std_dev=sd(gc_percentage)
      ),
      by=Virus
    ]
    rm(GTDB_v214_Metadata_bacteria_short_phages)
    
    GC_content_All=merge(
      phage_summary,
      host_summary,
      by.x = "Phage_Genome_name",
      by.y = "Virus",
      all.x = TRUE,
      sort = FALSE
    )
    rm(phage_summary, host_summary)
    
    GC_content_All$Differential=GC_content_All$Bacterial_Host_GC_percentage-GC_content_All$Phage_GC_percentage
    
  # Export file with GC contents of all phages from the JGLRI DB (after cleaning)
    write.csv(GC_content_All, file = paste0(Output_Dir, "/JGLRI_All_GCcontent.csv"), row.names = FALSE)


# Extract GC content for genomes encoding each of the main NAPs and their control domains
  # Control domains = 10 domains that are not NAPs and that are as abundant or almost as the NAP itself in the phage DB
  # Phages encoding control domains = phages that do not encode any of the studied NAPs (CbpA, Dps, Fis, Hc1, Hfp, Histone, HMF, HNS, HU, IHFA, IHFB, Lsr2, MvaT)
  
  GC_content_NAP=list()
  GC_content_NAP_summary=list()
  for (i in 1:length(NAP)) {
    print(i)
    # Genomes encoding NAP of interest
    NAP_Genomes=All_Main_NAPs_Genomes[[which(names(All_Main_NAPs_Genomes)==NAP[i])]]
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
    GC_content_NAP[[NAP[i]]]=data.frame(
      "NAP"=c(GC_content_All$Differential[which(GC_content_All$Phage_Genome_name%in%names(NAP_Genomes))], rep(NA, Nb_rows-length(NAP_Genomes))),
      "Control_dom_1"=c(GC_content_All$Differential[which(GC_content_All$Phage_Genome_name%in%(names(NoNAP_Phages)[which(names(NoNAP_Phages)%in%PFAMA_HMMsearch_Summary_short$Genome[which(PFAMA_HMMsearch_Summary_short$HMM_model_name==Control_domains[1])])]))], rep(NA, Nb_rows-length(NoNAP_Phages[which(names(NoNAP_Phages)%in%PFAMA_HMMsearch_Summary_short$Genome[which(PFAMA_HMMsearch_Summary_short$HMM_model_name==Control_domains[1])])]))),
      "Control_dom_2"=c(GC_content_All$Differential[which(GC_content_All$Phage_Genome_name%in%(names(NoNAP_Phages)[which(names(NoNAP_Phages)%in%PFAMA_HMMsearch_Summary_short$Genome[which(PFAMA_HMMsearch_Summary_short$HMM_model_name==Control_domains[2])])]))], rep(NA, Nb_rows-length(NoNAP_Phages[which(names(NoNAP_Phages)%in%PFAMA_HMMsearch_Summary_short$Genome[which(PFAMA_HMMsearch_Summary_short$HMM_model_name==Control_domains[2])])]))),
      "Control_dom_3"=c(GC_content_All$Differential[which(GC_content_All$Phage_Genome_name%in%(names(NoNAP_Phages)[which(names(NoNAP_Phages)%in%PFAMA_HMMsearch_Summary_short$Genome[which(PFAMA_HMMsearch_Summary_short$HMM_model_name==Control_domains[3])])]))], rep(NA, Nb_rows-length(NoNAP_Phages[which(names(NoNAP_Phages)%in%PFAMA_HMMsearch_Summary_short$Genome[which(PFAMA_HMMsearch_Summary_short$HMM_model_name==Control_domains[3])])]))),
      "Control_dom_4"=c(GC_content_All$Differential[which(GC_content_All$Phage_Genome_name%in%(names(NoNAP_Phages)[which(names(NoNAP_Phages)%in%PFAMA_HMMsearch_Summary_short$Genome[which(PFAMA_HMMsearch_Summary_short$HMM_model_name==Control_domains[4])])]))], rep(NA, Nb_rows-length(NoNAP_Phages[which(names(NoNAP_Phages)%in%PFAMA_HMMsearch_Summary_short$Genome[which(PFAMA_HMMsearch_Summary_short$HMM_model_name==Control_domains[4])])]))),
      "Control_dom_5"=c(GC_content_All$Differential[which(GC_content_All$Phage_Genome_name%in%(names(NoNAP_Phages)[which(names(NoNAP_Phages)%in%PFAMA_HMMsearch_Summary_short$Genome[which(PFAMA_HMMsearch_Summary_short$HMM_model_name==Control_domains[5])])]))], rep(NA, Nb_rows-length(NoNAP_Phages[which(names(NoNAP_Phages)%in%PFAMA_HMMsearch_Summary_short$Genome[which(PFAMA_HMMsearch_Summary_short$HMM_model_name==Control_domains[5])])]))),
      "Control_dom_6"=c(GC_content_All$Differential[which(GC_content_All$Phage_Genome_name%in%(names(NoNAP_Phages)[which(names(NoNAP_Phages)%in%PFAMA_HMMsearch_Summary_short$Genome[which(PFAMA_HMMsearch_Summary_short$HMM_model_name==Control_domains[6])])]))], rep(NA, Nb_rows-length(NoNAP_Phages[which(names(NoNAP_Phages)%in%PFAMA_HMMsearch_Summary_short$Genome[which(PFAMA_HMMsearch_Summary_short$HMM_model_name==Control_domains[6])])]))),
      "Control_dom_7"=c(GC_content_All$Differential[which(GC_content_All$Phage_Genome_name%in%(names(NoNAP_Phages)[which(names(NoNAP_Phages)%in%PFAMA_HMMsearch_Summary_short$Genome[which(PFAMA_HMMsearch_Summary_short$HMM_model_name==Control_domains[7])])]))], rep(NA, Nb_rows-length(NoNAP_Phages[which(names(NoNAP_Phages)%in%PFAMA_HMMsearch_Summary_short$Genome[which(PFAMA_HMMsearch_Summary_short$HMM_model_name==Control_domains[7])])]))),
      "Control_dom_8"=c(GC_content_All$Differential[which(GC_content_All$Phage_Genome_name%in%(names(NoNAP_Phages)[which(names(NoNAP_Phages)%in%PFAMA_HMMsearch_Summary_short$Genome[which(PFAMA_HMMsearch_Summary_short$HMM_model_name==Control_domains[8])])]))], rep(NA, Nb_rows-length(NoNAP_Phages[which(names(NoNAP_Phages)%in%PFAMA_HMMsearch_Summary_short$Genome[which(PFAMA_HMMsearch_Summary_short$HMM_model_name==Control_domains[8])])]))),
      "Control_dom_9"=c(GC_content_All$Differential[which(GC_content_All$Phage_Genome_name%in%(names(NoNAP_Phages)[which(names(NoNAP_Phages)%in%PFAMA_HMMsearch_Summary_short$Genome[which(PFAMA_HMMsearch_Summary_short$HMM_model_name==Control_domains[9])])]))], rep(NA, Nb_rows-length(NoNAP_Phages[which(names(NoNAP_Phages)%in%PFAMA_HMMsearch_Summary_short$Genome[which(PFAMA_HMMsearch_Summary_short$HMM_model_name==Control_domains[9])])]))),
      "Control_dom_10"=c(GC_content_All$Differential[which(GC_content_All$Phage_Genome_name%in%(names(NoNAP_Phages)[which(names(NoNAP_Phages)%in%PFAMA_HMMsearch_Summary_short$Genome[which(PFAMA_HMMsearch_Summary_short$HMM_model_name==Control_domains[10])])]))], rep(NA, Nb_rows-length(NoNAP_Phages[which(names(NoNAP_Phages)%in%PFAMA_HMMsearch_Summary_short$Genome[which(PFAMA_HMMsearch_Summary_short$HMM_model_name==Control_domains[10])])])))
    )
    names(GC_content_NAP[[NAP[i]]])=c(NAP[i], Control_domains)
    
    GC_content_NAP_summary[[NAP[i]]]=data.frame(
      "NAP"=c(GC_content_All$Differential[which(GC_content_All$Phage_Genome_name%in%names(NAP_Genomes))], rep(NA, Nb_rows_summary-length(NAP_Genomes))),
      "Control_Domains"=c(GC_content_All$Differential[which(GC_content_All$Phage_Genome_name%in%(names(NoNAP_Phages)[which(names(NoNAP_Phages)%in%unique(PFAMA_HMMsearch_Summary_short$Genome))]))], rep(NA, Nb_rows_summary-length(NoNAP_Phages[which(names(NoNAP_Phages)%in%PFAMA_HMMsearch_Summary_short$Genome)])))
    )
    names(GC_content_NAP_summary[[NAP[i]]])=c(NAP[i], "Control_Domains")
    
    rm(NAP_Genomes, Nb_rows, Nb_rows_summary, target_value, filtered_data, Control_domains, PFAMA_HMMsearch_Summary_short)
  }
  
  
# Export data for violin plots: data + Mann-Whitney tests
  # dataframes with all NAPs and control domains genome GC content
  # summary df with NAP genome length and all control domains genomes GC contents in one column
  # Mann-whitney statistics
  Statistics=list()
  for (i in 1:length(GC_content_NAP)) {
    print(i)
    Df=do.call(cbind, GC_content_NAP[[i]])
    Df_summary=do.call(cbind, GC_content_NAP_summary[[i]])
    write.csv(Df, file = paste0(Output_Dir, "/", NAP[i], "_and_Ctrldom_JGLRI_GCcontent_details.csv"), row.names = FALSE)
    write.csv(Df_summary, file = paste0(Output_Dir, "/", NAP[i], "_and_Ctrldom_JGLRI_GCcontent_summary.csv"), row.names = FALSE)
    # Mann-Whitney test: NAP phages VS NoNAP CtrlDom phages
    Statistics[[NAP[i]]]=wilcox.test(Df_summary[, 1], Df_summary[, 2], exact = FALSE, conf.int = TRUE)
    rm(Df, Df_summary)
  }
  sink(file = paste0(Output_Dir, "/NAPs_and_Ctrldom_JGLRI_GCcontent_MannWhitney.txt"))
  for (i in seq_along(Statistics)) {
    cat("========================================\n")
    cat("Comparaison :", names(Statistics)[i], "\n")
    cat("========================================\n")
    print(Statistics[[i]])
    cat("\n\n")
  }
  sink()
  
###############################################################################  
# Comparison NAP pop and NoNAP pop (GC content) - Scatterplot + Ancova stat
###############################################################################
  Statistics_ancova=list()
  # Colors
    nap_colors=c("#E8D79F", "#3A9AB2", "#2C7D37", "#B40F20", "gray77")
    names(nap_colors)=c(NAP, "None")
  
  for(i in 1:length(NAP)){
  
    print(NAP[i])
    
    # Reduce GC_content_All to phages encoding the NAP of interest + phages encoding No NAPs at all
    GC_content_All_NAP=as.data.frame(GC_content_All)
    GC_content_All_NAP$NAPs=rep(NA, length(GC_content_All_NAP))
    GC_content_All_NAP$NAPs[which(GC_content_All_NAP$Phage_Genome_name%in%names(All_Main_NAPs_Genomes[[which(names(All_Main_NAPs_Genomes)==NAP[i])]]))]=NAP[i]
    GC_content_All_NAP$NAPs[which(GC_content_All_NAP$Phage_Genome_name%in%names(NoNAP_Phages))]="None"
    GC_content_All_NAP=GC_content_All_NAP[which(!is.na(GC_content_All_NAP$NAPs)), ]
      
    # Scatterplot
    if(NAP[i]!="HU"){
      p=ggplot(GC_content_All_NAP, aes(x=Bacterial_Host_GC_percentage, y=Phage_GC_percentage, color=NAPs)) + 
        
      # Density plots for both 'None' and 1 category of NAP phages + Dots for the NAP phages (1 category)
        stat_density_2d(data=subset(GC_content_All_NAP, NAPs=="None"), aes(fill = ..level..), geom = "polygon", colour = scales::alpha(nap_colors[5], 0.5), linewidth = unit(0.7, "pt")) +
        stat_density_2d(data=subset(GC_content_All_NAP, NAPs==NAP[i]), aes(fill = ..level..), geom = "polygon", colour = scales::alpha(nap_colors[i], 0.5), linewidth = unit(0.7, "pt")) +
        geom_point(data=subset(GC_content_All_NAP, NAPs==NAP[i]), alpha=0.3) +
        
        # Colors
        scale_color_manual(values = scales::alpha(nap_colors, 1)) +
        scale_fill_gradient(low = scales::alpha("white", 0), high = scales::alpha("darkgrey", 0.7)) +
        
        # Scales X and Y
        scale_x_continuous(limits = c(20, 80), breaks = seq(0, 100, by = 10)) +
        scale_y_continuous(limits = c(20, 80), breaks = seq(0, 100, by = 10)) +
        
        # General aspect of the graphic
        ylab("Bacteriophage GC content (%)") +
        xlab("Bacterial Host GC content (%)") +
        theme(
          panel.background = element_blank(),
          axis.line = element_line(colour = "black", linewidth = unit(0.25, "pt"), linetype = "solid"),
          panel.grid.major = element_line(colour = "#C4C4C4", linewidth = unit(0.25, "pt")),
          panel.grid.minor = element_blank(),
          
          # Axes
          axis.title.y = element_text(face = "bold", angle = 90, color = "black"),
          axis.title.x = element_text(face = "bold", color = "black"),
          axis.text.x = element_text(color = "black"),
          axis.text.y = element_text(color = "black"),
          axis.ticks = element_line(color = "black", linewidth = unit(0.25, "pt")),
          axis.ticks.length = unit(0.25, "pt"),
          
          text = element_text(family = "sans", size = 7),
          
          # Legend
          legend.title = element_blank(),
          legend.text = element_text(size = 6, color = "black"),
          legend.key.height = unit(10, "pt"),
          legend.key.width = unit(6, "pt")
        ) +
        
        # Linear regression
        stat_poly_line(data=subset(GC_content_All_NAP, NAPs=="None"), method = "lm", se=FALSE) +
        stat_poly_line(data=subset(GC_content_All_NAP, NAPs==NAP[i]), method = "lm", se=FALSE)
    
    }else if(NAP[i]=="HU"){
      p=ggplot(GC_content_All_NAP, aes(x=Bacterial_Host_GC_percentage, y=Phage_GC_percentage, color=NAPs)) + 
        
        # Density plots for both 'None' and 1 category of NAP phages + Dots for the NAP phages (1 category)
        stat_density_2d(data=subset(GC_content_All_NAP, NAPs=="None"), aes(fill = ..level..), geom = "polygon", colour = scales::alpha(nap_colors[5], 0.5), linewidth = unit(0.7, "pt")) +
        stat_density_2d(data=subset(GC_content_All_NAP, NAPs==NAP[i]), aes(fill = ..level..), geom = "polygon", colour = scales::alpha(nap_colors[i], 0.5), linewidth = unit(0.7, "pt")) +

        # Colors
        scale_color_manual(values = scales::alpha(nap_colors, 1)) +
        scale_fill_gradient(low = scales::alpha("white", 0), high = scales::alpha("darkgrey", 0.7)) +
        
        # Scales X and Y
        scale_x_continuous(limits = c(20, 80), breaks = seq(0, 100, by = 10)) +
        scale_y_continuous(limits = c(20, 80), breaks = seq(0, 100, by = 10)) +
        
        # General aspect of the graphic
        ylab("Bacteriophage GC content (%)") +
        xlab("Bacterial Host GC content (%)") +
        theme(
          panel.background = element_blank(),
          axis.line = element_line(colour = "black", linewidth = unit(0.25, "pt"), linetype = "solid"),
          panel.grid.major = element_line(colour = "#C4C4C4", linewidth = unit(0.25, "pt")),
          panel.grid.minor = element_blank(),
          
          # Axes
          axis.title.y = element_text(face = "bold", angle = 90, color = "black"),
          axis.title.x = element_text(face = "bold", color = "black"),
          axis.text.x = element_text(color = "black"),
          axis.text.y = element_text(color = "black"),
          axis.ticks = element_line(color = "black", linewidth = unit(0.25, "pt")),
          axis.ticks.length = unit(0.25, "pt"),
          
          text = element_text(family = "sans", size = 7),
          
          # Legend
          legend.title = element_blank(),
          legend.text = element_text(size = 6, color = "black"),
          legend.key.height = unit(10, "pt"),
          legend.key.width = unit(6, "pt")
        ) +
        
        # Linear regression
        stat_poly_line(data=subset(GC_content_All_NAP, NAPs=="None"), method = "lm", se=FALSE) +
        stat_poly_line(data=subset(GC_content_All_NAP, NAPs==NAP[i]), method = "lm", se=FALSE)
    }
      
    # Export scatterplot
      ggsave(
        filename = paste0(Output_Dir, "/", NAP[i], "_GCcontent_Scatterplot.pdf"),
        plot = p
      )
    
    # Statistics - ANCOVA test (covariance analysis)
      # Model with interactions
      # Test if the slops of the 2 stat_poly_line are significantly different
      # Transform 'NAP' into factor
        GC_content_All_NAP$NAP=factor(GC_content_All_NAP$NAP)
      # Model to extract slops with interactions
        model=lm(Phage_GC_percentage ~ Bacterial_Host_GC_percentage * NAP, data = GC_content_All_NAP)
        Statistics_ancova[[NAP[i]]]=summary(model)
        
    rm(model, GC_content_All_NAP, p)
  }
    
    
# Export statistics:
  sink(file = paste0(Output_Dir, "/NAPs_vs_NoNAP_JGLRI_GCcontent_Ancova.txt"))
  for (i in seq_along(Statistics_ancova)) {
    cat("========================================\n")
    cat("ANCOVA test (covariance analysis). Comparaison :", names(Statistics_ancova)[i], "\n")
    cat("========================================\n")
    print(Statistics_ancova[[i]])
    cat("\n\n")
  }
  sink()
    
  
  