############################################################################################
# Script from Pauline Misson
# Created on: 26 March 2024
# Goal: NAPs_Abundancy_All_Plots_final.R
########################################################################################################################################################################################

# Goal:
  # 1. Build a GeomPoint plot to show NAPs domains abundances among all PFAM-A domains
  # 2. Build a scatter plot to show correlations between abundances of proteins encoded by Phage AND Bacterial genomes

  # For all plots, each time:
    # All bacteria
    # Only bacterial hosts
    # All bacteriophages
    # All archaea

# PARAMETERS
########################################################################################################################################################################################

rm(list=ls())

# Libraries
  library(data.table)
  library(ggplot2)
  library(dplyr)
  library(smplot2) 
  library(data.table)

# Type of graph and data
  Graph="Scatterplot"   # Phages_Geompoint / Bacteria_Geompoint / Archaea_Geompoint / Scatterplot
    # NB: Scatterplot can only be processed after "Phages_Geompoint"
  With_Prophages="No"   # Yes / No
    # with or without NAPs encoded by prophages or proviruses from the DBProka

# Input_Files
  if(Graph=="Phages_Geompoint"){
    # HMMsearch outputs
    NAP_HMMsearch_Summary=read.csv(file = "/Users/pmisson/Documents/Bioinformatics/HMMSEARCH_RESULTS/JGLRI_All/NAPs_JGLRI_HMMsearch_summary.csv", header = TRUE)
    PFAMA_HMMsearch=read.csv(file = "/Users/pmisson/Documents/Bioinformatics/HMMSEARCH_RESULTS/JGLRI_All/PFAMA_no9NAPs/PFAMA_no9NAPs_JGLRI_HMMsearch_summary.csv", header = TRUE)
      # Reduce HMMsearch results to minimum + add a column for NAP
      NAP_HMMsearch_Summary=NAP_HMMsearch_Summary[which(NAP_HMMsearch_Summary$Final_DBPhage_clean=="Yes"), ]
      NAP_HMMsearch_Summary=as.data.frame(cbind(Genome=NAP_HMMsearch_Summary$Genome, Domain=NAP_HMMsearch_Summary$NAP))
      NAP_HMMsearch_Summary$NAP=rep("Yes", length(NAP_HMMsearch_Summary$Genome))
      PFAMA_HMMsearch=PFAMA_HMMsearch[which(PFAMA_HMMsearch$Final_DBPhage_clean=="Yes"), ]
    # Number of genomes
    JGLRI_DB_Summary=read.csv(file = "/Users/pmisson/Documents/Bioinformatics/SEQUENCE_DB/JGLRI/FINAL_DB/JGLRI_Summary_Databases_concatSeq.csv", header = TRUE)
      Genomes_total_number=length(unique(JGLRI_DB_Summary$Genome_name[which(JGLRI_DB_Summary$Final_DBPhage_clean=="Yes")]))
      rm(JGLRI_DB_Summary)
  
    # Outputs
    All_Domains_Summary_Output="/Users/pmisson/Documents/Bioinformatics/HMMSEARCH_RESULTS/JGLRI_All/Abundancy/JGLRI_NAPs_PFAMA_Abundancy.csv"
    
  }else if(Graph%in%c("Bacteria_Geompoint", "Archaea_Geompoint", "Scatterplot")){
    # HMMsearch outputs
    PFAMA_HMMsearch=fread(file = "/Users/pmisson/Documents/Bioinformatics/HMMSEARCH_RESULTS/BACTERIA/DBProka_Final_2024/PFAMA/Pfam-A_summary.tsv")
    NAP_HMMsearch_Summary=read.csv(file = "/Users/pmisson/Documents/Bioinformatics/HMMSEARCH_RESULTS/BACTERIA/DBProka_Final_2024/NAPs_DBProka_HMMsearch_summary.csv", header = TRUE)
    # To remove NAPs predicted to be encoded by prophages
    if(With_Prophages=="No"){
      NAP_Coordinates_Summary=read.csv(file = "/Users/pmisson/Documents/Bioinformatics/SEQUENCE_DB/DBProka/FINAL_DB/All_NAPs_Coordinates.csv", header = TRUE)
      NAP_Coordinates_Summary=NAP_Coordinates_Summary[which(NAP_Coordinates_Summary$Encoded_by_predicted_prophage=="No"), ]
      print(table(NAP_Coordinates_Summary$Protein_name%in%NAP_HMMsearch_Summary$Protein))
      NAP_HMMsearch_Summary=NAP_HMMsearch_Summary[which(NAP_HMMsearch_Summary$Protein%in%NAP_Coordinates_Summary$Protein_name), ]
    }
    # Reduce HMMsearch results to minimum + add a column for NAP
    NAP_HMMsearch_Summary=NAP_HMMsearch_Summary[which(NAP_HMMsearch_Summary$Genome_in_final_DB=="Yes"), ]
    NAP_HMMsearch_Summary=as.data.frame(cbind(Genome=NAP_HMMsearch_Summary$Genome, Domain=NAP_HMMsearch_Summary$NAP))
    NAP_HMMsearch_Summary$NAP=rep("Yes", length(NAP_HMMsearch_Summary$Genome))
    # Metadata of DBProka
    DBProka_Summary=read.csv(file = "/Users/pmisson/Documents/Bioinformatics/SEQUENCE_DB/DBProka/FINAL_DB/DBProka_Summary.csv", header = TRUE)
    if(Graph%in%c("Bacteria_Geompoint", "Scatterplot")){
      DBProka_Summary=DBProka_Summary[grep(pattern = "d__Bacteria", DBProka_Summary$Taxonomy), ]
      DBProka_Summary=DBProka_Summary[which(DBProka_Summary$Final_DBProka_clean=="Yes"), ]
      # Reduce PFAMA HMMsearch and NAP_HMMsearch_Summary results to bacteria 
      print(table(DBProka_Summary$Assembly%in%PFAMA_HMMsearch$assembly_accession))
      PFAMA_HMMsearch=PFAMA_HMMsearch[which(PFAMA_HMMsearch$assembly_accession%in%DBProka_Summary$Assembly), ]
      NAP_HMMsearch_Summary=NAP_HMMsearch_Summary[which(NAP_HMMsearch_Summary$Genome%in%DBProka_Summary$Assembly), ]
      # For Scatterplot reduce PFAMA HMMsearch results, NAP_HMMsearch_Summary and DBProka_Summary to bacterial hosts
      if(Graph=="Scatterplot"){
        # Extract Genus of all predicted bacterial hosts
        Bacterial_Hosts=read.csv(file = "/Users/pmisson/Documents/Bioinformatics/HOST_PREDICTION/JGLRI/FINAL_DB/JGLRI_All_Host_Genus.csv", header = TRUE)
        Bacterial_Hosts_Genus=unname(unique(sapply(Bacterial_Hosts$Host.genus, function(x) unlist(strsplit(x, "g__")[[1]][2]))))
        rm(Bacterial_Hosts)
        # Extract accession numbers of bacterial hosts
        DBProka_Metadata=read.csv(file = "/Users/pmisson/Documents/Bioinformatics/METADATA/DBProka/gtdb_metadata_v214.csv", header = TRUE)
        DBProka_Metadata_reduced=as.data.frame(cbind(DBProka_Metadata$accession, DBProka_Metadata$gtdb_taxonomy))
        colnames(DBProka_Metadata_reduced)=c("accession", "gtdb_taxonomy")
        DBProka_Metadata_reduced$accession=sapply(DBProka_Metadata_reduced$accession, function(x) unlist(strsplit(x, "GB_|RS_")[[1]][2]))
        rm(DBProka_Metadata)
        Extract_Phylo=function(x){
          result=unlist(gsub(pattern="[a-z]*__", replacement="", unlist(strsplit(x, ";"))))
          if(length(result)==0){
            result=rep(NA, 7)
          }
          if(length(result)==1){
            if(is.na(result)){
              result=rep(NA, 7)
            }
          }
          if(length(result)==6){
            result=c(result, NA)
          }
          names(result)=c("Domain_i", "Phylum_i", "Class_i", "Order_i", "Family_i", "Genus_i", "Species_i")
          result
        }
        DBProka_Metadata_reduced_Phylo=sapply(DBProka_Metadata_reduced$gtdb_taxonomy, Extract_Phylo)
        DBProka_Metadata_reduced$Domain=DBProka_Metadata_reduced_Phylo["Domain_i", ]
        DBProka_Metadata_reduced$Genus=DBProka_Metadata_reduced_Phylo["Genus_i", ]
        DBProka_Metadata_reduced=DBProka_Metadata_reduced[which(DBProka_Metadata_reduced$Domain=="Bacteria"), ]
        DBProka_Metadata_reduced=DBProka_Metadata_reduced[which(DBProka_Metadata_reduced$Genus%in%Bacterial_Hosts_Genus), ]
        DBProka_Metadata_reduced=DBProka_Metadata_reduced[which(DBProka_Metadata_reduced$accession%in%DBProka_Summary$Assembly), ]
        # Cleaned PFAMA_HMMsearch to keep bacterial hosts information only
        print(table(DBProka_Metadata_reduced$accession%in%PFAMA_HMMsearch$assembly_accession))
        PFAMA_HMMsearch=PFAMA_HMMsearch[which(PFAMA_HMMsearch$assembly_accession%in%DBProka_Metadata_reduced$accession), ]
        # Cleaned NAP_HMMsearch_Summary to keep bacterial hosts information only
        NAP_HMMsearch_Summary=NAP_HMMsearch_Summary[which(NAP_HMMsearch_Summary$Genome%in%DBProka_Summary$Assembly), ]
        # Cleaned DBProka_Summary to keep bacterial hosts information only
        print(table(DBProka_Metadata_reduced$accession%in%DBProka_Summary$Assembly))
        DBProka_Summary=DBProka_Summary[which(DBProka_Summary$Assembly%in%DBProka_Metadata_reduced$accession), ]
      # For Scatterplot, download JGLRI_NAPs_PFAMA_Abundancy.csv made previously for the phage database
        JGLRI_NAPs_PFAMA_Abundancy=read.csv(file = "/Users/pmisson/Documents/Bioinformatics/HMMSEARCH_RESULTS/JGLRI_All/Abundancy/JGLRI_NAPs_PFAMA_Abundancy.csv", header = TRUE)
      }
      # Number of genomes
      Genomes_total_number=length(unique(DBProka_Summary$Assembly))
      # Outputs
      if(Graph=="Bacteria_Geompoint"){
        if(With_Prophages=="Yes"){
          All_Domains_Summary_Output="/Users/pmisson/Documents/Bioinformatics/HMMSEARCH_RESULTS/BACTERIA/DBProka_Final_2024/Abundancy/DBProka_Bacteria_NAPs_PFAMA_Abundancy.csv"
        }else if(With_Prophages=="No"){
          All_Domains_Summary_Output="/Users/pmisson/Documents/Bioinformatics/HMMSEARCH_RESULTS/BACTERIA/DBProka_Final_2024/Abundancy/DBProka_Bacteria_NAPs_PFAMA_Abundancy_noProphages.csv"
        }
      }else if(Graph=="Scatterplot"){
        if(With_Prophages=="Yes"){
          All_Domains_Summary_Output="/Users/pmisson/Documents/Bioinformatics/HMMSEARCH_RESULTS/DBProka_JGLRI_final/Abundancy/JGLRI_DBProka_BacterialHosts_NAPs_PFAMA_Abundancy_Scatterplot.csv"
        }else if(With_Prophages=="No"){
          All_Domains_Summary_Output="/Users/pmisson/Documents/Bioinformatics/HMMSEARCH_RESULTS/DBProka_JGLRI_final/Abundancy/JGLRI_DBProka_BacterialHosts_NAPs_PFAMA_Abundancy_Scatterplot_noProphages.csv"
        }
      }
    }else if(Graph=="Archaea_Geompoint"){
      DBProka_Summary=DBProka_Summary[grep(pattern = "d__Archaea", DBProka_Summary$Taxonomy), ]
      DBProka_Summary=DBProka_Summary[which(DBProka_Summary$Final_DBProka_clean=="Yes"), ]
      # Reduce PFAMA HMMsearch and NAP_HMMsearch_Summary results to archaea 
      print(table(DBProka_Summary$Assembly%in%PFAMA_HMMsearch$assembly_accession))
      PFAMA_HMMsearch=PFAMA_HMMsearch[which(PFAMA_HMMsearch$assembly_accession%in%DBProka_Summary$Assembly), ]
      NAP_HMMsearch_Summary=NAP_HMMsearch_Summary[which(NAP_HMMsearch_Summary$Genome%in%DBProka_Summary$Assembly), ]
      # Number of genomes
      Genomes_total_number=length(unique(DBProka_Summary$Assembly))
      # Outputs
      if(With_Prophages=="Yes"){
        All_Domains_Summary_Output="/Users/pmisson/Documents/Bioinformatics/HMMSEARCH_RESULTS/BACTERIA/DBProka_Final_2024/Abundancy/DBProka_Archaea_NAPs_PFAMA_Abundancy.csv"
      }else if(With_Prophages=="No"){
        All_Domains_Summary_Output="/Users/pmisson/Documents/Bioinformatics/HMMSEARCH_RESULTS/BACTERIA/DBProka_Final_2024/Abundancy/DBProka_Archaea_NAPs_PFAMA_Abundancy_noProviruses.csv"
      }
    }
  }
        
########################################################################################################################################################################################    

# Prepare All_Domains_Summary dataframe
  
  # For Geompoint graph
    # col1: Domain
    # col2: Genomes_percentage
    # col3: NAPs (Yes or No)
    # col4: Percentiles
  
  # For Scatterplot graph
    # col1: Domain
    # col2: Bacterial_Hosts_Genomes_percentage
    # col3: NAPs (Yes or No)
    # col4: Phage_Genomes_percentage

  if(Graph=="Phages_Geompoint"){
    # Reduce HMMsearch results to minimum + add a column for NAP
    #PFAMA_HMMsearch=PFAMA_HMMsearch[which(PFAMA_HMMsearch$Final_DBPhage_clean=="Yes"), ]
    PFAMA_HMMsearch=as.data.frame(cbind(Genome=PFAMA_HMMsearch$Genome, Domain=PFAMA_HMMsearch$HMM_model_name))
    PFAMA_HMMsearch$NAP=rep("No", length(PFAMA_HMMsearch$Genome))
    # Concatenate PFAMA and NAP results
    All_Domains_HMMsearch=rbind(PFAMA_HMMsearch, NAP_HMMsearch_Summary)
    # Make the dataframe unique (we don't care here if a genome encode several times the same domain)
    All_Domains_HMMsearch=unique(All_Domains_HMMsearch)
    # Percentage of genomes encoding each domain
    All_Domains_Summary=as.data.frame(table(All_Domains_HMMsearch$Domain))
    colnames(All_Domains_Summary)=c("Domain", "Genomes_percentage")
    All_Domains_Summary$Genomes_percentage=(All_Domains_Summary$Genomes_percentage/Genomes_total_number)*100
    # Add NAP column
    All_Domains_Summary$NAP=rep("No", length(All_Domains_Summary$Domain))
    All_Domains_Summary$NAP[which(All_Domains_Summary$Domain%in%All_Domains_HMMsearch$Domain[which(All_Domains_HMMsearch$NAP=="Yes")])]="Yes"
    
  }else if(Graph%in%c("Bacteria_Geompoint", "Archaea_Geompoint", "Scatterplot")){
    # NAPs
      # Keep only NAPs that are encoded by genomes from the final db
      NAP_HMMsearch_Summary=NAP_HMMsearch_Summary[which(NAP_HMMsearch_Summary$Genome%in%DBProka_Summary$Assembly), ]
      # Make the dataframe unique (we don't care here if a genome encode several times the same domain)
      NAP_HMMsearch_Summary=unique(NAP_HMMsearch_Summary)
      # Percentage of genomes encoding each domain
      NAP_HMMsearch_Summary_percent=as.data.frame(table(NAP_HMMsearch_Summary$Domain))
      if(Graph=="Scatterplot"){
        colnames(NAP_HMMsearch_Summary_percent)=c("Domain", "Bacterial_Hosts_Genomes_percentage")
        NAP_HMMsearch_Summary_percent$Bacterial_Hosts_Genomes_percentage=(NAP_HMMsearch_Summary_percent$Bacterial_Hosts_Genomes_percentage/Genomes_total_number)*100
      }else{
        colnames(NAP_HMMsearch_Summary_percent)=c("Domain", "Genomes_percentage")
        NAP_HMMsearch_Summary_percent$Genomes_percentage=(NAP_HMMsearch_Summary_percent$Genomes_percentage/Genomes_total_number)*100
      }
      # Add NAP column
      NAP_HMMsearch_Summary_percent$NAP=rep("Yes", length(NAP_HMMsearch_Summary_percent$Domain))
      rm(NAP_HMMsearch_Summary)
    # PFAMA
      # Remove from PFAMA_HMMsearch the columns containing the results for HMM models that have been used for NAPs 
      PFAMA_HMMsearch=as.data.frame(PFAMA_HMMsearch)
      PFAMA_HMMsearch=PFAMA_HMMsearch[, which(!colnames(PFAMA_HMMsearch)%in%c("Bac_DNA_binding", "Histone_HNS", "Lsr2", "CBFD_NFYB_HMF", "Hc1", "Cren7", "Alba", "Histone", "DUF1931"))]
      # Percentage of genomes encoding each domain
      PFAMA_HMMsearch_Summary=vector("list", length(colnames(PFAMA_HMMsearch)))
      if(Graph=="Scatterplot"){
        for(i in 3:length(colnames(PFAMA_HMMsearch))){
          #print(i)
          PFAMA_HMMsearch_Summary[[i]]=data.frame(
            Domain = colnames(PFAMA_HMMsearch)[i],
            Bacterial_Hosts_Genomes_percentage = (sum(PFAMA_HMMsearch[[i]]>0)/Genomes_total_number)*100
          )
        }
      }else{
        for(i in 3:length(colnames(PFAMA_HMMsearch))){
          #print(i)
          PFAMA_HMMsearch_Summary[[i]]=data.frame(
            Domain = colnames(PFAMA_HMMsearch)[i],
            Genomes_percentage = (sum(PFAMA_HMMsearch[[i]]>0)/Genomes_total_number)*100
          )
        }
      }
      PFAMA_HMMsearch_Summary=do.call(rbind, PFAMA_HMMsearch_Summary)
      PFAMA_HMMsearch_Summary$NAP=rep("No", length(PFAMA_HMMsearch_Summary$Domain))
      rm(PFAMA_HMMsearch)
    # Concatenate both NAP and PFAMA dataframes
      All_Domains_Summary=rbind(NAP_HMMsearch_Summary_percent, PFAMA_HMMsearch_Summary)
  }
    
  if(Graph%in%c("Phages_Geompoint", "Bacteria_Geompoint", "Archaea_Geompoint")){
  # Remove domains that have a Genomes_percentage of 0
    All_Domains_Summary=All_Domains_Summary[which(All_Domains_Summary$Genomes_percentage>0), ]
  # Arrange results from minimum to maximum
    All_Domains_Summary=All_Domains_Summary[order(All_Domains_Summary$Genomes_percentage, decreasing = FALSE), ]
    All_Domains_Summary$Domain=factor(All_Domains_Summary$Domain, levels = unique(All_Domains_Summary$Domain))
  # Percentiles
    All_Domains_Summary$percentile=ecdf(All_Domains_Summary$Genomes_percentage)(All_Domains_Summary$Genomes_percentage) * 100
    
  }else if(Graph=="Scatterplot"){
  # Concatenate Phage and Bacterial hosts dataframes
    All_Domains_Summary=merge(All_Domains_Summary, JGLRI_NAPs_PFAMA_Abundancy[, c(1, 2)], by = "Domain", all.x = TRUE)    
    colnames(All_Domains_Summary)[4]="Phage_Genomes_percentage"
  # Replace NA by 0
    All_Domains_Summary$Bacterial_Hosts_Genomes_percentage[which(is.na(All_Domains_Summary$Bacterial_Hosts_Genomes_percentage))]=0
    All_Domains_Summary$Phage_Genomes_percentage[which(is.na(All_Domains_Summary$Phage_Genomes_percentage))]=0
  # Remove domains that have a Bacterial_Hosts_Genomes_percentage and a Phage_Genomes_percentage of 0
    All_Domains_Summary=All_Domains_Summary[-which(All_Domains_Summary$Bacterial_Hosts_Genomes_percentage==0 & All_Domains_Summary$Phage_Genomes_percentage==0), ]
  }
    
# Export All_Domains_Summary table
  write.csv(All_Domains_Summary, file = All_Domains_Summary_Output, row.names = FALSE)
  
  
# Graphic  
  if(Graph%in%c("Phages_Geompoint", "Bacteria_Geompoint", "Archaea_Geompoint")){
    ggplot(data=All_Domains_Summary, aes(x=Domain, y=Genomes_percentage, color=NAP, alpha=NAP)) +
      geom_point() +
      geom_point(data=subset(All_Domains_Summary, NAP=="Yes"), size=3) +
      scale_color_manual(values=c("black", "red")) +
      scale_alpha_discrete(range = c(0.2, 1)) +
      geom_text(data=subset(All_Domains_Summary, NAP=="Yes"), aes(y=Genomes_percentage+0.5, label=Domain)) +
      scale_y_continuous(breaks=c(seq(0, 10, 2), seq(10, max(All_Domains_Summary$Genomes_percentage), 10)), trans="sqrt", expand = c(0.05, 0.05)) + # scale for Phages
      #scale_y_continuous(breaks=c(seq(0, 10, 10), seq(20, 100, 20)), expand = c(0.05, 0.05)) + # scale for Bacteria and Archaea
      scale_x_discrete(expand = c(0.05, 0.05)) +
      theme(
        panel.background = element_rect(fill = "white", colour = "gray77", linetype = "solid"),
        panel.grid.major.y = element_line(linewidth = 0.5, linetype = 'solid', colour = "gray77"),
        panel.grid.major.x = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line = element_line(colour = "black", linewidth = 1, linetype = "solid"),
        aspect.ratio = 1/2
      ) +
      coord_cartesian(
        clip = "off",   # Permet de voir des éléments en dehors des limites
        ylim = c(-1, max(All_Domains_Summary$Genomes_percentage) + 2), # Ajoute un espace au-dessus pour l'axe y
        xlim = c(-1, length(unique(All_Domains_Summary$Domain)) + 1)  # Ajoute un espace pour l'axe x
      ) +
      ylab("Bacteriophages (%)") +
      #ylab("Bacteria (%)") +
      #ylab("Archaea (%)") +
      xlab("PFAM Domains") +
      theme(
        plot.title = element_text(face = "bold", family="sans", hjust = 0.5),
        axis.title.y = element_text(face = "bold", family="sans", angle = 90),
        axis.title.x = element_text(face = "bold", family="sans"),
        axis.text.x = element_blank(),
        axis.ticks.x=element_blank(),
        text = element_text(family="sans", size=18)
      )
    
  }else if(Graph=="Scatterplot"){
    ggplot(All_Domains_Summary, aes(x=Bacterial_Hosts_Genomes_percentage, y=Phage_Genomes_percentage, color=NAP, alpha=NAP)) + 
      geom_point(size=3) +
      geom_point(data=subset(All_Domains_Summary,NAP=="Yes"), size=3) +
      scale_color_manual(values=c("black", "red")) +
      scale_y_log10(expand = c(0.05, 0.05)) +
      scale_x_log10(expand = c(0.05, 0.05), limits = c(0.1, 100)) +
      #sm_statCorr(color = 'red', corr_method="spearman") + # Spearman correlation
      geom_smooth(se=FALSE) + # Loess method
      #scale_y_continuous(limits = c(0, 4)) +
      #scale_x_continuous(limits = c(0, 1)) +
      geom_text(data=subset(All_Domains_Summary, NAP=="Yes"), aes(x=Bacterial_Hosts_Genomes_percentage+0.01, y=Phage_Genomes_percentage+0.001, label=Domain)) +
      theme(
        panel.background = element_rect(fill = "white"),
        panel.grid.minor = element_blank(),
        axis.line = element_line(colour = "black", linewidth = 0.5, linetype = "solid"),
        aspect.ratio = 1
      ) +
      ylab("Bacteriophages (%)") +
      xlab("Predicted bacterial hosts (%)") +
      theme(
        plot.title = element_text(family="sans", hjust = 0.5, size=15),
        axis.title.y = element_text(family="sans", angle = 90),
        axis.title.x = element_text(family="sans"),
        #axis.text.y = element_blank(),
        #axis.ticks.y=element_blank(),
        text = element_text(family="sans", size=15)
      ) 
  }
  
  
