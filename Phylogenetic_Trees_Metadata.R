###############################################################################
# Script from Pauline Misson
# Created on: 26 August 2026
# Title: Phylogenetic_Trees_Metadata.R
###############################################################################

# Goal:
  # From the tree labels, extract information to highlight (using ITOL):
    # Domains = Phages / Bacteria / Archaea
    # Bacterial/Archaeal Phylogeny (Phyla, Classes, Orders, Families)
    # Hosts phylogeny (Phyla, Classes, Orders, Families)
    # Phage lifestyle (temperate / virulent)


# PARAMETERS
###############################################################################

rm(list=ls())

# Libraries
  library(ggplot2)
  library(dplyr)
  library(stringr)
  library(ape)

# NAP
  NAPs=c("HU", "Hc1", "Lsr2")

# Input_Files
  # Protein tree
    HU_Tree_File="/Users/pmisson/Documents/Bioinformatics/PHYLOGENY/DBProka_JGLRI/HU/HU_JGLRI_DBProka_FastTree.tree"
    Hc1_Tree_File="/Users/pmisson/Documents/Bioinformatics/PHYLOGENY/DBProka_JGLRI/Hc1/Hc1_JGLRI_DBProka_FastTree.tree"
    Lsr2_Tree_File="/Users/pmisson/Documents/Bioinformatics/PHYLOGENY/DBProka_JGLRI/Lsr2/Lsr2_JGLRI_DBProka_FastTree.tree"
    Input_Tree_Files=c("HU"=HU_Tree_File, "Hc1"=Hc1_Tree_File, "Lsr2"=Lsr2_Tree_File)
  # DB NAP Summaries
    JGLRI_NAP_Summary=read.csv(file = "/Users/pmisson/Documents/Bioinformatics/HMMSEARCH_RESULTS/JGLRI_All/NAPs_JGLRI_HMMsearch_summary.csv", header = TRUE)
      JGLRI_NAP_Summary=JGLRI_NAP_Summary[which(JGLRI_NAP_Summary$Final_DBPhage_clean=="Yes"), ]
    DBProka_NAP_Summary=read.csv(file = "/Users/pmisson/Documents/Bioinformatics/SEQUENCE_DB/DBProka/FINAL_DB/All_NAPs_Coordinates.csv", header = TRUE)
      DBProka_NAP_Summary=DBProka_NAP_Summary[which(DBProka_NAP_Summary$Genome_in_final_DB=="Yes"), ]
    DBProka_DB_Summary=read.csv(file = "/Users/pmisson/Documents/Bioinformatics/SEQUENCE_DB/DBProka/FINAL_DB/DBProka_Summary.csv", header = TRUE)
  # JGLRI Lifestyles
    JGLRI_Lifestyle=read.csv(file = "/Users/pmisson/Documents/Bioinformatics/PHAGE_TYPE/JGLRI/FINAL_DB/JGLRI_Lifestyle_clean.csv", header = TRUE)
  # Bacterial host prediction
    JGLRI_Host_Prediction=read.csv(file = "/Users/pmisson/Documents/Bioinformatics/HOST_PREDICTION/JGLRI/FINAL_DB/JGLRI_All_Host_Genus_updated_phylo_v214.csv", header = TRUE)

# Outputs
  # Output directory
    HU_Outputs_Dir="/Users/pmisson/Documents/Bioinformatics/PHYLOGENY/DBProka_JGLRI/HU/Annotations"
    Hc1_Outputs_Dir="/Users/pmisson/Documents/Bioinformatics/PHYLOGENY/DBProka_JGLRI/Hc1/Annotations"
    Lsr2_Outputs_Dir="/Users/pmisson/Documents/Bioinformatics/PHYLOGENY/DBProka_JGLRI/Lsr2/Annotations"
    Outputs_Dir=c("HU"=HU_Outputs_Dir, "Hc1"=Hc1_Outputs_Dir, "Lsr2"=Lsr2_Outputs_Dir)
 
###############################################################################

Extract_Domain_DBProka_Phylo=function(x){
  domain=unlist(strsplit(x, ";")[[1]][1])
  domain=unlist(strsplit(domain, "d__")[[1]][2])
  domain
}
    
extract_common_taxa <- function(x, prefix) {
  predictions <- str_split(x, "\\s*/\\s*")[[1]]
  values <- str_extract(
    predictions,
    paste0("(?<=", prefix, "__)[^;]+")
  )
  if (all(is.na(values))) {
    return(NA_character_)
  }
  if (!any(is.na(values)) && length(unique(values)) == 1) {
    return(values[1])
  }
  return("several")
}

Attribute_Domain_colors=function(x){
  if(is.na(x) | x=="several"){
    Color=NA
  }else if(x=="Bacteria"){
    Color="#005EA6"
  }else if(x=="Archaea"){
    Color="#F4C430"
  }else if(x=="Bacteriophage"){
    Color="#DD1F1C"
  }else if(x=="Predicted_Virus"){
    Color="#B0D8FF"
  }
  Color
}

Attribute_Phylogeny_colors=function(DBProka_Phylo_submitted, Phage_Host_Phylo_submitted){
  # Save names of all unique Phyla (DBProka + Phage hosts)
  All_unique_Cat=unique(c(DBProka_Phylo_submitted, Phage_Host_Phylo_submitted))
  if(any(which(All_unique_Cat=="several"))){
    All_unique_Cat[which(All_unique_Cat=="several")]=NA
  }
  All_unique_Cat=All_unique_Cat[!is.na(All_unique_Cat)]
  # Attribute a color ID to each unique category of phylogeny
  Gradient=rainbow(length(All_unique_Cat))
  # Find DBProka and Phage Hosts phylogeny in All_unique_Cat
  Indice_DBProka=match(DBProka_Phylo_submitted, All_unique_Cat)
  Indice_PhageHost=match(Phage_Host_Phylo_submitted, All_unique_Cat)
  # Attribute the right color ID to each Phylogeny group of DBProka and Phage Hosts
  Color_DBProka=ifelse(!is.na(Indice_DBProka), Gradient[Indice_DBProka], NA)
  Color_PhageHost=ifelse(!is.na(Indice_PhageHost), Gradient[Indice_PhageHost], NA)
  # Results
  return(list(Color_DBProka = Color_DBProka, Color_PhageHost = Color_PhageHost))
}
    
Attribute_Phage_Phylogeny_colors=function(x){
  if(is.na(x)){
    Color=NA
  }else if(x=="unknown"){
    Color=NA
  }else if(x=="temperate"){
    Color="#006400"
  }else if(x=="virulent"){
    Color="#C80815"
  }
  Color
}
    
    
for(i in 1:length(NAPs)){
  
  print(NAPs[i])
    
# Leave names
  InputTree=read.tree(Input_Tree_Files[which(names(Input_Tree_Files)==NAPs[i])])
  LeavesNames=InputTree$tip.label
  # Identify bacterial and phage proteins from ITOL_tree_Labels
    Phage_Proteins=LeavesNames[which(LeavesNames%in%JGLRI_NAP_Summary$Protein)]
    Bacterial_Proteins=LeavesNames[which(LeavesNames%in%DBProka_NAP_Summary$Protein_name)]
    # Check that all proteins are found
      print("All proteins found:")
      print(length(LeavesNames)==sum(length(Phage_Proteins), length(Bacterial_Proteins)))
      # TRUE
      
# Clean inputs
  JGLRI_NAP_Summary_short=JGLRI_NAP_Summary[which(JGLRI_NAP_Summary$NAP==NAPs[i]), ]
  DBProka_NAP_Summary_short=DBProka_NAP_Summary[which(DBProka_NAP_Summary$NAP==NAPs[i]), ]
  JGLRI_Lifestyle_short=as.data.frame(cbind("Contig"=JGLRI_Lifestyle$Contig, "Phage_Lifestyle"=JGLRI_Lifestyle$Pred))
  
# Prepare ITOL_tree_new_Labels_Tab
  # Column 1: Protein
  # Column 2: Genome_name
  # Column 3: Genome_ID
  # Column 4: Database
  # Column 5: Domain
  # Column 6: Phylum
  # Column 7: Class
  # Column 8: Order
  # Column 9: Family
  # Column 10: Genus
  # Column 11: Species
  # Column 12: Host_Domain
  # Column 13: Host_Phylum
  # Column 14: Host_Class
  # Column 15: Host_Order
  # Column 16: Host_Family
  # Column 17: Host_Genus
  # Column 18: Phage_Lifestyle
  
# JGLRI NAP summary
  # Clean JGLRI_NAP_Summary_short to keep just columns of interest
    JGLRI_NAP_Summary_short=as.data.frame(cbind("Protein"=JGLRI_NAP_Summary_short$Protein, "Genome_name"=JGLRI_NAP_Summary_short$Genome, "Phage_Host"=JGLRI_NAP_Summary_short$iPHoP_prediction))
  # Add column for lifestyle
    print("All JGLRI Genomes identified:")
    print(table(JGLRI_NAP_Summary_short$Genome_name%in%JGLRI_Lifestyle_short$Contig))
    JGLRI_NAP_Summary_short=merge(JGLRI_NAP_Summary_short, JGLRI_Lifestyle_short, by.x="Genome_name", by.y="Contig", all.x=TRUE)
  # Add a column for Genome ID
    JGLRI_NAP_Summary_short$Genome_ID=sapply(JGLRI_NAP_Summary_short$Genome_name, function(x) unlist(strsplit(x, "\\$")[[1]][2]))
  # Add a column for Database
    JGLRI_NAP_Summary_short$Database=rep("JGLRI", length(JGLRI_NAP_Summary_short$Protein))
  # Add a column for Domain
    JGLRI_NAP_Summary_short$Domain=rep("Bacteriophage", length(JGLRI_NAP_Summary_short$Protein))
  # Add a column for DBProka Phylo
    JGLRI_NAP_Summary_short$DBProka_Phylo=rep(NA, length(JGLRI_NAP_Summary_short$Protein))
  rm(JGLRI_Lifestyle_short)
    
# DBProka NAP summary
  # Clean DBProka_NAP_Summary_short to keep only information of interest
    DBProka_NAP_Summary_short=as.data.frame(cbind("Protein"=DBProka_NAP_Summary_short$Protein_name, "Genome_ID"=DBProka_NAP_Summary_short$genome_id, "Genome_name"=DBProka_NAP_Summary_short$genome_id, "Database"=rep("DBProka", length(DBProka_NAP_Summary_short$Protein_name))))
  # Add column about DBProka_Phylo
    # reduce DBProka_DB_Summary to essential information
    DBProka_DB_Summary_short=as.data.frame(cbind("Assembly"=DBProka_DB_Summary$Assembly, "DBProka_Phylo"=DBProka_DB_Summary$Taxonomy))
    print("All DBProka assemblies identified:")
    print(table(DBProka_NAP_Summary_short$Genome_ID%in%DBProka_DB_Summary_short$Assembly))
    DBProka_NAP_Summary_short=merge(DBProka_NAP_Summary_short, DBProka_DB_Summary_short, by.x="Genome_ID", by.y="Assembly", all.x=TRUE)
  # Add a column about Domain
    # For Bacteria and Archaea
      DBProka_NAP_Summary_short$Domain=sapply(DBProka_NAP_Summary_short$DBProka_Phylo, Extract_Domain_DBProka_Phylo)
    # And for prophages/proviruses
      DBProka_NAP_Prophages=DBProka_NAP_Summary$Protein_name[which(DBProka_NAP_Summary$Encoded_by_predicted_prophage=="Yes")]
      if(length(DBProka_NAP_Prophages)>0){
        DBProka_NAP_Summary_short$Domain[which(DBProka_NAP_Summary_short$Protein%in%DBProka_NAP_Prophages)]="Predicted_Virus"
      }
      rm(DBProka_NAP_Prophages)
  # Add a column for 'Phage_Host'
    DBProka_NAP_Summary_short$Phage_Host=rep(NA, length(DBProka_NAP_Summary_short$Genome_ID))
  # Add a column 'Phage_Lifestyle'
    DBProka_NAP_Summary_short$Phage_Lifestyle=rep(NA, length(DBProka_NAP_Summary_short$Genome_ID))
  rm(DBProka_DB_Summary_short)
    
# Merge DBProka and JGLRI NAP summaries
  All_NAP_Summary=as.data.frame(rbind(DBProka_NAP_Summary_short, JGLRI_NAP_Summary_short))
  rm(DBProka_NAP_Summary_short, JGLRI_NAP_Summary_short)
  
# Detail Phage_Host Phylogeny and DBProka_Phylo
  All_NAP_Summary=All_NAP_Summary %>%
    mutate(
      Phylum  = str_extract(DBProka_Phylo, "(?<=p__)[^;]+"),
      Class   = str_extract(DBProka_Phylo, "(?<=c__)[^;]+"),
      Order   = str_extract(DBProka_Phylo, "(?<=o__)[^;]+"),
      Family  = str_extract(DBProka_Phylo, "(?<=f__)[^;]+"),
      Genus   = str_extract(DBProka_Phylo, "(?<=g__)[^;]+"),
      Species = str_extract(DBProka_Phylo, "(?<=s__)[^;]+")
    )
  All_NAP_Summary <- All_NAP_Summary %>%
    rowwise() %>%
    mutate(
      Host_Domain = extract_common_taxa(Phage_Host, "d"),
      Host_Phylum = extract_common_taxa(Phage_Host, "p"),
      Host_Class  = extract_common_taxa(Phage_Host, "c"),
      Host_Order  = extract_common_taxa(Phage_Host, "o"),
      Host_Family = extract_common_taxa(Phage_Host, "f"),
      Host_Genus  = extract_common_taxa(Phage_Host, "g")
    ) %>%
    ungroup()
  
# Add a column for new labels
  All_NAP_Summary$New_Label=rep(NA, length(All_NAP_Summary$Protein))
  for(j in 1:length(All_NAP_Summary$Protein)){
    # if phage, All_NAP_Summary$New_Label=HostGenus Phage PhageGenomeID
    if(All_NAP_Summary$Protein[j]%in%Phage_Proteins){
      if(All_NAP_Summary$Host_Genus[j]!="several" & !is.na(All_NAP_Summary$Host_Genus[j])){
        All_NAP_Summary$New_Label[j]=paste(All_NAP_Summary$Host_Genus[j], "Phage", All_NAP_Summary$Genome_ID[j], sep = " ")
      }else{
        All_NAP_Summary$New_Label[j]=paste("Phage", All_NAP_Summary$Genome_ID[j], sep = " ")
      }
    # if prokaryote, All_NAP_Summary$New_Label=Genus
    }else if(All_NAP_Summary$Protein[j]%in%Bacterial_Proteins){
      All_NAP_Summary$New_Label[j]=All_NAP_Summary$Genus[j]
    }
  }

# Make final dataframe based on LeavesNames order
  ITOL_tree_new_Labels_Tab=All_NAP_Summary %>%
    select(
      Protein,
      New_Label,
      Genome_name,
      Genome_ID,
      Database,
      Domain,
      Phylum,
      Class,
      Order,
      Family,
      Genus,
      Species,
      Host_Domain,
      Host_Phylum,
      Host_Class,
      Host_Order,
      Host_Family,
      Host_Genus,
      Phage_Lifestyle
    )
  
# Create color scales for all of them
  ITOL_tree_Colors_Tab=ITOL_tree_new_Labels_Tab
  
  # Domain
  ITOL_tree_Colors_Tab$Domain=unlist(sapply(ITOL_tree_new_Labels_Tab$Domain, Attribute_Domain_colors))
  ITOL_tree_Colors_Tab$Host_Domain=unlist(sapply(ITOL_tree_new_Labels_Tab$Host_Domain, Attribute_Domain_colors))
  
  # Phyla
  Color_Phyla=Attribute_Phylogeny_colors(DBProka_Phylo_submitted=ITOL_tree_new_Labels_Tab$Phylum, Phage_Host_Phylo_submitted=ITOL_tree_new_Labels_Tab$Host_Phylum)
  ITOL_tree_Colors_Tab$Phylum=Color_Phyla$Color_DBProka
  ITOL_tree_Colors_Tab$Host_Phylum=Color_Phyla$Color_PhageHost
  rm(Color_Phyla)
  
  # Classes
  Color_Classes=Attribute_Phylogeny_colors(DBProka_Phylo_submitted=ITOL_tree_new_Labels_Tab$Class, Phage_Host_Phylo_submitted=ITOL_tree_new_Labels_Tab$Host_Class)
  ITOL_tree_Colors_Tab$Class=Color_Classes$Color_DBProka
  ITOL_tree_Colors_Tab$Host_Class=Color_Classes$Color_PhageHost
  rm(Color_Classes)
  
  # Orders
  Color_Orders=Attribute_Phylogeny_colors(DBProka_Phylo_submitted=ITOL_tree_new_Labels_Tab$Order, Phage_Host_Phylo_submitted=ITOL_tree_new_Labels_Tab$Host_Order)
  ITOL_tree_Colors_Tab$Order=Color_Orders$Color_DBProka
  ITOL_tree_Colors_Tab$Host_Order=Color_Orders$Color_PhageHost
  rm(Color_Orders)
  
  # Families
  Color_Families=Attribute_Phylogeny_colors(DBProka_Phylo_submitted=ITOL_tree_new_Labels_Tab$Family, Phage_Host_Phylo_submitted=ITOL_tree_new_Labels_Tab$Host_Family)
  ITOL_tree_Colors_Tab$Family=Color_Families$Color_DBProka
  ITOL_tree_Colors_Tab$Host_Family=Color_Families$Color_PhageHost
  rm(Color_Families)
  
  # Geni
  Color_Geni=Attribute_Phylogeny_colors(DBProka_Phylo_submitted=ITOL_tree_new_Labels_Tab$Genus, Phage_Host_Phylo_submitted=ITOL_tree_new_Labels_Tab$Host_Genus)
  ITOL_tree_Colors_Tab$Genus=Color_Geni$Color_DBProka
  ITOL_tree_Colors_Tab$Host_Genus=Color_Geni$Color_PhageHost
  rm(Color_Geni)
  
  # Phage lifestyle
  ITOL_tree_Colors_Tab$Phage_Lifestyle=unlist(sapply(ITOL_tree_new_Labels_Tab$Phage_Lifestyle, Attribute_Phage_Phylogeny_colors))
  
# Export
  write.csv(ITOL_tree_new_Labels_Tab, file = paste0(Outputs_Dir[which(names(Outputs_Dir)==NAPs[i])], "/", NAPs[i], "_JGLRI_DBProka_Labels_new.csv"), na="", row.names = FALSE, quote=FALSE)
  write.csv(ITOL_tree_Colors_Tab, file = paste0(Outputs_Dir[which(names(Outputs_Dir)==NAPs[i])], "/", NAPs[i], "_JGLRI_DBProka_Labels_Colors.csv"), na="", row.names = FALSE, quote=FALSE)
  
# Clean
  rm(ITOL_tree_new_Labels_Tab, ITOL_tree_Colors_Tab, All_NAP_Summary, LeavesNames, Phage_Proteins, Bacterial_Proteins)
 
}

