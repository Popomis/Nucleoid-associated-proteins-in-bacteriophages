############################################################################################
# Script by Pauline Misson
# Created on: 2 April 2024
# Goal: Similarity_scores.R
########################################################################################################################################################################################

# Goal:
  # 1. Identify bacterial closest homologs for each phage protein sequence
  # 2. Extract bacterial closest homologs protein sequences
  # 3. Align the bacterial sequence with its corresponding phage protein sequence
  # 4. Calculate their similarity / identity scores
  # 5. Export closest homologs IDs and similarity/identity scores

# Outputs
  # Closest bacterial sequences to phage proteins
  # Phage protein sequences and their closest bacterial homolog sequences
  # Phage protein sequences and their closest bacterial homolog sequences aligned using MAFFT
  # Data frame with phage protein names, their corresponding bacterial closest homologs, patristic distances, identity and similarity scores

# PARAMETERS
########################################################################################################################################################################################

rm(list=ls())

# Libraries
  library(reticulate)
  library(ape)
  library(Biostrings)
  library(seqinr)
  library(dplyr)
  library(tidyr)

# Input_Files
  # All NAPs
    All_NAPs=c("Lsr2", "Hc1")
    
  # Trees
    Lsr2_Tree_File="/Users/pmisson/Documents/Bioinformatics/PHYLOGENY/DBProka_JGLRI/Lsr2/Lsr2_JGLRI_DBProka_FastTree.tree"
    Hc1_Tree_File="/Users/pmisson/Documents/Bioinformatics/PHYLOGENY/DBProka_JGLRI/Hc1/Hc1_JGLRI_DBProka_FastTree.tree"
      All_Tree_Files=c(Lsr2_Tree_File, Hc1_Tree_File)
      All_Tree_Files_Type=c("FastTree", "FastTree")
      
  # Tree Labels
    Lsr2_Tree_Labels_File="/Users/pmisson/Documents/Bioinformatics/PHYLOGENY/DBProka_JGLRI/Lsr2/Annotations/Lsr2_JGLRI_DBProka_Labels_new.csv"
    Hc1_Tree_Labels_File="/Users/pmisson/Documents/Bioinformatics/PHYLOGENY/DBProka_JGLRI/Hc1/Annotations/Hc1_JGLRI_DBProka_Labels_new.csv"
      All_Tree_Labels_Files=c(Lsr2_Tree_Labels_File, Hc1_Tree_Labels_File)
      
  # All Protein files (bacterial and phage sequences)
    Lsr2_Proteins_File="/Users/pmisson/Documents/Bioinformatics/PHYLOGENY/DBProka_JGLRI/Lsr2/Lsr2_JGLRI_DBProka_Proteins.faa"
    Hc1_Proteins_File="/Users/pmisson/Documents/Bioinformatics/PHYLOGENY/DBProka_JGLRI/Hc1/Hc1_JGLRI_DBProka_Proteins.faa"
      All_Proteins_Files=c(Lsr2_Proteins_File, Hc1_Proteins_File)
      
  # Phage protein files
    Lsr2_Phage_Proteins_File="/Users/pmisson/Documents/Bioinformatics/HMMSEARCH_RESULTS/JGLRI_All/Lsr2/Lsr2_clean_JGLRI_proteins.fasta"
    Hc1_Phage_Proteins_File="/Users/pmisson/Documents/Bioinformatics/HMMSEARCH_RESULTS/JGLRI_All/Hc1/Hc1_clean_JGLRI_proteins.fasta"
      All_Phage_Proteins_Files=c(Lsr2_Phage_Proteins_File, Hc1_Phage_Proteins_File)
      
  # Predicted Hosts
    JGLRI_Predicted_Hosts_File="/Users/pmisson/Documents/Bioinformatics/HOST_PREDICTION/JGLRI/FINAL_DB/JGLRI_All_Host_Genus_updated_phylo_v214.csv"
    
# Output directories
  Lsr2_Output_Dir="/Users/pmisson/Documents/Bioinformatics/PHYLOGENY/DBProka_JGLRI/Lsr2/Closest_bacterial_homologs/"
  Hc1_Output_Dir="/Users/pmisson/Documents/Bioinformatics/PHYLOGENY/DBProka_JGLRI/Hc1/Closest_bacterial_homologs/"
    All_Output_Dirs=c(Lsr2_Output_Dir, Hc1_Output_Dir)
  Geni_compare_Tab_Output="/Users/pmisson/Documents/Bioinformatics/PHYLOGENY/DBProka_JGLRI/HostGeni_ProtTree_Compare_Prediction.csv"
  
 
########################################################################################################################################################################################

# System
  Sys.setenv(PATH="/Users/pmisson/opt/anaconda3/bin:/Users/pmisson/opt/anaconda3/condabin:/usr/local/bin:/usr/bin:/bin:/usr/sbin:/sbin")
  # Specify the conda environment to be used in this script
    use_condaenv("myenv_MAFFT", required = TRUE)
  # Verify that the conda env is activated by executing a Python command
    py_run_string("import sys; print(sys.executable)")

# Open JGLRI_Predicted_Hosts_File
  JGLRI_Predicted_Hosts=read.csv(file = JGLRI_Predicted_Hosts_File, header = TRUE)
  # Extract phage genome ids from JGLRI_Predicted_Hosts
    extract_phage_id=function(genome){
      id=unlist(strsplit(genome, "\\$")[[1]][2])
      id
    }
    Phage_IDs_Predicted_Hosts=sapply(JGLRI_Predicted_Hosts$Virus, extract_phage_id)
    
# Functions

  # Function to find the closest sequence to each Phage_Proteins based on patristic distances
  find_closest_bacterial_sequence <- function(seq_name) {
    index_seq <- which(rownames(patristic_distances_without_phages_reduced) == seq_name)
    distances <- patristic_distances_without_phages_reduced[index_seq, ]
    closest_index <- unlist(which.min(distances))
    closest_sequence <- names(distances)[closest_index]
    names(closest_sequence)=seq_name
    return(closest_sequence)
  }

  find_patristic_distance_value=function(indice){
    phage_prot=Phage_Bacterial_closest_homologs_Tab$Phage_Proteins[indice]
    bacterial_prot=Phage_Bacterial_closest_homologs_Tab$Bacterial_closest_homolog[indice]
    patristic_distance_values=patristic_distances_without_phages_reduced[which(rownames(patristic_distances_without_phages_reduced)==phage_prot), which(colnames(patristic_distances_without_phages_reduced)==bacterial_prot)]
    patristic_distance_values
  }
  
  Modify_protein_names=function(prot_name){
    new_prot_name=unlist(strsplit(prot_name, " ")[[1]][1])
    new_prot_name=unlist(gsub(pattern = "\\^", replacement = "_", new_prot_name))
    new_prot_name=unlist(gsub(pattern = "\\$", replacement = "_", new_prot_name))
    new_prot_name=unlist(gsub(pattern = "@", replacement = "_", new_prot_name))
    new_prot_name
  }
  
  Modify_protein_names_2=function(prot_name){
    if(grepl(pattern = " ", prot_name)){
      prot_name_short=unlist(strsplit(prot_name, " ")[[1]][1])
      prot_name_short=unlist(sub(pattern = "\\.[0-9]+", replacement = "", prot_name_short))
      new_prot_name=paste0(prot_name_short, "@", Bacterial_HNS_Summary$genome_id[which(Bacterial_HNS_Summary$protein_id==prot_name_short)])
    }else{
      new_prot_name=prot_name
    }
    new_prot_name
  }
  
  find_identities=function(phage_prot){
    phage_indice=which(Phage_Bacterial_closest_homologs_Tab$Phage_Proteins==phage_prot)
    phage_indice_identity=which(rownames(Dist_Alignement_identity_percentages)==phage_prot)
    bacteria_indice_identity=which(colnames(Dist_Alignement_identity_percentages)==Phage_Bacterial_closest_homologs_Tab$Bacterial_closest_homolog[phage_indice])
    identity=Dist_Alignement_identity_percentages[phage_indice_identity, bacteria_indice_identity]
    identity
  }
  
  find_similarities=function(phage_prot){
    phage_indice=which(Phage_Bacterial_closest_homologs_Tab$Phage_Proteins==phage_prot)
    phage_indice_similarity=which(rownames(Dist_Alignement_similarity_percentages)==phage_prot)
    bacteria_indice_similarity=which(colnames(Dist_Alignement_similarity_percentages)==Phage_Bacterial_closest_homologs_Tab$Bacterial_closest_homolog[phage_indice])
    similarity=Dist_Alignement_similarity_percentages[phage_indice_similarity, bacteria_indice_similarity]
    similarity
  }
  
  modify_unknown_genus_label=function(genus){
    if(genus==""){
      final_genus="Unknown"
    }else{
      final_genus=genus
    }
    final_genus
  }
  
  extract_genus_host=function(phylo){
    if(!is.na(phylo)){
      genus=unlist(strsplit(phylo, "g__")[[1]][2])
    }else{
      genus=NA
    }
    if(length(grep(pattern = ";s__", genus))>0){
      genus=unlist(strsplit(genus, ";")[[1]][1])
    }
    genus
  }
  
  make_final_host_geni=function(x){
    indices=unlist(which(names(Bacterial_Hosts_Genus)==x))
    if(length(indices)>1){
      final_genus=paste(Bacterial_Hosts_Genus[indices], collapse = " / ")
    }else{
      final_genus=Bacterial_Hosts_Genus[indices]
    }
    final_genus
  }
  
  compare_host_bacterial_geni=function(indice){
    phage_host_genus=Phage_Bacterial_closest_homologs_Tab$Phage_Host_genus[indice]
    if(length(grep(pattern = " / ", phage_host_genus))>0){
      phage_host_genus=unlist(strsplit(phage_host_genus, " / "))
    }
    bacterial_genus=Phage_Bacterial_closest_homologs_Tab$Bacterial_Genus[indice]
    if(length(grep(pattern = bacterial_genus, phage_host_genus))>0){
      comparison="Match"
    }else{
      comparison="No match"
    }
    comparison
  }
  
  
# Loop for all NAPs, to:
  # 1. Identity bacterial closest homologs for each phage protein sequence
  # 2. Extract bacterial closest homologs protein sequences
  # 3. Align these sequences with the phage protein sequences
  # 4. Calculate their similarity / identity scores
  # 5. Check whether those closest homologs are encoded by bacteria that are predicted to be phage hosts
  # 6. Export closest homologs IDs - patristic/similarity/identity scores - phage host and bacterial Geni - test comparison geni
  # 7. Prepare tables to make boxplots on PRISMS to see the mean similarity/identity scores by host geni
  
  Comparison_Geni=numeric()
  
  for(i in 1:length(All_NAPs)){
    
      print(All_NAPs[i])
    
    # 1. From the Tree, identify the closest bacterial protein homologs to phage proteins 
  
      # Open the tree
        Tree=read.tree(All_Tree_Files[i])
      # Phage sequences: extract names of phage proteins from Tree_Labels_File
        Labels_Tree_Metadata=read.csv(file = All_Tree_Labels_Files[i], header = TRUE, na.strings = "")
        Phage_Proteins=Labels_Tree_Metadata$Protein[which(Labels_Tree_Metadata$Domain=="Bacteriophage")]
      # Check whether all protein names are different at the end
        print("All protein names are unique")
        print(length(Labels_Tree_Metadata$Protein)==length(unique(Labels_Tree_Metadata$Protein)))
      # Calculate the patristic distances between all sequences
        patristic_distances=cophenetic(Tree)
      # Verify that all phage proteins are found in patristic_distances matrix
        print("Verify that all phage proteins are found in patristic_distances matrix")
        print(table(Phage_Proteins%in%rownames(patristic_distances)))
      # Remove phages from the columns of patristic_distances matrix
        # Find columns in patristic_distances matrix corresponding to phages
          Phage_columns=sapply(Phage_Proteins, function(x) which(colnames(patristic_distances)==x))
        # Remove those columns from patristic_distances matrix 
          patristic_distances_without_phages=patristic_distances[ , -Phage_columns]
      # Reduce patristic_distances matrix to rows corresponding to phages
        # Find rows in patristic_distances matrix corresponding to phages
          Phage_rows=sapply(Phage_Proteins, function(x) which(rownames(patristic_distances)==x))
        # Remove rows that are not corresponding to phage proteins
          patristic_distances_without_phages_reduced=patristic_distances_without_phages[Phage_rows, ]
      # Remove proteins encoded by predicted prophages
        # Check whether all proteins encoded by predicted prophages are found in patristic_distances_without_phages_reduced colnames
          print("Remove prophages from patristic distance. Is there any prophage?")
          print(table(Labels_Tree_Metadata$Protein[which(Labels_Tree_Metadata$Domain=="Predicted_Virus")]%in%colnames(patristic_distances_without_phages_reduced)))
        # Remove them from patristic_distances_without_phages_reduced columns
          patristic_distances_without_phages_reduced=patristic_distances_without_phages_reduced[ , which(!colnames(patristic_distances_without_phages_reduced)%in%Labels_Tree_Metadata$Protein[which(Labels_Tree_Metadata$Domain=="Predicted_Virus")])]
        # Remove prophages from Labels_Tree_Metadata
          Labels_Tree_Metadata=Labels_Tree_Metadata[which(!Labels_Tree_Metadata$Domain%in%"Predicted_Virus"), ]
      # Find closest sequences for each sequence in Phage_Proteins
        closest_bacterial_sequences=sapply(Phage_Proteins, find_closest_bacterial_sequence)
        # Verify the number of closest_bacterial_sequences
          if(length(unlist(closest_bacterial_sequences))==length(Phage_Proteins)){
            print("Number of closest_bacterial_sequences = Number of phage proteins")
          }else if(length(unlist(closest_bacterial_sequences))>length(Phage_Proteins)){
            print("Number of closest_bacterial_sequences > Number of phage proteins")
          }else{
            print("NOT THE RIGHT NUMBER OF closest_bacterial_sequences")
          }
      # Table with phage sequences and their closest bacterial homolog
        if(length(unlist(closest_bacterial_sequences))==length(Phage_Proteins)){
          Phage_Bacterial_closest_homologs_Tab=data.frame(Phage_Proteins=Phage_Proteins, Bacterial_closest_homolog=unlist(closest_bacterial_sequences))
        }else if(length(unlist(closest_bacterial_sequences))>length(Phage_Proteins)){
          Phage_Bacterial_closest_homologs_Tab=data.frame(Phage_Proteins=names(unlist(closest_bacterial_sequences)), Bacterial_closest_homolog=unlist(closest_bacterial_sequences))
        }
        # Add a column with the patristic distances for each phage-bacterial pair
          rownames(Phage_Bacterial_closest_homologs_Tab)=seq_along(Phage_Bacterial_closest_homologs_Tab$Phage_Proteins)
          Phage_Bacterial_closest_homologs_Tab=cbind(Phage_Bacterial_closest_homologs_Tab, Patristic_distance=sapply(as.integer(rownames(Phage_Bacterial_closest_homologs_Tab)), find_patristic_distance_value))
      # Remove unecessary data for the rest of the script
        rm(Tree)
        rm(patristic_distances)
        rm(patristic_distances_without_phages)
        rm(patristic_distances_without_phages_reduced)
        rm(Phage_Proteins)
        rm(Phage_columns)
        rm(Phage_rows)
        rm(closest_bacterial_sequences)
          
        
    # 2. Extract Protein sequences of bacterial closest homologs
          
      # Open All_Proteins_File
        All_Proteins=Biostrings::readAAStringSet(filepath = All_Proteins_Files[i], format = "fasta")
      # Modify All_Proteins names to match with protein names in Phage_Bacterial_closest_homologs_Tab
        if(All_Tree_Files_Type[i]=="IQTree"){
          All_Proteins_names_new=sapply(names(All_Proteins), Modify_protein_names)
        }else{
          All_Proteins_names_new=names(All_Proteins)
        }
      # Identify Bacterial closest homologs in All_Proteins
        # Verify that all bacterial proteins are found in All_Proteins
          print("All bacterial proteins are found in All_Proteins")
          print(table(Phage_Bacterial_closest_homologs_Tab$Bacterial_closest_homolog%in%All_Proteins_names_new))
          # Find closest bacterial homologs
          Closest_bacterial_homologs_Indices=sapply(unique(Phage_Bacterial_closest_homologs_Tab$Bacterial_closest_homolog), function(x) which(All_Proteins_names_new==x))
      # Extract their sequences
        Closest_bacterial_homologs_ProtSeq=All_Proteins[Closest_bacterial_homologs_Indices]
      # Export Closest_bacterial_homologs_ProtSeq in fasta
        Output_Bacterial_Protein_fasta_file=paste0(All_Output_Dirs[i], All_NAPs[i], "_Bacteria_ClosestBacterialHomologs.faa")
        writeXStringSet(Closest_bacterial_homologs_ProtSeq, filepath = Output_Bacterial_Protein_fasta_file, format = "fasta")
      # Remove unnecessary data for the rest of the script
        rm(All_Proteins)
        rm(All_Proteins_names_new)
        rm(Closest_bacterial_homologs_Indices)
        rm(Closest_bacterial_homologs_ProtSeq)
        
        
    # 3. Align these sequences with the phage protein sequences
        
      setwd(All_Output_Dirs[i])
      Phage_Bacteria_Proteins_File=paste0(All_NAPs[i], "_Phage_ClosestBacterialHomologs.faa")
      Phage_Bacteria_Proteins_aligned_File=paste0(All_NAPs[i], "_Phage_ClosestBacterialHomologs_aligned.faa")
      Command_line_concatenation=paste0("cat ", All_Phage_Proteins_Files[i], " ", Output_Bacterial_Protein_fasta_file, " > ", Phage_Bacteria_Proteins_File)
      Command_line_alignment=paste0("mafft --auto --reorder ", Phage_Bacteria_Proteins_File, " > ", Phage_Bacteria_Proteins_aligned_File)
      system(Command_line_concatenation)
      system(Command_line_alignment)
      # Remove unecessary data for the rest of the script
        rm(Phage_Bacteria_Proteins_File)
        rm(Command_line_concatenation)
        rm(Command_line_alignment)
        rm(Output_Bacterial_Protein_fasta_file)

      
    # 4. Comparison of bacterial and phage protein sequences at the amino acid level (identities and similarities)
        
      # Distance alignment matrix for identity and similarity
        # Open input files
          Phage_Bacteria_Protein_Sequences_aligned=read.alignment(file = Phage_Bacteria_Proteins_aligned_File, format = "fasta")
        # Calculate identity scores
          Dist_Alignement_identity=as.matrix(dist.alignment(Phage_Bacteria_Protein_Sequences_aligned, matrix = "identity"))
          # Modify scores to be in percentages
            Dist_Alignement_identity_percentages=1-(Dist_Alignement_identity^2)
          # Modify colnames and rownames
            if(All_Tree_Files_Type[i]=="IQTree"){
              colnames(Dist_Alignement_identity_percentages)=sapply(colnames(Dist_Alignement_identity_percentages), Modify_protein_names)
              rownames(Dist_Alignement_identity_percentages)=sapply(rownames(Dist_Alignement_identity_percentages), Modify_protein_names)
            }
            
        # Calculate similarity scores
          Dist_Alignement_similarity=as.matrix(dist.alignment(Phage_Bacteria_Protein_Sequences_aligned, matrix = "similarity"))
          # Modify scores to be in percentages
            Dist_Alignement_similarity_percentages=1-(Dist_Alignement_similarity^2)
          # Modify colnames and rownames
            if(All_Tree_Files_Type[i]=="IQTree"){
              colnames(Dist_Alignement_similarity_percentages)=sapply(colnames(Dist_Alignement_similarity_percentages), Modify_protein_names)
              rownames(Dist_Alignement_similarity_percentages)=sapply(rownames(Dist_Alignement_similarity_percentages), Modify_protein_names)
            }
      # Add identity and similarity information to Phage_Bacterial_closest_homologs_Tab
        Phage_Bacterial_closest_homologs_Tab=cbind(Phage_Bacterial_closest_homologs_Tab, Identity=sapply(Phage_Bacterial_closest_homologs_Tab$Phage_Proteins, find_identities), Similarity=sapply(Phage_Bacterial_closest_homologs_Tab$Phage_Proteins, find_similarities))
      # Remove unecessary data for the rest of the script
        rm(Phage_Bacteria_Protein_Sequences_aligned)
        rm(Dist_Alignement_identity)
        rm(Dist_Alignement_identity_percentages)
        rm(Dist_Alignement_similarity)
        rm(Dist_Alignement_similarity_percentages)
        rm(Phage_Bacteria_Proteins_aligned_File)
       
        
    # 5. Compare bacterial genus with predicted host genus
        
      # Genus of Phage predicted hosts
        
        # Find Host Genus for all phages of interest
          # Extract unique phage genome ID from Labels_Tree_Metadata
            Phage_IDs_indices=sapply(Phage_Bacterial_closest_homologs_Tab$Phage_Proteins, function(x) which(Labels_Tree_Metadata$Protein==x))
            Phage_IDs_Proteins=Labels_Tree_Metadata$Genome_ID[Phage_IDs_indices]
            Phage_IDs_Proteins_unique=unique(Phage_IDs_Proteins)
          # Verify that all unique phages IDs are found in JGLRI_Predicted_Hosts
            print("All phages found in JGLRI_Predicted_Hosts")
            print(table(Phage_IDs_Proteins_unique%in%Phage_IDs_Predicted_Hosts))
          # All predicted bacterial hosts
            Indices_Phages=unlist(sapply(Phage_IDs_Proteins_unique, function(x) which(Phage_IDs_Predicted_Hosts==x)))
            Bacterial_Hosts=JGLRI_Predicted_Hosts$Host.genus[Indices_Phages]
            names(Bacterial_Hosts)=JGLRI_Predicted_Hosts$Virus[Indices_Phages]
          # Extract Genus from all predicted bacterial hosts
            Bacterial_Hosts_Genus=sapply(Bacterial_Hosts, extract_genus_host)
          # If one phage got several predictions, concatenate them
            Bacterial_Hosts_Genus_Final=tapply(Bacterial_Hosts_Genus, names(Bacterial_Hosts_Genus), paste, collapse = " / ")
        # Sort Bacterial_Hosts_Genus_Final to be in the same order as Phage_Bacterial_closest_homologs_Tab$Phage_Proteins
          # Extract Phage IDs from Bacterial_Hosts_Genus names
            Phage_IDs_Bacterial_Hosts_Genus=sapply(names(Bacterial_Hosts_Genus_Final), function(x) unlist(strsplit(x, "\\$")[[1]][2]))
          # Verify that Phage_IDs_Proteins match Phage_IDs_Bacterial_Hosts_Genus
            print("Phage_IDs_Proteins match Phage_IDs_Bacterial_Hosts_Genus")
            print(table(Phage_IDs_Proteins%in%Phage_IDs_Bacterial_Hosts_Genus))
          # Sort Bacterial_Hosts_Genus_Final
            Indices_Final_Host=sapply(Phage_IDs_Proteins, function(x) which(Phage_IDs_Bacterial_Hosts_Genus==x))
            Bacterial_Hosts_Genus_Final_sorted=Bacterial_Hosts_Genus_Final[Indices_Final_Host]
        # Add them to Phage_Bacterial_closest_homologs_Tab
          Phage_Bacterial_closest_homologs_Tab=cbind(Phage_Bacterial_closest_homologs_Tab, Phage_Host_genus=Bacterial_Hosts_Genus_Final_sorted)
      
      # Genus of Bacteria
          
        # Extract Genus of bacteria encoding the closest bacterial homologs
          Indices_Bacterial_homologs_Labels=sapply(Phage_Bacterial_closest_homologs_Tab$Bacterial_closest_homolog, function(x) which(Labels_Tree_Metadata$Protein==x))
          Bacterial_homologs_Genus=Labels_Tree_Metadata$Genus[Indices_Bacterial_homologs_Labels]
        # Add this to Phage_Bacterial_closest_homologs_Tab
          Phage_Bacterial_closest_homologs_Tab=cbind(Phage_Bacterial_closest_homologs_Tab, Bacterial_Genus=Bacterial_homologs_Genus)
        
      # Compare Phage Host and Bacterial Geni
        
        # Comparison test
          Comparison=sapply(seq_along(Phage_Bacterial_closest_homologs_Tab$Phage_Host_genus), compare_host_bacterial_geni)
        # Add comparison test to Phage_Bacterial_closest_homologs_Tab
          Phage_Bacterial_closest_homologs_Tab=cbind(Phage_Bacterial_closest_homologs_Tab, Comparison_Geni=Comparison)
        # Percentage of 'Match'
          Comparison_Geni[All_NAPs[i]]=(length(which(Phage_Bacterial_closest_homologs_Tab$Comparison_Geni=="Match"))/length(unique(Phage_Bacterial_closest_homologs_Tab$Phage_Proteins)))*100
        
      # Sort Phage_Bacterial_closest_homologs_Tab in function of means of protein sequence similarities per host Genus  
        # Calculate means of similarities for each Phage_Host_genus
          Means=sapply(unique(Phage_Bacterial_closest_homologs_Tab$Phage_Host_genus), function(x) {
            mean(Phage_Bacterial_closest_homologs_Tab$Similarity[Phage_Bacterial_closest_homologs_Tab$Phage_Host_genus == x], na.rm = TRUE)
          })
        # Associate names of Phage_Host_genus
          names(Means)=unique(Phage_Bacterial_closest_homologs_Tab$Phage_Host_genus)
        # Sort means 
          Means=sort(Means, decreasing = FALSE)
        # Sort Phage_Host_genus column in function of means
          Phage_Bacterial_closest_homologs_Tab$Phage_Host_genus=factor(
            Phage_Bacterial_closest_homologs_Tab$Phage_Host_genus, 
            levels = names(Means)
          )
        # Sort table in function of factors
          Phage_Bacterial_closest_homologs_Tab=Phage_Bacterial_closest_homologs_Tab[order(Phage_Bacterial_closest_homologs_Tab$Phage_Host_genus), ]
        
      # Clean
        rm(Phage_IDs_indices)
        rm(Phage_IDs_Proteins)
        rm(Phage_IDs_Proteins_unique)
        rm(Indices_Phages)
        rm(Bacterial_Hosts)
        rm(Bacterial_Hosts_Genus)
        rm(Bacterial_Hosts_Genus_Final)
        rm(Phage_IDs_Bacterial_Hosts_Genus)
        rm(Indices_Bacterial_homologs_Labels)
        rm(Indices_Final_Host)
        rm(Bacterial_homologs_Genus)
        rm(Bacterial_Hosts_Genus_Final_sorted)
        rm(Comparison)
        rm(Means)
        
          
    # 6. Export Phage_Bacterial_closest_homologs_Tab for all Geni
          
        Output_Phage_Bacterial_closest_homologs_Tab_File=paste0(All_Output_Dirs[i], All_NAPs[i], "_Phage_ClosestBacterialHomologs.csv")
        write.csv(Phage_Bacterial_closest_homologs_Tab, file=Output_Phage_Bacterial_closest_homologs_Tab_File, row.names = FALSE)
        rm(Output_Phage_Bacterial_closest_homologs_Tab_File)
          
        
    # 7. Tables for PRISM graphs
        # Add information about the host prediction: Split similarity scores between columns "Predicted_Host_Genus_X" and "Non_Host_Genus_X"
        # Add mean for each Genus
        # Add number of phage proteins for each Genus
        
      All_Geni=unique(Phage_Bacterial_closest_homologs_Tab$Bacterial_Genus)
      max_genus=max(table(Phage_Bacterial_closest_homologs_Tab$Bacterial_Genus))
      Phage_Bacterial_closest_homologs_Tab_match_host=Phage_Bacterial_closest_homologs_Tab[which(Phage_Bacterial_closest_homologs_Tab$Comparison_Geni=="Match"), ]
      Phage_Bacterial_closest_homologs_Tab_No_match_host=Phage_Bacterial_closest_homologs_Tab[which(Phage_Bacterial_closest_homologs_Tab$Comparison_Geni=="No match"), ]
      
      Phage_Bacterial_closest_homologs_Tab_for_PRISM=vector("list", length(All_Geni))
      for(j in 1:length(All_Geni)){
        #print(j)
        # find similarity scores calculated with bacterial proteins encoded by predicted host or by non-hosts
        encoded_by_predicted_host=Phage_Bacterial_closest_homologs_Tab_match_host$Similarity[which(Phage_Bacterial_closest_homologs_Tab_match_host$Bacterial_Genus==All_Geni[j])]
        encoded_by_non_host=Phage_Bacterial_closest_homologs_Tab_No_match_host$Similarity[which(Phage_Bacterial_closest_homologs_Tab_No_match_host$Bacterial_Genus==All_Geni[j])]
        # adjust the length of the vectors to match max_genus
        encoded_by_predicted_host=c(encoded_by_predicted_host, rep(NA, max_genus-length(encoded_by_predicted_host)))
        encoded_by_non_host=c(encoded_by_non_host, rep(NA, max_genus-length(encoded_by_non_host)))
        # Add mean
        mean_genus=mean(Phage_Bacterial_closest_homologs_Tab$Similarity[which(Phage_Bacterial_closest_homologs_Tab$Bacterial_Genus==All_Geni[j])])
        # Add number of phage proteins
        nb_phage_prot=length(Phage_Bacterial_closest_homologs_Tab$Phage_Proteins[which(Phage_Bacterial_closest_homologs_Tab$Bacterial_Genus==All_Geni[j])])
        # name values
        names(encoded_by_predicted_host)=paste0(rep("Encoded_by_predicted_host_", max_genus), 1:max_genus)
        names(encoded_by_non_host)=paste0(rep("Encoded_by_non_host_", max_genus), 1:max_genus)
        names(mean_genus)="Mean"
        names(nb_phage_prot)="Nb_Phage_Prot"
        # save in vector
        Phage_Bacterial_closest_homologs_Tab_for_PRISM[[All_Geni[j]]]=c(encoded_by_predicted_host, encoded_by_non_host, mean_genus, nb_phage_prot)
        # clean
        rm(encoded_by_predicted_host, encoded_by_non_host, mean_genus, nb_phage_prot)
      }
      Phage_Bacterial_closest_homologs_Tab_for_PRISM=do.call(rbind, Phage_Bacterial_closest_homologs_Tab_for_PRISM)
      Phage_Bacterial_closest_homologs_Tab_for_PRISM=as.data.frame(Phage_Bacterial_closest_homologs_Tab_for_PRISM)
    # Order table in function of means  
      Phage_Bacterial_closest_homologs_Tab_for_PRISM=Phage_Bacterial_closest_homologs_Tab_for_PRISM[order(Phage_Bacterial_closest_homologs_Tab_for_PRISM$Mean, decreasing = FALSE), ]
    # Export tables
      Similarity_File=paste0(All_Output_Dirs[i], All_NAPs[i], "_Phage_ClosestBacterialHomologs_Genus_Similarity_for_PRISM.csv")
      write.csv(Phage_Bacterial_closest_homologs_Tab_for_PRISM, file=Similarity_File, row.names = TRUE)
    # Clean
      rm(All_Geni, max_genus, Phage_Bacterial_closest_homologs_Tab_match_host, Phage_Bacterial_closest_homologs_Tab_No_match_host)
      rm(Phage_Bacterial_closest_homologs_Tab)
      rm(Phage_Bacterial_closest_homologs_Tab_for_PRISM)
      rm(Similarity_File)
      rm(Labels_Tree_Metadata)

  } 
    
# Conclusions about comparison of Geni
  Geni_compare_Tab=data.frame(NAP=names(Comparison_Geni), Host_ProtTree_samethan_Prediction_percent=as.numeric(Comparison_Geni))
  # Export Geni_compare_Tab
    write.csv(Geni_compare_Tab, file = Geni_compare_Tab_Output, row.names = FALSE)

