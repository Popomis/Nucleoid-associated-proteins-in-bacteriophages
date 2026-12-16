###############################################################################################################
# Script by Pauline Misson
# Created on: 17 February 2026
# Title: Cooccurrence_analysis.R
###############################################################################################################

# Goal:
  # Identify the proteins (eggNOG OGs) and COG categories preferentially associated with phage genomes encoding
  # a given NAP, compared with ALL the other phages of the database (= phages that do not encode this specific NAP;
  # they may encode another NAP).
  # Could be protein partners involved in the function of these phage NAPs.
  # Host and taxonomy of the phages are deliberately not taken into account (known bias: hits can partly reflect
  # the host range of the NAP-encoding phages rather than a functional link with the NAP).

  # 0. Run eggNOG-mapper on the phage proteomes (out of R, on terminal)
        # The '.emapper.annotations' files can be given as they are (the '##' lines are skipped when reading)
        # NB: some proteins don't have any eggNOG hit -> they are absent from the eggNOG-mapper outputs
  # 1. Protein database (.faa): check of the eggNOG-mapper outputs + genome size (reported only, not used in the tests)
  # 2. Read and combine the eggNOG-mapper outputs, and remove the NAP proteins (by protein name)
        # + diagnostic: proteins still assigned to NAP-related OGs (nothing is removed, to be inspected by hand)
  # 3. Genome universe = phages with >= 1 eggNOG hit (phages without any eggNOG hit are removed from the analysis)
        # + presence/absence of each eggNOG OG in each genome
  # 4. Co-occurrence tests on eggNOG OGs:
        # Fisher test on the contingency table (NAP / no NAP x OG / no OG)
        # NB: here, not adjusted for genome size: larger / more complete genomes are more likely to encode any OG
        # Odds ratio = conditional maximum likelihood estimate of fisher.test(), with its 95% CI
        # Zero cells in the contingency table -> odds ratio = Inf (or 0): kept, and drawn on a ceiling row in the plots
  # 5. Same tests on COG categories
        # A. COG categories untouched
        # B. COG categories split (some eggNOG OGs belong to several COG categories)
  # 6. Export the tests
  # 7. Bubble plot of the eggNOG OGs
  # 8. Bubble plot of the split COG categories + legend

# PARAMETERS
###############################################################################################################

rm(list=ls())

# Libraries
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(Biostrings)
  library(hrbrthemes)
  library(ggrepel)
  library(scales)
  library(cowplot)

NAP="Lsr2"  # Modif for NAP to be studied (HU / Lsr2 / Hc1)

# Analysis parameters
  min_genomes_feature=5           # An OG / COG category must be present in >= this number of genomes (all genomes together)
                                  # to be tested. Filter blind to NAP status -> does not bias the BH correction, and
                                  # removes features that can never be significant (more power for the others)
  fisher_conf_int=TRUE            # FALSE: skip the 95% CI of the odds ratios (about 3x faster)
  use_cache=FALSE                 # TRUE: reload the tests from the .rds of a previous run (to re-make the plots only)
                                  # /!\ set to FALSE again as soon as an input or a parameter changes

# Input files
  Bioinfo_dir="/Users/pmisson/Documents/Bioinformatics/"
  DB_dir=paste0(Bioinfo_dir, "SEQUENCE_DB/JGLRI/FINAL_DB/")
  Cooc_dir=paste0(Bioinfo_dir, "COOCCURRENCE/")

  # All the proteins of the phage database: used to check the eggNOG-mapper outputs (+ genome sizes, for information)
    All_Phage_Proteins_File=paste0(DB_dir, "JGLRI_Proteins_clean_3.faa")
  # Genomes encoding the NAP + NAP proteins
    Genomes_with_NAP_File=paste0(DB_dir, "NAP_Phages/", NAP, "_Phages_Genomes.fna")
    Phage_NAPs_Summary_File=paste0(DB_dir, "NAP_Phages/Summary_for_Manuscript/", NAP, "_JGLRI_Proteins_Summary_Manuscript.csv")
  # eggNOG-mapper outputs covering ALL the proteins of the database (duplicated proteins are removed)
    # Here: NoNAP phages + HU, Lsr2 and Hc1 phages. A single eggNOG-mapper output run on JGLRI_Proteins_clean_3.faa works too.
    # The coverage of the database is checked below.
    EggNOGMapper_Files=c(
      paste0(Cooc_dir, "No_NAP/EGGNOG/NoNAP_Phages_Proteomes_EggNOGMapper.emapper.annotations_modif.txt"),
      paste0(Cooc_dir, "HU/EGGNOG/HU_Phages_Proteomes_EggNOGMapper.emapper.annotations.txt"),
      paste0(Cooc_dir, "Lsr2/EGGNOG/Lsr2_Phages_Proteomes_EggNOGMapper.emapper.annotations.txt"),
      paste0(Cooc_dir, "Hc1/EGGNOG/Hc1_Phages_Proteomes_EggNOGMapper.emapper.annotations.txt")
    )

  # COG and EggNOG_OG categories
    # COG categories (downloaded from https://ftp.ncbi.nih.gov/pub/COG/COG2024/data/)
      # The colour palette was made only once for all NAPs, with:
        #COG_functional_cat=read.table(file = paste0(Bioinfo_dir, "SEQUENCE_DB/COG2024/cog-24.fun.tab"), header = FALSE, sep = "\t", quote = "")
        #colnames(COG_functional_cat)=c("Functional_category_ID", "Functional_group", "Functional_category_RGB_color", "Functional_category_description")
        #COG_functional_cat=COG_functional_cat[which(COG_functional_cat$Functional_category_ID!="-"), ]
        #raw_cols=khroma::colour("smoothrainbow")(50)
        #hcl_vals=as(hex2RGB(raw_cols), "polarLUV")
        #raw_cols2=raw_cols[hcl_vals@coords[, "C"] > 40]
        #cols_main=raw_cols2[seq(1, length(raw_cols2), length.out = length(COG_functional_cat$Functional_category_ID)-1)] |> as.character()
        #COG_functional_cat$Functional_category_RGB_color[which(COG_functional_cat$Functional_category_description!="Function unknown")]=cols_main
        #COG_functional_cat$Functional_category_RGB_color[which(COG_functional_cat$Functional_category_description=="Function unknown")]="grey80"
        #write.csv(COG_functional_cat, file = paste0(Bioinfo_dir, "SEQUENCE_DB/COG2024/cog-24.fun.tab.colorpalette.csv"), row.names = FALSE)
      COG_functional_cat=read.csv(file = paste0(Bioinfo_dir, "SEQUENCE_DB/COG2024/cog-24.fun.tab.colorpalette.csv"), header = TRUE)

      # cog-24.def.tab_modif.tab: only the 3 first columns of cog-24.def.tab were kept (some optional columns are empty)
        # In terminal:
        #awk -F'\t' '{ if (NF >= 3) { print $1 "\t" $2 "\t" $3 } else { print $0 } }' cog-24.def.tab > cog-24.def.tab_modif.tab
      # NB: read with fread(quote = "") and not read.table(): read.table() treats ' as a quote and # as a comment by default,
      # which silently merges / truncates lines when a description contains an apostrophe (e.g. "3'-5' exonuclease")
      COG_cat_description=fread(file = paste0(Bioinfo_dir, "SEQUENCE_DB/COG2024/cog-24.def.tab_modif.tab"),
                                header = FALSE, sep = "\t", quote = "", select = 1:3,
                                col.names = c("COG_ID", "COG_functional_category", "COG_name"))

    # EggNOG_OG categories (downloaded from http://eggnog5.embl.de/#/app/downloads)
      EggNOG_level_files=c("Bacteria_2", "Archaea_2157", "Eukaryota_2759", "Viruses_10239", "Mononegavirales_11157",
                           "Tectiviridae_10656", "Caudovirales_28883", "Podoviridae_10744", "Siphoviridae_10699", "Myoviridae_10662")
      All_EggNOG_OG=rbindlist(lapply(EggNOG_level_files, function(level){
        fread(file = paste0(Bioinfo_dir, "SEQUENCE_DB/EggNOG_5.0/", level, "_annotations.tsv"),
              header = FALSE, sep = "\t", quote = "", select = 1:4,
              col.names = c("Organism_cat", "OG_ID", "Functional_category_ID", "OG_Description"),
              colClasses = "character")
      }))

    # Redundancies between All_EggNOG_OG and COG_cat_description
      # Some COGs are present in both: keep the COG2024 description
      All_EggNOG_OG=All_EggNOG_OG[!(OG_ID %in% COG_cat_description$COG_ID)]
      # Concatenate COG and OG descriptions in the same dataframe
      All_COG_OG=data.table(ID=c(COG_cat_description$COG_ID, All_EggNOG_OG$OG_ID),
                            COG_functional_category=c(COG_cat_description$COG_functional_category, All_EggNOG_OG$Functional_category_ID),
                            Description=c(COG_cat_description$COG_name, All_EggNOG_OG$OG_Description))
      # Remove duplicated IDs: COGs absent from COG2024 are listed at several levels (e.g. Bacteria and Archaea),
      # which would duplicate rows when joining the descriptions to the results
      cat("Duplicated IDs removed from All_COG_OG:", sum(duplicated(All_COG_OG$ID)), "\n")
      All_COG_OG=All_COG_OG[!duplicated(ID)]
      rm(All_EggNOG_OG, COG_cat_description)

# NAP-related OGs: used only as a diagnostic in section 2 (no protein is removed with them)
  if(NAP=="HU"){
    nap_features=c("COG0776", "34A6P", "30GWN", "2SFHI", "3447N", "3483U", "4QB3B", "30JUB", "30XEW")
  }else if(NAP=="Lsr2"){
    nap_features=c(unique(All_COG_OG$ID[which(All_COG_OG$Description=="Lsr2")]), "32RKK")
  }else if(NAP=="Hc1"){
    nap_features=c(unique(All_COG_OG$ID[which(All_COG_OG$Description=="Histone H1-like protein Hc1")]), "32Z73", "32Y0S")
  }

# Functions
  # Genome name from a protein name ('Genome@N'); contigs of a same genome ('Genome.contig.X') are merged
  Extract_genome_names=function(x){
    genome=sub("@.*$", "", x)
    sub("\\.contig.*$", "", genome)
  }

  # eggNOG OG kept for each protein (same rule as before, vectorised):
  # the last OG before the first Bacteria / Viruses / Eukaryota / Archaea / Caudovirales... level
  Extract_eggNOG_OGs=function(x){
    OG=sub(pattern = "@2\\|Bacteria.*|@10239\\|Viruses.*|@2759\\|Eukaryota.*|@2157\\|Archaea.*|@2157\\|.*|@28883\\|Caudovirales.*|@10744\\|Podoviridae.*|@10699\\|Siphoviridae.*|@10662\\|Myoviridae.*",
           replacement = "", x)
    to_redo=grepl(pattern = "@11157\\|Mononegavirales|@10656\\|Tectiviridae|@2157\\||@28883\\|Caudovirales|@10744\\|Podoviridae|@10699\\|Siphoviridae|@10662\\|Myoviridae", OG)
    OG[to_redo]=sub(pattern = "@11157\\|Mononegavirales.*|@10656\\|Tectiviridae.*|@2157\\|.*|@28883\\|Caudovirales.*|@10744\\|Podoviridae.*|@10699\\|Siphoviridae.*|@10662\\|Myoviridae.*",
                    replacement = "", x[to_redo])
    sub(".*,", "", OG)   # last OG of the list
  }

  # Read an eggNOG-mapper output, raw or modified ('##' lines skipped, '#query' renamed 'query')
  # Only the needed columns are read (the GOs / KEGG columns are huge and not used)
  Read_emapper=function(f){
    cmd=paste("grep -v '^##'", shQuote(f))
    header=sub("^#", "", names(fread(cmd = cmd, sep = "\t", quote = "", header = TRUE, nrows = 0)))
    cols=c("query", "eggNOG_OGs", "Description", "Preferred_name", "PFAMs")
    stopifnot(all(cols %in% header))
    fread(cmd = cmd, sep = "\t", quote = "", header = TRUE, colClasses = "character",
          select = match(cols, header), col.names = cols)
  }

  # COG category ID(s) -> description(s); several letters -> descriptions separated by " __ "
  COG_desc_map=setNames(COG_functional_cat$Functional_category_description, COG_functional_cat$Functional_category_ID)
  Describe_COG_cat=function(ids){
    vapply(ids, function(id){
      if(is.na(id) || id=="" || id=="-") return(NA_character_)
      letters_id=strsplit(id, "")[[1]]
      desc=COG_desc_map[letters_id]
      desc[is.na(desc)]=letters_id[is.na(desc)]   # unknown letter -> the letter itself
      paste(desc, collapse = " __ ")
    }, character(1), USE.NAMES = FALSE)
  }

  # Co-occurrence tests for every feature (eggNOG OG or COG category): Fisher exact test, no genome size correction
    # gf: unique data.table(Genome, feature), restricted to the genome universe
    # Uses: Genomes_with_NAP, Genomes_no_NAP (section 3)
  Run_cooccurrence_tests=function(gf, min_genomes){

    # Contingency tables, all features at once
    gf=gf[, .(feature, isNAP = Genome %in% Genomes_with_NAP)]
    ct=gf[, .(NAP_GeneB = sum(isNAP), n_genomes = .N), by = feature]
    rm(gf)
    ct[, `:=`(NoNAP_GeneB   = n_genomes - NAP_GeneB,
              NAP_NoGeneB   = length(Genomes_with_NAP) - NAP_GeneB)]
    ct[, NoNAP_NoGeneB := length(Genomes_no_NAP) - NoNAP_GeneB]
    cat("  Features:", nrow(ct), "- tested (present in >=", min_genomes, "genomes):", sum(ct$n_genomes >= min_genomes), "\n")
    ct=ct[n_genomes >= min_genomes]
    setcolorder(ct, c("feature", "n_genomes", "NAP_GeneB", "NAP_NoGeneB", "NoNAP_GeneB", "NoNAP_NoGeneB"))

    # Percentages of phages encoding the feature
    ct[, `:=`(Percentage_NAP_Phages   = round(NAP_GeneB   / length(Genomes_with_NAP) * 100, digits = 1),
              Percentage_NoNAP_Phages = round(NoNAP_GeneB / length(Genomes_no_NAP)  * 100, digits = 2))]

    # Fisher test. matrix(c(a, b, c, d), nrow = 2) -> OR = (a*d)/(b*c), conditional MLE
    t0=Sys.time()
    fisher_res=t(mapply(function(a, b, c, d){
      ft=fisher.test(matrix(c(a, b, c, d), nrow = 2), conf.int = fisher_conf_int)
      if(fisher_conf_int) c(ft$p.value, ft$estimate, ft$conf.int) else c(ft$p.value, ft$estimate, NA, NA)
    }, ct$NAP_GeneB, ct$NAP_NoGeneB, ct$NoNAP_GeneB, ct$NoNAP_NoGeneB))
    ct[, `:=`(p.value    = fisher_res[, 1],
              odds.ratio = fisher_res[, 2],
              conf.low   = fisher_res[, 3],
              conf.high  = fisher_res[, 4])]
    rm(fisher_res)
    cat("  Fisher tests done in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")

    # Zero cells in the contingency table: the odds ratio is Inf (or 0); flagged and set explicitly
    ct[, or_separation := fcase(
      (NoNAP_GeneB == 0 | NAP_NoGeneB == 0) & (NAP_GeneB == 0 | NoNAP_NoGeneB == 0), "undefined",
      NoNAP_GeneB == 0 | NAP_NoGeneB == 0,                                           "infinite",
      NAP_GeneB == 0 | NoNAP_NoGeneB == 0,                                           "zero",
      default = "none")]
    ct[, odds.ratio := fifelse(or_separation == "infinite",  Inf,
                       fifelse(or_separation == "zero",      0,
                       fifelse(or_separation == "undefined", NA_real_, odds.ratio)))]
    ct[, q.value := p.adjust(p.value, method = "BH")]   # BH on the features tested only
    setcolorder(ct, c("feature", "n_genomes", "NAP_GeneB", "NAP_NoGeneB", "NoNAP_GeneB", "NoNAP_NoGeneB",
                      "Percentage_NAP_Phages", "Percentage_NoNAP_Phages", "or_separation",
                      "p.value", "odds.ratio", "conf.low", "conf.high", "q.value"))
    ct[order(q.value)]
  }

# Outputs
  Output_Directory=paste0(Cooc_dir, NAP, "/")
  Summary_Output_File=paste0(Output_Directory, NAP, "_JGLRI_cooccurrences_protein_Summary_noSizeCorrection.csv")
  Summary_COG_CAT_Output_File=paste0(Output_Directory, NAP, "_JGLRI_cooccurrences_protein_COG_CAT_noSizeCorrection.csv")
  Summary_COG_CAT_splitted_Output_File=paste0(Output_Directory, NAP, "_JGLRI_cooccurrences_protein_COG_CAT_splitted_noSizeCorrection.csv")
  NAP_leftovers_Output_File=paste0(Output_Directory, NAP, "_JGLRI_cooccurrences_NAP_OG_leftovers_to_check.csv")
  Cache_File=paste0(Output_Directory, NAP, "_JGLRI_cooccurrences_tests_cache_noSizeCorrection.rds")
  BubblePlot_EggNOG_Output_File=paste0(Output_Directory, NAP, "_Cooccurrence_BubblePlot_noSizeCorrection.pdf")
  BubblePlot_COGcatsplitted_Output_File=paste0(Output_Directory, NAP, "_Cooccurrence_COG_cat_splitted_BubblePlot_noSizeCorrection.pdf")
  BubblePlot_COGcatsplitted_Legend_Output_File=paste0(Output_Directory, NAP, "_Cooccurrence_COG_cat_splitted_BubblePlot_Legend.pdf")


###############################################################################################################

# 1. Protein database (genome sizes are only reported, not used in the tests)
  # Protein lengths without loading the sequences; names = first word of the fasta header
  Protein_lengths=fasta.seqlengths(All_Phage_Proteins_File, seqtype = "AA")
  All_proteins=data.table(protein = sub(" .*", "", names(Protein_lengths)), aa_length = unname(Protein_lengths))
  rm(Protein_lengths)
  All_proteins[, Genome := Extract_genome_names(protein)]
  stopifnot(!anyDuplicated(All_proteins$protein))
  All_genomes_faa=unique(All_proteins$Genome)

  # Diagnostic: genomes made of several contigs (contigs '.contig.X' of a same sample are merged by Extract_genome_names)
    n_contigs=All_proteins[, .(n_contigs = uniqueN(sub("@.*$", "", protein))), by = Genome]
    cat("Genomes made of several merged contigs:", sum(n_contigs$n_contigs > 1), "out of", nrow(n_contigs), "\n")
    rm(n_contigs)

  # Genomes encoding the NAP (fasta names: first word of the header, same cleaning as the protein names)
    Genomes_with_NAP=unique(Extract_genome_names(sub(" .*", "", names(fasta.seqlengths(Genomes_with_NAP_File)))))
    Phage_NAPs_Summary=read.csv(file = Phage_NAPs_Summary_File, header = TRUE)
    missing_NAP_genomes=setdiff(Genomes_with_NAP, All_genomes_faa)
    if(length(missing_NAP_genomes) > 0){
      warning(length(missing_NAP_genomes), " NAP genomes are absent from the protein database and are ignored, e.g.: ",
              paste(head(missing_NAP_genomes, 5), collapse = ", "))
    }
    Genomes_with_NAP=intersect(Genomes_with_NAP, All_genomes_faa)

  # Genome size (for information only): all the proteins of the genome (with or without eggNOG hit), NAP proteins excluded
    Genome_size=All_proteins[!(protein %in% Phage_NAPs_Summary$Protein_name),
                             .(coding_bp = sum(aa_length) * 3, n_proteins = .N), by = Genome]


# 2. Read and combine the eggNOG-mapper outputs, and remove the NAP proteins
  EggNOGMapper_Output=rbindlist(lapply(EggNOGMapper_Files, Read_emapper))
  EggNOGMapper_Output=unique(EggNOGMapper_Output, by = "query")   # proteins present in several outputs

  # Coverage of the database by the eggNOG-mapper outputs
    cat("eggNOG-mapper queries absent from the protein database:", sum(!(EggNOGMapper_Output$query %in% All_proteins$protein)), "(should be 0)\n")
    cat("Proteins of the database with an eggNOG hit:", round(mean(All_proteins$protein %in% EggNOGMapper_Output$query) * 100, 1), "%\n")
    EggNOGMapper_Output=EggNOGMapper_Output[query %in% All_proteins$protein]

  # Remove the NAPs (by protein name: proteins carrying only a NAP-like domain are kept)
    n_NAP_annotated=sum(EggNOGMapper_Output$query %in% Phage_NAPs_Summary$Protein_name)
    cat("NAP proteins removed:", n_NAP_annotated, "out of", nrow(Phage_NAPs_Summary),
        "in Phage_NAPs_Summary (NAPs without eggNOG hit are not in the eggNOG-mapper outputs)\n")
    EggNOGMapper_Output=EggNOGMapper_Output[!(query %in% Phage_NAPs_Summary$Protein_name)]

  # Diagnostic only: proteins still assigned to NAP-related OGs (nothing is removed)
    # - NAP genome + only a NAP domain in PFAMs -> NAP missed by the HMMsearch? (add it to Phage_NAPs_Summary)
    # - NoNAP genome + only a NAP domain -> NAP missed by the HMMsearch: this genome should be in the NAP set
    # - other domains in PFAMs -> multi-domain protein: legitimate hit
    nap_pattern=paste0("(^|,)(", paste(nap_features, collapse = "|"), ")@")
    NAP_leftovers=EggNOGMapper_Output[grepl(nap_pattern, eggNOG_OGs)]
    NAP_leftovers[, `:=`(Genome = Extract_genome_names(query),
                         set    = fifelse(Extract_genome_names(query) %in% Genomes_with_NAP, "NAP", "NoNAP"))]
    NAP_leftovers[, aa_length := All_proteins$aa_length[match(query, All_proteins$protein)]]
    cat("Proteins still assigned to", NAP, "-related OGs (to check by hand, see", basename(NAP_leftovers_Output_File), "):\n")
    print(table(NAP_leftovers$set))

  # eggNOG OG kept for each protein; only the needed columns are kept (memory)
    rm(All_proteins)
    EggNOGMapper_Output=EggNOGMapper_Output[, .(Genome = Extract_genome_names(query), eggNOG_OGs = Extract_eggNOG_OGs(eggNOG_OGs))]
    invisible(gc())


# 3. Genome universe, presence / absence of each eggNOG OG in each genome
  # Some genomes encode several times the same OG: kept once per genome
  Genome_Feature=unique(EggNOGMapper_Output[eggNOG_OGs != "" & eggNOG_OGs != "-", .(Genome, feature = eggNOG_OGs)])
  rm(EggNOGMapper_Output)
  invisible(gc())

  # Genome universe = phages with >= 1 eggNOG hit once the NAPs are removed. Phages without any eggNOG hit are removed
  # from the analysis (in both groups)
    All_genomes=sort(unique(Genome_Feature$Genome))
    cat("Phages removed (no eggNOG hit):",
        length(setdiff(Genomes_with_NAP, All_genomes)), "with", NAP, "/",
        length(setdiff(setdiff(All_genomes_faa, Genomes_with_NAP), All_genomes)), "without", NAP, "\n")
    Genomes_with_NAP=intersect(Genomes_with_NAP, All_genomes)
    Genomes_no_NAP=setdiff(All_genomes, Genomes_with_NAP)
    cat("Phages analysed:", length(Genomes_with_NAP), "with", NAP, "/", length(Genomes_no_NAP), "without\n")

  # Genome size of the analysed phages
    Genome_size=Genome_size[match(All_genomes, Genome)]
    stopifnot(!anyNA(Genome_size$coding_bp))
    Genome_size[, NAP := as.integer(Genome %in% Genomes_with_NAP)]
    # Genome size of the two groups (NOT corrected for in this version: shows how strong the bias can be)
    print(Genome_size[, .(median_coding_bp = median(coding_bp), median_n_proteins = median(n_proteins)), by = NAP])

  # COG category of each OG (from COG2024 / eggNOG 5.0 descriptions)
    OG_COG_cat=unique(Genome_Feature[, .(feature)])
    OG_COG_cat[, `:=`(COG_name                   = All_COG_OG$Description[match(feature, All_COG_OG$ID)],
                      COG_Functional_category_ID = All_COG_OG$COG_functional_category[match(feature, All_COG_OG$ID)])]
    OG_COG_cat[, COG_Functional_category_description := Describe_COG_cat(COG_Functional_category_ID)]
    cat("OGs without description in All_COG_OG:", sum(is.na(OG_COG_cat$COG_name)), "out of", nrow(OG_COG_cat), "\n")


if(use_cache && file.exists(Cache_File)){
  cat("Tests reloaded from", Cache_File, "\n")
  Tests=readRDS(Cache_File)
  with_tests_eggNOG_OGs=Tests$eggNOG_OGs
  with_tests_COG_CAT=Tests$COG_CAT
  with_tests_COG_CAT_splitted=Tests$COG_CAT_splitted
  rm(Tests)
}else{

# 4. Co-occurrence tests on the eggNOG OGs
  cat("eggNOG OGs:\n")
  with_tests_eggNOG_OGs=Run_cooccurrence_tests(Genome_Feature, min_genomes_feature)
  # Add COG name, Functional_category_ID and Functional_category_description
  with_tests_eggNOG_OGs=merge(with_tests_eggNOG_OGs, OG_COG_cat, by = "feature", all.x = TRUE, sort = FALSE)
  with_tests_eggNOG_OGs=with_tests_eggNOG_OGs[order(q.value)]


# 5. Co-occurrence tests on the COG categories
  # COG category of each genome / OG combination; OGs without COG category ("", "-" or NA) are not counted
  Genome_COG_Cat_all=merge(Genome_Feature, OG_COG_cat[, .(feature, COG_Functional_category_ID)], by = "feature")
  Genome_COG_Cat_all=Genome_COG_Cat_all[!is.na(COG_Functional_category_ID) & !(COG_Functional_category_ID %in% c("", "-"))]

  ## A. COG categories untouched
    cat("COG categories (untouched):\n")
    Genome_COG_Cat=unique(Genome_COG_Cat_all[, .(Genome, feature = COG_Functional_category_ID)])
    with_tests_COG_CAT=Run_cooccurrence_tests(Genome_COG_Cat, min_genomes_feature)
    setnames(with_tests_COG_CAT, "feature", "cog_cat")
    with_tests_COG_CAT[, COG_Functional_category_description := Describe_COG_cat(cog_cat)]
    with_tests_COG_CAT=with_tests_COG_CAT[order(-odds.ratio)]

  ## B. COG categories split (one letter per row)
    cat("COG categories (split):\n")
    Genome_COG_Cat_splitted=unique(Genome_COG_Cat_all[, .(feature = strsplit(COG_Functional_category_ID, "")[[1]]),
                                                      by = .(Genome, COG_Functional_category_ID)][, .(Genome, feature)])
    unknown_letters=setdiff(unique(Genome_COG_Cat_splitted$feature), names(COG_desc_map))
    if(length(unknown_letters) > 0){
      warning("COG letters absent from COG_functional_cat, removed: ", paste(unknown_letters, collapse = ", "))
      Genome_COG_Cat_splitted=Genome_COG_Cat_splitted[feature %in% names(COG_desc_map)]
    }
    with_tests_COG_CAT_splitted=Run_cooccurrence_tests(Genome_COG_Cat_splitted, min_genomes_feature)
    setnames(with_tests_COG_CAT_splitted, "feature", "cog_cat")
    with_tests_COG_CAT_splitted[, COG_Functional_category_description := Describe_COG_cat(cog_cat)]
    with_tests_COG_CAT_splitted=with_tests_COG_CAT_splitted[order(-odds.ratio)]
    rm(Genome_COG_Cat_all, Genome_COG_Cat, Genome_COG_Cat_splitted)

  saveRDS(list(eggNOG_OGs = with_tests_eggNOG_OGs, COG_CAT = with_tests_COG_CAT, COG_CAT_splitted = with_tests_COG_CAT_splitted),
          file = Cache_File)
}


# 6. Export the tests
  # Columns: Fisher exact test, not adjusted for genome size (p.value, odds.ratio, conf.low, conf.high, q.value);
  # or_separation: "infinite" / "zero" = zero cell in the 2x2 table
  fwrite(with_tests_eggNOG_OGs, file = Summary_Output_File)
  fwrite(with_tests_COG_CAT, file = Summary_COG_CAT_Output_File)
  fwrite(with_tests_COG_CAT_splitted, file = Summary_COG_CAT_splitted_Output_File)
  fwrite(NAP_leftovers[order(set, Genome)], file = NAP_leftovers_Output_File)


# 7. BubblePlot of the eggNOG OGs - Color + Labels for the top hits only
  # Transform data:
    # q.value -> q_adj to avoid values of 0 -> -log(q_adj)
    # Odds ratios that are Inf (zero cell) or absurdly large are flagged as "unbounded" and placed on a ceiling row
    # above the largest finite OR. OR = 0 (OG absent from all the NAP genomes) cannot be drawn on a log scale:
    # they stay in the exported table but not in the plot (their bubble size would be 0 anyway)
  or_inf_thresh=1e6
  df0=as.data.frame(with_tests_eggNOG_OGs) %>%
    mutate(
      q_adj       = pmax(q.value, 1e-300),
      neglog10_q  = -log10(q_adj),
      or_infinite = is.infinite(odds.ratio) | odds.ratio > or_inf_thresh
    ) %>%
    filter(is.finite(neglog10_q), !is.na(odds.ratio), odds.ratio > 0)

  # Ceiling: at least half a decade above the largest finite OR, rounded up to a power of 10
  finite_max=max(df0$odds.ratio[!df0$or_infinite])
  or_ceiling=10^ceiling(log10(finite_max) + 0.5)
  df0=df0 %>%
    mutate(odds.ratio_plot = if_else(or_infinite, or_ceiling, odds.ratio))
  has_inf=any(df0$or_infinite)

  # Top COG categories to be colored (single categories only: they are the only ones with a colour in the palette)
    # Top 4 from the split COG-category test (significant q-value, highest odds.ratio, excluding "Function unknown" / S)
    top_from_cog_ids=as.data.frame(with_tests_COG_CAT_splitted) %>%
      filter(q.value < 0.05, odds.ratio > 1, cog_cat != "S") %>%
      arrange(desc(odds.ratio), q.value) %>%
      slice_head(n = 4) %>%
      pull(cog_cat)
    # Letters -> descriptions, directly from COG_functional_cat
    top_from_cog_desc=unname(COG_desc_map[top_from_cog_ids])

    # Top 4 from df0 scoring (most significant OGs), excluding already-selected and multi-category descriptions
    top_COG_cat_extra=df0 %>%
      filter(
        COG_Functional_category_description %in% COG_desc_map[COG_desc_map != "Function unknown"],
        !COG_Functional_category_description %in% top_from_cog_desc
      ) %>%
      group_by(COG_Functional_category_description) %>%
      summarise(max_q = max(neglog10_q, na.rm = TRUE), .groups = "drop") %>%
      arrange(desc(max_q)) %>%
      slice_head(n = 4) %>%
      pull(COG_Functional_category_description)

  # Combine and apply highlight (OGs with several COG categories -> "Other")
    top_COG_cat_final=unique(c(top_from_cog_desc, top_COG_cat_extra))
    df0=df0 %>%
      mutate(
        COG_highlight = if_else(
          !is.na(COG_Functional_category_description) & COG_Functional_category_description %in% top_COG_cat_final,
          as.character(COG_Functional_category_description),
          "Other"
        )
      )

  # Color palette
    cols=setNames(COG_functional_cat$Functional_category_RGB_color, COG_functional_cat$Functional_category_description)
    names(cols)[which(names(cols)=="Function unknown")]="Other"

  # Points to be labelled
    # Top hits by OR
    Points_Top=df0 %>%
      filter(
        is.finite(neglog10_q),
        is.finite(odds.ratio_plot),
        odds.ratio_plot > 0,
        !is.na(COG_name),
        trimws(COG_name) != ""
      ) %>%
      mutate(
        or_s   = rescale(log10(odds.ratio_plot)),   # to see top points (right and top)
        score  = or_s
      ) %>%
      arrange(desc(score), desc(neglog10_q)) %>%
      slice_head(n = 2)

    # Hits from top_COG_cat_final that have odds ratios >1 and q.value<0.01
    Points_topCOGcat=df0 %>%
      filter(COG_Functional_category_description %in% top_COG_cat_final,
             odds.ratio > 1,                     # Inf passes, fine
             q.value < 0.01,
             Percentage_NAP_Phages >= 5) %>%
      arrange(desc(Percentage_NAP_Phages)) %>%
      slice_head(n = 20)

    # 10 most significant hits with OR < 1 (negatively associated with NAP)
    Points_lowOR=df0 %>%
      filter(
        is.finite(neglog10_q),
        is.finite(odds.ratio),
        odds.ratio < 1,
        !is.na(COG_name),
        trimws(COG_name) != ""
      ) %>%
      arrange(desc(neglog10_q)) %>%
      slice_head(n = 10)

    # 50 top hits ranked by odds ratio only (OR > 1, q.value < 0.01), whatever their COG category
    # Infinite ORs come first (ties broken by q.value); OGs without a name are labelled with their eggNOG OG ID
    Points_TopOR=df0 %>%
      filter(odds.ratio > 1, q.value < 0.01) %>%
      arrange(desc(odds.ratio), q.value) %>%
      slice_head(n = 50) %>%
      mutate(COG_name = if_else(is.na(COG_name) | trimws(COG_name) %in% c("", "-"), feature, COG_name))

    # Combine: drop scoring columns first, then deduplicate by feature
    all_hits_for_label=bind_rows(Points_Top, Points_topCOGcat, Points_lowOR, Points_TopOR) %>%
      select(-any_of(c("or_s", "score"))) %>%
      distinct(feature, .keep_all = TRUE)
    rm(Points_Top, Points_topCOGcat, Points_lowOR, Points_TopOR)

  # Y-axis breaks and labels: powers of 10, plus "∞" at the ceiling
    y_min=floor(log10(min(df0$odds.ratio_plot)))
    if(has_inf){
      y_breaks=10^seq(y_min, log10(or_ceiling) - 1, by = 1)
      y_labels=parse(text = c(paste0("10^", log10(y_breaks)), '"∞"'))  # quoted -> drawn as text in Avenir
      y_breaks=c(y_breaks, or_ceiling)
    }else{
      y_breaks=10^seq(y_min, ceiling(log10(finite_max)), by = 1)
      y_labels=parse(text = paste0("10^", log10(y_breaks)))
    }

  # Plot with odds.ratio and q-value thresholds
    q_thresh=0.05
    x_thresh=-log10(q_thresh)

    p=ggplot(df0, aes(x     = neglog10_q,
                      y     = odds.ratio_plot,
                      size  = Percentage_NAP_Phages,
                      fill  = COG_highlight,
                      shape = or_infinite)) +               # triangles = unbounded OR
      { if(has_inf) geom_hline(yintercept = sqrt(finite_max * or_ceiling),     # dotted axis-break line
                               linetype = "dotted", linewidth = 0.4, color = "grey50") } +
      geom_point(alpha = 0.7, color = "black", stroke = 0.25) +
      geom_hline(yintercept = 1,        linetype = "dashed", linewidth = 0.6, color = "black") +
      geom_vline(xintercept = x_thresh, linetype = "dashed", linewidth = 0.6, color = "black") +
      geom_text_repel(
        data          = all_hits_for_label,
        aes(label     = COG_name,
            colour    = COG_highlight),
        family        = "Avenir Light",
        size          = 2.47,
        box.padding   = 0.6,
        point.padding = 0.4,
        force         = 5,
        force_pull    = 0.5,
        max.overlaps  = Inf,
        segment.color = "black",
        segment.alpha = 0.6,
        segment.size  = 0.3,
        min.segment.length = 0.1,
        seed          = 42,
        show.legend   = FALSE
      ) +
      scale_shape_manual(values = c(`FALSE` = 21, `TRUE` = 24), guide = "none") +
      scale_y_log10(breaks = y_breaks, labels = y_labels) +
      scale_x_continuous(trans = "log1p") +
      scale_size_area(max_size = 18, name = "Bacteriophage (%)") +
      scale_fill_manual(values  = cols, name = "COG category") +
      scale_colour_manual(values = cols, guide = "none") +
      coord_cartesian(clip = "off") +
      theme_ipsum(base_family = "Avenir Light", base_size = 7) +
      theme(
        legend.position  = "bottom",
        legend.box       = "vertical",
        legend.key.size  = unit(0.3, "cm"),
        legend.text      = element_text(size = 7),
        legend.title     = element_text(size = 7, family = "Avenir Heavy"),
        legend.spacing.y = unit(0.1, "cm"),
        plot.margin      = margin(5, 40, 5, 5),
        axis.title.x     = element_text(hjust = 0.5, family = "Avenir Heavy", size = 7),
        axis.title.y     = element_text(hjust = 0.5, family = "Avenir Heavy", size = 7)
      ) +
      guides(
        fill = guide_legend(ncol = 3, override.aes = list(shape = 21, size = 3)),   # keeps filled circles in legend
        size = guide_legend(nrow = 1, override.aes = list(shape = 21))
      ) +
      labs(
        x = expression(log(1 + -log[10](q.value))),
        y = "Odds ratio (log10)"
      )

  # Export in pdf — A5 landscape
    ggsave(BubblePlot_EggNOG_Output_File,
           plot   = p,
           width  = 8.27,
           height = 5.83,
           units  = "in",
           device = cairo_pdf)


# 8. Bubble plot of the tests made on the split COG categories
  # Create a fig for legend only
    pct_max=100
    pct_breaks=c(10, 25, 50, 75, 100)

    # Dummy data: one row per COG category, just to populate the color legend
    df_for_legend=COG_functional_cat %>%
      transmute(
        Functional_category_description,
        neglog10_q            = 1,
        odds.ratio            = 1,
        Percentage_NAP_Phages = 50   # arbitrary, within limits — just to show a bubble
      )

    p_ghost=ggplot(df_for_legend, aes(x    = neglog10_q,
                                      y    = odds.ratio,
                                      size = Percentage_NAP_Phages,
                                      fill = Functional_category_description)) +
      geom_point(shape = 21) +
      scale_size_area(max_size = 18,
                      limits   = c(0, pct_max),
                      breaks   = pct_breaks,
                      name     = "Bacteriophage (%)") +
      scale_fill_manual(values = setNames(COG_functional_cat$Functional_category_RGB_color,
                                          COG_functional_cat$Functional_category_description),
                        name   = "COG category",
                        drop   = FALSE) +   # show all levels even if absent from data
      theme_ipsum(base_family = "Avenir Light", base_size = 7) +
      theme(
        legend.position  = "bottom",
        legend.box       = "vertical",
        legend.key.size  = unit(0.2, "cm"),
        legend.text      = element_text(size = 7),
        legend.title     = element_text(size = 7, family = "Avenir Heavy"),
        legend.spacing.y = unit(0.05, "cm")
      ) +
      guides(
        fill = guide_legend(ncol = 1, override.aes = list(size = 3)),
        size = guide_legend(nrow = 1, override.aes = list(size = c(2, 4, 6, 8, 10)))
      )

    # Export legend - A6 portrait
    legend_only=get_legend(p_ghost)
    rm(p_ghost, df_for_legend)
    ggsave(BubblePlot_COGcatsplitted_Legend_Output_File,
           plot   = ggdraw(legend_only),
           width  = 4.13,
           height = 5.83,
           units  = "in",
           device = cairo_pdf)

  # Bubbleplot on the tests
    # Transform data
      # q.value -> q_adj to avoid values of 0 -> -log(q_adj)
      # Inf odds ratios (a zero cell in the 2x2 table) are flagged and placed on a ceiling row (linear axis: 0 is kept)
    df1=as.data.frame(with_tests_COG_CAT_splitted) %>%
      mutate(
        Functional_category_description = COG_Functional_category_description,
        q_adj       = pmax(q.value, 1e-300),
        neglog10_q  = -log10(q_adj),
        or_infinite = is.infinite(odds.ratio)
      ) %>%
      filter(is.finite(neglog10_q), !is.na(odds.ratio), odds.ratio >= 0)

    # Ceiling: one tick step above the top regular break
    finite_max_cat=max(df1$odds.ratio[!df1$or_infinite])
    y_breaks_cat=pretty(c(0, finite_max_cat))
    y_step_cat=diff(y_breaks_cat)[1]
    or_ceiling_cat=max(y_breaks_cat) + y_step_cat
    has_inf_cat=any(df1$or_infinite)

    df1=df1 %>%
      mutate(odds.ratio_plot = if_else(or_infinite, or_ceiling_cat, odds.ratio))

    if(has_inf_cat){
      y_labels_cat=c(as.character(y_breaks_cat), "∞")
      y_breaks_cat=c(y_breaks_cat, or_ceiling_cat)
    }else{
      y_labels_cat=as.character(y_breaks_cat)
    }

    # Bubbles to be labelled: top 10 by significance + odds ratio combined
    df1_top10=df1 %>%
      slice_max(order_by  = neglog10_q + log(pmax(odds.ratio_plot, 1e-3)),
                n         = 10,
                with_ties = FALSE)

    # Plot with odds.ratio and q-value thresholds
    q_thresh=0.05
    x_thresh=-log10(q_thresh)

    p_COGCAT=ggplot(df1, aes(x     = neglog10_q,
                             y     = odds.ratio_plot,
                             size  = Percentage_NAP_Phages,
                             fill  = Functional_category_description,
                             shape = or_infinite)) +
      { if(has_inf_cat) geom_hline(yintercept = or_ceiling_cat - y_step_cat/2,   # axis-break line
                                   linetype = "dotted", linewidth = 0.4, color = "grey50") } +
      geom_point(alpha = 0.7, color = "black", stroke = 0.25) +
      geom_hline(yintercept = 1,        linetype = "dashed", linewidth = 0.6, color = "black") +
      geom_vline(xintercept = x_thresh, linetype = "dashed", linewidth = 0.6, color = "black") +
      scale_shape_manual(values = c(`FALSE` = 21, `TRUE` = 24), guide = "none") +
      scale_y_continuous(breaks = y_breaks_cat, labels = y_labels_cat,
                         expand = expansion(mult = c(0.05, 0.08))) +
      scale_x_continuous(trans = "log1p") +
      scale_size_area(max_size = 18,
                      limits   = c(0, pct_max),    # consistent with legend
                      breaks   = pct_breaks,
                      name     = "Bacteriophage (%)") +
      scale_fill_manual(values = setNames(COG_functional_cat$Functional_category_RGB_color,
                                          COG_functional_cat$Functional_category_description),
                        name = "COG category") +
      coord_cartesian(clip = "off") +
      theme_ipsum(base_family = "Avenir Light", base_size = 7) +
      theme(
        legend.position = "none",          # legend exported separately
        plot.margin     = margin(5, 40, 5, 5),
        axis.title.x    = element_text(hjust = 0.5, family = "Avenir Heavy", size = 7),
        axis.title.y    = element_text(hjust = 0.5, family = "Avenir Heavy", size = 7)
      ) +
      labs(
        x = expression(log(1 + -log[10](q.value))),
        y = "Odds ratio"
      ) +
      geom_text_repel(data        = df1_top10,
                      aes(label   = Functional_category_description),
                      size        = 2.47,
                      family      = "Avenir Light",
                      color       = "black",
                      box.padding = 0.6,
                      force         = 5,
                      force_pull    = 0.5,
                      max.overlaps = Inf,
                      segment.color = "black",
                      segment.alpha = 0.6,
                      segment.size  = 0.3,
                      min.segment.length = 0.1,
                      seed          = 42)

    # Export in pdf — A6 portrait
    ggsave(BubblePlot_COGcatsplitted_Output_File,
           plot   = p_COGCAT,
           width  = 4.13,
           height = 5.83,
           units  = "in",
           device = cairo_pdf)
