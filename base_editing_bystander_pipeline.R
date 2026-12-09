#input the files

input_file = "user_input.txt"
codon_file = "codon_table.txt"
blosum_file = "blosum_scoring_system.txt"
output_dir = "pipeline_output"   

#make an output directory to save the tables you make

dir.create(output_dir, showWarnings=FALSE)

#read the files as tables 

variants = read.delim(input_file, header = TRUE, stringsAsFactors = FALSE, check.names = FALSE) # check.names = FALSE stops R from rewriting odd column names

variants$dna_window = toupper(variants$dna_window) #makes sure the input DNA is uppercase to be able to match to the codons 

codon_table = read.delim(codon_file, header = TRUE, stringsAsFactors = FALSE, colClasses = "character") # colClasses = character prevents R from mistaking single letters for commands (eg. Amino acids T and F as TRUE/FALSE)

blosum = read.delim(blosum_file, header = TRUE, stringsAsFactors = FALSE, colClasses = c("character", "character", "numeric"))

#being able to call the amino acid (col 2 of codon table) based on the codon (col 1 of codon table) 
codon_lookup = codon_table[[2]]          
names(codon_lookup) = codon_table[[1]]   

#being able to call the BLOSUM substitution score (col 3 of blosum table) based on the amino acid substitution (joining col 1 and col 2 of blosum table for old <-> new amino acid - substitutions in either direction return the same score) 
blosum_lookup = blosum[[3]] 
names(blosum_lookup) = paste0(blosum[[1]], blosum[[2]]) 

#making graph comparing mutation type against allele frequency, PER GENE 

type_colours <- c(Missense = "blue", Nonsense = "red")

for (gene_name in unique(variants$gene)) {
  gene_data = variants[variants$gene == gene_name, ]
  bar_data = gene_data[order(gene_data$mutation_type,-gene_data$allele_frequency), ]
  bar_colours <- type_colours[as.character(bar_data$mutation_type)]

#plotting allele frequency on a log scale to simplify values + assigning bounds for the resulting y-axis values 

  y_low = 10^floor(log10(min(bar_data$allele_frequency)))
  y_high = 10^ceiling(log10(max(bar_data$allele_frequency)))

#making graph comparing mutation type against allele frequency, PER GENE 
  barplot(bar_data$allele_frequency, names.arg = bar_data$aa_change, col = bar_colours, log = "y", ylim = c(y_low, y_high), xlab = "Variant", ylab = "Allele Freq. (log scale)", main = paste(gene_name, "Mutation Type vs Allele Frequency"))
  legend("topright", legend = names(type_colours), fill = type_colours, bty = "n")

#making graph comparing location of variant along the gene against allele frequency, PER GENE 
#using log10(allele_freq) to simplify values 

  log_freq = log10(gene_data$allele_frequency)
  point_colours = type_colours[as.character(gene_data$mutation_type)]

  x_range = range(gene_data$cdna_position)
  x_pad = (x_range[2] - x_range[1]) * 0.08

  plot(gene_data$cdna_position, log_freq, type = "n", xlim = c(x_range[1] - x_pad, x_range[2] + x_pad), ylim = c(min(log_freq) - 0.4, max(log_freq) + 0.4), xlab = "Variant Position Along cDNA", ylab = "log10(allele frequency)", main = paste(gene_name, "Variant Position vs Allele Frequency"))

#making it a lollipop plot - variant position along gene is plotted on x axis and log10(allele_freq) on y axis, and there are lines connecting the data point to the x-axis to look like lollipops

  segments(x0 = gene_data$cdna_position, y0 = par("usr")[3], x1 = gene_data$cdna_position, y1 = log_freq, col = point_colours, lwd = 2)

  points(gene_data$cdna_position, log_freq, pch = 19, cex = 1.6, col = point_colours)
  
  text(gene_data$cdna_position, log_freq, labels = gene_data$aa_change, pos = 3, cex = 0.8)
  
legend("top", legend = names(type_colours), col = type_colours, horiz = TRUE, pch = 19, bty = "n")}

#reads the DNA window, given the start of the frame, to read codons and convert to amino acid chain 
#loop to do this for every variant  

translate_window = function(window, frame_start) {
  start = frame_start
  n_codons = floor((nchar(window) - start + 1) / 3) #incomplete codons at the end of the window are not considered 
  codon_starts = start + 3 * (seq_len(n_codons) - 1)
  codons = substring(window, codon_starts, codon_starts + 2) #makes a list of the codons in the window 
  amino_acids = unname(codon_lookup[codons]) #finds the amino acids for each codon 
  return(data.frame(codon_start = codon_starts, codon = codons, aa = amino_acids, stringsAsFactors = FALSE)) }
    

#defining blosum scores based on amino acid substitutions
score_change = function(old_aa, new_aa) {
  score = unname(blosum_lookup[paste0(old_aa, new_aa)])
  return(score) }
  
#analyzes variants per row - each row of "user_input.txt" is one variant  
analyze_variant = function(row) {
  parts = strsplit(row$aberration, ">")[[1]] #considering the point mutation eg. G>A
  ref_base = parts[1]   # the base before the mutation (normal) - G here 
  alt_base = parts[2]   # the base after the mutation (mutant) - A here 
  
    #defines the variants as adenine or cytidine base editable, or not base editable 
    if (row$aberration %in% c("G>A", "C>T")) {
    editor <- "Adenine base editable"
  } else if (row$aberration %in% c("T>C", "A>G")) {
    editor <- "Cytidine base editable"
  } else {
    editor <- "Not base editable by these rules"
  }

  bases = strsplit(row$dna_window, "")[[1]] #numbering bases from left to right (5' -> 3') to indicate the position of test nucleotide substitutions
  
  #then, testing the effect of bystander editing - look for every letter in the DNA window equal to the "mutant" base and test turning it back into the "normal" base
  editable_positions = which(bases == alt_base)
  nucleotide_labels = paste0(alt_base, seq_along(editable_positions))
  
  codon_info = translate_window(row$dna_window, row$frame_start)
  aa_sequence = paste(codon_info$aa, collapse = "") 

  results = list()   #empty list that will get added to
  if (editor != "Not base editable by these rules") {
    for (j in seq_len(nrow(codon_info))) {

      codon_start = codon_info$codon_start[j]
      codon_positions = codon_start:(codon_start + 2)

      in_codon = which(editable_positions %in% codon_positions)
      if (length(in_codon) == 0) next   #go to next codon if there is nothing to edit (no applicable nucleotide in the codon)

      #if a codon has multiple applicable nucleotides, test the effect of switching combinations of one/both/all 3 of them
      for (n_edited in seq_along(in_codon)) {
        combos = combn(seq_along(in_codon), n_edited)

        for (k in seq_len(ncol(combos))) {   
          chosen = in_codon[combos[, k]]
          positions = editable_positions[chosen]

          #Make the edited codon: split into letters, swap the chosen letters for the normal base, and glue back together.
          codon_letters = strsplit(codon_info$codon[j], "")[[1]]
          codon_letters[positions - codon_start + 1] = ref_base
          new_codon = paste(codon_letters, collapse = "")

          old_aa = codon_info$aa[j]
          new_aa = unname(codon_lookup[new_codon])
          
          #characterizing the swaps as a short explanation for the BLOSUM score (a more positive score is a less disruptive swap)

          if (new_aa == old_aa) {
            effect <- "Same amino acid"
          } else if (new_aa == "*") {
            effect <- "Stop gained"
          } else if (old_aa == "*") {
            effect <- "Stop lost"
          } else {
            effect <- "Amino acid changed"
          }

#summarize the possible bystander substitutions and associated BLOSUM scores for the variant 

          results[[length(results) + 1]] <- data.frame(
            Gene = row$gene,
            Protein_Change = row$aa_change,
            Editor_Type = editor,
            Edited_Nucleotide = paste(nucleotide_labels[chosen], collapse = " + "),
            Window_Position = paste(positions, collapse = " + "),
            Num_Edited_Together = n_edited,   # used for the sum, removed from the final table
            Codon_Before = codon_info$codon[j],
            Codon_After = new_codon,
            AA_Before = old_aa,
            AA_After = new_aa,
            Effect = effect,
            BLOSUM_Score = score_change(old_aa, new_aa),
            stringsAsFactors = FALSE)
        }
      }
    }
  }

#disregards substitutions in incomplete codons of the window 
  covered = unlist(lapply(codon_info$codon_start, function(s) s:(s + 2)))
  n_unscored = sum(!(editable_positions %in% covered))
  
  SUM_ALL_COMBINATIONS = TRUE

  # do.call(rbind, list) collates tables 
  if (length(results) > 0) {
    tbl = do.call(rbind, results)
    if (SUM_ALL_COMBINATIONS) {
      total = sum(tbl$BLOSUM_Score)
    } else {
      total = sum(tbl$BLOSUM_Score[tbl$Num_Edited_Together == 1])
    }
  } else {
    # No bystanders at all (or not an editable variant type): one explanatory row.
    tbl = data.frame(Gene = row$gene, Protein_Change = row$aa_change,
                      Editor_Type = editor,
                      Edited_Nucleotide = "none in a complete codon",
                      Window_Position = NA, Num_Edited_Together = NA,
                      Codon_Before = NA, Codon_After = NA, AA_Before = NA,
                      AA_After = NA, Effect = NA, BLOSUM_Score = NA,
                      stringsAsFactors = FALSE)
    # No bystanders = nothing disruptive, so the sum is 0 for editable types.
    total = ifelse(editor == "Not base editable by these rules", NA, 0)
  }


  tbl$Num_Edited_Together = NULL

  #sum up the BLOSUM scores for the variant
  sum_row = tbl[1, ]
  sum_row[1, ] = NA
  sum_row$Gene = row$gene
  sum_row$Protein_Change = row$aa_change
  sum_row$Edited_Nucleotide = "SUM OF BLOSUM SCORES"
  sum_row$BLOSUM_Score = total
  tbl = rbind(tbl, sum_row)

  return(list(table = tbl, total = total, editor = editor,
              aa_sequence = aa_sequence, n_unscored = n_unscored)) } 

summary_list = list()   # will collect one line per variant for the final ranking
all_tables = list()   # will collect every variant's table

for (i in seq_len(nrow(variants))) {
  row = variants[i, ]
  res = analyze_variant(row)


  all_tables[[i]] = res$table
  summary_list[[i]] = data.frame(Gene = row$gene, Protein_Change = row$aa_change, Editor_Type = res$editor, BLOSUM_Sum = res$total, stringsAsFactors = FALSE) } 

#output the substitutions + scores summary file 

write.csv(do.call(rbind, all_tables), file.path(output_dir, "all_variant_tables.csv"), row.names = FALSE, na = "")

#ranks all variants in descending order by BLOSUM sum 

ranking = do.call(rbind, summary_list)
ranking = ranking[order(ranking$BLOSUM_Sum, decreasing = TRUE), ]
ranking$Rank = seq_len(nrow(ranking))
ranking = ranking[, c("Rank", "Gene", "Protein_Change", "Editor_Type", "BLOSUM_Sum")]
print("Pipeline complete. Output files and graphs can be found in the original folder. A higher BLOSUM score indicates that the variant is better amenable to base editing without disruptive bystanders.")

#output the ranking summary file 

write.csv(ranking, file.path(output_dir, "variant_ranking.csv"), row.names = FALSE)
