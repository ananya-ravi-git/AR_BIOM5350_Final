# Claude history: R base-editing bystander pipeline

Date: Wednesday, December 9, 2026

Input files attached by the user: `user_input.txt`, `codon_table.txt`, `blosum_scoring_system.txt` (the codon and BLOSUM files were later re-uploaded in corrected form).

Notes on this transcript: user messages and Claude's replies are reproduced in order. Background tool work (installing R, running the script, checking plots) is summarised in brackets. The final version of the code is in the appendix at the end, and is also delivered as `base_editing_bystander_pipeline.R`.

---

## 1. User

Please use beginner-level R code and include comments on each step of the code, and why you used certain commands over others.

Please make a pipeline that can use the information in “user_input.txt” about pathogenic variants found in genes of interest (attached. It is a tab-delimited text file with header). The columns are: column 1 – gene (which is the gene name), column 2 - cDNA position (which tells you where in the coding DNA strand the mutation happens), column 3 - aberration (which is the mutation itself), column 4 - amino acid change (which is the consequence of the mutation), column 5 - mutation type (missense or nonsense), column 6 - allele frequency (how common the mutation is, so a higher allele frequency makes it more common), column 7 – DNA window (the 27 base pairs of DNA from the human genome with the mutation site in the middle), column 8 – closest reading start (this is a number indicating what letter of the DNA window the amino acid reading frame starts at). 

Then, for each gene, given the variants inputted in that gene, the pipeline should make a graph comparing mutation type versus allele frequency, and a graph plotting the relative positions of the variants along the gene versus allele frequency (based on the cDNA aberration position – for example, 136 is earlier in the gene that 1222).

Then the pipeline should look at the DNA window provided. Keeping in mind where the reading frame starts, it should construct the corresponding amino acid sequence for that DNA window using the codon table attached (tab-delimited text file with header named "codon_table.txt") where column 1 is the codon and column 2 is the resulting amino acid (symbol). 

Then it should test the effect of different base pair substitutions on the amino acid sequence for each variant. 

If it is a G>A variant based on the “aberration” column of “user_input.txt”, the pipeline should look at the DNA window and assign numbers 1,2,3... in order from left to right to all the A’s. Then, for each A, if it were changed to a G, given the codon it belongs to, the pipeline should see if it still codes for the same amino acid or if it changes, and note down what it changes to. If there are multiple As within a codon, it should try all combinations of one/both/all of them changing to Gs and note down what the new amino acids would be.

If it is a A>G variant based on the “aberration” column of “user_input.txt”, the pipeline should look at the DNA window and assign numbers 1,2,3... in order from left to right to all the G’s. Then, for each G, if it were changed to a A, given the codon it belongs to, the pipeline should see if it still codes for the same amino acid or if it changes, and note down what it changes to. If there are multiple Gs within a codon, it should try all combinations of one/both/all of them changing to As and note down what the new amino acids would be.

If it is a C>T variant based on the “aberration” column of “user_input.txt”, the pipeline should look at the DNA window and assign numbers 1,2,3... in order from left to right to all the T’s. Then, for each T, if it were changed to a C, given the codon it belongs to, the pipeline should see if it still codes for the same amino acid or if it changes, and note down what it changes to. If there are multiple Ts within a codon, it should try all combinations of one/both/all of them changing to Cs and note down what the new amino acids would be.

If it is a T>C variant based on the “aberration” column of “user_input.txt”, the pipeline should look at the DNA window and assign numbers 1,2,3... in order from left to right to all the C’s. Then, for each C, if it were changed to a T, given the codon it belongs to, the pipeline should see if it still codes for the same amino acid or if it changes, and note down what it changes to. If there are multiple Cs within a codon, it should try all combinations of one/both/all of them changing to Ts and note down what the new amino acids would be.

Use the BLOSUM scoring system (in the attached tab-delimited text file with header named "blosum_scoring_system.txt") where column 1 is the original amino acid (symbol) and column 2 is the new amino acid (symbol) and column 3 is the score for the change. 

Then the pipeline should output, for each variant, a table with the following information: 
•	The gene name and protein change from “user_input.txt”
•	If it is adenine base editable (if it’s G>A or C>T in the aberration column) or cytidine base editable (if it’s T>C or A>G in the aberration column)
•	For each numbered applicable nucleotide discussed earlier, the before and after amino acid and associated BLOSUM score 
•	Sum of the BLOSUM scores 

Then the pipeline should list all variants in “user_input.txt” in descending order of BLOSUM score sum, with a message that “the higher the sum is, the more the variant is amenable to base editing without too many disruptive bystanders”.

## 2. Claude

I'll build the R pipeline, then test-run it on your three files.

*[Installed R, wrote the first version of the script, ran it on the three files, and inspected the plots.]*

I've written the R pipeline and run it on your three files. Your `codon_table.txt` has a typo that changes the ranking, so please fix it before relying on the results.

**The codon table typo:** it lists AAA and AAG as L (leucine). In the real genetic code both are K (lysine). The script prints a warning when it sees this. With your file as given, the top of the ranking is:

| Rank | Variant | BLOSUM sum |
|---|---|---|
| 1 | ARG1 W122* | 8 |
| 2 | ARG1 S2G | 6 |
| 3 | ARG1 R21* | 6 |
| 4 | PAH R270K | 5 |

With AAA and AAG corrected to K, the order changes noticeably:

| Rank | Variant | BLOSUM sum |
|---|---|---|
| 1 | PAH R270K | 15 |
| 2 | PAH G46S | 13 |
| 3 | ARG1 W122* | 8 |
| 4 | ARG1 S2G | 7 |

PAH G46S moves from rank 10 to rank 2, and PAH R261* stays last at -15 either way. I left your file untouched. To fix it, edit those two lines in `codon_table.txt` and rerun.

**What the script does:** it makes two graphs per gene and translates each DNA window in its reading frame. It tests every single and combined bystander edit within each codon, scores them with BLOSUM, and saves a table per variant. It then ranks all variants with your message.

- **Beginner-level R:** it uses only base R, so there are no packages to install. Every step is commented with what it does and why that command was chosen.
- **The four editing rules:** I wrote one general block instead of four near-identical ones. It finds every letter equal to the mutant base and tests turning it back into the normal base, which gives exactly your G>A, A>G, C>T and T>C rules.
- **Allele frequency plots:** the graphs use log10 of allele frequency, because the values span roughly 1e-7 to 1e-3.

**Assumptions to check:**
- **Window is the normal sequence:** I assumed the window shows the sequence before the mutation, with the variant site at position 14. The script warns if the middle letter doesn't match the aberration. All 11 of your windows matched.
- **Target base not counted:** the target base itself is never scored, only the other letters of the same kind.
- **Reading frame start:** values like 11 are treated as the same frame as 2, since only the remainder after dividing by 3 matters.
- **Sum of scores:** it adds up every tested scenario, singles and combinations. Setting `SUM_ALL_COMBINATIONS` to `FALSE` at the top counts singles only.
- **Stop codons:** your BLOSUM file has no stop-codon rows, so I used the BLOSUM62 values (-4 for any change to or from a stop, +1 for stop to stop). They are editable settings at the top of the script.
- **Unscored letters:** letters in incomplete codons at the window edge can't be translated. They are reported in a note instead of scored.

Files are in `/home/claude`:
- `base_editing_bystander_pipeline.R`
- `pipeline_output.zip` (4 graphs, one CSV per variant, `all_variant_tables.csv`, `variant_ranking.csv`)

To run it yourself, put the script and your three `.txt` files in one folder. Then use `setwd()` to point R at that folder and run `source("base_editing_bystander_pipeline.R")`.

## 3. User

1. I manually performed what the pipeline would do, for the input variants, to check your output. Please number relevant nucleotides based on their position from left to right of the provided DNA window, but only consider amino acid changes after the reading frame starts. the reading frame tells you where to start reading the codons by, and therefore where the amino acid sequence starts. I see that you tested the effect of nucleotide substitutions on amino acid sequence in regions before the reading frame from your output for ARG1 S2G and ARG1 R21* . You are considering nucleotides before the reading frame starts as coding. This is unnecessary and also considers an incorrect amino acid sequence for the whole window. You have considered the correct reading frame for the other variants. 
2. Thank you for catching the error in the codon file and the missing substitution information in the BLOSUM file. I have made the corrections (I made AAA and AAG code for K instead of L in the codon file and added the score for stop<->amino acid as -4 and stop<-> as 1 to the BLOSUM file). I have re-uploaded the files to this message - please adjust the code accordingly. 
3. In the variant_ranking output file, you can omit the window_AA_sequence column 
4. You dont need to output a table per variant - the all_variant_tables is sufficient 
5. In the all_variant_tables file, you can omit the Num_Edited_Together column 
6. For the gene_mutation_type_vs_allele_freq visual, please use bar graphs for each variant instead of the box and whisker plot (and please label each bar with the variant it corresponds to). The color scheme can remain as is. 
7. For the gene_position_vs_allele_freq visual, please include a line connecting the data point (dot) to the x-axis


Please re-write the code incorporating these edits (but please still use beginner-level R code and include comments on each step of the code, and why you used certain commands over others)

## 4. Claude

*[Rewrote the script (version 2), ran it on the corrected files, cross-checked all 11 BLOSUM sums with an independent Python calculation, and inspected the plots.]*

I've rewritten the script with all seven edits and run it on your corrected files. The BLOSUM sums for all 11 variants match a separate Python calculation I wrote as a cross-check.

1. **Reading frame:** the frame start is now used exactly as given. The old script folded the start down to its frame (11 became 2), which made letters before position 11 count as coding. Letters are still numbered left to right across the whole window, but only codons from the frame start onward are tested. ARG1 S2G now reads `MSAKS` and ARG1 R21* reads `PRGGV`. Numbered letters that aren't tested (before the frame, or in an incomplete codon at the right edge) are noted in the console.
2. **Corrected files:** I removed the stop-codon placeholder settings. Stop changes are now looked up in your BLOSUM file like any other change, and the script stops with a clear error if a pair is ever missing from it.
3. **Ranking file:** the amino acid sequence column is gone from `variant_ranking.csv`.
4. **Per-variant tables:** these are no longer saved. The console shows one short line per variant with its amino acids and sum, and `all_variant_tables.csv` holds the full tables.
5. **Edited-together column:** it is removed from `all_variant_tables.csv`. The script still uses it internally for the singles-only option.
6. **Bar graph:** there is one bar per variant, labelled with the variant, in the same colours. The bars are grouped by mutation type and sorted by frequency within each group. The y-axis is a log scale of the actual allele frequencies, because on a linear scale PAH R408W would make the other bars invisible. A bar graph on a log scale has an arbitrary baseline, so compare bar heights rather than areas.
7. **Position graph:** each dot now has a line down to the x-axis. I also moved the legend to the top so it doesn't cover the lines.

The ranking changed for the two ARG1 variants that start at frame 11:

| Rank | Variant | Sum |
|---|---|---|
| 1 | PAH R270K | 15 |
| 2 | PAH G46S | 13 |
| 3 | ARG1 W122* | 8 |
| 4 | ARG1 S2G | 5 (was 7) |
| 5 | ARG1 R291* | 5 |
| 6 | PAH Q428* | 3 |
| 7 | ARG1 I8T | 3 |
| 8 | PAH Q383* | 2 |
| 9 | ARG1 R21* | 0 (was 6) |
| 10 | PAH R408W | -1 |
| 11 | PAH R261* | -15 |

Everything is in `/home/claude`:
- `base_editing_bystander_pipeline.R`
- `pipeline_output.zip` (4 graphs, `all_variant_tables.csv`, `variant_ranking.csv`)

## 5. User

Thank you for incorporating the edits. I also checked the output for ARG1 R21* and S2G and they look good now.

## 6. Claude

You're welcome, glad R21* and S2G now match your manual check. If you add more variants to `user_input.txt`, the script should handle them as long as the columns stay in the same order and the windows are 27 letters with the variant site in the middle.

## 7. User

in 3a of the  pipeline version 2, why do you need stringsAsFactors=FALSE:

```plaintext
return(data.frame(codon_start = codon_starts, codon = codons,
                    aa = amino_acids, stringsAsFactors = FALSE))
```

## 8. Claude

It isn't strictly needed on a modern R, but it protects the script on older versions.

The argument controls whether text columns become **factors** (R's category type, stored internally as integer codes with labels) or stay as plain text. Before R 4.0.0 the default was `TRUE`, so `codon` and `aa` would have silently become factors. From R 4.0.0 onward the default is `FALSE`, so on a current install, deleting it changes nothing.

The factor conversion would have caused real problems later in the script:

- **`strsplit(codon_info$codon[j], "")`** fails on a factor. It needs plain text and gives a "non-character argument" error.
- **`new_aa == old_aa`** compares `old_aa` (from the data frame) with `new_aa` (from the lookup vector, plain text). Comparing a factor with text can behave unexpectedly, and comparing two factors with different sets of labels throws an error.
- **Indexing** with a factor uses its hidden integer codes instead of its text labels, so a lookup like `codon_lookup[some_factor]` can return the wrong amino acid without any warning.

I wrote it explicitly so the script behaves the same on any R version and nobody has to remember which version changed the default. For the same reason, `read.delim()` in Step 1 also says `stringsAsFactors = FALSE`.

If you know everyone running the script has R 4.0 or later, you can delete it safely. You can check your version by typing `R.version.string` in the console.

## 9. User

role of strsplit( ) in 3c

## 10. Claude

`strsplit()` cuts a piece of text into smaller pieces wherever it finds a separator you specify. It is used three times in 3c.

**1. Splitting the aberration**
```r
parts <- strsplit(row$aberration, ">")[[1]]
```
`"G>A"` is cut at the `>` into `"G"` and `"A"`, which become `ref_base` and `alt_base`. This is how one block of code handles all four rules (G>A, A>G, C>T, T>C) instead of four copies.

**2. Splitting the DNA window into single letters**
```r
bases <- strsplit(row$dna_window, "")[[1]]
```
An empty separator `""` means "cut between every character", so the 27-letter window becomes 27 separate letters. R can't ask "which letters equal A?" about a single long string, but it can on a vector of letters (`which(bases == alt_base)`). It also lets us look up the middle letter with `bases[centre]`.

**3. Splitting a codon to edit it**
```r
codon_letters <- strsplit(codon_info$codon[j], "")[[1]]
codon_letters[positions - codon_start + 1] <- ref_base
```
`"AAA"` becomes `"A" "A" "A"`, so I can swap just the chosen letters (for example the first and third) and then glue them back with `paste(..., collapse = "")`. Text can't be edited letter by letter in R, but a vector can.

**Why the `[[1]]`?** `strsplit()` always returns a **list** with one entry per piece of text you give it, even if you give it only one. `[[1]]` pulls out the first entry, which gives you the plain vector of pieces you actually want.

**Why `strsplit()` and not `substring()`?** I use `substring()` in `translate_window()` to cut out codons at known positions. `strsplit()` is the better fit here because we want every letter separated, or we want to split on a symbol like `>`, rather than cut at fixed positions.

## 11. User

1. what exactly do rbind( ) and do.call( ) do? Why use join() instead of rbind(), or rbind() instead of do.call()?
2. I dont think we need the part of the code in 3c that avoids numbering the nucleotide at the position of the variant since the input user sequence is wild type DNA and not the mutated version. for example, if you are considering a G>A mutation and want to test changing all the As in the window to Gs, the nucleotide at position 14 ("variant position") will be G and therefore wont be changed. you dont need the warning message to double check the window - let me know if you agree

## 12. Claude

## 1. `rbind()`, `do.call()`, and joins

**`rbind()`** means "row bind". It stacks tables on top of each other, so the rows of the second go beneath the first. The columns must have the same names. I use it directly in `tbl <- rbind(tbl, sum_row)` to add the sum as a last row, because there are exactly two tables.

**`do.call()`** calls a function and hands it the contents of a list as its separate arguments. It's needed because my tests accumulate in a **list** (`results`) with a number of one-row tables that isn't known in advance. `rbind(results)` would treat the whole list as one thing and give a confusing result. What I actually need is `rbind(results[[1]], results[[2]], results[[3]], ...)`, however many there are. `do.call(rbind, results)` does that unpacking for any length. The same trick stacks the per-variant tables in Step 4 and Step 5.

An alternative to `do.call()` is to call `rbind()` inside the loop each time (`all <- rbind(all, new_row)`). It works, but it is slower on big tables and clumsier to read.

**`join()`:** base R has no function called `join()`. You may be thinking of `merge()` in base R, or `left_join()` in the dplyr package. Those combine tables **side by side**, matching rows by a shared key column, like a VLOOKUP in Excel. They add columns, whereas `rbind()` adds rows. Here every table has identical columns and we only need to stack them, with no matching by key, so `rbind()` is the right tool.

## 2. The check for the variant position

I agree with your reasoning, with one clarification: nothing in the code skips position 14. The numbering just uses `which(bases == alt_base)`. Because the window is wild type, position 14 holds the normal base (G in your G>A example), so it is never picked up as an A. The only code related to this is the warning, which just prints a message and doesn't change any numbering or results.

So the warning isn't needed for the logic to work. I'd lean towards keeping it as a cheap guard for future input files. It prints nothing when the window is right, which it was for all 11 of your variants. If a window were ever pasted from the mutant sequence, the target base would get numbered and scored as a bystander with no sign that anything was wrong. If you'd rather have a shorter script, removing the `centre` lines and the `if` block that prints the warning is safe. Tell me which you'd like and I'll make the change.

## 13. User

please remove that warning since it is unlikely to happen and gives a shorter script

## 14. Claude

I removed the warning and its `centre` line from step 3c. In their place is a short comment saying the window is wild type, so the variant site holds the normal base and is never counted as a bystander.

I reran the script and every graph and table is identical to the previous run, so nothing else changed. The updated script is `base_editing_bystander_pipeline.R`.

## 15. User

can you please return a complete chat history of this interaction including the code which I can download

---

# Appendix: final code (version 2, warning removed)

This is the same file as `base_editing_bystander_pipeline.R`. The very first version of the script (from reply 2) was replaced by this one in reply 4.

```r
##############################################################################
# BASE-EDITING BYSTANDER PIPELINE (beginner-level R, base R only) - version 2
#
# What it does:
#   1. Reads your variants (user_input.txt), codon table, and BLOSUM scores
#   2. Makes 2 graphs per gene (a bar graph of allele frequency for each
#      variant, and cDNA position vs allele frequency)
#   3. Translates each DNA window into amino acids, starting at the reading frame
#   4. Tests every possible "bystander" edit in the window, scores it with
#      BLOSUM, and saves ONE table containing every variant
#   5. Ranks all variants by their BLOSUM sum
#
# How to run:  put this script and the 3 .txt files in the same folder, then
#   setwd("path/to/that/folder")      # <- in R/RStudio, set your working folder
#   source("base_editing_bystander_pipeline.R")
#
# I only use base R (no extra packages to install) so the script runs on any
# computer that has R, and every command is a standard one you can look up
# with ?command_name (for example ?read.delim).
##############################################################################


##############################################################################
# STEP 0: SETTINGS - the only part you should need to change
##############################################################################

input_file  <- "user_input.txt"
codon_file  <- "codon_table.txt"
blosum_file <- "blosum_scoring_system.txt"
output_dir  <- "pipeline_output"   # all graphs and tables are saved here

# When one codon has several editable letters, the pipeline tests each one
# alone AND every combination of them together.
#   TRUE  = the "sum of BLOSUM scores" adds up ALL of those tested scenarios
#   FALSE = the sum only adds up the single-letter edits
SUM_ALL_COMBINATIONS <- TRUE

# dir.create makes the output folder. showWarnings = FALSE stops R from
# complaining if the folder already exists (e.g. when you re-run the script).
dir.create(output_dir, showWarnings = FALSE)

# Make R print wide tables on one line instead of wrapping them.
options(width = 200)


##############################################################################
# STEP 1: READ THE THREE INPUT FILES
##############################################################################

# read.delim() is made for TAB-delimited text files (read.csv would expect
# commas). header = TRUE means line 1 holds column names.
# check.names = FALSE stops R from rewriting odd column names, and
# strip.white = TRUE trims stray spaces (your "cDNA Position " header has one).
variants <- read.delim(input_file, header = TRUE, stringsAsFactors = FALSE,
                       check.names = FALSE, strip.white = TRUE)

# I rename the columns to short, space-free names so the code below is easier
# to read. This relies on your column ORDER (gene, position, aberration, ...).
names(variants) <- c("gene", "cdna_position", "aberration", "aa_change",
                     "mutation_type", "allele_frequency", "dna_window",
                     "frame_start")

# toupper() makes sure every DNA letter is a capital, so "a" and "A" match.
variants$dna_window <- toupper(variants$dna_window)

# colClasses = "character" forces R to read every column as text. Without it,
# R can mistake single letters like "T" or "F" (Thr, Phe) for TRUE/FALSE!
codon_table <- read.delim(codon_file, header = TRUE, stringsAsFactors = FALSE,
                          colClasses = "character", strip.white = TRUE)

# Here the 3rd column is a number, so I say so explicitly.
blosum <- read.delim(blosum_file, header = TRUE, stringsAsFactors = FALSE,
                     colClasses = c("character", "character", "numeric"),
                     strip.white = TRUE)

# ---- Build "lookup tables" -------------------------------------------------
# A named vector lets us ask codon_lookup["ATG"] and instantly get "M".
# This is simpler and faster than searching through the table every time.
codon_lookup <- codon_table[[2]]          # the amino acid symbols
names(codon_lookup) <- codon_table[[1]]   # the codons become the names

# For BLOSUM we need TWO letters to find a score, so I glue them together:
# the name "AG" holds the score for Ala -> Gly. paste0() joins with no space.
# Your updated file now also contains the stop codon ("*") rows, so stop
# changes are looked up exactly like any other amino acid change.
blosum_lookup <- blosum[[3]]
names(blosum_lookup) <- paste0(blosum[[1]], blosum[[2]])
# (Your file lists each pair in both directions, with duplicates. That is fine:
#  a named vector simply returns the first match.)

# ---- Safety checks on the input files --------------------------------------
if (length(codon_lookup) != 64) {
  message("WARNING: the codon table does not have 64 codons.")
}
# In the real genetic code AAA and AAG both code for lysine (K).
if (codon_lookup["AAA"] != "K" || codon_lookup["AAG"] != "K") {
  message("WARNING: in ", codon_file, " AAA is listed as ", codon_lookup["AAA"],
          " and AAG as ", codon_lookup["AAG"], ". The standard genetic code has ",
          "K (lysine) for both.")
}


##############################################################################
# STEP 2: GRAPHS FOR EACH GENE
##############################################################################

# Colours: one per mutation type, used in both graphs. Defined once, outside
# the loop, because it never changes from gene to gene.
type_colours <- c(Missense = "steelblue", Nonsense = "firebrick")

# unique() gives each gene name once, and the loop repeats the plotting code
# for every gene, so you never have to copy and paste code per gene.
for (gene_name in unique(variants$gene)) {

  # Keep only this gene's rows. The comma at the end means "all columns".
  gene_data <- variants[variants$gene == gene_name, ]

  # ---- Graph A: bar graph, one bar per variant -----------------------------
  # order() gives the row order that sorts the table. Sorting by mutation type
  # first (the minus sign flips the frequency so the MOST common comes first)
  # puts same-type bars next to each other, so you can compare the types.
  bar_data <- gene_data[order(gene_data$mutation_type,
                              -gene_data$allele_frequency), ]
  bar_colours <- type_colours[as.character(bar_data$mutation_type)]

  # Allele frequencies range over several powers of 10, so I use a log10 y-axis
  # (each tick is 10x the one below). On a normal axis the rarest variants
  # would be invisible. A log axis cannot start at 0, so I pick the power of
  # 10 just below the smallest value (floor) and just above the largest
  # (ceiling) as the axis limits. barplot() starts the bars at the lower limit.
  y_low  <- 10^floor(log10(min(bar_data$allele_frequency)))
  y_high <- 10^ceiling(log10(max(bar_data$allele_frequency)))

  # png() opens an image file; everything plotted until dev.off() goes into it.
  png(file.path(output_dir, paste0(gene_name, "_mutation_type_vs_allele_freq.png")),
      width = 1200, height = 1000, res = 150)

  # names.arg labels each bar with its variant (protein change).
  barplot(bar_data$allele_frequency, names.arg = bar_data$aa_change,
          col = bar_colours, log = "y", ylim = c(y_low, y_high),
          xlab = "Variant (colour = mutation type)",
          ylab = "Allele frequency (log scale)",
          main = paste(gene_name, ": allele frequency by variant and mutation type"))
  legend("topright", legend = names(type_colours), fill = type_colours, bty = "n")
  dev.off()   # closes and saves the image

  # ---- Graph B: position along the gene vs allele frequency ----------------
  # Here I plot log10(allele frequency) (e.g. -5 means 0.00001).
  log_freq <- log10(gene_data$allele_frequency)
  point_colours <- type_colours[as.character(gene_data$mutation_type)]

  png(file.path(output_dir, paste0(gene_name, "_position_vs_allele_freq.png")),
      width = 1400, height = 1000, res = 150)

  # Leave a little extra room on the left/right so the labels are not cut off.
  x_range <- range(gene_data$cdna_position)
  x_pad   <- (x_range[2] - x_range[1]) * 0.08

  # type = "n" sets up the empty plot (axes, labels, limits) WITHOUT drawing
  # the dots yet. I draw the lines first and the dots second, so each dot sits
  # neatly on top of the end of its line.
  plot(gene_data$cdna_position, log_freq, type = "n",
       xlim = c(x_range[1] - x_pad, x_range[2] + x_pad),
       ylim = c(min(log_freq) - 0.4, max(log_freq) + 0.4),
       xlab = "cDNA position (further right = later in the gene)",
       ylab = "log10(allele frequency)",
       main = paste(gene_name, ": variant position vs allele frequency"))

  # par("usr") holds the edges of the plot area; its 3rd value is the bottom
  # edge, which is where the x-axis sits. segments() draws one line per
  # variant from the x-axis (bottom edge) up to the dot.
  segments(x0 = gene_data$cdna_position, y0 = par("usr")[3],
           x1 = gene_data$cdna_position, y1 = log_freq,
           col = point_colours, lwd = 2)

  points(gene_data$cdna_position, log_freq, pch = 19, cex = 1.6,
         col = point_colours)
  # text() writes the protein change next to each dot (pos = 3 means "above").
  text(gene_data$cdna_position, log_freq, labels = gene_data$aa_change,
       pos = 3, cex = 0.8)
  legend("top", legend = names(type_colours), col = type_colours, horiz = TRUE,
         pch = 19, bty = "n")
  dev.off()
}


##############################################################################
# STEP 3: HELPER FUNCTIONS
##############################################################################
# A function is a reusable recipe. Writing these once keeps the main loop
# short and means a fix only has to be made in one place.

# ---- 3a. Translate a DNA window into codons and amino acids ----------------
translate_window <- function(window, frame_start) {
  # The reading frame starts AT the window letter given by frame_start, so the
  # first codon is letters frame_start to frame_start + 2. Letters to the left
  # of frame_start are NOT part of the coding sequence and are never read.
  # (An earlier version folded the start down with %% 3, which wrongly made
  #  letters before a start such as 11 count as coding. Using the number
  #  directly fixes that.)
  start <- frame_start

  # How many COMPLETE 3-letter codons fit from there? floor() rounds down so
  # leftover letters at the end (an incomplete codon) are ignored.
  n_codons <- floor((nchar(window) - start + 1) / 3)

  # First letter of each codon: start, start+3, start+6, ...
  codon_starts <- start + 3 * (seq_len(n_codons) - 1)

  # substring() is vectorised: it cuts out all the codons in one command.
  codons <- substring(window, codon_starts, codon_starts + 2)

  # Look up every codon in the codon table at once.
  amino_acids <- unname(codon_lookup[codons])

  return(data.frame(codon_start = codon_starts, codon = codons,
                    aa = amino_acids, stringsAsFactors = FALSE))
}

# ---- 3b. BLOSUM score for one amino acid change ----------------------------
score_change <- function(old_aa, new_aa) {
  # paste0 builds the two-letter key (e.g. "AG"); unname drops the label so
  # the table shows a clean number.
  score <- unname(blosum_lookup[paste0(old_aa, new_aa)])
  # If the pair is missing from the BLOSUM file, stop with a clear message
  # instead of quietly producing NA values that would wreck the sums.
  if (is.na(score)) {
    stop("No BLOSUM score found for ", old_aa, " -> ", new_aa)
  }
  return(score)
}

# ---- 3c. Analyse ONE variant -----------------------------------------------
# Takes one row of 'variants' and returns the output table and the BLOSUM sum.
analyze_variant <- function(row) {

  # Split the aberration, e.g. "G>A", into the normal base and the mutant base.
  parts    <- strsplit(row$aberration, ">")[[1]]
  ref_base <- parts[1]   # the base BEFORE the mutation (the "healthy" base)
  alt_base <- parts[2]   # the base AFTER the mutation

  # Your four rules (G>A, A>G, C>T, T>C) all follow the same pattern:
  #   look for every letter equal to the MUTANT base (alt_base) in the window
  #   and test turning it back into the NORMAL base (ref_base).
  # e.g. G>A -> find the A's, try changing them to G.
  # So instead of writing 4 near-identical blocks of code, one general block
  # handles all four. That is less code to check and less room for typos.
  if (row$aberration %in% c("G>A", "C>T")) {
    editor <- "Adenine base editable"
  } else if (row$aberration %in% c("T>C", "A>G")) {
    editor <- "Cytidine base editable"
  } else {
    editor <- "Not base editable by these rules"
  }

  # Split the window into single letters. The window is the normal (wild type)
  # sequence, so the variant site (middle letter) holds the NORMAL base and is
  # never picked up as a mutant-base bystander below.
  bases <- strsplit(row$dna_window, "")[[1]]

  # which() returns the POSITIONS where the condition is TRUE, left to right.
  # Numbering is based on the WHOLE window, left to right (1, 2, 3, ...), so
  # a letter's number never depends on where the reading frame starts.
  editable_positions <- which(bases == alt_base)
  nucleotide_labels <- paste0(alt_base, seq_along(editable_positions))

  # Codons start at the reading frame, so letters before it are never tested.
  codon_info <- translate_window(row$dna_window, row$frame_start)
  aa_sequence <- paste(codon_info$aa, collapse = "")   # e.g. "QRHGS..."

  # ---- Test the edits, codon by codon --------------------------------------
  results <- list()   # an empty list; we add one small table per test
  if (editor != "Not base editable by these rules") {
    for (j in seq_len(nrow(codon_info))) {

      codon_start <- codon_info$codon_start[j]
      codon_positions <- codon_start:(codon_start + 2)

      # Which editable letters sit inside THIS codon? (indexes into the vector above)
      in_codon <- which(editable_positions %in% codon_positions)
      if (length(in_codon) == 0) next   # nothing to edit here, go to next codon

      # Try 1 letter alone, then every pair, then every triple, ...
      for (n_edited in seq_along(in_codon)) {

        # combn() lists every way of choosing n_edited items.
        # IMPORTANT: I give it seq_along(in_codon) (1, 2, ...) instead of the
        # numbers themselves. If you give combn() a single number such as 14,
        # it assumes you mean 1:14 - a well-known R trap that this avoids.
        combos <- combn(seq_along(in_codon), n_edited)

        for (k in seq_len(ncol(combos))) {   # each column of 'combos' is one combination
          chosen <- in_codon[combos[, k]]
          positions <- editable_positions[chosen]

          # Make the edited codon: split into letters, swap the chosen
          # letters for the normal base, glue back together.
          codon_letters <- strsplit(codon_info$codon[j], "")[[1]]
          codon_letters[positions - codon_start + 1] <- ref_base
          new_codon <- paste(codon_letters, collapse = "")

          old_aa <- codon_info$aa[j]
          new_aa <- unname(codon_lookup[new_codon])

          if (new_aa == old_aa) {
            effect <- "Same amino acid"
          } else if (new_aa == "*") {
            effect <- "Stop gained"
          } else if (old_aa == "*") {
            effect <- "Stop lost"
          } else {
            effect <- "Amino acid changed"
          }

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

  # Letters that were numbered but not tested: before the reading frame, or in
  # an incomplete codon at the right-hand edge of the window.
  covered <- unlist(lapply(codon_info$codon_start, function(s) s:(s + 2)))
  n_unscored <- sum(!(editable_positions %in% covered))

  # do.call(rbind, list) stacks all the small tables into one big table.
  if (length(results) > 0) {
    tbl <- do.call(rbind, results)
    if (SUM_ALL_COMBINATIONS) {
      total <- sum(tbl$BLOSUM_Score)
    } else {
      total <- sum(tbl$BLOSUM_Score[tbl$Num_Edited_Together == 1])
    }
  } else {
    # No bystanders at all (or not an editable variant type): one explanatory row.
    tbl <- data.frame(Gene = row$gene, Protein_Change = row$aa_change,
                      Editor_Type = editor,
                      Edited_Nucleotide = "none in a complete codon",
                      Window_Position = NA, Num_Edited_Together = NA,
                      Codon_Before = NA, Codon_After = NA, AA_Before = NA,
                      AA_After = NA, Effect = NA, BLOSUM_Score = NA,
                      stringsAsFactors = FALSE)
    # No bystanders = nothing disruptive, so the sum is 0 for editable types.
    total <- ifelse(editor == "Not base editable by these rules", NA, 0)
  }

  # The helper column has done its job (the sum above), so drop it from the
  # table. Assigning NULL to a column removes it.
  tbl$Num_Edited_Together <- NULL

  # Add the sum as a last row of the table.
  sum_row <- tbl[1, ]
  sum_row[1, ] <- NA
  sum_row$Gene <- row$gene
  sum_row$Protein_Change <- row$aa_change
  sum_row$Edited_Nucleotide <- "SUM OF BLOSUM SCORES"
  sum_row$BLOSUM_Score <- total
  tbl <- rbind(tbl, sum_row)

  return(list(table = tbl, total = total, editor = editor,
              aa_sequence = aa_sequence, n_unscored = n_unscored))
}


##############################################################################
# STEP 4: RUN EVERY VARIANT AND BUILD THE COMBINED TABLE
##############################################################################

summary_list <- list()   # will collect one line per variant for the final ranking
all_tables   <- list()   # will collect every variant's table

# seq_len(nrow(...)) counts 1, 2, 3 ... for each row of the input file.
for (i in seq_len(nrow(variants))) {
  row <- variants[i, ]
  res <- analyze_variant(row)

  # One short progress line per variant (the full tables go in the CSV file).
  cat(row$gene, row$aa_change, "| reading frame starts at window letter",
      row$frame_start, "| amino acids read:", res$aa_sequence,
      "| BLOSUM sum:", res$total)
  if (res$n_unscored > 0) {
    cat(" | (", res$n_unscored, "numbered letter(s) not tested: before the",
        "reading frame or in an incomplete codon)")
  }
  cat("\n")

  all_tables[[i]] <- res$table
  summary_list[[i]] <- data.frame(Gene = row$gene, Protein_Change = row$aa_change,
                                  Editor_Type = res$editor,
                                  BLOSUM_Sum = res$total, stringsAsFactors = FALSE)
}

# One combined file with every variant's table. na = "" leaves empty cells
# blank in Excel instead of writing the text "NA".
write.csv(do.call(rbind, all_tables), file.path(output_dir, "all_variant_tables.csv"),
          row.names = FALSE, na = "")


##############################################################################
# STEP 5: RANK ALL VARIANTS BY BLOSUM SUM
##############################################################################

ranking <- do.call(rbind, summary_list)

# order() gives the row order that sorts the values; decreasing = TRUE puts the
# highest first. I use order() rather than sort() because sort() would only
# sort the numbers, while order() lets me reorder the whole table.
ranking <- ranking[order(ranking$BLOSUM_Sum, decreasing = TRUE), ]
ranking$Rank <- seq_len(nrow(ranking))
ranking <- ranking[, c("Rank", "Gene", "Protein_Change", "Editor_Type", "BLOSUM_Sum")]

cat("\n\n##############################################################\n")
cat("ALL VARIANTS, RANKED BY BLOSUM SUM (highest first)\n")
cat("##############################################################\n")
print(ranking, row.names = FALSE)
cat("\nThe higher the sum is, the more the variant is amenable to base editing",
    "without too many disruptive bystanders.\n")

write.csv(ranking, file.path(output_dir, "variant_ranking.csv"), row.names = FALSE)

cat("\nDone! Graphs and tables are saved in the folder:", output_dir, "\n")
```
