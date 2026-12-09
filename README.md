# AR_BIOM5350_Final

This is a guide to use the “base_editing_bystander_pipeline.R” to look at the bystander editing profile of the pathogenic base-editable variants you are interested in! It will also compare between the mutation type/location and allele frequency of your variants per gene. 

First, make a folder (let’s name it “code”), and put the base_editing_bystander_pipeline.R, “blosum_scoring_system.txt”, “codon_table.txt”, and user_input.txt into it. 

In the user_input.txt, fill out the fields in this particular format: 

•	Column 1 – gene symbol (eg. PAH for the Phenylalanine Hydroxylase gene)
•	Column 2 – cDNA aberration (just the number. If is is c.61, just type 61) 
•	Column 3 – mutation: G>A, C>T, T>C, or A>G. The program will not run for variants not these mutations. 
•	Column 4 - protein change: just the symbols of old, position, and new (eg. G46S). You can get all the above information form ClinVar (https://www.ncbi.nlm.nih.gov/clinvar/) 
•	Column 5 – what type of mutation is it? (eg. Missense or nonsense? You can get this information from gnomAD - https://gnomad.broadinstitute.org/) 
•	Column 6 – the allele frequency of the variant (just the number, eg. 4.2e-7). You can also get this from gnomAD.
•	Column 7 – the wild type coding sequence (5’ -> 3’) spanning your variant (27 bases with your variant at 14) from the hg38 genome (you can get it from the UCSC genome browser - https://genome.ucsc.edu/)
•	Column 8 – The earliest nucleotide position in your DNA window that is in-frame with the associated amino acid sequence – also seen on the genome browser (eg. If you have ATCCCGAA and the earliest full codon is CCC, this will be 3). 

Then, go to https://cran.r-project.org/ and install R on your computer. Open terminal and type “cd”, drag the folder (“code”) next to it, and press enter. Then type “Rscript base_editing_bystander_pipeline.R” and press enter.

Your output will be 2 files (“all_variant_tables.csv” and “variant_ranking.csv”) in the pipeline_output folder made in the “code” folder. The plots will be as “Rplots.pdf” in the “code” folder. 
