#!/bin/bash

# Directory containing the .fasta files
dir=~/Documents/Emily/Tenacibaculum_genomics/OneDrive_1_6-08-2024

# Get a list of all .fasta files in the directory
files=($dir/*.fasta)

# Loop over all combinations of files (including reverse)
for (( i=0; i<${#files[@]}; i++ )); do
  for (( j=0; j<${#files[@]}; j++ )); do
    if [ "$i" -ne "$j" ]; then
      file1=${files[$i]}
      file2=${files[$j]}
      
      # Extract base names for output file
      base1=$(basename "$file1" .fasta)
      base2=$(basename "$file2" .fasta)
      
      # Run orthoani without nohup and with output redirection
      orthoani -q "$file1" -r "$file2" > output_ANI_${base1}_${base2}.txt
    fi
  done
done

