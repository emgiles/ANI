#!/bin/bash

# Create an empty associative array to store the matrix
declare -A matrix

# Declare an array to store the accession numbers
accessions=()

# Specify the output file where the matrix will be saved
output_file="matrix_output.txt"

# Create or clear the output file before starting
> "$output_file"

# Loop through all .txt files to process them
for file in output_ANI_*.txt; do
    # Extract the first and second accession numbers from the filename
    acc1=$(echo "$file" | sed -E 's/.*_ANI_([A-Za-z0-9.-]+)_.*\.txt/\1/')
    acc2=$(echo "$file" | sed -E 's/.*_ANI_([A-Za-z0-9.-]+)_([A-Za-z0-9.-]+)\.txt/\2/')

    # Read the value from the file
    value=$(cat "$file")

    # Add accession numbers to the array if not already added
    if [[ ! " ${accessions[@]} " =~ " ${acc1} " ]]; then
        accessions+=("$acc1")
    fi
    if [[ ! " ${accessions[@]} " =~ " ${acc2} " ]]; then
        accessions+=("$acc2")
    fi

    # Store the value in the matrix
    matrix["$acc1,$acc2"]=$value
    matrix["$acc2,$acc1"]=$value
done

# Print the header row (accession numbers) to the output file
echo -n "Accessions" >> "$output_file"
for acc in "${accessions[@]}"; do
    echo -n ",$acc" >> "$output_file"
done
echo >> "$output_file"

# Print the matrix with pairwise comparison values to the output file
for acc1 in "${accessions[@]}"; do
    echo -n "$acc1" >> "$output_file"
    for acc2 in "${accessions[@]}"; do
        # Check if the value exists in the matrix
        if [[ -z "${matrix["$acc1,$acc2"]}" ]]; then
            echo -n ",0" >> "$output_file"  # Use 0 if no value is found (if no comparison was made)
        else
            echo -n ",${matrix["$acc1,$acc2"]}" >> "$output_file"
        fi
    done
    echo >> "$output_file"
done

echo "Matrix saved to $output_file"
