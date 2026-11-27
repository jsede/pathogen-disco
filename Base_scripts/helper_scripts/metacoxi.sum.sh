#!/bin/bash

# Check if input file is provided
if [ "$#" -ne 1 ]; then
    echo "Usage: $0 input_file.tsv"
    exit 1
fi

# Set the input file from the command line
input_file="$1"

# Ensure the input file exists
if [ ! -f "$input_file" ]; then
    echo "Error: File '$input_file' not found!"
    exit 1
fi

# Generate the output file name by appending text to the input file name
output_file="${input_file%.tsv}_summed.tsv"

# Process the file with awk
awk -F$'\t' '
BEGIN { OFS=FS }
NR > 1 { abundance[$1] += $2 }  # Column 1 = Species Name, Column 2 = Abundance
END {
    for (species in abundance) {
        print species, abundance[species]
    }
}
' "$input_file" > "$output_file"

echo "Summed abundances saved to $output_file"

