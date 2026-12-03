#!/bin/bash

# Create the output directory if it doesn't exist
output_dir="console_output"
mkdir -p "$output_dir"

# Get the current date and time in YYYY-MM-DD-HH-MM format
current_datetime=$(date +%F-%H-%M)

# Define the output file name
output_file="${output_dir}/${current_datetime}-output.txt"

# Execute the program "ABC" and redirect the output to the file
./AMTRAC -r 5 > "$output_file"
