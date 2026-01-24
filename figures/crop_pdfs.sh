#!/bin/bash

# Create a temporary directory
temp_dir=$(mktemp -d)

# Crop each PDF in the current directory and save to the temporary directory
for file in *.pdf; do
  pdfcrop "$file" "$temp_dir/$file"
done

# Move the cropped PDFs back to the original directory, replacing the originals
mv "$temp_dir"/*.pdf ./

# Remove the temporary directory
rmdir "$temp_dir"
