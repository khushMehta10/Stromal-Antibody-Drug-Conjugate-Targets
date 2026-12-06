#!/bin/bash

echo "========================================================================"
echo "DOWNLOADING GEO SUPPLEMENTARY DATA"
echo "========================================================================"

# Download the RAW tar file
echo ""
echo "Downloading GSE180286_RAW.tar..."
curl -fL -O https://ftp.ncbi.nlm.nih.gov/geo/series/GSE180nnn/GSE180286/suppl/GSE180286_RAW.tar

if [ ! -f "GSE180286_RAW.tar" ]; then
    echo "Download failed."
    exit 1
fi

echo "Download complete"

# Check file size
FILE_SIZE=$(du -h GSE180286_RAW.tar | cut -f1)
echo "File size: $FILE_SIZE"

# Create extraction directory
mkdir -p geo_raw_data
cd geo_raw_data

echo ""
echo "========================================================================"
echo "EXTRACTING TAR FILE"
echo "========================================================================"

# Extract
echo ""
echo "Extracting..."
tar -xvf ../GSE180286_RAW.tar

echo ""
echo "Extraction complete"

# List the extracted files
echo ""
echo "========================================================================"
echo "EXTRACTED FILES"
echo "========================================================================"
echo ""
ls -lh

# Count files
N_FILES=$(ls -1 | wc -l)
echo ""
echo "Total files: $N_FILES"

# Count the per-sample expression tables that preprocess.py reads
N_TABLES=$(ls -1 *expression_matrix.txt.gz 2>/dev/null | wc -l)
echo ""
echo "Expression tables (*expression_matrix.txt.gz): $N_TABLES (expected 15)"

# Show sample of file types
echo ""
echo "File types present:"
ls -1 | sed 's/.*\.//' | sort | uniq -c

echo ""
echo "========================================================================"
echo "NEXT STEPS"
echo "========================================================================"
echo ""
echo "Files extracted to: geo_raw_data/"
echo ""
echo "Next step: python preprocess.py"
echo ""
echo "========================================================================"
