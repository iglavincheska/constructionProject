#!/bin/bash
TARGET_DIR="/cluster/scratch/iglavinchesk/3_PacBio/0_data/postevol_Pacbio"
TOTAL_MANIFESTS=0
TOTAL_CHECKS=0
OK_COUNT=0
FAILED_COUNT=0
MISSING_COUNT=0
FAILURES=()

# Find data_md5.txt files
MANIFESTS=$(find "$TARGET_DIR" -name "data_md5.txt")

for manifest in $MANIFESTS; do
    ((TOTAL_MANIFESTS++))
    dir=$(dirname "$manifest")
    echo "Processing $manifest ..."
    
    # Run md5sum -c in the directory
    # Capture both stdout and stderr
    results=$(cd "$dir" && md5sum -c "$(basename "$manifest")" 2>&1)
    
    while IFS= read -r line; do
        if [[ -z "$line" ]]; then continue; fi
        ((TOTAL_CHECKS++))
        if echo "$line" | grep -q ": OK$"; then
            ((OK_COUNT++))
        elif echo "$line" | grep -q ": FAILED$"; then
            ((FAILED_COUNT++))
            if [ ${#FAILURES[@]} -lt 50 ]; then
                FAILURES+=("$dir/$(echo "$line" | cut -d: -f1): FAILED")
            fi
        elif echo "$line" | grep -q "No such file or directory"; then
            ((MISSING_COUNT++))
            if [ ${#FAILURES[@]} -lt 50 ]; then
                # Try to extract filename from "md5sum: filename: No such file or directory"
                fname=$(echo "$line" | awk -F': ' '{print $2}')
                FAILURES+=("$dir/$fname: MISSING")
            fi
        else
            # Some other error? Count as failed for safety if it looks like a file status
            if [[ "$line" == *": "* ]]; then
                 ((FAILED_COUNT++))
            fi
        fi
    done <<< "$results"
done

echo "--- Summary ---"
echo "Total Manifests: $TOTAL_MANIFESTS"
echo "Total Checks: $TOTAL_CHECKS"
echo "OK Count: $OK_COUNT"
echo "FAILED Count: $FAILED_COUNT"
echo "Missing Count: $MISSING_COUNT"
echo ""
if [ ${#FAILURES[@]} -gt 0 ]; then
    echo "First failing/missing files (up to 50):"
    for fail in "${FAILURES[@]}"; do
        echo "$fail"
    done
fi
