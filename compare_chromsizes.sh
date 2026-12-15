#!/usr/bin/env bash
# compare_fai.sh  FILE1.fai  FILE2.fai
# Compares chromosome sizes by extracting the leading number from each name.

FAI1="$1"
FAI2="$2"

[[ -z "$FAI1" || -z "$FAI2" ]] && { echo "Usage: $0 file1.fai file2.fai"; exit 1; }

awk -v f1="$FAI1" -v f2="$FAI2" '
function get_num(name,    n) {
    if (match(name, /[0-9]+/))
        return substr(name, RSTART, RLENGTH) + 0
    return name
}

NR == FNR {
    n = get_num($1)
    s1[n] = $2
    next
}
{
    n = get_num($1)
    s2[n] = $2
}

END {
    for (n in s1) seen[n] = 1
    for (n in s2) seen[n] = 1

    # collect and sort numerically
    k = 0
    for (n in seen) keys[++k] = n
    for (i = 1; i <= k; i++)
        for (j = i+1; j <= k; j++)
            if (keys[i]+0 > keys[j]+0) { t=keys[i]; keys[i]=keys[j]; keys[j]=t }

    printf "%-6s  %12s  %12s  %10s  %8s\n", "chr", f1, f2, "diff", "pct_diff"
    printf "%-6s  %12s  %12s  %10s  %8s\n", "------", "------------", "------------", "----------", "--------"

    for (i = 1; i <= k; i++) {
        n = keys[i]
        a = (n in s1) ? s1[n] : "missing"
        b = (n in s2) ? s2[n] : "missing"
        if (a ~ /missing/ || b ~ /missing/) {
            diff = "N/A"; pct = "N/A"
        } else {
            diff = a - b
            pct  = sprintf("%+.2f%%", (b > 0) ? (a-b)/b*100 : 0)
        }
        printf "%-6s  %12s  %12s  %10s  %8s\n", n, a, b, diff, pct
    }
}
' "$FAI1" "$FAI2"