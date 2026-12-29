# span_reads.awk - count SAM records spanning position p with >=f bp either side.
#
#   samtools view BAM region | awk -v p=POS -v f=FLANK -v lab=LABEL -f span_reads.awk
#
# With -v tsv=1 it prints three numbers instead, for scripts to read:
#   <spanning>  <MAPQ>=mq>  <MAPQ 0>
# -v minmq=N sets the "counts as placed" threshold (default 1).
# NB: do not name it mq - that is the running MAPQ sum below.
#
# Portable to mawk: no and(), no next in END.

BEGIN { if (minmq == "") minmq = 1 }

function refspan(cig,   n, i, c, s) {
    s = 0; n = "";
    for (i = 1; i <= length(cig); i++) {
        c = substr(cig, i, 1);
        if (c ~ /[0-9]/) { n = n c }
        else { if (c ~ /[MDN=X]/) s += n + 0; n = "" }
    }
    return s;
}

{
    flag = $2 + 0;
    if (int(flag / 2048) % 2) next;        # supplementary
    if (int(flag / 256)  % 2) next;        # secondary
    if (int(flag / 4)    % 2) next;        # unmapped
    if ($6 == "*") next;

    s = $4 + 0;
    e = s + refspan($6) - 1;
    if (s <= p - f && e >= p + f) {
        n++;
        mq += $5;
        if ($5 >= minmq) uniq++;
        if ($5 >= 60) hiq++;
    }
}

END {
    if (tsv) {
        printf "%d %d %d\n", n + 0, uniq + 0, (n + 0) - (uniq + 0);
    }
    else if (n == 0)
        printf "    %-28s  %4d spanning reads\n", lab, 0;
    else
        printf "    %-28s  %4d spanning  |  mean MAPQ %5.1f  |  MAPQ>=1 %d  MAPQ60 %d\n",
               lab, n, mq / n, uniq + 0, hiq + 0;
}