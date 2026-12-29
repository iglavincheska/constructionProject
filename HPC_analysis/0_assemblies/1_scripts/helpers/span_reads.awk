# span_reads.awk - count SAM records spanning position p with >=f bp either side.
#
#   samtools view BAM region | awk -v p=POS -v f=FLANK -v lab=LABEL -f span_reads.awk
#
# Portable to mawk: no and(), no next in END.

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
        if ($5 >= 1)  uniq++;
        if ($5 >= 60) hiq++;
    }
}

END {
    if (n == 0)
        printf "    %-28s  %4d spanning reads\n", lab, 0;
    else
        printf "    %-28s  %4d spanning  |  mean MAPQ %5.1f  |  MAPQ>=1 %d  MAPQ60 %d\n",
               lab, n, mq / n, uniq + 0, hiq + 0;
}