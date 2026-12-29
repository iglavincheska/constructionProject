#!/bin/bash
# Submit the pipeline with afterok dependencies.
#
#   assembly phase  01 merge -> 02 validate -> 03 decontam (decontam=yes rows)
#                   -> 04 hifiasm -> 05 YaHS (rows with Hi-C)
#   reads phase     01 -> 02 -> 03 alone, to repair a bad read file
#   check phase     06 stage the YaHS scaffolds, build the mapping table, map
#                   each sample to its own scaffolds and to the strain reference
#                   -> 07 binned depth, spanning drops, flags and CNV calls
#                   -> 08 PAF + svim-asm VCF (assembly vs reference)
#                   -> 09 rearrangement validation + duplication classes
#
# Edit samples.tsv first. Usage:
#   bash .../run_all.sh                 # assembly phase, then the check phase
#                                       # chained after it
#   bash .../run_all.sh assembly        # assembly phase only
#   bash .../run_all.sh check           # check phase only (YaHS must be done)
#                                       # (verifies the conda env first; see
#                                       #  00_setup_env.sh --install)
#   ONLY=3 bash .../run_all.sh reads    # re-merge/decontaminate those samples
#                                       # only, touching nothing downstream
#   ONLY=3,5 bash .../run_all.sh        # restrict to those sample indices
#   FORCE=1 bash .../run_all.sh check   # redo rows whose outputs already exist
#
# The check phase skips any row whose output files are already on disk, so a
# re-run after a partial failure queues only the rows that are actually missing.
#
# The check phase cannot be submitted up front with the rest: its array size
# comes from samples_mapping.tsv, which does not exist until the YaHS scaffolds
# are staged. In the default mode it is therefore chained as a small job that
# runs after YaHS and submits the array itself.
set -euo pipefail
P=/cluster/scratch/iglavinchesk/WP3/HPC_analysis/0_assemblies/1_scripts
source "$P/00_config.sh"

MODE="${1:-all}"
case "$MODE" in all|assembly|reads|check) ;;
    *) echo "usage: $0 [all|assembly|reads|check]" >&2; exit 1 ;; esac

# ---- comma-separated index lists ("1-18" or "3,5,9") as sets ---------------
# Done in awk, not comm: these lists are numeric, and comm wants them in
# lexicographic order, where 10 sorts before 2.
expand() {  # "1-4,7" -> one index per line
    tr , '\n' <<<"$1" | while read -r f; do
        [[ -z "$f" ]] && continue
        if [[ "$f" == *-* ]]; then seq "${f%%-*}" "${f##*-}"; else echo "$f"; fi
    done | sort -n -u
}
_setop() {  # keep|drop  listA  listB
    local mode="$1"
    awk -v mode="$mode" '
        NR==FNR { b[$1]=1; next }
        (mode=="keep") ? ($1 in b) : !($1 in b) { printf "%s%s", (c++?",":""), $1 }
        END { print "" }
    ' <(expand "$3") <(expand "$2")
}
intersect() { [[ -z "$1" || -z "$2" ]] && { echo ""; return; }; _setop keep "$1" "$2"; }
# An empty second list must short-circuit: with an empty first file awk's
# NR==FNR is still true for file 2's opening line, which would swallow it.
subtract()  { [[ -z "$1" ]] && { echo ""; return; }
              [[ -z "$2" ]] && { expand "$1" | paste -sd, -; return; }
              _setop drop "$1" "$2"; }

# A step script's --todo prints its row list on stdout and a count on stderr.
# If it FAILS it prints nothing, and an empty list is indistinguishable from
# "nothing to do" - which silently reports the step as complete. So check the
# exit status and stop. Returns non-zero; callers must use `|| exit 1`, since
# an exit inside $(...) would only leave the subshell.
todo_of() {   # script
    local out rc err
    err=$(mktemp)
    out=$(FORCE="${FORCE:-}" bash "$P/$1" --todo 2>"$err"); rc=$?
    cat "$err" >&2; rm -f "$err"
    if (( rc != 0 )); then
        echo "ERROR: $1 --todo failed (exit $rc). Refusing to treat that as" >&2
        echo "       'nothing to do' - fix the error above and re-run." >&2
        return 1
    fi
    printf '%s' "$out"
}

# ---------------------------------------------------------------- check -----
# Staging and table-building are seconds of work, so they run here rather than
# as jobs of their own; only the mapping goes to the queue.
run_check() {
    echo "== check phase =="
    # Verify the environment before anything is submitted: without this, a
    # missing module surfaces as 18 array tasks that each queue, start and die
    # on import. SKIP_ENV_CHECK=1 bypasses it.
    if [[ -s "$P/00_setup_env.sh" && -z "${SKIP_ENV_CHECK:-}" ]]; then
        if ! bash "$P/00_setup_env.sh" --check; then
            echo >&2
            echo "ERROR: environment incomplete; nothing submitted." >&2
            echo "       bash $P/00_setup_env.sh --install     # on the login node" >&2
            echo "       SKIP_ENV_CHECK=1 $0 check             # to submit anyway" >&2
            exit 1
        fi
        echo
    fi
    bash "$P/04_mapping.sh" --stage
    bash "$P/04_mapping.sh" --make-table
    local table="${TABLE:-$P/samples_mapping.tsv}"
    [[ -s "$table" ]] || { echo "ERROR: no $table" >&2; exit 1; }
    if grep -q UNRESOLVED "$table"; then
        echo "ERROR: $table has UNRESOLVED rows; fix them and re-run '$0 check'" >&2
        exit 1
    fi
    # ONLY names sample indices in samples.tsv; the table has one row per
    # mapping, so translate through the sample names.
    local rows
    if [[ -n "${ONLY:-}" ]]; then
        local names
        names=$(tr , '\n' <<<"$ONLY" | while read -r i; do sample_field "$i" 1; done)
        rows=$(grep -v '^#' "$table" | awk -F'\t' -v n="$names" '
            BEGIN{split(n,a,"\n"); for (k in a) want[a[k]]=1}
            want[$1]{printf "%s%d", (c++?",":""), NR}')
        [[ -n "$rows" ]] || { echo "ERROR: ONLY=$ONLY matches no rows in $table" >&2; exit 1; }
    else
        rows="1-$(grep -vc '^#' "$table")"
    fi
    # Ask each step which of those rows it still has work for, so a finished
    # row does not sit in the queue only to exit immediately. The step scripts
    # own this: they know their own output names. FORCE=1 redoes everything.
    local map_todo flag_todo
    map_todo=$(todo_of 04_mapping.sh) || exit 1
    flag_todo=$(todo_of 05_coverage_flags.sh) || exit 1
    map_todo=$(intersect "$rows" "$map_todo")
    flag_todo=$(intersect "$rows" "$flag_todo")

    # 08/09 are per SAMPLE, not per mapping row, so they have their own table
    # and indices. Both are resolved HERE, before the first sbatch: a failure
    # in any step's --todo should leave nothing queued, not half a phase.
    bash "$P/06_paf_vcf.sh" --make-table >/dev/null
    local atable="${ASM_TABLE:-$P/samples_asm.tsv}"
    [[ -s "$atable" ]] || { echo "ERROR: no $atable" >&2; exit 1; }
    if grep -q UNRESOLVED "$atable"; then
        echo "ERROR: $atable has UNRESOLVED rows; fix them and re-run '$0 check'" >&2
        exit 1
    fi
    local arows pv_todo val_todo pv_raw val_raw
    if [[ -n "${ONLY:-}" ]]; then
        local anames
        anames=$(tr , '\n' <<<"$ONLY" | while read -r i; do sample_field "$i" 1; done)
        arows=$(grep -v '^#' "$atable" | awk -F'\t' -v n="$anames" '
            BEGIN{split(n,a,"\n"); for (k in a) want[a[k]]=1}
            want[$1]{printf "%s%d", (c++?",":""), NR}')
    else
        arows="1-$(grep -vc '^#' "$atable")"
    fi
    pv_raw=$(todo_of 06_paf_vcf.sh)   || exit 1
    val_raw=$(todo_of 07_validate.sh) || exit 1
    pv_todo=$(intersect "$arows" "$pv_raw")
    val_todo=$(intersect "$arows" "$val_raw")

    if [[ -z "$map_todo" && -z "$flag_todo" && -z "$pv_todo" && -z "$val_todo" ]]; then
        echo "nothing to submit: every step is complete for the selected rows."
        echo "  re-run with FORCE=1 to redo them anyway."
        return 0
    fi

    # Flag rows whose BAM is already on disk can start now; the rest wait on
    # their own mapping task. aftercorr pairs task N to task N of the mapping
    # array, which is exact here because both arrays use the same row numbers.
    local flag_now flag_after
    flag_now=$(subtract "$flag_todo" "$map_todo")
    flag_after=$(intersect "$flag_todo" "$map_todo")

    # N-run BEDs first, once per genome: the flagging array must not race to
    # build the same BED from several tasks at once.
    if [[ -n "$flag_todo" ]]; then bash "$P/05_coverage_flags.sh" --ngaps; fi

    local jm=none jf1=none jf2=none
    if [[ -n "$map_todo" ]]; then
        jm=$(sbatch --parsable --array="$map_todo%8" "$P/04_mapping.sh")
        echo "submitted: mapping $jm   (rows $map_todo)"
    else
        echo "skipped:   mapping       (all BAMs present)"
    fi
    if [[ -n "$flag_now" ]]; then
        jf1=$(sbatch --parsable --array="$flag_now%8" "$P/05_coverage_flags.sh")
        echo "submitted: flags $jf1   (rows $flag_now, BAMs already present)"
    fi
    if [[ -n "$flag_after" ]]; then
        jf2=$(sbatch --parsable --array="$flag_after%8" \
              --dependency=aftercorr:"$jm" "$P/05_coverage_flags.sh")
        echo "submitted: flags $jf2   (rows $flag_after, after mapping $jm)"
    fi
    [[ -n "$flag_todo" ]] || echo "skipped:   flags         (all outputs present)"

    # ---- 08 PAF + VCF, 09 validation -------------------------------------
    # 08 needs only the staged scaffolds, so it runs alongside the mapping
    # rather than after it; 09 needs 07's flags and 08's PAF, so it waits on
    # whichever of those is still outstanding.
    local jp=none jv=none
    if [[ -n "$pv_todo" ]]; then
        jp=$(sbatch --parsable --array="$pv_todo%5" "$P/06_paf_vcf.sh")
        echo "submitted: paf/vcf $jp   (rows $pv_todo)"
    else
        echo "skipped:   paf/vcf       (all PAFs and VCFs present)"
    fi
    if [[ -n "$val_todo" ]]; then
        # Not an array: both validators take seconds per sample, so the whole
        # set runs in one process. And when nothing it depends on is still in
        # the queue, it runs right here on the login node - no wait at all.
        local deps=""
        if [[ "$jf2" != none ]]; then deps+="${deps:+,}afterok:$jf2"; fi
        if [[ "$jf1" != none ]]; then deps+="${deps:+,}afterok:$jf1"; fi
        if [[ "$jp"  != none ]]; then deps+="${deps:+,}afterok:$jp";  fi
        if [[ -n "$deps" ]]; then
            jv=$(sbatch --parsable --dependency="$deps" "$P/07_validate.sh" --all)
            echo "submitted: validate $jv   (single job, after $deps)"
        else
            echo "running:   validate      (inputs present; running here, not queued)"
            echo
            bash "$P/09_validate.sh" --all || {
                echo "ERROR: validation failed; see above." >&2; exit 1; }
            echo
        fi
    else
        echo "skipped:   validate      (all outputs present)"
    fi
    echo "logs: $LOGS"
}

if [[ "$MODE" == check ]]; then
    run_check
    exit 0
fi

# ---------------------------------------------------------------- reads -----
# Re-merge (and re-decontaminate) without touching hifiasm, YaHS or anything
# downstream - for recovering from a truncated or half-written read file.
# ONLY=<indices> restricts it; with no ONLY it re-does every sample, which is
# rarely what you want, so it says so and makes you confirm.
if [[ "$MODE" == reads ]]; then
    echo "== reads only: 01 merge -> 02 validate -> 03 decontam =="
    if [[ -z "${ONLY:-}" ]]; then
        echo "WARNING: no ONLY= set, so this re-merges ALL samples and overwrites"
        echo "         every file in 01_reads. Use ONLY=<indices> for a repair."
        read -r -p "         re-merge everything? [y/N] " yn
        [[ "${yn:-}" == [yY]* ]] || { echo "aborted."; exit 1; }
    fi
    R_ALL=${ONLY:-$(all_indices)}
    R_DC=$([[ -z "${ONLY:-}" ]] && decontam_indices \
           || comm -12 <(tr , '\n' <<<"$(decontam_indices)" | sort) \
                       <(tr , '\n' <<<"$ONLY" | sort) | paste -sd, -)
    echo "samples: $R_ALL | decontam: ${R_DC:-none}"
    r1=$(sbatch --parsable --array="$R_ALL%10" "$P/01_merge_reads.slurm.sh")
    r2=$(sbatch --parsable --array="$R_ALL%10" --dependency=afterok:"$r1" "$P/01.2_validate_reads.slurm.sh")
    r3=none
    if [[ -n "$R_DC" ]]; then
        r3=$(sbatch --parsable --array="$R_DC" --dependency=afterok:"$r2" "$P/01.b_decontam.slurm.sh")
    fi
    echo "submitted: merge $r1 -> validate $r2 -> decontam $r3"
    echo
    echo "Nothing downstream is queued. When these finish, verify and continue:"
    echo "    bash $P/00_check_reads.sh"
    echo "    ONLY=$R_ALL bash $0 check     # re-map; delete the bad BAMs first"
    echo "logs: $LOGS"
    exit 0
fi

# ------------------------------------------------------------- assembly -----
keep() { [[ -z "${ONLY:-}" ]] && echo "$1" || comm -12 <(tr , '\n' <<<"$1" | sort) <(tr , '\n' <<<"$ONLY" | sort) | paste -sd, ; }
ALL=${ONLY:-$(all_indices)}; DC=$(keep "$(decontam_indices)"); HIC=$(keep "$(hic_indices)")

echo "samples: $ALL | decontam: ${DC:-none} | Hi-C: ${HIC:-none}"
sample_rows | awk -F'\t' '{printf "  %2d %-26s decontam=%-3s hic=%s\n", NR, $1, $5, ($6=="-"?"no":"yes")}'

j1=$(sbatch --parsable --array="$ALL%10" "$P/01_merge_reads.slurm.sh")
j2=$(sbatch --parsable --array="$ALL%10" --dependency=afterok:$j1 "$P/01.2_validate_reads.slurm.sh")
prev=$j2; j3=none
if [[ -n "$DC" ]]; then
    j3=$(sbatch --parsable --array="$DC" --dependency=afterok:$j2 "$P/01.b_decontam.slurm.sh")
    prev=$j3
fi
j4=$(sbatch --parsable --array="$ALL%10" --dependency=afterok:$prev "$P/02_hifiasm.slurm.sh")
j5=none
if [[ -n "$HIC" ]]; then
    j5=$(sbatch --parsable --array="$HIC%5" --dependency=afterok:$j4 "$P/03_yahs.slurm.sh")
fi
echo "submitted: merge $j1 -> validate $j2 -> decontam $j3 -> hifiasm $j4 -> yahs $j5"

j6=none
if [[ "$MODE" == all ]]; then
    dep=$j5; if [[ "$dep" == none ]]; then dep=$j4; fi
    # A chained job, because the mapping array's size is not known until the
    # scaffolds exist. It re-enters this script in check mode and submits the
    # array from there.
    j6=$(sbatch --parsable --dependency=afterok:"$dep" \
         --job-name=06_chain --time=00:20:00 --mem-per-cpu=4G --cpus-per-task=1 \
         --output="$LOGS/06_chain_%j.log" \
         --wrap="ONLY='${ONLY:-}' bash $P/run_all.sh check")
    echo "            -> 06 chain $j6 (stages scaffolds, then submits the mapping array)"
    echo
    echo "If YaHS fails the chain never runs; re-enter with: bash $0 check"
else
    echo
    echo "Assembly phase only. When YaHS finishes: bash $0 check"
fi
echo "logs: $LOGS"