# Shell helpers for the snoRNA-RBP target overlap test.

# genome_size BED: total length of the intervals per chromosome for bedtools fisher -g
genome_size() {
    awk -v OFS='\t' '{len[$1]+=$3-$2} END {for (c in len) print c,len[c]}' "$1" | sort -k1,1
}

# Only the bedtools fisher contingency table is kept: its p-values are recomputed exactly downstream.
# bedtools fisher counts overlapping pairs (a target overlapping two peaks of the RBP counts twice): n11 is replaced by
# the number of targets overlapping at least one peak (each target counted once), keeping the bedtools margins
# (targets, peaks, estimated total), so that n11 + n12 = number of targets.
fisher_counts() {
    local a=$1 b=$2 genome=$3
    shift 3
    local label u
    label=$(IFS=$'\t'; printf '%s' "$*")
    u=$(bedtools intersect -a "$a" -b "$b" -s -u | wc -l)
    bedtools fisher -a "$a" -b "$b" -g "$genome" -s |
        awk -v OFS='\t' -v label="$label" -v u="$u" \
            '/^# +in -a [|]/ {n11=$5; n12=$7} /not in -a [|]/ {n21=$6; n22=$8}
             END {a=n11+n12; b=n11+n21; N=a+n21+n22; print label,u,a-u,b-u,N-a-b+u}'
}

# fisher_counts of the targets of one snoRNA in one region (exon or intron) against the peaks of each RBP in that region.
# Without snoRNA targets or RBP peaks in the region, the pair is not testable and no line is written.
region_counts() {
    local targets=$1 genome=$2 sno=$3 source=$4 region=$5 i
    local -a rbps beds
    read -ra rbps <<< "$6"
    read -ra beds <<< "$7"
    [ -s "$targets" ] || return 0
    for i in "${!beds[@]}"; do
        [ -s "${beds[$i]}" ] || continue
        fisher_counts "$targets" "${beds[$i]}" "$genome" "$sno" "${rbps[$i]}" "$source" "$region"
    done
}
