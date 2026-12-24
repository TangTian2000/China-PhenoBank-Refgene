# Functions used by benchmark.sh
normalize_calls() {
    awk -F '\t' -v OFS='\t' '
        NF != 5 {
            print "Expected five fields from a single sample." > "/dev/stderr"
            exit 1
        }
        {
            g = $5
            if (g ~ /\./) next
            if (g !~ /^[01][\/|][01]$/) next
            split(g, a, /[\/|]/)
            if ((a[1] + 0) > (a[2] + 0)) {
                t = a[1]
                a[1] = a[2]
                a[2] = t
            }
            g = a[1] "/" a[2]
            key = $1 ":" $2 ":" $3 ":" $4
            if (key in seen) {
                if (seen[key] != g) {
                    print "Conflicting genotypes for variant key: " key > "/dev/stderr"
                    exit 1
                }
                next
            }
            seen[key] = g
            if (g == "0/0") next
            print key, g
        }'
}
summarize_pair() {
    local label="$1" d5="$2" d6="$3"
    awk -F '\t' -v OFS='\t' -v label="$label" '
        FILENAME == ARGV[1] {
            d5[$1] = $2
            n5++
            next
        }
        {
            n6++
            if ($1 in d5) {
                common++
                if (d5[$1] == $2) same++
                else diff++
            }
        }
        END {
            n5 += 0
            n6 += 0
            common += 0
            same += 0
            diff += 0
            only5 = n5 - common
            only6 = n6 - common
            total_union = n5 + n6 - common
            common_rate = common > 0 \
                ? sprintf("%.6f", same/common) : "NA"
            union_rate = total_union > 0 \
                ? sprintf("%.6f", same/total_union) : "NA"
            print label, "PASS_DP20_GQ30", \
                n5, n6, common, only5, only6, \
                total_union, same, diff, \
                common_rate, union_rate
        }' "$d5" "$d6"
}
