# Helper of Run_SPECK for parameter-study tables.
#
#   awk -v mode=list -f param_table.awk TABLE
#       print the case names of TABLE, one per line
#   awk -v casename=NAME -f param_table.awk TABLE config.nml
#       print config.nml with the values of case NAME filled in
#
# TABLE: lines starting with '#' and empty lines are ignored. The first remaining
# line is the header "name VAR1 VAR2 ..."; every following line is one case:
# its name and one value per variable ("-" keeps the standard value).
# A variable must appear in config.nml as a line "VAR = value".

function fail(msg) { print "param_table: " msg > "/dev/stderr"; err = 1; exit 1 }

# (the variable is not called "case": that is a reserved word in gawk)

FNR == NR {
    if ($0 ~ /^[ \t]*(#|$)/) next
    if (ncol == 0) {
        if ($1 != "name") fail("the first line of the table must start with \"name\"")
        ncol = NF
        for (j = 2; j <= NF; j++) {
            if ($j == "out_dir") fail("out_dir cannot be changed in a table")
            hdr[j] = $j
        }
        next
    }
    if (NF != ncol) fail("case \"" $1 "\" has " NF-1 " values, but the header has " ncol-1 " variables")
    if ($1 in seen) fail("case name \"" $1 "\" appears twice")
    seen[$1] = 1
    if (mode == "list") print $1
    if ($1 == casename) {
        found = 1
        for (j = 2; j <= ncol; j++) if ($j != "-") val[hdr[j]] = $j
    }
    next
}

mode == "list" { exit }

{
    for (v in val) {
        if ($0 ~ ("^[ \t]*" v "[ \t]*=")) {
            comment = ""
            k = index($0, "!")
            if (k > 0) comment = "   " substr($0, k)
            printf "%s = %s,%s\n", v, val[v], comment
            used[v] = 1
            next
        }
    }
    print
}

END {
    if (err) exit 1
    if (mode == "list") exit 0
    if (!found) { print "param_table: no case \"" casename "\" in the table" > "/dev/stderr"; exit 1 }
    for (v in val) if (!(v in used)) {
        print "param_table: variable \"" v "\" is not in the standard namelist of Run_SPECK" > "/dev/stderr"
        bad = 1
    }
    if (bad) exit 1
}
