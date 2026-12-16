########################################################################
# vmd_interface_selections.tcl
#
# Purpose
# -------
# Generalised version of the interface analysis: instead of two chains,
# take any two VMD selections, find residues in contact, report a compact
# summary, and append one representation per selection.
#
# Background
# ----------
# An "interface residue" is a residue in one selection that has at least
# one heavy atom within a cutoff of a heavy atom in the other selection.
# This is the standard geometric first pass, useful for:
#
#   * protein-protein interfaces between domains or chains
#   * protein-ligand binding sites (ligand as selection B)
#   * protein-DNA / protein-RNA contacts
#   * crystal contacts, dimer interfaces, symmetry mates
#
# For each residue pair the report gives the minimum atom-atom distance,
# the two atoms realising it, and how many atom pairs fall inside the
# cutoff. The atom names distinguish a hydrogen-bonding contact (OG1...
# NE2) from pure packing (CB...CB); the pair count distinguishes a single
# glancing touch from a packed interface.
#
# Selections that overlap (e.g. domain A and domain B of the same chain)
# produce intra-residue pairs; those are dropped by default (-exclude-self 1)
# because a residue is not in contact with itself.
#
# Inputs
# ------
# A loaded molecule plus two selection expressions. Options:
#   -selA <expr>     first selection (default: "chain A")
#   -selB <expr>     second selection (default: "chain B")
#   -nameA <label>   label for selection A in the report (default: the
#                    selection, truncated to 50 characters)
#   -nameB <label>   label for selection B
#   -mol <id>        molecule id (default: top)
#   -cutoff <A>      contact cutoff in Angstrom (default: 4.5)
#   -chainattr <kw>  keyword used when building the residue selections for
#                    representations (default: chain; use segname if needed)
#   -heavy <0|1>     ignore hydrogens (default: 1)
#   -exclude-self <0|1>  drop residue pairs where both atoms are in the same
#                    residue (default: 1)
#   -outfile <path>  write the full summary to a text file
#   -pairs <path>    write the resolved atom pairs as TSV (optional)
#   -quiet <0|1>     suppress console output
#   -reps <0|1>      append the two representations (default: 1)
#   -table <n|all>   residue-pair rows printed to the console: 0 = none,
#                    n = the n closest, all = every row (default: 0)
#   -style <s>       representation style (default: Licorice)
#   -material <s>    representation material (default: AOChalky)
#   -color <s>       coloring method (default: Type)
#   -h               print usage and exit
#
# Outputs
# -------
# Console: counts, closest pair, interface-residue lists, and optionally the
#          contact table (-table). VMD: two representations appended, one per
#          selection, restricted to sidechain + CA atoms. Nothing is returned,
#          so the VMD console does not echo a long dict; results are stored in
#          ::iface::last_result.
# Files:   -outfile (full text), -pairs (atom-level TSV, opt-in).
#
# Dependencies
# ------------
# VMD (Tcl 8.5+). No external packages and no other file required. This
# script is standalone: it duplicates the shared engine that also exists in
# vmd_interface_residues.tcl, so either file can be used alone. If you fix a
# bug in the core here, apply the same fix there.
#
# Usage
# -----
#   source scripts/vmd_interface_selections.tcl
#
#   # protein-ligand contacts
#   interface_selections -selA "protein" -selB "resname LIG" -nameA protein \
#       -nameB ligand
#
#   # two domains of the same chain, 5 A cutoff
#   interface_selections -selA "chain A and resid 1 to 120" \
#       -selB "chain A and resid 121 to 250" -cutoff 5.0
#
#   # protein-DNA
#   interface_selections -selA "protein" -selB "nucleic" -table 10
#
#   # inspect the result afterwards
#   interface_selections -selA protein -selB "resname LIG" -quiet 1
#   puts [dict get $::iface::last_result n_atom_pairs]
#
# Notes
# -----
# * Both selections must be non-empty. If a selection matches nothing, the
#   error lists the available chains to help debug the expression.
# * Representations are built from residue ids, grouped by chain, so they
#   work for selections spanning several chains.
# * Overlapping selections: same-residue pairs are removed, but contacts
#   between different residues of the same molecule are reported normally.
########################################################################

namespace eval ::iface {
    variable version "2.0"
    variable last_result [dict create]
}

########################################################################
# Small helpers
########################################################################

proc ::iface::_dist {a b} {
    set dx [expr {[lindex $a 0] - [lindex $b 0]}]
    set dy [expr {[lindex $a 1] - [lindex $b 1]}]
    set dz [expr {[lindex $a 2] - [lindex $b 2]}]
    return [expr {sqrt($dx*$dx + $dy*$dy + $dz*$dz)}]
}

proc ::iface::_resid_key {resid} {
    if {[string is entier -strict $resid]} {
        return [expr {double($resid)}]
    }
    if {[regexp {^([0-9]+)([A-Za-z]*)$} $resid -> num suffix]} {
        return [expr {double($num) + 0.5}]
    }
    return 1.0e9
}

proc ::iface::_cmp_key {a b} {
    set ka [::iface::_resid_key [lindex [split $a |] 1]]
    set kb [::iface::_resid_key [lindex [split $b |] 1]]
    if {$ka < $kb} { return -1 }
    if {$ka > $kb} { return 1 }
    return [string compare $a $b]
}

proc ::iface::_molid {mol} {
    if {$mol eq "top"} {
        if {[molinfo num] == 0} {
            error "no molecule loaded; use `mol new <file>` first"
        }
        if {[catch {molinfo top get id} id]} {
            set id [molinfo top]
        }
        return $id
    }
    if {![string is entier -strict $mol]} {
        error "molecule id must be an integer or 'top', got '$mol'"
    }
    if {$mol < 0 || $mol >= [molinfo num]} {
        error "molecule id $mol does not exist ([molinfo num] loaded)"
    }
    return $mol
}

proc ::iface::_numreps {molid} {
    if {[catch {molinfo $molid get numreps} n]} {
        error "could not query the number of representations: $n"
    }
    return $n
}

proc ::iface::_index_residues {sel} {
    set indices  [$sel get index]
    set chains   [$sel get chain]
    set resids   [$sel get resid]
    set resnames [$sel get resname]
    set by_atom [dict create]
    set meta    [dict create]
    foreach idx $indices ch $chains ri $resids rn $resnames {
        set key "$ch|$ri|$rn"
        dict set by_atom $idx $key
        dict set meta $key [list $ch $ri $rn]
    }
    return [list $by_atom $meta]
}

proc ::iface::_index_atoms {sel} {
    set coords [dict create]
    set names  [dict create]
    foreach idx [$sel get index] xyz [$sel get {x y z}] name [$sel get name] {
        dict set coords $idx $xyz
        dict set names  $idx $name
    }
    return [list $coords $names]
}

# Display an empty chain attribute as "-", so the table stays aligned.
proc ::iface::_disp_chain {ch} {
    if {$ch eq "" || $ch eq "?" || $ch eq "."} { return "-" }
    return $ch
}

proc ::iface::_short {text max} {
    if {[string length $text] <= $max} { return $text }
    return "[string range $text 0 [expr {$max - 2}]].."
}

########################################################################
# Contact search
########################################################################

proc ::iface::_contact_pairs {selA selB cutoff} {
    if {![catch {measure contacts $cutoff $selA $selB} result]} {
        lassign $result listA listB
        if {[llength $listA] == [llength $listB]} {
            set flat {}
            foreach i $listA j $listB { lappend flat $i $j }
            return $flat
        }
        puts "WARNING: measure contacts returned lists of different length (\
[llength $listA] vs [llength $listB]); falling back to a distance scan."
    } else {
        puts "WARNING: measure contacts failed ($result); falling back to a distance scan."
    }

    lassign [::iface::_index_atoms $selA] coordsA _nA
    lassign [::iface::_index_atoms $selB] coordsB _nB
    set flat {}
    dict for {ia xa} $coordsA {
        dict for {ib xb} $coordsB {
            if {[::iface::_dist $xa $xb] <= $cutoff} { lappend flat $ia $ib }
        }
    }
    return $flat
}

########################################################################
# Representations
########################################################################

# Build "(chain X and resid ...) or (chain Y and resid ...)" from residue keys.
proc ::iface::_residue_selection {keys chainattr} {
    set by_chain [dict create]
    foreach key $keys {
        lassign [split $key |] ch ri rn
        dict lappend by_chain $ch $ri
    }
    set parts {}
    dict for {ch resids} $by_chain {
        if {$ch eq "" || $ch eq "?" || $ch eq "."} {
            lappend parts "resid [join $resids { }]"
        } else {
            lappend parts "($chainattr $ch and resid [join $resids { }])"
        }
    }
    return [join $parts " or "]
}

# Append one representation covering the given residues, sidechain + CA only.
# Returns {rep_index atom_count}, or -1 if there is nothing to draw.
proc ::iface::_add_rep {molid keys chainattr style material color} {
    if {[llength $keys] == 0} { return -1 }

    set base [::iface::_residue_selection $keys $chainattr]
    if {$base eq ""} { return -1 }
    set sel "($base) and ((not backbone) or name CA)"

    set probe [atomselect $molid $sel]
    set natoms [$probe num]
    $probe delete
    if {$natoms == 0} {
        puts "WARNING: representation selection matches 0 atoms: $sel"
        puts "         check -chainattr (currently '$chainattr')."
    }

    set before [::iface::_numreps $molid]
    if {[catch {mol addrep $molid} err]} {
        error "mol addrep failed: $err"
    }
    set after [::iface::_numreps $molid]
    if {$after <= $before} {
        error "mol addrep reported success but the representation count did not \
increase ($before -> $after)"
    }
    set rep [expr {$after - 1}]

    mol modstyle    $rep $molid $style
    mol modmaterial $rep $molid $material
    mol modcolor    $rep $molid $color
    mol modselect   $rep $molid $sel
    return [list $rep $natoms]
}

########################################################################
# Shared engine
########################################################################

proc ::iface::_run {opts} {
    set molid       [dict get $opts molid]
    set cutoff      [dict get $opts cutoff]
    set chainattr   [dict get $opts chainattr]
    set outfile     [dict get $opts outfile]
    set pairsfile   [dict get $opts pairsfile]
    set quiet       [dict get $opts quiet]
    set reps_on     [dict get $opts reps]
    set table_opt   [dict get $opts table]
    set exclude_self [dict get $opts exclude_self]

    set selA_text [dict get $opts selA]
    set selB_text [dict get $opts selB]
    set labelA    [dict get $opts labelA]
    set labelB    [dict get $opts labelB]
    set shortA    [dict get $opts shortA]
    set shortB    [dict get $opts shortB]

    set heavy_clause ""
    if {[dict get $opts heavy]} { set heavy_clause " and not hydrogen" }

    set selA [atomselect $molid "($selA_text)$heavy_clause"]
    set selB [atomselect $molid "($selB_text)$heavy_clause"]
    if {[$selA num] == 0 || [$selB num] == 0} {
        set all [atomselect $molid all]
        set chains [lsort -unique [$all get chain]]
        $all delete; $selA delete; $selB delete
        error [format "empty selection (A=%d atoms, B=%d atoms). Available chains: %s" \
                   [$selA num] [$selB num] $chains]
    }

    # ------------------------------------------------------------- contacts --
    set flat [::iface::_contact_pairs $selA $selB $cutoff]
    set n_atom_pairs [expr {[llength $flat] / 2}]

    lassign [::iface::_index_residues $selA] mapA metaA
    lassign [::iface::_index_residues $selB] mapB metaB
    lassign [::iface::_index_atoms $selA] coordA nameA
    lassign [::iface::_index_atoms $selB] coordB nameB

    set pairInfo [dict create]
    set atomRows {}
    foreach {ia ib} $flat {
        set keyA [dict get $mapA $ia]
        set keyB [dict get $mapB $ib]
        if {$exclude_self && $keyA eq $keyB} { continue }

        set d [::iface::_dist [dict get $coordA $ia] [dict get $coordB $ib]]
        set pairKey "$keyA\u0001$keyB"
        if {[dict exists $pairInfo $pairKey]} {
            lassign [dict get $pairInfo $pairKey] dmin atA atB count
            if {$d < $dmin} {
                set dmin $d
                set atA [dict get $nameA $ia]
                set atB [dict get $nameB $ib]
            }
            dict set pairInfo $pairKey [list $dmin $atA $atB [expr {$count + 1}]]
        } else {
            dict set pairInfo $pairKey [list $d [dict get $nameA $ia] \
                                             [dict get $nameB $ib] 1]
        }
        if {$pairsfile ne ""} {
            lassign [dict get $metaA $keyA] chA riA rnA
            lassign [dict get $metaB $keyB] chB riB rnB
            lappend atomRows [list $chA $riA $rnA [dict get $nameA $ia] \
                                   $chB $riB $rnB [dict get $nameB $ib] $d]
        }
    }
    set n_atom_pairs [expr {[dict size $pairInfo] > 0 ? $n_atom_pairs : 0}]

    # ------------------------------------------------------------- sorting --
    set rows {}
    dict for {pairKey info} $pairInfo {
        lassign [split $pairKey "\u0001"] keyA keyB
        lassign [dict get $metaA $keyA] chA riA rnA
        lassign [dict get $metaB $keyB] chB riB rnB
        lassign $info dmin atA atB count
        lappend rows [list $dmin $keyA $keyB $chA $riA $rnA $atA \
                           $chB $riB $rnB $atB $count]
    }
    set rows [lsort -real -index 0 $rows]

    set resA {}
    set resB {}
    dict for {pairKey info} $pairInfo {
        lassign [split $pairKey "\u0001"] keyA keyB
        lappend resA $keyA
        lappend resB $keyB
    }
    set resA [lsort -command ::iface::_cmp_key [lsort -unique $resA]]
    set resB [lsort -command ::iface::_cmp_key [lsort -unique $resB]]

    # -------------------------------------------------------------- output --
    set head {}
    lappend head "======================================================================"
    lappend head [format " Interface:  %s  <->  %s     cutoff %.2f A" \
                      [::iface::_short $labelA 50] [::iface::_short $labelB 50] $cutoff]
    lappend head [format " molecule %s | atoms: A=%d  B=%d  contacts=%d" \
                      $molid [$selA num] [$selB num] $n_atom_pairs]
    lappend head [format " interface residues: A=%d  B=%d" \
                      [llength $resA] [llength $resB]]
    if {[llength $rows] > 0} {
        lassign [lindex $rows 0] d0 _k0 _kb0 ca0 ra0 rna0 ata0 cb0 rb0 rnb0 atb0 _c0
        lappend head [format " closest residue pair: %s %s%s (%s) -- %s %s%s (%s)   %.2f A" \
                          [::iface::_disp_chain $ca0] $rna0 $ra0 $ata0 \
                          [::iface::_disp_chain $cb0] $rnb0 $rb0 $atb0 $d0]
    }
    lappend head "======================================================================"

    set table {}
    if {[llength $rows] == 0} {
        lappend head " No residue pairs within ${cutoff} A."
    } else {
        lappend table [format " %3s  %-6s %5s  %-8s %-5s   %-6s %5s  %-8s %-5s  %8s %6s" \
                           "#" "chainA" "resid" "resname" "atomA" \
                           "chainB" "resid" "resname" "atomB" "dmin(A)" "pairs"]
        set i 0
        foreach row $rows {
            lassign $row dmin keyA keyB chA riA rnA atA chB riB rnB atB count
            incr i
            lappend table [format " %3d  %-6s %5s  %-8s %-5s   %-6s %5s  %-8s %-5s  %8.2f %6d" \
                               $i [::iface::_disp_chain $chA] $riA $rnA $atA \
                               [::iface::_disp_chain $chB] $riB $rnB $atB $dmin $count]
        }
    }

    set tail {}
    if {[llength $resA] > 0} {
        lappend tail ""
        lappend tail [format " %s interface residues (%d):" $shortA [llength $resA]]
        lappend tail "   [::iface::_format_residue_list $resA $metaA]"
    }
    if {[llength $resB] > 0} {
        lappend tail ""
        lappend tail [format " %s interface residues (%d):" $shortB [llength $resB]]
        lappend tail "   [::iface::_format_residue_list $resB $metaB]"
    }

    set show 0
    if {$table_opt eq "all"} {
        set show [llength $rows]
    } elseif {[string is entier -strict $table_opt]} {
        set show [expr {$table_opt > 0 ? $table_opt : 0}]
    } else {
        error "-table must be an integer >= 0 or 'all', got '$table_opt'"
    }
    if {$show > [llength $rows]} { set show [llength $rows] }

    set console {}
    lappend console {*}$head
    if {$show > 0} {
        lappend console {*}[lrange $table 0 $show]
    } elseif {[llength $rows] > 0} {
        lappend console [format " %d residue pairs in contact (table not printed; use -table <n> or -table all)" \
                             [llength $rows]]
    }
    lappend console {*}$tail

    if {!$quiet} { puts [join $console "\n"] }

    # ---------------------------------------------------------------- files --
    if {$outfile ne ""} {
        # Machine-readable: comment lines then a plain column table. No
        # decorative rules, no residue lists -- those stay on the console and
        # in ::iface::last_result. Load with e.g.
        #   np.loadtxt(path, dtype=str, comments='#')
        #   pandas.read_csv(path, sep='\t', comment='#', header=None)
        set fh [open $outfile w]
        puts $fh [format "# VMD interface analysis: %s vs %s, cutoff %.2f A, heavy=%s" \
                      $labelA $labelB $cutoff [dict get $opts heavy]]
        puts $fh "# atomA/atomB are the atoms realising dmin for each residue pair."
        puts $fh [format "# contacts=%d residue_pairs=%d interface_residues: %s=%d, %s=%d" \
                      $n_atom_pairs [llength $rows] $shortA [llength $resA] \
                      $shortB [llength $resB]]
        if {[llength $rows] > 0} {
            lassign [lindex $rows 0] d0 _k0 _kb0 ca0 ra0 rna0 ata0 cb0 rb0 rnb0 atb0 _c0
            puts $fh [format "# closest: %s %s%s (%s) -- %s %s%s (%s) %.2f A" \
                          [::iface::_disp_chain $ca0] $rna0 $ra0 $ata0 \
                          [::iface::_disp_chain $cb0] $rnb0 $rb0 $atb0 $d0]
        }
        puts $fh "# columns: chainA resid resname atomA chainB resid resname atomB dmin_A pairs"
        foreach row $rows {
            lassign $row dmin keyA keyB chA riA rnA atA chB riB rnB atB count
            puts $fh [format "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%.2f\t%d" \
                          [::iface::_disp_chain $chA] $riA $rnA $atA \
                          [::iface::_disp_chain $chB] $riB $rnB $atB $dmin $count]
        }
        close $fh
        if {!$quiet} { puts "wrote $outfile" }
    }

    if {$pairsfile ne ""} {
        set fh [open $pairsfile w]
        puts $fh "# chainA\tresidA\tresnameA\tatomA\tchainB\tresidB\tresnameB\tatomB\tdistance_A"
        set atomRows [lsort -real -index 8 $atomRows]
        foreach row $atomRows {
            lassign $row chA riA rnA anA chB riB rnB anB d
            puts $fh [format "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%.3f" \
                          $chA $riA $rnA $anA $chB $riB $rnB $anB $d]
        }
        close $fh
        if {!$quiet} { puts "wrote $pairsfile ([llength $atomRows] atom pairs)" }
    }

    # ----------------------------------------------------- representations --
    set reps {}
    if {$reps_on && [llength $rows] > 0} {
        foreach {label keys} [list $shortA $resA $shortB $resB] {
            set info [::iface::_add_rep $molid $keys $chainattr \
                          [dict get $opts style] [dict get $opts material] \
                          [dict get $opts color]]
            if {[lindex $info 0] >= 0} {
                lassign $info rep natoms
                lappend reps $rep
                if {!$quiet} {
                    puts [format "representation %d: %s, %d residues, %d atoms drawn" \
                              $rep $label [llength $keys] $natoms]
                }
            }
        }
    }

    $selA delete
    $selB delete

    set ::iface::last_result [dict create n_atom_pairs $n_atom_pairs \
                                   residuesA $resA residuesB $resB \
                                   pairs $rows reps $reps]
    return
}

proc ::iface::_format_residue_list {keys meta} {
    set parts {}
    foreach key $keys {
        lassign [dict get $meta $key] ch ri rn
        lappend parts "$rn$ri"
    }
    return [join $parts " "]
}

########################################################################
# Usage
########################################################################

proc ::iface::_usage_selections {} {
    puts "interface_selections -- interface analysis between two VMD selections"
    puts ""
    puts "Usage:"
    puts "  interface_selections -selA <expr> -selB <expr> \[options\]"
    puts ""
    puts "Options:"
    puts "  -selA <expr>        first selection (default: \"chain A\")"
    puts "  -selB <expr>        second selection (default: \"chain B\")"
    puts "  -nameA <label>      label for A in the report"
    puts "  -nameB <label>      label for B in the report"
    puts "  -mol <id>           molecule id (default: top)"
    puts "  -cutoff <A>         contact cutoff in Angstrom (default: 4.5)"
    puts "  -chainattr <kw>     chain keyword for reps (default: chain)"
    puts "  -heavy <0|1>        ignore hydrogens (default: 1)"
    puts "  -exclude-self <0|1> drop same-residue pairs (default: 1)"
    puts "  -outfile <path>     write the full summary to a file"
    puts "  -pairs <path>       write every atom contact as TSV"
    puts "  -quiet <0|1>        suppress console output (default: 0)"
    puts "  -reps <0|1>         append two representations (default: 1)"
    puts "  -table <n|all>      contact rows printed: 0, n closest, or all (default: 0)"
    puts "  -style <s>          representation style (default: Licorice)"
    puts "  -material <s>       representation material (default: AOChalky)"
    puts "  -color <s>          coloring method (default: Type)"
    puts "  -h                  print this help"
    puts ""
    puts "Examples:"
    puts "  interface_selections -selA protein -selB \"resname LIG\" -nameB ligand"
    puts "  interface_selections -selA \"chain A and resid 1 to 120\" \\"
    puts "                       -selB \"chain A and resid 121 to 250\" -cutoff 5.0"
    puts "  interface_selections -selA protein -selB nucleic -table 10 -outfile dna.txt"
}

########################################################################
# Public
########################################################################

proc interface_selections {args} {
    if {[lsearch -exact $args -h] >= 0 || [lsearch -exact $args --help] >= 0} {
        ::iface::_usage_selections
        return
    }
    if {[llength $args] % 2 != 0} {
        error "interface_selections: options must be given as -key value pairs \
(try -h)"
    }

    array set opt {
        -selA "chain A" -selB "chain B" -nameA "" -nameB ""
        -mol top -cutoff 4.5 -chainattr chain -heavy 1 -exclude-self 1
        -outfile "" -pairs "" -quiet 0 -reps 1 -table 0
        -style Licorice -material AOChalky -color Type
    }
    foreach {key val} $args {
        if {![info exists opt($key)]} {
            error "interface_selections: unknown option '$key' (try -h)"
        }
        set opt($key) $val
    }

    if {![string is double -strict $opt(-cutoff)] || $opt(-cutoff) <= 0} {
        error "interface_selections: -cutoff must be a positive number, got '$opt(-cutoff)'"
    }

    set labelA $opt(-nameA)
    if {$labelA eq ""} { set labelA $opt(-selA) }
    set labelB $opt(-nameB)
    if {$labelB eq ""} { set labelB $opt(-selB) }

    set molid [::iface::_molid $opt(-mol)]
    ::iface::_run [dict create \
        molid $molid selA $opt(-selA) selB $opt(-selB) \
        labelA $labelA labelB $labelB \
        shortA [expr {$opt(-nameA) ne "" ? $opt(-nameA) : "selection A"}] \
        shortB [expr {$opt(-nameB) ne "" ? $opt(-nameB) : "selection B"}] \
        chainattr $opt(-chainattr) \
        cutoff [expr {double($opt(-cutoff))}] heavy $opt(-heavy) \
        exclude_self $opt(-exclude-self) outfile $opt(-outfile) \
        pairsfile $opt(-pairs) quiet $opt(-quiet) reps $opt(-reps) \
        table $opt(-table) style $opt(-style) material $opt(-material) \
        color $opt(-color)]
    return
}

puts "vmd_interface_selections.tcl loaded. Try: interface_selections -h"
