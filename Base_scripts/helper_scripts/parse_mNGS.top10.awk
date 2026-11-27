#!/usr/bin/awk -f

BEGIN {
    # Set field separator to tab
    FS="\t"
}

# 1. Dynamically map column names to their index from the header row
NR==1 {
    for(i=1; i<=NF; i++) {
        col[$i] = i
    }
    next
}

# 2. Process each data row
{
    contig_id  = $col["contig_id"]
    contig_len = $col["length"]
    tpm        = $col["tpm_tpm"]
    
    # Extract database bitscores and raw titles
    nt_bit     = $col["nt_bitscore"]
    nr_bit     = $col["nr_bitscore"]
    nt_k       = $col["nt_k"]
    nr_k       = $col["nr_k"]
    nt_name    = $col["nt_stitle"]
    nr_name    = $col["nr_stitle"]
    
    # Extract specific parsed taxonomic ranks
    nt_s       = $col["nt_s"]
    nr_s       = $col["nr_s"]
    nt_g       = $col["nt_g"]
    nr_g       = $col["nr_g"]
    
    nt_pident  = $col["nt_pident"]
    nr_pident  = $col["nr_pident"]

    total_contigs++
    total_tpm += tpm

    # Force empty values to 0 for numerical comparison
    nt_val = (nt_bit == "" || nt_bit == "NA") ? 0 : nt_bit + 0
    nr_val = (nr_bit == "" || nr_bit == "NA") ? 0 : nr_bit + 0

    # THE BATTLE: Highest Bit Score Wins with Hierarchical Naming
    if (nt_val == 0 && nr_val == 0) {
        best_k      = "Unclassified"
        best_name   = "No Hit"
        best_source = "None"
        best_id     = "0.00"
    } else if (nt_val >= nr_val) {
        best_k      = (nt_k != "" && nt_k != "NA") ? nt_k : "Unclassified"
        
        # Name Fallback: Species -> Genus -> Truncated Title
        if (nt_s != "" && nt_s != "NA") {
            best_name = nt_s
        } else if (nt_g != "" && nt_g != "NA") {
            best_name = nt_g " (Genus)"
        } else {
            best_name = nt_name
        }
        
        best_source = "nt"
        best_id     = nt_pident
    } else {
        best_k      = (nr_k != "" && nr_k != "NA") ? nr_k : "Unclassified"
        
        # Name Fallback: Species -> Genus -> Truncated Title
        if (nr_s != "" && nr_s != "NA") {
            best_name = nr_s
        } else if (nr_g != "" && nr_g != "NA") {
            best_name = nr_g " (Genus)"
        } else {
            best_name = nr_name
        }
        
        best_source = "nr"
        best_id     = nr_pident
    }

    # Final cleanup to ensure terminal readability
    if (length(best_name) > 45) {
        best_name = substr(best_name, 1, 42) "..."
    }

    # Aggregate TPM: Split known kingdoms from completely unknown contigs
    if (best_k != "Unclassified") {
        kingdom_tpm[best_k] += tpm
    } else {
        unknown_tpm += tpm
    }

    # Format the standard output line once
    fmt_str = sprintf("%f\tID: %s | Kingdom: %-12s | Length: %sbp | TPM: %.2f | Hit: %s (%s) | Idnt: %s%%", 
                      tpm, contig_id, best_k, contig_len, tpm, best_name, best_source, best_id)

    # Store in the Overall Global array
    all_lines[contig_id] = fmt_str

    # Strict sorting using the empirical best kingdom ONLY
    if (best_k ~ /Viruses/) {
        vir_lines[contig_id] = fmt_str
    } else if (best_k ~ /Eukaryota/) {
        euk_lines[contig_id] = fmt_str
    } else if (best_k ~ /Bacteria/) {
        bac_lines[contig_id] = fmt_str
    } else if (best_k ~ /Archaea/) {
        arc_lines[contig_id] = fmt_str
    }

    # "Dark Matter" check: Has protein hit, lacks nucleotide hit
    if (nt_val == 0 && nr_val > 0) {
        prot_only++
    }

    # Unmapped check: Failed to map to anything
    if (nt_val == 0 && nr_val == 0) {
        unmapped++
    }
}

# 3. Output the summaries
END {
    print "=== Global Metrics ==="
    printf "Total Contigs: %d\n", total_contigs
    printf "Total TPM: %.2f\n\n", total_tpm

    print "=== Dominant Kingdoms (by TPM) ==="
    sort_cmd = "sort -rn | head -n 5"
    for (k in kingdom_tpm) {
        printf "%.2f\t%s\n", kingdom_tpm[k], k | sort_cmd
    }
    close(sort_cmd)
    
    # Append the unknown TPM directly at the end of the sorted knowns
    printf "%.2f\tUnknown\n\n", unknown_tpm + 0

    print "=== 1. Top 10 Contigs Overall (by TPM) ==="
    all_sort = "sort -rn | head -n 10 | cut -f2-"
    for (a in all_lines) {
        print all_lines[a] | all_sort
    }
    close(all_sort)
    print ""

    print "=== 2. Top 10 Eukaryota Contigs (by TPM) ==="
    euk_sort = "sort -rn | head -n 10 | cut -f2-"
    c = 0
    for (i in euk_lines) {
        print euk_lines[i] | euk_sort
        c++
    }
    close(euk_sort)
    if (c == 0) print "No explicitly annotated Eukaryota contigs found."
    print ""

    print "=== 3. Top 10 Bacteria Contigs (by TPM) ==="
    bac_sort = "sort -rn | head -n 10 | cut -f2-"
    c = 0
    for (i in bac_lines) {
        print bac_lines[i] | bac_sort
        c++
    }
    close(bac_sort)
    if (c == 0) print "No explicitly annotated Bacteria contigs found."
    print ""

    print "=== 4. Top 10 Archaea Contigs (by TPM) ==="
    arc_sort = "sort -rn | head -n 10 | cut -f2-"
    c = 0
    for (i in arc_lines) {
        print arc_lines[i] | arc_sort
        c++
    }
    close(arc_sort)
    if (c == 0) print "No explicitly annotated Archaea contigs found."
    print ""

    print "=== 5. Top 10 Viral Contigs (by TPM) ==="
    vir_sort = "sort -rn | head -n 10 | cut -f2-"
    c = 0
    for (i in vir_lines) {
        print vir_lines[i] | vir_sort
        c++
    }
    close(vir_sort)
    if (c == 0) print "No explicitly annotated Viral contigs found."
    print ""

    print "=== Divergent / Unclassified Candidates ==="
    printf "Contigs with ONLY protein (nr) hits: %d\n", prot_only + 0
    printf "Contigs with ZERO database hits: %d\n", unmapped + 0
}

