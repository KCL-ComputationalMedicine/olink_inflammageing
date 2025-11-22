#!/bin/bash

set -euo pipefail

# Activate conda environment
conda activate base
source activate ldsc || { echo "Failed to activate ldsc environment"; exit 1; }

# Define paths
INPUT_DIR="/scratch/prj/dtr/MF/GWAS_summary_stats"
OUTPUT_DIR="/scratch/users/k1634508/recovered/Olink/metabolomics"
LDSC_DIR="$OUTPUT_DIR/LDSC"
MUNGE_SCRIPT="/users/k1634508/ldsc/munge_sumstats.py"
MERGE_ALLELES="/users/k1634508/ldsc/eur_w_ld_chr/w_hm3.snplist"
SNP_TABLE="/scratch/users/k1634508/recovered/snp151.txt.gz"
SORTED_SNP_TABLE="/scratch/users/k1634508/recovered/snp_sorted"

# Initialize output with header from MERGE_ALLELES + appended columns
awk -F'\t' 'FNR==1 { print $0 "\tchr\tpos\talleles" }' "$MERGE_ALLELES" > "${MERGE_ALLELES}_hg37"

# Now process each chunk and append matches
for chunk in /scratch/users/k1634508/recovered/snp_chunks/*.tsv.gz; do
  gunzip -cd $chunk | awk -F'\t' '
    FNR==NR && NF>=10 { db[$5] = $2 "\t" $4 "\t" $10; next }
    FNR==1 { next }  # skip header of MERGE_ALLELES (already handled)
    $1 in db { print $0 "\t" db[$1] }
  ' /dev/stdin  "$MERGE_ALLELES" >> "${MERGE_ALLELES}_hg37"
done

mkdir -p "$LDSC_DIR"

# Loop through metabolite folders
for fold in "$INPUT_DIR"/M*; do
    metabolite=$(basename "$fold")
    echo "Processing $metabolite..."

    metabolite_outdir="$OUTPUT_DIR/$metabolite"
    mkdir -p "$metabolite_outdir"

    munged_concat_file="$LDSC_DIR/${metabolite}_ldsc"
    rm -f "$munged_concat_file"
    header_saved=false

    # Process chromosomes 1 to 22
    for i in {1..22}; do
        chr_file="$fold/${metabolite}_chr${i}.gz"
        if [[ ! -f "$chr_file" ]]; then
            echo "Warning: Missing file $chr_file. Skipping."
            continue
        fi

        tmp_file="$metabolite_outdir/chr${i}_tmp"
        munged_file="$metabolite_outdir/chr${i}"

        # Step 1: Extract chr, pos, a1, a2 from MarkerName
        gunzip -c "$chr_file" | awk 'BEGIN {OFS="\t"}
            NR==1 {
                header = $0;
                print "chr", "pos", header;
                next
            }
            {
                split($1, arr, ":");
                print arr[1], arr[2], $0
            }' > "$tmp_file.annot"

        # Step 2: Join with rsid and allele info from SNP table
        awk -F'\t' -v OFS='\t' 'NR==FNR { key=$4 FS $5; snp[key]=$1; next }
           FNR==1 { print "rsid", $0; next }
           { key=$1 FS $2; if (key in snp) print snp[key], $0 }' "${MERGE_ALLELES}_hg37" "$tmp_file.annot" | awk -F'\t' -v OFS='\t' '
        NR==1 {
           for (i=1; i<=NF; i++) {
               if ($i == "MarkerName") col = i;
            }
        }
        {
            out = "";
            for (i=1; i<=NF; i++) {
                if (i != col) out = out ? out OFS $i : $i;
            }
            print out;
        }
        ' > "$tmp_file"


        # Step 3: Munge summary statistics
        python "$MUNGE_SCRIPT" \
            --sumstats "$tmp_file" \
            --out "$munged_file" \
            --snp rsid \
            --N-col N \
            --a1 Allele1 \
            --a2 Allele2 \
            --p P-value \
            --frq Freq1 \
            --keep-maf

        # Step 4: Concatenate munged results
        if [ "$header_saved" = false ]; then
            zcat "$munged_file.sumstats.gz" > "$munged_concat_file"
            header_saved=true
        else
            zcat "$munged_file.sumstats.gz" | tail -n +2 >> "$munged_concat_file"
        fi

        # Clean up temporary files
        rm -f "$tmp_file" "$tmp_file.annot" "$tmp_file.annot_sorted" "$tmp_file.merged" "$tmp_file.header" "$munged_file.sumstats.gz"
    done

    # Merge with w_hm3.snplist
    echo -e "SNP\tA1\tA2\tZ\tN\tFREQ" > $metabolite_outdir/tmp
    awk 'NR==FNR{a[$1$2$3]; next} ($1$2$3 in a)' "$MERGE_ALLELES" "$munged_concat_file" | awk '{if($6<0.4) print $0}' >> $metabolite_outdir/tmp
    awk -v OFS='\t' 'NR==FNR { a[$1$3$2]; next }
     ($1$2$3 in a) {
         tmp = $2; $2 = $3; $3 = tmp;     # swap $2 and $3
         $4 = -$4;                        # invert sign of column 4
         $6 = 1 - $6;                     # invert MAF in column 6
         print
     }' "$MERGE_ALLELES" "$munged_concat_file" | awk '{if($6<0.4) print $0}' >> $metabolite_outdir/tmp

     cut -f1-5 $metabolite_outdir/tmp  > "$munged_concat_file"
     gzip "$munged_concat_file"

    rm -rf "$metabolite_outdir"
    echo "Finished processing $metabolite"
done

# Deactivate environment
conda deactivate
