#!/bin/bash

conda activate base
source activate ldsc

INPUT_DIR="/scratch/prj/dtr/MF/GWAS_summary_stats"
OUTPUT_DIR="/scratch/users/k1634508/recovered/Olink/metabolomics"
LDSC_DIR="$OUTPUT_DIR/LDSC"
MUNGE_SCRIPT="/users/k1634508/ldsc/munge_sumstats.py"
MERGE_ALLELES="/users/k1634508/ldsc/data/eur_w_ld_chr/w_hm3.snplist"

mkdir -p "$LDSC_DIR"

for fold in "$INPUT_DIR"/*v1; do
    protein=$(basename "$fold")
    echo "Processing $protein..."

    protein_outdir="$OUTPUT_DIR/$protein"
    mkdir -p "$protein_outdir"

    munged_concat_file="$LDSC_DIR/${protein}_ldsc"
    rm -f "$munged_concat_file"  # remove old output if it exists
    header_saved=false

    for i in {1..22}; do

        chr_file="$fold/${protein}_chr${i}.gz"
        tmp_file="$protein_outdir/chr${i}_tmp"
        munged_file="$protein_outdir/chr${i}"

        # Decompress and convert -log10(P) in column 13 to P-value
        gunzip -c "$chr_file" | awk 'BEGIN{OFS="\t"} NR==1{$13="PVAL"; print} NR>1{$13=10^(-$13); print}' > "$tmp_file"

        # Munge the summary statistics
        "$MUNGE_SCRIPT" \
            --sumstats "$tmp_file" \
            --out "${munged_file}" \
            --info-min 0.9 \
            --snp rsid \
            --N-col N \
            --a1 ALLELE1 \
            --a2 ALLELE0 \
            --p PVAL \
            --frq A1FREQ \
            --keep-maf

        # Concatenate munged results
        if [ "$header_saved" = false ]; then
            zcat "${munged_file}.sumstats.gz" > "$munged_concat_file"
            header_saved=true
        else
            zcat "$munged_file.sumstats.gz" | tail -n +2 >> "$munged_concat_file"
        fi

        # Clean up temporary files
        rm -f "$tmp_file" "$munged_file"
    done

    # Merge with w_hm3.snplist
    echo -e "A2\tA1\tN\tZ\tSNP\tFREQ" > $protein_outdir/tmp
    awk 'NR==FNR{a[$1$2$3]; next} ($5$2$1 in a)' "$MERGE_ALLELES" "$munged_concat_file" | awk '{if($6<0.4) print $0}' >> $protein_outdir/tmp
    awk -v OFS='\t' 'NR==FNR { a[$1$3$2]; next }
     ($5$2$1 in a) {
         tmp = $1; $1 = $2; $2 = tmp;     # swap $2 and $3
         $4 = -$4;                        # invert sign of column 4
         $6 = 1 - $6;                     # invert MAF in column 6
         print
     }' "$MERGE_ALLELES" "$munged_concat_file" | awk '{if($6<0.4) print $0}' >> $protein_outdir/tmp

     cut -f1-5 $protein_outdir/tmp > "$munged_concat_file"
     gzip "$munged_concat_file"

    rm -rf "$protein_outdir"
    echo "Finished processing $protein"
done


conda deactivate
