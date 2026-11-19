
for KEEP in pops/*.txt; do
    POP=$(basename $KEEP .txt)   # e.g. pops/BOD.txt -> BOD
    echo "== $POP =="
    vcftools --gzvcf $VCF \
        --keep $KEEP \
        --freq  \
        --out ${POP}_AF
done
