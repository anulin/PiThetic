bcftools norm -f reference.fasta -c s -Ov -o corrected.vcf cohort_20.vcf

while read -r sample; do
    holodeck simulate \
        --reference "$REF" \
        --vcf corrected.vcf \
        --sample "$sample" \
        --output "simfull/${sample}20x" \
        --coverage 20 \
        --read-length 150 \
        --fragment-mean 350 \
        --fragment-stddev 50 \
        --targets target.bed \
        --seed "$RANDOM" &
done < <(bcftools query -l "$VCF")
