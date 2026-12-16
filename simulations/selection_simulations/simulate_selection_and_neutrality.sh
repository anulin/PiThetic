
#for s=0.05 
for j in $(seq 5 10); do
    i=100
    s=$(printf "0.%03d" $((i * 5)))
    y=$((100 * i))
    x=$((200 * i + 5 * i * i / 100))
    t=$j
    
    echo "Running s=$s, SAA=$x, SaA=$y"
    
    msms 10 50000 \
        -s "$t" \
        -SAA "$x" \
        -SaA "$y" \
        -SI 0.025 1 0.00003 \
        -Snu  5 \
        -N 100000 > "msms_sts_${t}SI_5e-2.txt" &
done
for j in $(seq 5 10); do
    i=0
    s=$(printf "0.%03d" $((i * 5)))
    y=$((100 * i))
    x=$((200 * i + 5 * i * i / 100))
    t=$j
    
    echo "Running s=$s, SAA=$x, SaA=$y"
    
    msms 10 50000 \
        -s "$t" \
        -SAA "$x" \
        -SaA "$y" \
        -SI 0.025 1 0.00003 \
        -Snu  5 \
        -N 100000 > "msms_sts_${t}SI_0.txt" &
done
