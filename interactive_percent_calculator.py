def calculate_percentages():
    print("=== Alignment Percentage Calculator ===")
    
    try:
        reads_unaligned = int(input("Enter reads_unaligned (just once per organism): "))
        n = int(input("Enter number of aligned entries: "))
        
        reads_aligned_list = []
        for i in range(n):
            val = int(input(f"  Enter reads_aligned #{i+1}: "))
            reads_aligned_list.append(val)
        
        total_aligned = sum(reads_aligned_list)
        total_reads = reads_unaligned + total_aligned
        
        percent_unaligned = (reads_unaligned / total_reads) * 100
        percent_aligned = (total_aligned / total_reads) * 100

        print("\n--- Results ---")
        print(f"Total reads_aligned: {total_aligned}")
        print(f"Total reads: {total_reads}")
        print(f"Percent reads_unaligned: {percent_unaligned:.2f}%")
        print(f"Percent reads_aligned: {percent_aligned:.2f}%")
    
    except Exception as e:
        print(f"Error: {e}")

if __name__ == "__main__":
    while True:
        calculate_percentages()
        again = input("\nCalculate another? (y/n): ").lower()
        if again != 'y':
            break