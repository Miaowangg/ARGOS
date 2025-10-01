import pandas as pd

# === CONFIGURATION ===
EXCEL_FILE = "Copy of assemblyQC_ARGOS.xlsx"
SHEET_NAME = "Sheet1"
START_ROW_INDEX = 3419  # Change to 0-based row index (e.g., Excel row 3420 => Python index 3419)

# === Load Excel ===
df = pd.read_excel(EXCEL_FILE, sheet_name=SHEET_NAME)

# === Clean numeric columns ===
df["reads_unaligned"] = pd.to_numeric(df["reads_unaligned"], errors="coerce")
df["reads_aligned"] = pd.to_numeric(df["reads_aligned"], errors="coerce")

# === Get reference unaligned value ===
try:
    ref_unaligned = df.loc[START_ROW_INDEX, "reads_unaligned"]
except KeyError:
    print(f"❌ Invalid row index: {START_ROW_INDEX}")
    exit()

# === Collect all contiguous rows with same reads_unaligned ===
aligned_rows = []
i = START_ROW_INDEX
while i < len(df) and df.loc[i, "reads_unaligned"] == ref_unaligned:
    aligned_rows.append(i)
    i += 1

# === Calculate sums ===
total_aligned = df.loc[aligned_rows, "reads_aligned"].sum()
total_reads = ref_unaligned + total_aligned
percent_unaligned = (ref_unaligned / total_reads) * 100
percent_aligned = (total_aligned / total_reads) * 100

# === Display results ===
print("\n=== Alignment Summary ===")
print(f"From Excel row: {START_ROW_INDEX + 1}")
print(f"Reads unaligned: {ref_unaligned:,}")
print(f"Aligned entries: {len(aligned_rows)} rows")
print(f"Total reads aligned: {total_aligned:,}")
print(f"Total reads: {total_reads:,}")
print(f"Calculated percent unaligned: {percent_unaligned:.2f}%")
print(f"Calculated percent aligned: {percent_aligned:.2f}%")