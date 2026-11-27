from itertools import product
from Bio.SeqUtils.ProtParam import ProteinAnalysis
import pandas as pd

# لیست 20 اسید آمینه استاندارد
AMINO_ACIDS = ["A", "R", "N", "D", "C", "Q", "E", "G", "H", "I",
               "L", "K", "M", "F", "P", "S", "T", "W", "Y", "V"]

def generate_initial_peptides():
    """تولید تمام ترکیب‌های ممکن از پپتیدهای دارای طول ۲"""
    return ["".join(p) for p in product(AMINO_ACIDS, repeat=2)]

def extend_peptides(base_peptides):
    """گسترش پپتیدها با افزودن یک اسید آمینه جدید در هر مرحله"""
    new_peptides = []
    for base in base_peptides:
        for aa in AMINO_ACIDS:
            new_peptides.append(base + aa)
    return new_peptides

def analyze_peptide(peptide):
    """محاسبه ویژگی‌های بیوشیمیایی، ساختاری و ایمونولوژیکی پپتید"""
    
    analysis = ProteinAnalysis(peptide)
    
    mw = analysis.molecular_weight()
    pi = analysis.isoelectric_point()
    aa_comp = analysis.count_amino_acids()
    instability = analysis.instability_index()
    gravy = analysis.gravy()
    
    # محاسبه شاخص آلیفاتیک
    aliphatic_index = sum(aa_comp.get(aa, 0) * 100 for aa in ["A", "V", "I", "L"])

    
    # محاسبه بار الکتریکی
    positive_residues = sum(aa_comp.get(aa, 0) for aa in ["R", "K"])
    negative_residues = sum(aa_comp.get(aa, 0) for aa in ["D", "E"])
    net_charge = positive_residues - negative_residues
    
    # نیمه‌عمر تقریبی
    n_terminal = peptide[0]
    half_life_mammalian = "7.2 hours" if n_terminal == "T" else ">1 hour"
    
    # پیش‌بینی ساختار ثانویه (Chou-Fasman)
    chou_fasman = {
        "H": ["A", "L", "M", "Q", "E", "K", "H", "V"],  # α-helix
        "S": ["V", "I", "Y", "F", "W", "T"],  # β-sheet
        "C": ["G", "P", "D", "N", "S"]  # Coil
    }
    structure_counts = {"H": 0, "S": 0, "C": 0}
    for aa in peptide:
        for structure, aas in chou_fasman.items():
            if aa in aas:
                structure_counts[structure] += 1

    # محاسبه احتمال آنتی‌ژن بودن
    antigenic_score = sum(aa_comp.get(aa, 0) for aa in ["Y", "W", "F", "H", "K", "R", "E", "D"]) / len(peptide) * 100

    # امتیاز نهایی برای انتخاب بهترین پپتیدها
    total_score = (100 - instability) + (aliphatic_index / 10) + (antigenic_score / 10) + (50 if gravy < 0 else 0)

    return {
        "Sequence": peptide,
        "Molecular Weight": mw,
        "pI": pi,
        "Instability Index": instability,
        "Aliphatic Index": aliphatic_index,
        "GRAVY": gravy,
        "Net Charge": net_charge,
        "α-helix": structure_counts["H"],
        "β-sheet": structure_counts["S"],
        "Coil": structure_counts["C"],
        "Antigenicity Score": antigenic_score,
        "Half-life (Mammalian)": half_life_mammalian,
        "Total Score": total_score
    }

# دریافت ورودی از کاربر برای تعیین طول پپتید
peptide_length = int(input("🔬 Enter peptide length (2-9): ").strip())
if peptide_length < 2 or peptide_length > 9:
    print("❌ Length must be between 2 and 9!")
    exit()

# شروع از پپتیدهای دو تایی
best_peptides = generate_initial_peptides()
all_results = []

for length in range(2, peptide_length + 1):
    print(f"🔹 Generating peptides of length {length}...")
    
    # اگر طول ۲ است، تمامی پپتیدها تولید می‌شوند
    if length == 2:
        peptides = best_peptides
    else:
        # بعد از طول ۲، فقط پپتیدهای قبلی را توسعه می‌دهیم
        peptides = extend_peptides(best_peptides)
    
    # تحلیل تمامی پپتیدها
    results = [analyze_peptide(peptide) for peptide in peptides]

    # مرتب‌سازی پپتیدها بر اساس امتیاز کل و انتخاب ۵ تای برتر
    results_sorted = sorted(results, key=lambda x: x["Total Score"], reverse=True)
    best_peptides = [p["Sequence"] for p in results_sorted[:5]]

    # ذخیره نتایج در لیست کلی
    all_results.extend(results_sorted[:5])

# ذخیره خروجی در فایل اکسل
df = pd.DataFrame(all_results)
output_filename = f"peptide_analysis_{peptide_length}.xlsx"
df.to_excel(output_filename, index=False)

print(f"\n✅ Peptide analysis completed! Results saved in {output_filename}")
