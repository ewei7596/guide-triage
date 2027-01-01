"""Summarise a guides CSV: how many guides pass, and why the others failed.

    python examples/filter_report.py white_guides.csv
"""
import sys

import pandas as pd

df = pd.read_csv(sys.argv[1]).fillna({"fail_reason": ""})
total = len(df)
passed = int(df["pass_all_filters"].sum())
print(f"{passed}/{total} guides pass all filters ({passed / total:.0%})")
print("\nRejected by each filter (a guide can fail more than one):")
for name, col in [("gc", "pass_gc"), ("homopolymer", "pass_homopolymer"), ("selfcomp", "pass_selfcomp"), ("rnafold", "pass_rnafold")]:
    if col not in df.columns:
        continue    
    print(f"  {name:12s} {int((~df[col]).sum())}")
print("\nFail reasons (combinations):")
print(df[df["fail_reason"] != ""]["fail_reason"].value_counts().to_string())
