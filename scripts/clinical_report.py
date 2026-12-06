#!/usr/bin/env python3
import sys
import csv

def parse_info(info_str):
    out = {}
    for item in info_str.split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            out[k] = v
    return out

def acmg_triage(chrom, pos, ref, alt, qual, dp, info):
    clnsig = info.get("CLNSIG", "")
    clndn = info.get("CLNDN", "")
    geneinfo = info.get("GENEINFO", "HTT:3064")
    rsid = info.get("RS", ".")

    if clnsig and clnsig != ".":
        sig_l = clnsig.lower()
        if "pathogenic" in sig_l and "likely_benign" not in sig_l and "conflicting" not in sig_l:
            tier = "Tier 1 - Known Pathogenic/Likely Pathogenic"
            evidence = "PS1/PP5-like (ClinVar pathogenic evidence; confirm phase/zygosity & repeat status)"
        elif "uncertain_significance" in sig_l or "conflicting" in sig_l:
            tier = "Tier 2 - Known VUS / Conflicting"
            evidence = "VUS (Insufficient/conflicting clinical evidence; needs segregation/functional data)"
        else:
            tier = "Tier 4 - Benign / Likely Benign"
            evidence = "BA1/BS1/BP4-like (ClinVar benign/likely benign classification)"
        return tier, evidence, clnsig, clndn, geneinfo, rsid

    is_indel = (len(ref) != len(alt))
    if is_indel:
        tier = "Tier 2 - Novel Indel Candidate"
        evidence = "PVS1/PM4-like (Novel indel outside ClinVar; inspect reading frame & repeat tract)"
    else:
        tier = "Tier 3 - Novel SNV Candidate"
        evidence = "PM2/PP3-like (Absent from ClinVar slice; evaluate missense/synonymous/splice impact)"

    return tier, evidence, "Novel_Unannotated", "Not_in_ClinVar", geneinfo, "."

def main():
    if len(sys.argv) != 4:
        sys.stderr.write("Usage: clinical_report.py <sample_name> <annotated.vcf> <out_tsv>\n")
        sys.exit(1)

    sample, vcf_path, out_tsv = sys.argv[1], sys.argv[2], sys.argv[3]
    rows = []

    with open(vcf_path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 8:
                continue
            chrom, pos, vid, ref, alt, qual, flt, info_str = parts[:8]
            info = parse_info(info_str)
            dp = info.get("DP", ".")
            tier, ev, clnsig, clndn, gene, rs = acmg_triage(chrom, pos, ref, alt, qual, dp, info)
            rows.append({
                "sample": sample,
                "chrom": chrom,
                "pos": pos,
                "ref": ref,
                "alt": alt,
                "qual": qual,
                "dp": dp,
                "gene": gene,
                "rsid": rs,
                "clnsig": clnsig,
                "clndn": clndn,
                "triage_tier": tier,
                "acmg_inspired_rationale": ev,
            })

    fieldnames = [
        "sample", "chrom", "pos", "ref", "alt", "qual", "dp",
        "gene", "rsid", "clnsig", "clndn", "triage_tier", "acmg_inspired_rationale"
    ]
    with open(out_tsv, "w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    print(f"[{sample}] Triaged {len(rows)} variants -> {out_tsv}")
    for r in rows:
        print(f"  {r['chrom']}:{r['pos']} {r['ref']}>{r['alt']} | {r['clnsig']} | {r['triage_tier']}")

if __name__ == "__main__":
    main()
