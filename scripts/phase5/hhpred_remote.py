"""Track C remote fallback — submit Tier S sequences to the Tuebingen
HHpred web server when local UniRef30 isn't available.

The Tuebingen MPI Toolkit (https://toolkit.tuebingen.mpg.de) accepts FASTA
input and returns HHpred results (HMM-vs-HMM search vs UniRef30 + PDB +
SCOP70 etc.). REST API is `https://toolkit.tuebingen.mpg.de/jobs`.

For this project (4 Tier S queries), running them by hand on the website is
the simplest path: it takes ~5-10 minutes per query, free.

This script writes user-friendly batch files and prints the website URL
the user can submit them through.
"""
from __future__ import annotations
from pathlib import Path

QUERIES = {
    "A0A941WGV7_Parabacteroides_DUF3872": (
        "MKTIAIGCIILLSIVILFFSCNDKPNIQQAYDFSLSHWHLQEEIRKDESVEIRFTLHRSG"
        "EYKDAKYYIGYIQMSGKGEVCDQAGTLLVNRELHELDAMAGLDKSDPLEQVFTLFYKSLS"
        "TKPSQVKFVVMDNFKQSKEYSISFENDSEEADKNYR"
    ),
    "A0A7W6HUA9_Butyricimonas_Iset": (
        "MKKHLLLIFALISLISLMSFTVDYGQKPKEQTQKVGMLSDIVGAPIIIAPPPSTITVFRG"
        "SNVSFKVTFISDLQVDGVLTKINKYGAKERLQRDYTLHIIGNDMIITLDEVREADEGEYD"
        "LEIFNRKGSVSVRFKLNIILY"
    ),
    "A0A919JMV3_Actinoplanes_Ig": (
        "MAAPAHASGADNTPPAAPYVLYASGLRWTGGCLPLTIGIQRTTDNATPQSALIYEVFADG"
        "IRLGALADNGVNAAVWGTLHFTRPGPQTVTARAVDAAGNRSAPSNADVVTAYAC"
    ),
    "A0A1L7CFB1_Corynebacterium_TM_Ig": (
        "MSENPHNSPQMGDDRPAGRFRGRAGRKDSARRVVSAATHQARQRAHNLGNEVREVVDAQP"
        "ETTGRGGVLALVYVLAAMAVGSIALGALPSPAEIATRPFVSQDSSAQLGSFSIDKASLTP"
        "TSDERVAVLLVQATMTSAREPFGPQLLLHSGDSTFAPEQYGCPLAQPGIPTPCESRFLVP"
        "ADVELPATLEIYRGTRQGSSVIEVTLESVEKTTPVTQSPTPQPPVPALQPPAPPLELGDD"
        "LEPTQDDLLAPPDPAPPIDGEQPNEQHQVSVEGDDRG"
    ),
}

OUT_DIR = Path("results/phase5/tracks_C_hhpred")


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    for label, seq in QUERIES.items():
        fp = OUT_DIR / f"{label}.fasta"
        content = f">{label}\n" + "\n".join(seq[i:i+60] for i in range(0, len(seq), 60))
        fp.write_text(content + "\n")
        print(f"  {fp}  ({len(seq)} aa)")

    print(f"\n=== Tuebingen HHpred web submission instructions ===")
    print(f"")
    print(f"For each FASTA in {OUT_DIR}/:")
    print(f"  1. Open https://toolkit.tuebingen.mpg.de/tools/hhpred")
    print(f"  2. Paste the FASTA content")
    print(f"  3. Default settings (UniRef30 + PDB + SCOP + Pfam) are fine")
    print(f"  4. Submit, wait ~5-10 min, download results as text/HHM")
    print(f"  5. Save to {OUT_DIR}/<label>_hhr.txt")
    print(f"")
    print(f"After all 4 are run, integrate with `python scripts/phase5/")
    print(f"integrate_hhpred_hits.py` (template; writes")
    print(f"hits_summary.tsv with HHpred prob >= 80%).")


if __name__ == "__main__":
    main()
