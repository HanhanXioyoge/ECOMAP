import urllib.request
import pandas as pd

PATHWAY_RULES = {
    "Glycolysis / Gluconeogenesis": {"00010"},
    "TCA Cycle & Glyoxylate": {"00020", "00630"},
    "Pentose Phosphate Pathway": {"00030"},
    "Oxidative Phosphorylation": {"00190"},
    "Amino Acid Biosynthesis": {
        "00220", "00250", "00260", "00270", "00280", "00290", "00300",
        "00310", "00330", "00340", "00350", "00360", "00380", "00400", "01230"
    },
    "Nucleotide & Purine/Pyrimidine": {"00230", "00240", "01232"},
    "Lipid & Cofactor Metabolism": {
        "00061", "00062", "00071", "00100", "00120", "00130", "00140",
        "00561", "00562", "00564", "00565", "00590", "00591", "00592", "00600",
        "00730", "00740", "00750", "00760", "00770", "00780", "00785", "00790", "00860"
    },
    "Substrate Transport & Boundary": {"02010", "02060"}
}

def fetch_lines(url):
    with urllib.request.urlopen(url, timeout=30) as resp:
        return resp.read().decode("utf-8").strip().splitlines()

def build_kegg_map(org_code, out_tsv):
    # 1. UniProt -> KEGG gene
    uni2kegg = {}
    for line in fetch_lines(f"https://rest.kegg.jp/conv/{org_code}/uniprot"):
        up, kg = line.split("\t")
        up_id = up.replace("up:", "").strip()
        uni2kegg.setdefault(kg.strip(), set()).add(up_id)

    # 2. KEGG gene -> KEGG pathway
    rows = set()
    for line in fetch_lines(f"https://rest.kegg.jp/link/pathway/{org_code}"):
        kg, pw = line.split("\t")
        pw_num = pw.replace(f"path:{org_code}", "").strip()
        if kg in uni2kegg:
            for pname, num_set in PATHWAY_RULES.items():
                if pw_num in num_set:
                    for up_id in uni2kegg[kg]:
                        rows.add((up_id, pname))

    df = pd.DataFrame(sorted(rows), columns=["UniProt", "Pathway"])
    df.to_csv(out_tsv, sep="\t", index=False)
    print(f"Saved {out_tsv} with {df['UniProt'].nunique()} proteins. Counts by pathway:")
    print(df["Pathway"].value_counts(), "\n")

build_kegg_map("eco", "eciML1515_8pathways.tsv")
build_kegg_map("sce", "ecYeast_8pathways.tsv")