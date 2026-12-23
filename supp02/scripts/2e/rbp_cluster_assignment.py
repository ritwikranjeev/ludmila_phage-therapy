#!/usr/bin/env python3
"""Place the OCPT-Ludmila receptor-binding protein in the Staphylococcus phage
RBP clustering of Krusche et al. 2025 (Cell Rep 44:115369).

Writes one table into data/2e/:

  rbp_cluster_assignment.tsv   the cluster call, with the identities behind it

This script is NOT needed to draw Supp. Figure 2e. It produces the number
quoted in the text, and it is the only part of the 2e analysis that reaches
outside this repository for data.

WHY THIS EXISTS

scripts/2e/rbp_orthology.py identifies LUD_17 as the tail fibre by orthology to
phiP68 gp17 and measures how far it has diverged. Neither step says what the
protein binds. phiP68 is the structural anchor, not a functional one, and its
own receptor requirement is narrow: it binds only TarS-mediated
beta-1,4-GlcNAc and is blocked by TarM-mediated alpha-GlcNAc.

Krusche et al. expressed representative RBPs and measured binding by flow
cytometry against S. aureus with defined wall teichoic acid genotypes
(delta-tagO, wild type, delta-tarM, delta-tarS, delta-tarM/S) and against
S. epidermidis 1457. Their clustering therefore carries measured receptor
preference rather than predicted preference, and assigning LUD_17 to a cluster
is how that measurement is reached. The clusters that matter here differ: the
phiP68 cluster is TarS-dependent, the phiCSA13 cluster is not.

WHAT THIS DOES

The same procedure as the authors' notebook, run locally rather than in Colab:
six-frame ORF calling over the Ludmila genome at a 100 aa floor, a protein
BLAST database of those ORFs, blastp of every reference RBP against it, and the
authors' own thresholds of >80% identity over >=80% of the reference length.
The highest-identity surviving hit is the call.

WHAT THIS DOES NOT DO

It transfers a measurement made on another phage's protein. The assayed member
of the cluster is phiCSA13_orf2; LUD_17 is not identical to it, and the binding
values themselves are not reproduced here. Cite them from the paper.

It also inherits a quirk of the reference set: those ORFs are called from
nucleotide genomes and start at the first Met after a stop, so several are
truncated at the N-terminus relative to the annotated protein. Coverage in the
output is coverage of the reference, not of LUD_17.

Requires blastp and makeblastdb on PATH, and a checkout of the reference files:

  git clone https://github.com/JKrusche1/PhARIS

Usage:
  python3 scripts/2e/rbp_cluster_assignment.py --pharis ../PhARIS
  python3 scripts/2e/rbp_cluster_assignment.py --pharis ../PhARIS --check
"""

from __future__ import annotations
import argparse, csv, json, re, shutil, subprocess, sys, tempfile
from pathlib import Path

try:
    from Bio import SeqIO
except ImportError:
    sys.exit("This script needs Biopython (pip install biopython).")

# Authors' thresholds, from the PhARIS notebook. Both must be met.
MIN_IDENTITY = 80.0
MIN_COVERAGE = 0.80
MIN_ORF_AA = 100

# Values measured when this script was written; --check re-asserts them so a
# dependency or reference-set change that shifts the call is caught loudly.
EXPECTED = {"cluster": "phiCSA13", "nearest": "phiS24-1_orf14",
            "identity_pct": 98.8}


def call_orfs(seq, min_aa):
    """Six-frame ORFs, first Met after each stop. Matches the PhARIS notebook."""
    out, n = [], 0
    for s in (seq, seq.reverse_complement()):
        for frame in range(3):
            end = len(s) - ((len(s) - frame) % 3)
            for pro in str(s[frame:end].translate(11)).split("*"):
                i = pro.find("M")
                if i < 0:
                    continue
                aa = pro[i:]
                if len(aa) >= min_aa:
                    n += 1
                    out.append((f"orf{n}", aa))
    return out


def blast_references(ref_dir, db, tmp):
    """blastp every reference RBP file against the ORF database."""
    hits = []
    for fasta in sorted(Path(ref_dir).glob("*.fasta")):
        out = tmp / f"{fasta.stem}.tsv"
        subprocess.run(["blastp", "-query", str(fasta), "-db", str(db),
                        "-outfmt", "6", "-out", str(out)], check=True)
        if not out.exists() or out.stat().st_size == 0:
            continue
        lengths = {r.id.split()[0]: len(r.seq)
                   for r in SeqIO.parse(str(fasta), "fasta")}
        with out.open() as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                query, subject, ident, alen = f[0], f[1], float(f[2]), int(f[3])
                cov = alen / lengths[query]
                if ident > MIN_IDENTITY and cov >= MIN_COVERAGE:
                    hits.append({"file": fasta.stem, "reference_rbp": query,
                                 "orf": subject, "identity_pct": ident,
                                 "coverage_pct": round(100 * min(cov, 1.0), 1)})
    return hits


def main():
    here = Path(__file__).resolve().parent
    root = here.parents[2]
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genome", type=Path,
                    default=root / "fig02/data/2c/Ludmila.fasta")
    ap.add_argument("--gbk", type=Path,
                    default=root / "fig02/data/2c/pharokka.gbk")
    ap.add_argument("--pharis", type=Path, default=root.parent / "PhARIS",
                    help="checkout of github.com/JKrusche1/PhARIS")
    ap.add_argument("--work", type=Path, default=here.parents[1] / "data" / "2e")
    ap.add_argument("--min-orf", type=int, default=MIN_ORF_AA)
    ap.add_argument("--check", action="store_true",
                    help="assert the cluster call recorded in EXPECTED")
    args = ap.parse_args()

    for tool in ("blastp", "makeblastdb"):
        if shutil.which(tool) is None:
            sys.exit(f"{tool} not found on PATH. Install NCBI BLAST+.")
    for p in (args.genome, args.gbk):
        if not p.exists():
            sys.exit(f"Missing input: {p}")
    ref_dir = args.pharis / "files" / "RBPs_main"
    rev_dir = args.pharis / "files" / "RBPs_rev"
    meta = args.pharis / "files" / "RBP.json"
    if not ref_dir.is_dir() or not meta.exists():
        sys.exit(f"PhARIS reference files not found under {args.pharis}\n"
                 "  git clone https://github.com/JKrusche1/PhARIS")
    args.work.mkdir(parents=True, exist_ok=True)

    genome = next(SeqIO.parse(str(args.genome), "fasta"))
    orfs = call_orfs(genome.seq, args.min_orf)
    print(f"OCPT-Ludmila: {len(orfs)} ORFs >= {args.min_orf} aa", file=sys.stderr)

    clusters = json.loads(meta.read_text())["clusterlist_main"]

    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        qdb = tmp / "orfs.fasta"
        with qdb.open("w") as fh:
            for name, aa in orfs:
                fh.write(f">{name}\n{aa}\n")
        db = tmp / "orf_db"
        subprocess.run(["makeblastdb", "-in", str(qdb), "-dbtype", "prot",
                        "-out", str(db)], check=True, capture_output=True)
        hits = blast_references(ref_dir, db, tmp)
        rev_hits = blast_references(rev_dir, db, tmp) if rev_dir.is_dir() else []

    if not hits:
        sys.exit("No primary S. aureus binding RBP detected above the "
                 "PhARIS thresholds.")
    hits.sort(key=lambda h: h["identity_pct"], reverse=True)
    top = hits[0]

    cluster = next((name for name, members in clusters.items()
                    for m in members if top["reference_rbp"] in m), "")
    if not cluster:
        print(f"  NOTE: {top['reference_rbp']} is in no cluster list; the "
              "reference set has changed", file=sys.stderr)

    # Map the winning ORF back to the Pharokka CDS, so the call is reported
    # against the locus the rest of the analysis uses rather than an ORF number.
    aa = dict(orfs)[top["orf"]]
    cds = ""
    for rec in SeqIO.parse(str(args.gbk), "genbank"):
        feats = [f for f in rec.features if f.type == "CDS"
                 and f.qualifiers.get("translation")]
        feats.sort(key=lambda f: int(f.location.start))
        for i, f in enumerate(feats, 1):
            if f.qualifiers["translation"][0] == aa:
                cds = f"LUD_{i:02d}"
    if not cds:
        print("  NOTE: the matched ORF is not identical to any Pharokka CDS",
              file=sys.stderr)

    # Identity to the member of the cluster that was actually assayed, which is
    # the protein the binding data belong to.
    assayed = next((h for h in hits
                    if h["file"] == cluster and h["reference_rbp"].startswith(cluster)),
                   None)

    row = {"cds": cds, "orf": top["orf"], "protein_length_aa": len(aa),
           "cluster": cluster, "nearest_rbp": top["reference_rbp"],
           "identity_pct": round(top["identity_pct"], 1),
           "coverage_pct": top["coverage_pct"],
           "assayed_rbp": assayed["reference_rbp"] if assayed else "",
           "identity_to_assayed_pct": round(assayed["identity_pct"], 1) if assayed else "",
           "secondary_rbp_detected": "yes" if rev_hits else "no"}

    out = args.work / "rbp_cluster_assignment.tsv"
    with out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, delimiter="\t", fieldnames=list(row))
        w.writeheader()
        w.writerow(row)
    print(f"wrote {out}", file=sys.stderr)

    print(f"\n  {cds or top['orf']} ({len(aa)} aa)", file=sys.stderr)
    print(f"  cluster            {cluster}", file=sys.stderr)
    print(f"  nearest RBP        {top['reference_rbp']}  "
          f"{top['identity_pct']:.1f}% over {top['coverage_pct']:.0f}% of it",
          file=sys.stderr)
    if assayed:
        print(f"  assayed member     {assayed['reference_rbp']}  "
              f"{assayed['identity_pct']:.1f}%", file=sys.stderr)
    print(f"  secondary RBP      {row['secondary_rbp_detected']}", file=sys.stderr)

    if args.check:
        bad = []
        if cluster != EXPECTED["cluster"]:
            bad.append(f"cluster: expected {EXPECTED['cluster']}, got {cluster}")
        if top["reference_rbp"] != EXPECTED["nearest"]:
            bad.append(f"nearest RBP: expected {EXPECTED['nearest']}, "
                       f"got {top['reference_rbp']}")
        if abs(top["identity_pct"] - EXPECTED["identity_pct"]) > 0.5:
            bad.append(f"identity: expected {EXPECTED['identity_pct']}%, "
                       f"got {top['identity_pct']:.1f}%")
        if bad:
            sys.exit("CHECK FAILED\n  " + "\n  ".join(bad))
        print("\ncheck OK", file=sys.stderr)


if __name__ == "__main__":
    main()
