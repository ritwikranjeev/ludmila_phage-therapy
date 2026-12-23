#!/usr/bin/env python3
"""Identify the OCPT-Ludmila receptor-binding protein by orthology to
structurally characterised Rosenblumvirus virion proteins.

Writes two tables into data/2e/ for scripts/2e/rbp_divergence.R:

  rbp_orthology.tsv   per-CDS amino-acid identity against each reference phage
  rbp_windows.tsv     windowed identity along the two fibre proteins, against
                      phiP68 and against S24-1

WHY THIS EXISTS

Pharokka annotates the OCPT-Ludmila CDS at 11857-13785 as "minor tail protein".
It is the orthologue of phiP68 gp17, the tail fibre that carries the
receptor-binding domain (Hrebik et al. 2019, Sci Adv 5:eaaw7414; PDB 6IAC,
"Portal and tail of native bacteriophage P68", 647 aa). That assignment rests
on three lines of evidence, all reproduced by this script:

  1. length    642 aa against a 647 aa phiP68 orthologue
  2. synteny   same position in an otherwise colinear genome
  3. domains   divergence from phiP68 is confined to the C-terminal region,
               residues 241 on, over a conserved stem

Point 3 is what makes this more than a length coincidence, and it is what the
figure panel shows.

WHY THE PANEL CARRIES TWO REFERENCES

phiP68 is the structurally characterised member of the genus, which is why the
orthology call is anchored to it. It is not Ludmila's nearest neighbour. LUD_17
is 68.1% identical to the phiP68 tail fibre and 98.6% identical to the S24-1
orthologue, so "divergent from phiP68" and "divergent from its closest
relatives" are different statements, and only the first is measured by a phiP68
track. Both references are therefore written out and drawn: phiP68 locates the
domain boundary, S24-1 shows how much of that boundary is specific to Ludmila.
Almost none of it is. The C-terminal region is conserved against S24-1, which
constrains what the panel may claim without weakening the RBP assignment.

The CDS at 9579-11024 (LUD_15) is reported alongside it as the other markedly
divergent protein of substantial size: 481 aa at 83.2% identity to a phiP68
protein of the same length. It is NOT the P68 head fibre, which PDB 6IAW models
at 67 residues, and no receptor-binding domain is assigned to it. Pharokka
calls it a tail protein and no functional claim is made beyond that.

WHAT IT DOES NOT DO

This is orthology plus domain architecture, not a binding assay. The output
supports "putative receptor-binding protein (phiP68 gp17 homologue)" and no
stronger claim. References are ORF-called from nucleotide genomes rather than
taken from curated RefSeq protein sets, and identities come from Biopython
pairwise alignment rather than BLAST, so the values are reproducible here but
are not BLAST bitscores or E-values. For publication numbers, re-run the
identities with blastp against the RefSeq protein sets.

Inputs (both already committed in the repository):
  ../fig02/data/2c/pharokka.gbk          OCPT-Ludmila annotation, 22 CDS
  ../supp02/data/2d/viridic_input_new.fasta   the VIRIDIC input set

Usage:
  python3 scripts/2e/rbp_orthology.py
  python3 scripts/2e/rbp_orthology.py --window 40 --check
"""

from __future__ import annotations
import argparse, csv, os, re, sys
from pathlib import Path

try:
    from Bio import SeqIO, Align
except ImportError:
    sys.exit("This script needs Biopython (pip install biopython).")

# Reference genomes, by accession in viridic_input_new.fasta. Order is the
# column order in the output table: the two structurally characterised phages
# first, then Ludmila's closest relatives, then the rest of the genus.
REFERENCES = [
    ("NC_004679.1", "phiP68"),
    ("NC_004678.1", "phi44AHJD"),
    ("NC_016565.1", "S24-1"),
    ("NC_048107.1", "Pabna"),
    ("NC_055814.1", "Portland"),
    ("NC_023550.1", "GRCS"),
    ("NC_009875.1", "SAP-2"),
    ("NC_047813.1", "Andhra"),
]
PRIMARY = "phiP68"

# References the windowed track is written for. phiP68 carries the structure
# and the domain boundary; S24-1 is the nearest relative and is what decides
# whether that boundary is Ludmila-specific. Any name in REFERENCES may be
# added here; the figure draws one trace per entry.
TRACKS = ("phiP68", "S24-1")

# Published phiP68 virion protein lengths, used only as a sanity check on the
# orthology calls. Hrebik et al. 2019 Sci Adv 5:eaaw7414; PDB 6IAC (tail, 647
# aa) and 6IAW (head fibre, 67 aa). LUD_15's 481 aa orthologue matches neither,
# which is why no functional assignment is made for it: the check at the end of
# main() is expected to print NO PUBLISHED MATCH for that protein.
P68_EXPECT = {"tail fibre gp17 (RBP)": 647, "head fibre": 67}

# The two Ludmila CDS the figure panel draws, keyed by start coordinate so the
# script does not depend on Pharokka's product strings.
FIBRES = {11857: ("LUD_17", "putative RBP (phiP68 gp17 homologue)"),
          9579:  ("LUD_15", "tail protein (phiP68 homologue)")}

# Values measured when this script was written; --check re-asserts them so a
# dependency or input change that shifts the result is caught loudly.
EXPECTED = {("LUD_17", "phiP68"): 68.1, ("LUD_15", "phiP68"): 83.2,
            ("LUD_17", "S24-1"): 98.6, ("LUD_14", "phiP68"): 98.6,
            ("LUD_15", "S24-1"): 93.8}


def read_ludmila(gbk: Path):
    """CDS from the Pharokka GenBank, sorted by start, numbered LUD_01.."""
    out = []
    for rec in SeqIO.parse(str(gbk), "genbank"):
        for f in rec.features:
            if f.type != "CDS":
                continue
            aa = f.qualifiers.get("translation", [None])[0]
            if not aa:
                continue
            out.append({"start": int(f.location.start) + 1,
                        "end": int(f.location.end),
                        "strand": "+" if f.location.strand == 1 else "-",
                        "product": f.qualifiers.get("product", ["?"])[0],
                        "aa": aa})
    out.sort(key=lambda d: d["start"])
    for i, d in enumerate(out, 1):
        d["cds"] = f"LUD_{i:02d}"
        d["length"] = len(d["aa"])
    return out


def call_orfs(seq, min_aa=50):
    """Longest ORF per stop codon, both strands, three frames."""
    best = {}
    for strand, s in ((1, seq), (-1, seq.reverse_complement())):
        for frame in range(3):
            end = len(s) - ((len(s) - frame) % 3)
            prot = str(s[frame:end].translate())
            for m in re.finditer(r"M[^*]{%d,}" % (min_aa - 1), prot):
                key = (strand, frame, m.end())
                aa = m.group(0)
                if key not in best or len(aa) > len(best[key]):
                    best[key] = aa
    return list(best.values())


def make_aligner(mode):
    al = Align.PairwiseAligner(scoring="blastp")
    al.mode = mode
    return al


def best_hit(query, orfs, aligner, lo=0.5, hi=2.0):
    """Highest-scoring ORF within a length band of the query."""
    top, hit = None, None
    for o in orfs:
        if not (lo < len(o) / len(query) < hi):
            continue
        sc = aligner.score(query, o)
        if top is None or sc > top:
            top, hit = sc, o
    return hit


def pct_identity(a, b, aligner):
    """Identity over the alignment, and the alignment itself."""
    aln = aligner.align(a, b)[0]
    s1, s2 = str(aln[0]), str(aln[1])
    pairs = [(x, y) for x, y in zip(s1, s2) if not (x == "-" and y == "-")]
    ident = sum(1 for x, y in pairs if x == y and x != "-")
    return (100.0 * ident / len(pairs) if pairs else 0.0), s1, s2


def windows(s1, s2, win):
    """Identity in consecutive windows of `win` query residues."""
    rows, qpos = [], 0
    for i in range(0, len(s1), win):
        wa, wb = s1[i:i + win], s2[i:i + win]
        pairs = [(x, y) for x, y in zip(wa, wb) if x != "-"]
        if not pairs:
            continue
        start = qpos + 1
        qpos += len(pairs)
        rows.append((start, qpos,
                     100.0 * sum(1 for x, y in pairs if x == y) / len(pairs)))
    return rows


def main():
    here = Path(__file__).resolve().parent
    root = here.parents[2]
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gbk", type=Path,
                    default=root / "fig02/data/2c/pharokka.gbk")
    ap.add_argument("--refs", type=Path,
                    default=root / "supp02/data/2d/viridic_input_new.fasta")
    ap.add_argument("--work", type=Path, default=here.parents[1] / "data" / "2e")
    ap.add_argument("--window", type=int, default=40,
                    help="window size in query residues (default 40)")
    ap.add_argument("--min-orf", type=int, default=50)
    ap.add_argument("--check", action="store_true",
                    help="assert the identities recorded in EXPECTED")
    # accepted and ignored, so run.sh can pass its common flags
    ap.add_argument("--host-range", default=None, help=argparse.SUPPRESS)
    args = ap.parse_args()

    for p in (args.gbk, args.refs):
        if not p.exists():
            sys.exit(f"Missing input: {p}")
    args.work.mkdir(parents=True, exist_ok=True)

    lud = read_ludmila(args.gbk)
    print(f"OCPT-Ludmila: {len(lud)} CDS with translations", file=sys.stderr)

    pool = {r.id: r.seq for r in SeqIO.parse(str(args.refs), "fasta")}
    missing = [a for a, _ in REFERENCES if a not in pool]
    if missing:
        sys.exit("Accessions absent from %s: %s" % (args.refs, ", ".join(missing)))

    local, glob = make_aligner("local"), make_aligner("global")
    orfs = {}
    for acc, name in REFERENCES:
        orfs[name] = call_orfs(pool[acc], args.min_orf)
        print(f"  {name:<10} {len(orfs[name]):>3} ORFs >= {args.min_orf} aa",
              file=sys.stderr)

    # ---- table 1: identity of every CDS against every reference ----------
    rows, track_hit = [], {}
    for d in lud:
        for _, name in REFERENCES:
            hit = best_hit(d["aa"], orfs[name], local)
            if hit is None:
                rows.append({"cds": d["cds"], "start": d["start"], "end": d["end"],
                             "strand": d["strand"], "length_aa": d["length"],
                             "product": d["product"], "reference": name,
                             "ref_length_aa": "", "identity_pct": "",
                             "aligned_aa": ""})
                continue
            ident, s1, s2 = pct_identity(d["aa"], hit, glob)
            rows.append({"cds": d["cds"], "start": d["start"], "end": d["end"],
                         "strand": d["strand"], "length_aa": d["length"],
                         "product": d["product"], "reference": name,
                         "ref_length_aa": len(hit),
                         "identity_pct": round(ident, 1),
                         "aligned_aa": sum(1 for x in s1 if x != "-")})
            if name in TRACKS:
                track_hit[(d["cds"], name)] = (hit, s1, s2, ident)

    t1 = args.work / "rbp_orthology.tsv"
    with t1.open("w", newline="") as fh:
        w = csv.DictWriter(fh, delimiter="\t", fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {t1} ({len(rows)} rows)", file=sys.stderr)

    # ---- table 2: windowed identity along the two fibres -----------------
    wrows = []
    for d in lud:
        if d["start"] not in FIBRES:
            continue
        tag, label = FIBRES[d["start"]]
        if d["cds"] != tag:
            print(f"  NOTE: CDS at {d['start']} is {d['cds']}, expected {tag}; "
                  "CDS numbering has shifted", file=sys.stderr)
        for name in TRACKS:
            if (d["cds"], name) not in track_hit:
                sys.exit(f"No {name} orthologue for {d['cds']}")
            hit, s1, s2, ident = track_hit[(d["cds"], name)]
            for start, end, pct in windows(s1, s2, args.window):
                wrows.append({"cds": d["cds"], "label": label,
                              "protein_length_aa": d["length"],
                              "ref_length_aa": len(hit), "reference": name,
                              "window_start": start, "window_end": end,
                              "identity_pct": round(pct, 1)})

    t2 = args.work / "rbp_windows.tsv"
    with t2.open("w", newline="") as fh:
        w = csv.DictWriter(fh, delimiter="\t", fieldnames=list(wrows[0]))
        w.writeheader()
        w.writerows(wrows)
    print(f"wrote {t2} ({len(wrows)} rows)", file=sys.stderr)

    # ---- orthology sanity check against published lengths ----------------
    print("\nphiP68 orthologue lengths for the two fibres:", file=sys.stderr)
    for d in lud:
        if d["start"] in FIBRES and (d["cds"], PRIMARY) in track_hit:
            hit, _, _, ident = track_hit[(d["cds"], PRIMARY)]
            near = [k for k, v in P68_EXPECT.items() if abs(len(hit) - v) <= 10]
            print(f"  {d['cds']}  {d['length']:>4} aa vs {len(hit):>4} aa "
                  f"({ident:.1f}%)  {near[0] if near else 'NO PUBLISHED MATCH'}",
                  file=sys.stderr)

    if args.check:
        bad = []
        idx = {(r["cds"], r["reference"]): r["identity_pct"] for r in rows}
        for key, want in EXPECTED.items():
            got = idx.get(key)
            if got == "" or got is None or abs(float(got) - want) > 0.5:
                bad.append(f"{key[0]} vs {key[1]}: expected {want}%, got {got}%")
        if bad:
            sys.exit("CHECK FAILED\n  " + "\n  ".join(bad))
        print(f"\ncheck OK ({len(EXPECTED)} identities match)", file=sys.stderr)


if __name__ == "__main__":
    main()
