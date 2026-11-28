"""Generate the certificate tables of the manuscript (Appendix C) from the JSON data.

Usage: python3 tools/make_tables.py  (writes manuscript/certificate_tables.tex)
"""

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CERT = json.loads((ROOT / "verification" / "data" / "certificate.json").read_text())
SECTION = {-551: "C.5", -759: "C.6", -899: "C.7", -935: "C.8"}


def num(x):
    return f"{x}" if x >= 0 else f"-{-x}"


def tok(t):
    if t is None:
        return "--"
    r, s = t
    return f"{r}" if s == 0 else f"{r}^{{{s}}}"


def tuple_tex(cs):
    return "(" + ",\\allowbreak\\ ".join(num(c) for c in cs) + ")"


def main():
    out = []
    for D in (-551, -759, -899, -935):
        C = CERT[str(D)]
        h = C["h"]
        out.append(f"\\subsection{{Tables for $D={D}$ ($h={h}$)}}\\label{{app:tables{-D}}}")
        out.append("\\subsubsection*{Reduced forms and split prime representatives}")
        out.append("\\begin{center}\\small\\begin{tabular}{rrrrcc}\\toprule")
        out.append("$i$ & $a_i$ & $b_i$ & $c_i$ & $(p,b)$ & $(p',b')$\\\\\\midrule")
        for f in C["forms"]:
            a, b, c = f["form"]
            reps = f["reps"]
            r1 = f"$({reps[0][0]},{reps[0][1]})$" if reps else "--"
            r2 = f"$({reps[1][0]},{reps[1][1]})$" if reps else "--"
            out.append(f"{f['i']} & {a} & {num(b)} & {c} & {r1} & {r2}\\\\")
        out.append("\\bottomrule\\end{tabular}\\end{center}")
        out.append("\\subsubsection*{Pair-to-catalog map}")
        if D % 3 == 0:
            out.append("Each entry is a triple of tokens for the twists $e=0,1,2$; a dash marks a pair "
                       "with $\\chi(i)=\\chi(j)=-1$, which is not admissible.")
        out.append("\\begin{small}\\raggedright\\begin{description}[leftmargin=2.2em,labelwidth=1.8em,itemsep=2pt]")
        for i in range(1, h):
            row = C["map"][str(i)]
            if D % 3 == 0:
                items = ["--" if t is None else "(" + ", ".join(f"${tok(x)}$" for x in t) + ")" for t in row]
            else:
                items = [f"${tok(t)}$" for t in row]
            out.append(f"\\item[{i}] " + "; ".join(items))
        out.append("\\end{description}\\par\\end{small}")
        out.append("\\subsubsection*{Polynomial catalog and witnesses}")
        out.append("\\begin{footnotesize}\\raggedright\\begin{description}[leftmargin=2.6em,labelwidth=2.2em,itemsep=3pt]")
        for r, e in C["catalog"].items():
            if "excluded_degree" in e:
                w = f"$s={e['s']}$; excluded (degree {e['excluded_degree']})"
            else:
                g = ", ".join(str(x) for x in e["g"])
                w = f"$s={e['s']}$, $\\ell={e['ell']}$, $g=({g})$"
            out.append(f"\\item[{r}] ${tuple_tex(e['coeffs'])}$\\\\ {w}")
        out.append("\\end{description}\\par\\end{footnotesize}")
        out.append("\\clearpage")
    (ROOT / "manuscript" / "certificate_tables.tex").write_text("\n".join(out) + "\n")
    print("wrote manuscript/certificate_tables.tex")


if __name__ == "__main__":
    main()
