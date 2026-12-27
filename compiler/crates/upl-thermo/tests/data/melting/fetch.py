"""Recreate optional measured data outside the checkout. See thermo.md section 14."""

import hashlib
import json
import os
import re
import subprocess
from html.parser import HTMLParser
from pathlib import Path
from urllib.request import urlopen


def pdf_lines(path):
    return subprocess.check_output(
        ["pdftotext", "-layout", "-enc", "UTF-8", str(path), "-"], encoding="utf-8"
    ).splitlines()


def sodium(path):
    for line in pdf_lines(path):
        if re.match(r"^\s*[ACGT]{8,}\s", line):
            seq, ct, tm, _, low, _ = line.split()
            yield "DSC", seq, ct, 1000, 0, 0, tm, "NA"
            yield "DSC", seq, 180, 69, 0, 0, low, "NA"


def magnesium(path):
    lines = pdf_lines(path)
    split = next(i for i, line in enumerate(lines) if line.startswith("Table S2."))
    for line in lines[:split]:
        if re.match(r"^\s*[ACGT]{8,}\s", line):
            seq, *temps = line.split()
            for mg, tm in zip((0, 0.5, 1.5, 3, 10, 20, 50, 125), temps):
                mono = 1000 if mg == 0 else (1 if mg < 50 else 5)
                yield "UV", seq, 2, mono, mg, 0, tm.rstrip("e"), "NA"

    # S2 prints the first numeric row before some wrapped sequences finish.
    # Its 40/60-mers wrap after 28 or 29 characters. Other lengths fit one line.
    seqs = []
    observations = []
    for line in lines[split:]:
        if re.match(r"^a\s+b\s+c\b", line):
            break
        fields = line.split()
        if fields and re.fullmatch("[ACGT]+", fields[0]):
            if seqs and len(seqs[-1]) in (28, 29, 57, 58):
                seqs[-1] += fields[0]
            else:
                seqs.append(fields[0])
        if len(fields) >= 9 and re.fullmatch(r"\d+\.\d+[a-l]?", fields[-9]):
            observations.append((len(seqs) - 1, fields[-9:]))
    for index, (ct, length, _, _, _, mono, mg, tm, _) in observations:
        seq = seqs[index]
        if len(seq) != int(length):
            raise ValueError(f"S2 sequence length mismatch at row group {index + 1}")
        yield "MIX", seq, ct.rstrip("abcdefghijkl"), round(float(mono) * 1000), mg, 0, tm, "NA"


class TableText(HTMLParser):
    def __init__(self):
        super().__init__()
        self.parts = []

    def handle_data(self, data):
        self.parts.extend(data.split())


def formamide(path):
    parser = TableText()
    parser.feed(path.read_text(encoding="utf-8"))
    text = " ".join(parser.parts)
    for pair, strand in [("DNA:DNA", 1), ("DNA:RNA", 2), ("RNA:DNA", 1)]:
        seq = re.search(rf"strand-{strand}: 5′-([ACTG ]+)-3′", text)[1].replace(" ", "")
        temps = re.search(rf"{pair} (\d+) (\d+) (\d+)", text).groups()
        panel = "FA-D" if pair == "DNA:DNA" else "FA-H"
        if panel == "FA-H":
            seq = seq.replace("T", "U")
        for pct, tm in zip((0, 25, 50), temps):
            yield panel, seq, 3, 100, 0, pct, tm, "NA"


def sen_nielsen(path):
    lines = pdf_lines(path)
    seq = next(line.split("-")[1].replace(" ", "") for line in lines
               if line.lstrip().startswith("DNA3 "))
    start = next(i for i, line in enumerate(lines) if "Table S5 Thermal" in line)
    for line in lines[start:]:
        fields = line.replace("−", "-").split()
        if fields and fields[0] == "100":
            break  # extrapolation
        if len(fields) == 9 and fields[0].isdigit():
            tm = fields[2].split("±")[0]
            dg = fields[4].split("±")[0] if fields[4] != "c" else "NA"
            yield "FA-S", seq, 5, 100, 0, fields[0], tm, dg


def lna(path):
    # Owczarzy 2011 supplement. S2: 53 duplexes, 1 M Na+, 4 uM total strands. S4: 11
    # duplexes from earlier papers, Ct and Na+ per row. '+' precedes an LNA nucleotide.
    # The complement is all DNA. tm_pred_C is the prediction printed in the supplement.
    num = r"(-?\d+\.\d+)"
    s2 = re.compile(r"\s*(VAL-\d\d)\s+([ACGT+]+)\s+\d+%" + rf"\s+{num}" * 5 + r"\s*$")
    s4 = re.compile(r"\s*\((S\d)\)\s+([ACGT+]+)\s+(\d+)" + rf"\s+{num}" * 4 + r"\s*$")
    rows = []
    for line in pdf_lines(path):
        line = line.replace("\u2212", "-")
        if m := s2.match(line):
            name, seq, tm, pred = m.group(1, 2, 3, 4)
            rows.append(("LNA-S2", name, seq, 4, 1000, tm, pred))
        elif m := s4.match(line):
            ref, seq, ct, na, tm, pred = m.group(1, 2, 3, 4, 5, 6)
            index = sum(r[0] == "LNA-S4" for r in rows) + 1
            rows.append(("LNA-S4", f"{ref}-{index:02}", seq, ct, round(float(na) * 1000), tm, pred))
    if [sum(r[0] == p for r in rows) for p in ("LNA-S2", "LNA-S4")] != [53, 11]:
        raise ValueError("expected 53 rows of Table S2 and 11 of Table S4")
    return rows


def verify(path, data, expected):
    digest = hashlib.sha256(data).hexdigest()
    if digest != expected:
        raise ValueError(f"{path.name}: expected SHA-256 {expected}, got {digest}")


def extract(cache, name, source):
    readers = {"bi034621r": sodium, "bi702363u": magnesium, "formamide": formamide,
               "gkm210": sen_nielsen, "bi200904e": lna}
    raw = cache / (name + (".html" if name == "formamide" else ".pdf"))
    if raw.exists():
        verify(raw, raw.read_bytes(), source["sha256"])
    else:
        with urlopen(source["url"], timeout=60) as response:
            data = response.read()
        verify(raw, data, source["sha256"])
        raw.write_bytes(data)

    comments = [source["source_and_licence"], *source["method"], source["url"],
                "SHA-256 " + source["sha256"]]
    lines = ["# " + line for line in comments]
    lines.append(source.get(
        "columns", "panel\ttop_5to3\tct_uM\tmono_mM\tmg_mM\tfa_pct\ttm_C\tdg37_kcal_mol"))
    lines.extend("\t".join(map(str, row)) for row in readers[name](raw))
    output = cache / (name + ".tsv")
    data = ("\n".join(lines) + "\n").encode("utf-8")
    verify(output, data, source["tsv_sha256"])
    output.write_bytes(data)
    print(f"Verified {output.name}")


def main():
    cache = Path(os.environ.get("UPL_MELTING_CACHE", Path.home() / ".cache/uprobe/melting")).resolve()
    if any((p / ".git").exists() for p in (cache, *cache.parents)):
        raise SystemExit("Set UPL_MELTING_CACHE to a directory outside Git.")
    cache.mkdir(parents=True, exist_ok=True)
    sources = json.loads(Path(__file__).with_name("sources.json").read_text(encoding="utf-8"))
    failures = []
    for name, source in sources.items():
        try:
            extract(cache, name, source)
        except (OSError, ValueError, subprocess.CalledProcessError) as exc:
            failures.append(f"{name}: {exc}")
    if failures:
        raise SystemExit("\n".join(failures))


if __name__ == "__main__":
    main()
