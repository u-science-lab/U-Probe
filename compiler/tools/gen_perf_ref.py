#!/usr/bin/env python
"""Large synthetic reference for performance runs of the off-target measurement (seeded).

Written under compiler/.perf/ (git-ignored), nothing of it is golden data:

    perf.fa, perf.gtf     ~30 Mb genome, ~20,000 genes, ~60,000 transcripts
    genomes.yaml          registry entry `perf` (absolute paths, `index_dir: .perf/index`)
    smfish20.yaml         uprobe/templates/smfish_stellaris.yaml with 20 targets
    smfish2.yaml          the same with 2 targets (one with many copies)

What makes the search heavy, as in a real transcriptome:

  * 20 target genes with long mRNAs (about 4 kb, 8 exons), so that 20 targets give about 80,000
    candidate windows, as 20 human genes do;
  * 6 of them are family parents (as GAPDH and ACTB): each has 20-60 processed pseudogenes
    (one exon, the spliced mRNA or a 5'-truncated part of it at 0.5-4 % divergence, biotype
    processed_pseudogene) and 3 protein-coding paralogs (3-10 % divergence, same exon structure);
  * repeats (25 families of 280 nt, 2-6 % divergence) in the 3' UTR of 15 % of the genes, three
    targets included;
  * one ubiquitous repeat (as Alu in human 3' UTRs: 280 nt, 2-12 % divergence) in the 3' UTR of
    40 % of the genes, six more targets included: each of its 20-mers has a site within 2
    substitutions in thousands of transcripts, which is where `bowtie -a` writes millions of lines;
  * alternative transcripts (internal exons skipped), 3 per gene on average.

    compiler/.ref-venv/bin/python compiler/tools/gen_perf_ref.py [--genes N] [--out DIR]

Then (TOOLS = the directory of bowtie, on PATH and in UPL_TOOLS_DIR):

    uprobe-upl reference build perf --genomes compiler/.perf/genomes.yaml --index bowtie -t 8
    uprobe-upl run -p compiler/.perf/smfish20.yaml -g compiler/.perf/genomes.yaml -o OUT -t 8 --timings
    uprobe run -p compiler/.perf/smfish20.yaml -g compiler/.perf/genomes.yaml -o OUT --threads 8
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))
from gen_ref_golden import gene_lines  # noqa: E402

SEED = 20261215
COMPILER = Path(__file__).resolve().parent.parent
TEMPLATE = COMPILER.parent / 'uprobe' / 'templates' / 'smfish_stellaris.yaml'
BASES = np.frombuffer(b'ACGT', dtype=np.uint8)
COMPLEMENT = bytes.maketrans(b'ACGT', b'TGCA')
CONTIGS = 10
TARGETS = 20
PARENTS = 6


def rc(seq):
    return seq.translate(COMPLEMENT)[::-1]


class Maker:
    def __init__(self, seed):
        self.rng = np.random.default_rng(seed)

    def seq(self, n):
        return BASES[self.rng.integers(0, 4, int(n))].tobytes()

    def mutate(self, seq, rate):
        """Substitutions at about `rate` of the positions."""
        arr = np.frombuffer(seq, dtype=np.uint8).copy()
        at = np.flatnonzero(self.rng.random(len(arr)) < rate * 4 / 3)
        arr[at] = BASES[self.rng.integers(0, 4, len(at))]
        return arr.tobytes()

    def between(self, low, high):
        return int(self.rng.integers(low, high + 1))


def build(genes_wanted, out):
    mk = Maker(SEED)
    repeats = [mk.seq(280) for _ in range(25)]
    # A gene: name, id, biotype, exons (transcript order), transcripts as tuples of exon indexes.
    genes = []

    def exons_of(count, low, high):
        return [mk.seq(mk.between(low, high)) for _ in range(count)]

    alu = mk.seq(280)

    def with_repeat(exons, ubiquitous=False):
        if ubiquitous:
            repeat = mk.mutate(alu, mk.rng.uniform(0.02, 0.12))
        else:
            repeat = mk.mutate(repeats[mk.between(0, len(repeats) - 1)], mk.rng.uniform(0.02, 0.06))
        at = 60 if len(exons[-1]) > 60 else len(exons[-1])
        exons[-1] = exons[-1][:at] + repeat + exons[-1][at:]

    def isoforms(count_exons, wanted):
        internal = list(range(1, count_exons - 1))
        found = [tuple(range(count_exons))]
        tries = 0
        while len(found) < wanted and tries < 20:
            tries += 1
            skip = set(mk.rng.choice(internal, size=mk.between(1, min(2, len(internal))), replace=False).tolist())
            form = tuple(i for i in range(count_exons) if i not in skip)
            if form not in found:
                found.append(form)
        return found

    def add(name, biotype, exons, wanted):
        number = len(genes) + 1
        forms = isoforms(len(exons), wanted) if len(exons) > 2 else [tuple(range(len(exons)))]
        genes.append({'name': name, 'id': f'ENSG{number:011d}.{1 + number % 9}', 'biotype': biotype,
                      'exons': exons, 'forms': forms, 'number': number})
        return genes[-1]

    # Targets: long mRNAs; the first PARENTS have families.
    targets = []
    for t in range(TARGETS):
        exons = exons_of(8, 420, 600)
        if t in (PARENTS, PARENTS + 1, PARENTS + 2):
            with_repeat(exons)
        if PARENTS + 3 <= t < PARENTS + 9:
            with_repeat(exons, ubiquitous=True)
        targets.append(add(f'TGT{t + 1:02d}', 'protein_coding', exons, 4))
    for t in range(PARENTS):
        parent = targets[t]
        mrna = b''.join(parent['exons'])
        for c in range(mk.between(20, 60)):
            start = mk.between(0, int(len(mrna) * 0.4)) if c % 3 else 0
            copy = mk.mutate(mrna[start:], mk.rng.uniform(0.005, 0.04))
            add(f'{parent["name"]}P{c + 1}', 'processed_pseudogene', [copy], 1)
        for c in range(3):
            rate = mk.rng.uniform(0.03, 0.10)
            add(f'{parent["name"]}L{c + 1}', 'protein_coding', [mk.mutate(e, rate) for e in parent['exons']], 3)
    while len(genes) < genes_wanted:
        exons = exons_of(mk.between(4, 7), 80, 220)
        if mk.rng.random() < 0.15:
            with_repeat(exons)
        if mk.rng.random() < 0.40:
            with_repeat(exons, ubiquitous=True)
        biotype = 'lncRNA' if mk.rng.random() < 0.15 else 'protein_coding'
        add(f'G{len(genes) + 1:05d}', biotype, exons, min(1 + int(mk.rng.geometric(0.4)), 6))

    order = mk.rng.permutation(len(genes))
    per_contig = -(-len(genes) // CONTIGS)
    lines, transcripts = [], 0
    with open(out / 'perf.fa', 'wb') as fasta:
        for c in range(CONTIGS):
            chrom = f'chr{c + 1}'
            pieces, at = [], 0
            for index in order[c * per_contig:(c + 1) * per_contig]:
                gene = genes[int(index)]
                spacer = mk.seq(mk.between(150, 450))
                pieces.append(spacer)
                at += len(spacer)
                # The locus on its own strand: exons joined by introns.
                locus, spans = [], []
                offset = 0
                for i, exon in enumerate(gene['exons']):
                    if i:
                        intron = mk.seq(mk.between(60, 150))
                        locus.append(intron)
                        offset += len(intron)
                    spans.append((offset, offset + len(exon)))
                    locus.append(exon)
                    offset += len(exon)
                locus = b''.join(locus)
                minus = bool(mk.rng.random() < 0.5)
                size = len(locus)
                if minus:
                    locus = rc(locus)
                    spans = [(size - b, size - a) for a, b in spans]
                # 1-based closed genome coordinates, per exon in transcript order.
                placed = [(at + a + 1, at + b) for a, b in spans]
                coding = gene['biotype'] == 'protein_coding'
                if coding and not minus:
                    cds = (placed[0][0] + 30, placed[-1][0] + 20)
                elif coding:
                    cds = (placed[-1][1] - 20, placed[0][1] - 30)
                else:
                    cds = None
                models = []
                for n, form in enumerate(gene['forms']):
                    tags = (['Ensembl_canonical'] + (['MANE_Select'] if coding else [])) if n == 0 else []
                    exons = sorted(placed[i] for i in form)
                    models.append((f'ENST{gene["number"]:08d}{n + 1:03d}.1', tags, exons, cds))
                    transcripts += 1
                lines.extend(gene_lines(chrom, '-' if minus else '+', gene['name'], gene['id'], gene['biotype'],
                                        models, 'gencode'))
                pieces.append(locus)
                at += size
            pieces.append(mk.seq(300))
            sequence = b''.join(pieces)
            fasta.write(b'>' + chrom.encode() + b'\n')
            for i in range(0, len(sequence), 80):
                fasta.write(sequence[i:i + 80] + b'\n')
    (out / 'perf.gtf').write_text('\n'.join(lines) + '\n')
    return genes, targets, transcripts


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    parser.add_argument('--genes', type=int, default=20_000)
    parser.add_argument('--out', type=Path, default=COMPILER / '.perf')
    args = parser.parse_args()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    for stale in ('perf.fa.fai', 'perf.gtf.uplgtf'):
        (out / stale).unlink(missing_ok=True)
    genes, targets, transcripts = build(args.genes, out)
    entry = {'fasta': str(out / 'perf.fa'), 'gtf': str(out / 'perf.gtf'), 'align_index': ['bowtie'],
             'index_dir': str(out / 'index')}
    (out / 'genomes.yaml').write_text(
        f'# Written by compiler/tools/gen_perf_ref.py (seed {SEED}).\n' + yaml.safe_dump({'perf': entry}, sort_keys=False))
    template = yaml.safe_load(TEMPLATE.read_text())
    template.pop('meta', None)
    names = [t['name'] for t in targets]
    for file, chosen in (('smfish20.yaml', names), ('smfish2.yaml', [names[0], names[-1]])):
        protocol = dict(template, genome='perf', targets=chosen, encoding={name: {} for name in chosen})
        (out / file).write_text(yaml.safe_dump(protocol, sort_keys=False))
    size = (out / 'perf.fa').stat().st_size
    print(f'{out}: {len(genes)} genes, {transcripts} transcripts, FASTA {size / 1e6:.1f} MB; targets {", ".join(names)}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
