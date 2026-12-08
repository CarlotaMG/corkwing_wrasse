#!/usr/bin/env python3
"""Compare the project genome annotation (EVidenceModeler, fSymMel2.gff.gz) with the
NCBI RefSeq annotation of fSymMel2.1 (GCF_947650265.1), and the recovery of genome
genes by the Trinity transcriptome under each annotation.

Inputs (downloaded from https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/947/650/265/GCF_947650265.1_fSymMel2.1/):
  resources/refseq/GCF_947650265.1_fSymMel2.1_genomic.gff.gz
  resources/refseq/GCF_947650265.1_fSymMel2.1_assembly_report.txt   (RefSeq -> GenBank names)
plus the project annotation, the transcriptome-to-genome alignment (align_transcriptome.sh)
and the DE gene sets.

Annotation comparison: protein-coding gene models are matched when their coding
sequences overlap on the same strand.

Assignment rule (same as summarise_annotation_coverage.sh, 7 Dec 2026):
a Trinity transcript alignment is assigned to an mRNA model only if its aligned
blocks overlap >=1 exon of the model; coverage = share of the alignment's genomic
span lying within the mRNA span. Best model per transcript (max coverage).
"""
import gzip, struct, re, csv, sys, bisect, json
from collections import defaultdict

# Paths relative to chapter1_rnaseq/ (run from that folder). Pure Python 3, no extra packages.
REFSEQ_GFF = 'resources/refseq/GCF_947650265.1_fSymMel2.1_genomic.gff.gz'
REPORT = 'resources/refseq/GCF_947650265.1_fSymMel2.1_assembly_report.txt'
OLE_GFF = 'resources/genome_based_annotations/fSymMel2.gff.gz'
BAM = 'results/annotation/genome_based/alignment/alignment.sorted.bam'
R = 'results/'
OUT_DIR = 'results/annotation/refseq_comparison'
SETS = {
    'DESeq2 background': (R + 'functional_enrichment/de_gene_sets/background_genes.tsv', 'tsv'),
    'Tier 1': (R + 'functional_enrichment/tier1_shared_temperature_response/tier1_shared_temperature_genes.csv', 'csv'),
    'Tier 2': (R + 'functional_enrichment/tier2_pop_divergence/tier2_pop_divergence_genes.csv', 'csv'),
    'Tier 2b': (R + 'functional_enrichment/tier2_pop_divergence/tier2b_local_adaptation/tier2b_local_adaptation_candidates.csv', 'csv'),
    'Interaction': (R + 'DE/interaction_effects/significant_interaction_genes.csv', 'csv'),
    'Tier 3 misexpressed': (R + 'functional_enrichment/tier3_hybrid_inheritance/tier3_misexpressed_genes.csv', 'csv'),
}

# --- RefSeq -> GenBank sequence names
rs2gb = {}
for l in open(REPORT):
    if l.startswith('#'): continue
    c = l.rstrip('\n').split('\t')
    if c[6] != 'na': rs2gb[c[6]] = c[4]

def attr(a, k):
    m = re.search(r'(?:^|;)' + k + r'=([^;]+)', a)
    return m.group(1) if m else None

def read_gff(path, refseq):
    """Return mRNA models: id -> dict(chrom, strand, start, end, gene, exons[], cds[]),
    and gene biotype (RefSeq) / name."""
    mrna, genes = {}, {}
    exons, cds = defaultdict(list), defaultdict(list)
    with gzip.open(path, 'rt') as f:
        for l in f:
            if l.startswith('#'): continue
            c = l.rstrip('\n').split('\t')
            if len(c) < 9: continue
            chrom = rs2gb.get(c[0], c[0]) if refseq else c[0]
            t, s, e, a = c[2], int(c[3]), int(c[4]), c[8]
            if t == 'gene':
                genes[attr(a, 'ID')] = {'biotype': attr(a, 'gene_biotype'), 'name': attr(a, 'Name')}
            elif t == 'mRNA':
                mrna[attr(a, 'ID')] = dict(chrom=chrom, strand=c[6], start=s, end=e, gene=attr(a, 'Parent'))
            elif t == 'exon':
                exons[attr(a, 'Parent')].append((s, e))
            elif t == 'CDS':
                cds[attr(a, 'Parent')].append((s, e))
    for m in mrna:
        mrna[m]['exons'] = sorted(exons.get(m, []))
        mrna[m]['cds'] = sorted(set(cds.get(m, [])))
    return mrna, genes

def ov(a, b):
    return sum(max(0, min(y1, y2) - max(x1, x2) + 1) for x1, y1 in a for x2, y2 in b)

def merge(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1] + 1: out[-1][1] = max(out[-1][1], e)
        else: out.append([s, e])
    return [tuple(x) for x in out]

class Index:
    """Simple binned interval index over mRNA spans."""
    B = 100000
    def __init__(self, mrna):
        self.bins = defaultdict(list); self.m = mrna
        for k, v in mrna.items():
            for b in range(v['start'] // self.B, v['end'] // self.B + 1):
                self.bins[(v['chrom'], b)].append(k)
    def query(self, chrom, s, e):
        seen = set()
        for b in range(s // self.B, e // self.B + 1):
            for k in self.bins.get((chrom, b), ()):
                if k in seen: continue
                v = self.m[k]
                if v['start'] <= e and v['end'] >= s:
                    seen.add(k); yield k

def bam_alignments(path):
    f = gzip.open(path, 'rb')
    assert f.read(4) == b'BAM\1'
    lt = struct.unpack('<i', f.read(4))[0]; f.read(lt)
    n = struct.unpack('<i', f.read(4))[0]; names = []
    for _ in range(n):
        l = struct.unpack('<i', f.read(4))[0]
        nm = f.read(l)[:-1].decode(); f.read(4)
        names.append(nm.split('|')[-1])
    while True:
        h = f.read(4)
        if len(h) < 4: break
        bs = struct.unpack('<i', h)[0]; d = f.read(bs)
        ref, pos, lrn, mapq, bin_, ncig, flag, lseq = struct.unpack('<iiBBHHHi', d[:20])
        if flag & 4 or ref < 0: continue
        qn = d[32:32 + lrn - 1].decode()
        cig = struct.unpack('<%dI' % ncig, d[32 + lrn:32 + lrn + 4 * ncig])
        p = pos + 1; blocks = []; bs_ = p
        for c in cig:
            op, ln = c & 15, c >> 4
            if op in (0, 2, 7, 8): p += ln          # M, D, =, X: part of a block
            elif op == 3:                           # N: intron, close block
                if p > bs_: blocks.append((bs_, p - 1))
                p += ln; bs_ = p
        if p > bs_: blocks.append((bs_, p - 1))
        if blocks:
            yield qn, names[ref], blocks

def assign(mrna):
    idx = Index(mrna); best = {}
    for qn, chrom, blocks in ALN:
        s, e = blocks[0][0], blocks[-1][1]
        for k in idx.query(chrom, s, e):
            v = mrna[k]
            if not v['exons'] or ov(blocks, v['exons']) <= 0: continue
            cov = (min(e, v['end']) - max(s, v['start']) + 1) / (e - s + 1) * 100
            if qn not in best or cov > best[qn][0]:
                best[qn] = (cov, v['gene'], k)
    return best

def tgene(t): return re.sub(r'_i\d+$', '', t)

def summarise(best, label):
    g = {}
    for t, (cov, gene, m) in best.items():
        tg = tgene(t)
        if tg not in g or cov > g[tg][0]: g[tg] = (cov, gene)
    res = {
        'transcripts assigned': len(best),
        'Trinity genes assigned': len(g),
        'Trinity genes >=40%': sum(c >= 40 for c, _ in g.values()),
        'Trinity genes >=70%': sum(c >= 70 for c, _ in g.values()),
        # a genome gene is recovered when it is the best match of at least one Trinity transcript
        'genome genes recovered (all)': len({x for _, x, _m in best.values()}),
        'genome genes recovered (>=40%)': len({x for c, x, _m in best.values() if c >= 40}),
        'genome genes recovered (>=70%)': len({x for c, x, _m in best.values() if c >= 70}),
    }
    return res, g

def load_set(p, kind):
    if kind == 'tsv':
        return {l.split('\t')[0].strip() for l in open(p) if l.strip()}
    return {r['gene_id'] for r in csv.DictReader(open(p))}

if __name__ == '__main__':
    import os
    out = {}
    ole, ole_genes = read_gff(OLE_GFF, False)
    rs, rs_genes = read_gff(REFSEQ_GFF, True)
    pc = {k for k, v in rs_genes.items() if v['biotype'] == 'protein_coding'}
    rs_pc = {k: v for k, v in rs.items() if v['gene'] in pc and v['cds']}

    # --- 1. annotation-level comparison (coding sequence, same strand)
    def gene_cds(mr):
        d = defaultdict(list); info = {}
        for k, v in mr.items():
            if not v['cds']: continue
            d[v['gene']].extend(v['cds']); info[v['gene']] = (v['chrom'], v['strand'])
        return {g: (info[g][0], info[g][1], merge(iv)) for g, iv in d.items()}
    og, rg = gene_cds(ole), gene_cds(rs_pc)
    gidx = defaultdict(list)
    for g, (ch, st, iv) in rg.items():
        for b in range(iv[0][0] // 100000, iv[-1][1] // 100000 + 1): gidx[(ch, b)].append(g)
    o2r = defaultdict(dict)
    for g, (ch, st, iv) in og.items():
        cand = set()
        for b in range(iv[0][0] // 100000, iv[-1][1] // 100000 + 1): cand.update(gidx.get((ch, b), ()))
        for r in cand:
            rch, rst, riv = rg[r]
            if rst != st: continue
            o = ov(iv, riv)
            if o > 0:
                lo, lr = sum(e - s + 1 for s, e in iv), sum(e - s + 1 for s, e in riv)
                o2r[g][r] = (o / lo, o / lr)
    r2o = defaultdict(set)
    for g, d in o2r.items():
        for r in d: r2o[r].add(g)
    one2one = sum(1 for g, d in o2r.items() if len(d) == 1 and len(r2o[next(iter(d))]) == 1)
    recip50 = sum(1 for g, d in o2r.items() if any(a >= .5 and b >= .5 for a, b in d.values()))
    utr = sum(1 for v in rs_pc.values() if v['exons'] and (v['exons'][0][0] < v['cds'][0][0] or v['exons'][-1][1] > v['cds'][-1][1]))
    out['annotation'] = {
        'Ole protein-coding genes': len(og), 'Ole mRNAs': len(ole),
        'RefSeq protein-coding genes': len(rg), 'RefSeq protein-coding mRNAs': len(rs_pc),
        'RefSeq lncRNA genes': sum(v['biotype'] == 'lncRNA' for v in rs_genes.values()),
        'RefSeq mRNAs with UTR': utr,
        'Ole genes overlapping a RefSeq gene (CDS, same strand)': len(o2r),
        'Ole genes with no RefSeq match': len(og) - len(o2r),
        'RefSeq genes overlapped by an Ole gene': len(r2o),
        'RefSeq genes with no Ole match': len(rg) - len(r2o),
        'one-to-one matches': one2one,
        'Ole genes with >=50% reciprocal CDS overlap': recip50,
        'Ole genes matching >1 RefSeq gene': sum(len(d) > 1 for d in o2r.values()),
        'RefSeq genes matching >1 Ole gene': sum(len(s) > 1 for s in r2o.values()),
    }

    # --- 2. Trinity recovery with each annotation
    ALN = list(bam_alignments(BAM))
    out['alignments'] = len(ALN)
    b_ole = assign(ole); b_rs = assign({k: v for k, v in rs.items() if v['gene'] in pc})
    s_ole, g_ole = summarise(b_ole, 'Ole'); s_rs, g_rs = summarise(b_rs, 'RefSeq')
    out['trinity_ole'] = s_ole; out['trinity_refseq'] = s_rs
    # agreement on Trinity genes assigned by both
    both = set(g_ole) & set(g_rs)
    o2r_map = {g: set(d) for g, d in o2r.items()}
    agree = sum(1 for t in both if g_rs[t][1] in o2r_map.get(g_ole[t][1], set()))
    out['agreement'] = {'Trinity genes assigned by both': len(both), 'assigned to matching genes': agree,
                        'assigned by RefSeq only': len(set(g_rs) - set(g_ole)), 'assigned by Ole only': len(set(g_ole) - set(g_rs))}
    ole_only = set(og) - set(o2r); rs_only = set(rg) - set(r2o)
    rec_ole = {x for c, x, _m in b_ole.values() if c >= 40}; rec_rs = {x for c, x, _m in b_rs.values() if c >= 40}
    out['annotation']['Ole-only genes supported by Trinity (>=40%)'] = len(ole_only & rec_ole)
    out['annotation']['RefSeq-only genes supported by Trinity (>=40%)'] = len(rs_only & rec_rs)
    out['sets'] = {}
    for name, (p, kind) in SETS.items():
        s = load_set(p, kind)
        out['sets'][name] = {'n': len(s), 'Ole': len(s & set(g_ole)), 'RefSeq': len(s & set(g_rs)),
                             'Ole >=40%': sum(1 for t in s if t in g_ole and g_ole[t][0] >= 40),
                             'RefSeq >=40%': sum(1 for t in s if t in g_rs and g_rs[t][0] >= 40)}
    import os
    os.makedirs(OUT_DIR, exist_ok=True)
    json.dump(out, open(os.path.join(OUT_DIR, 'refseq_comparison_summary.json'), 'w'), indent=1)
    print(json.dumps(out, indent=1))
