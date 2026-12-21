#!/usr/bin/env python3
"""TideBin: deterministic contig binning from sequence composition,
coverage profiles and (optionally) paired-end mate links.

Features
--------
* Canonical tetranucleotide frequencies (TNF), computed with NumPy.
* Log2 coverage per sample from the supplied depth table.
* Mate-pair links between contigs parsed directly from BAM files
  (BGZF/BAM binary format, standard library only).

Clustering
----------
Core (long) contigs are clustered with average-linkage hierarchical
clustering on a length-scaled distance that combines TNF and coverage.
Clusters are then merged when their centroids are close in both
features, and all contigs are assigned to the nearest centroid with
length-scaled distance-ratio scores, a copy-number shift allowance
for coverage, and a margin / absolute-score gate.  Finally, mate-pair
link support can move a contig to a bin it is strongly linked to.

Only NumPy and SciPy are used, and only for array / clustering
primitives.  No randomness is used anywhere.
"""

import collections
import gzip
import os
import struct
import sys

import numpy as np

# Length-scaled dispersion parameters, fitted on the supplied
# development assembly only (see NOTES.md).  TNF squared distance
# between two contigs of the same genome is modelled as
# A_TNF * (1/L_i + 1/L_j) + 2 * B_TNF, and log2-coverage squared
# distance as s * (A_COV * (1/L_i + 1/L_j) + 2 * B_COV**2).
A_TNF = 3.3
B_TNF = 8.0e-5
A_COV = 13.0
B_COV = 0.03

CUT = 2.0            # hierarchical cut on the scaled distance
ASSIGN_THR = 12.0    # distance-ratio score gate for assignment
ASSIGN_MARGIN = 0.5  # required gap between best and second-best score
COPY_PENALTY = np.array([0.0, 1.0, 2.0, 3.0])  # for copy shifts 0..3
MAPQ_MIN = 10
LINK_BETA = 2.5


# ---------------------------------------------------------------------
# Input parsing
# ---------------------------------------------------------------------

def read_fasta(path):
    order = []
    seqs = {}
    name = None
    chunks = []
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(chunks).upper()
                fields = line[1:].split()
                if not fields:
                    continue
                name = fields[0]
                if name in seqs:
                    # Duplicate IDs are not expected; keep the first.
                    name = None
                    chunks = []
                    continue
                order.append(name)
                chunks = []
            elif name is not None and line.strip():
                chunks.append(line.strip())
    if name is not None:
        seqs[name] = "".join(chunks).upper()
    return order, seqs


def read_depth(path):
    """Return (coverage dict contig -> list of means, n_samples)."""
    cov = {}
    n_samples = 0
    with open(path, encoding="utf-8", errors="replace") as fh:
        header = fh.readline()
        if not header:
            return cov, 0
        ncols = len(header.rstrip("\n").split("\t"))
        rest = ncols - 3
        if rest <= 0:
            n_samples = 0
        elif rest % 2 == 0:
            # mean / variance pairs: means at positions 3, 5, 7, ...
            n_samples = rest // 2
        else:
            # No variance columns: every remaining column is a mean.
            n_samples = rest
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3 or not parts[0]:
                continue
            vals = []
            try:
                if rest % 2 == 0 and rest > 0:
                    for k in range(n_samples):
                        vals.append(float(parts[3 + 2 * k]))
                else:
                    for k in range(n_samples):
                        vals.append(float(parts[3 + k]))
            except (ValueError, IndexError):
                continue
            cov[parts[0]] = vals
    return cov, n_samples


# ---------------------------------------------------------------------
# Tetranucleotide frequencies
# ---------------------------------------------------------------------

def _canonical_map():
    # Map a 4-base code (A=0, C=1, G=2, T=3, most significant first)
    # to the canonical (reverse-complement symmetric) class id.
    mapping = []
    seen = {}
    for code in range(256):
        bases = [(code >> (6 - 2 * j)) & 3 for j in range(4)]
        rc = [3 - b for b in reversed(bases)]
        rc_code = 0
        for b in rc:
            rc_code = (rc_code << 2) | b
        key = min(code, rc_code)
        if key not in seen:
            seen[key] = len(seen)
        mapping.append(seen[key])
    return np.array(mapping, dtype=np.int64)


_CANON = _canonical_map()
_BASE_TABLE = np.full(256, -1, dtype=np.int64)
for _ch, _v in ((ord("A"), 0), (ord("C"), 1), (ord("G"), 2), (ord("T"), 3),
                (ord("a"), 0), (ord("c"), 1), (ord("g"), 2), (ord("t"), 3)):
    _BASE_TABLE[_ch] = _v


def tnf_vector(seq):
    if len(seq) < 4:
        return np.full(136, 1.0 / 136.0)
    codes = _BASE_TABLE[np.frombuffer(seq.encode("ascii", "ignore"),
                                      dtype=np.uint8)]
    if codes.size < 4:
        return np.full(136, 1.0 / 136.0)
    valid = (codes[:-3] >= 0) & (codes[1:-2] >= 0) & (codes[2:-1] >= 0) \
        & (codes[3:] >= 0)
    if not np.any(valid):
        return np.full(136, 1.0 / 136.0)
    kmer = ((codes[:-3][valid] << 6) | (codes[1:-2][valid] << 4)
            | (codes[2:-1][valid] << 2) | codes[3:][valid])
    counts = np.bincount(_CANON[kmer], minlength=136).astype(np.float64)
    total = counts.sum()
    if total <= 0:
        return np.full(136, 1.0 / 136.0)
    return counts / total


# ---------------------------------------------------------------------
# Clustering helpers
# ---------------------------------------------------------------------

def centroids_of(labels, X, lc, lengths, ns):
    cents = []
    for k in sorted(set(int(v) for v in labels if v >= 0)):
        idx = np.where(labels == k)[0]
        mu_t = np.average(X[idx], axis=0, weights=lengths[idx])
        if ns > 0:
            mu_c = np.median(lc[idx], axis=0)
        else:
            mu_c = np.zeros(0)
        cents.append((k, mu_t, mu_c))
    return cents


def merge_phase(labels, X, lc, lengths, ns):
    labels = labels.copy()
    while True:
        cents = centroids_of(labels, X, lc, lengths, ns)
        if len(cents) <= 1:
            break
        best = None
        for a in range(len(cents)):
            ka, muta, muca = cents[a]
            for b in range(a + 1, len(cents)):
                kb, mutb, mucb = cents[b]
                dt = float(np.linalg.norm(muta - mutb))
                if ns >= 2:
                    ds = float(np.linalg.norm(
                        (muca - muca.mean()) - (mucb - mucb.mean())))
                    dtot = abs(float(muca.mean() - mucb.mean()))
                    ok = (dt < 0.020 and ds < 0.25
                          and (dtot < 0.35 or abs(dtot - round(dtot)) < 0.15))
                    score = dt + ds
                elif ns == 1:
                    dtot = abs(float(muca[0] - mucb[0]))
                    ok = dt < 0.018 and dtot < 0.25
                    score = dt + dtot
                else:
                    ok = dt < 0.018
                    score = dt
                if ok and (best is None or score < best[0]):
                    best = (score, ka, kb)
        if best is None:
            break
        labels = np.where(labels == best[2], best[1], labels)
    return labels


def _feature_scores(i, cents, X, lc, lengths, ns, cov_present):
    exp_t = np.sqrt(A_TNF / lengths[i] + B_TNF)
    scores = []
    for (_k, mu_t, mu_c) in cents:
        st = (float(np.linalg.norm(X[i] - mu_t)) / exp_t) ** 2
        if ns > 0 and cov_present[i]:
            exp_c = np.sqrt(ns * (A_COV / lengths[i] + B_COV * B_COV))
            best_c = np.inf
            for m in range(4):
                dc = float(np.linalg.norm(lc[i] - mu_c - m))
                val = (dc / exp_c) ** 2 + COPY_PENALTY[m]
                if val < best_c:
                    best_c = val
            st += best_c
        scores.append(st)
    return np.array(scores)


def assign_phase(labels, X, lc, lengths, ns, cov_present):
    labels = labels.copy()
    seen = set()
    for _ in range(8):
        cents = centroids_of(labels, X, lc, lengths, ns)
        if not cents:
            break
        new = np.full(len(X), -1, dtype=np.int64)
        for i in range(len(X)):
            scores = _feature_scores(i, cents, X, lc, lengths, ns,
                                     cov_present)
            order_sc = np.argsort(scores, kind="stable")
            if scores[order_sc[0]] < ASSIGN_THR and (
                    len(scores) == 1
                    or scores[order_sc[1]] - scores[order_sc[0]]
                    > ASSIGN_MARGIN):
                new[i] = cents[int(order_sc[0])][0]
        key = new.tobytes()
        if np.array_equal(new, labels) or key in seen:
            labels = new
            break
        seen.add(key)
        labels = new
    return labels


def pairwise_distances(core, X, lc, lengths, ns):
    """Length-scaled pairwise distance matrix for core contigs."""
    from scipy.spatial.distance import squareform  # local, clarity

    m = len(core)
    if m == 1:
        return np.zeros((1, 1))
    Xc = X[core]
    sq = np.sum(Xc * Xc, axis=1)
    d_t2 = sq[:, None] + sq[None, :] - 2.0 * (Xc @ Xc.T)
    np.maximum(d_t2, 0.0, out=d_t2)
    inv = 1.0 / lengths[core]
    exp_t2 = A_TNF * (inv[:, None] + inv[None, :]) + 2.0 * B_TNF
    if ns > 0:
        Cc = lc[core]
        sqc = np.sum(Cc * Cc, axis=1)
        d_c2 = sqc[:, None] + sqc[None, :] - 2.0 * (Cc @ Cc.T)
        row_sum = Cc.sum(axis=1)
        diff_sum = row_sum[:, None] - row_sum[None, :]
        best = None
        for shift in (-2, -1, 0, 1, 2):
            cand = d_c2 - 2.0 * shift * diff_sum + (shift * shift) * ns
            best = cand if best is None else np.minimum(best, cand)
        np.maximum(best, 0.0, out=best)
        exp_c2 = ns * (A_COV * (inv[:, None] + inv[None, :])
                       + 2.0 * B_COV * B_COV)
        D = np.sqrt(d_t2 / exp_t2 + best / exp_c2)
    else:
        D = np.sqrt(d_t2 / exp_t2)
    np.fill_diagonal(D, 0.0)
    return D


# ---------------------------------------------------------------------
# BAM mate-pair links
# ---------------------------------------------------------------------

def _read_bam_header(fh):
    magic = fh.read(4)
    if magic != b"BAM\x01":
        raise ValueError("not a BAM file")
    l_text = struct.unpack("<i", fh.read(4))[0]
    fh.read(l_text)
    n_ref = struct.unpack("<i", fh.read(4))[0]
    refs = []
    for _ in range(n_ref):
        l_name = struct.unpack("<i", fh.read(4))[0]
        name = fh.read(l_name).rstrip(b"\x00").decode("utf-8", "replace")
        fh.read(4)  # l_ref
        refs.append(name)
    return refs


def parse_bam_edges(path, wanted, mapq_min=MAPQ_MIN):
    edges = collections.Counter()
    try:
        fh = gzip.open(path, "rb")
    except OSError:
        return edges
    try:
        refs = _read_bam_header(fh)
        while True:
            raw = fh.read(4)
            if len(raw) < 4:
                break
            block_size = struct.unpack("<i", raw)[0]
            if block_size < 32:
                # Skip malformed / truncated block.
                if block_size > 0:
                    fh.read(block_size)
                else:
                    break
                continue
            data = fh.read(block_size)
            if len(data) < block_size:
                break
            ref_id, _pos, _ln, mapq, _bin, _nc, flag, _lseq, \
                next_ref_id, _npos, _tlen = struct.unpack_from(
                    "<iiBBHHHiiii", data, 0)
            if flag & 0x800 or flag & 0x100 or flag & 0x400 \
                    or flag & 0x4 or flag & 0x8:
                continue
            if mapq < mapq_min:
                continue
            if ref_id < 0 or next_ref_id < 0 or next_ref_id == ref_id:
                continue
            if ref_id >= len(refs) or next_ref_id >= len(refs):
                continue
            a = refs[ref_id]
            b = refs[next_ref_id]
            if a not in wanted or b not in wanted:
                continue
            if a < b:
                edges[(a, b)] += 1
            else:
                edges[(b, a)] += 1
    except (OSError, EOFError, struct.error, ValueError):
        pass
    finally:
        try:
            fh.close()
        except Exception:
            pass
    return edges


def read_manifest(path):
    try:
        with open(path, encoding="utf-8", errors="replace") as fh:
            lines = [ln.strip() for ln in fh]
    except OSError:
        return []
    lines = [ln for ln in lines if ln]
    if not lines or all(ln == "-" for ln in lines):
        return []
    base = os.path.dirname(os.path.abspath(path))
    resolved = []
    for ln in lines:
        if ln == "-":
            continue
        if os.path.isabs(ln):
            resolved.append(ln)
        elif os.path.exists(ln):
            resolved.append(ln)
        else:
            resolved.append(os.path.join(base, ln))
    return resolved


def refine_with_links(labels, order, X, lc, lengths, ns, cov_present,
                      edges):
    if not edges:
        return labels
    adj = {c: [] for c in order}
    for (a, b), v in sorted(edges.items()):
        adj[a].append((b, v))
        adj[b].append((a, v))
    cents = centroids_of(labels, X, lc, lengths, ns)
    if not cents:
        return labels
    idx_of = {c: i for i, c in enumerate(order)}
    new_labels = labels.copy()
    for i in np.argsort(-lengths, kind="stable"):
        support = collections.Counter()
        for nb, v in adj.get(order[i], []):
            lab = int(new_labels[idx_of[nb]])
            if lab >= 0:
                support[lab] += min(v, 3)
        if not support:
            continue
        scores = {}
        for (k, mu_t, mu_c) in cents:
            scores[k] = _feature_scores(i, [(k, mu_t, mu_c)], X, lc,
                                        lengths, ns, cov_present)[0]
        cur = int(new_labels[i])
        # Exclusive-link rule: many links to one bin, essentially none
        # to the current bin, and the feature score is not hopeless.
        best_link = min(support, key=lambda k: (-support[k], k))
        if (best_link != cur and support[best_link] >= 5
                and support.get(cur, 0) <= 1
                and scores.get(best_link, np.inf) < 60.0):
            new_labels[i] = best_link
            continue
        best_k = min(scores, key=lambda k: (scores[k]
                                            - LINK_BETA * support.get(k, 0), k))
        if (best_k != cur and support.get(best_k, 0) >= 3
                and scores[best_k] < ASSIGN_THR + 10.0):
            new_labels[i] = best_k
    return new_labels


# ---------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------

def main(argv):
    if len(argv) < 5:
        sys.stderr.write(
            "usage: bin.py <contigs.fna> <depth.tsv> <bams_manifest> "
            "<out.tsv> [threads]\n")
        return 2
    fasta_path, depth_path, manifest_path, out_path = argv[1:5]
    # Threads are accepted for interface compatibility; the algorithm
    # is deterministic and single-threaded by design.
    order, seqs = read_fasta(fasta_path)
    if not order:
        sys.stderr.write("no contigs in FASTA\n")
        return 1
    cov, ns = read_depth(depth_path)
    lengths = np.array([len(seqs[c]) for c in order], dtype=np.float64)
    n = len(order)

    # Coverage matrix.
    cov_present = np.zeros(n, dtype=bool)
    if ns > 0:
        medians = []
        for s in range(ns):
            vals = [cov[c][s] for c in order
                    if c in cov and len(cov[c]) > s]
            medians.append(float(np.median(vals)) if vals else 1.0)
        C = np.empty((n, ns), dtype=np.float64)
        for i, c in enumerate(order):
            if c in cov and len(cov[c]) >= ns:
                C[i] = np.maximum(np.array(cov[c][:ns], dtype=np.float64),
                                  0.05)
                cov_present[i] = True
            else:
                C[i] = np.maximum(np.array(medians, dtype=np.float64), 0.05)
        lc = np.log2(C)
    else:
        lc = np.zeros((n, 0), dtype=np.float64)

    X = np.array([tnf_vector(seqs[c]) for c in order], dtype=np.float64)

    if n == 1:
        labels = np.array([0], dtype=np.int64)
    else:
        # Core contigs: long enough for reliable features.
        core = None
        for thr in (5000, 2000, 1000, 0):
            cand = np.where(lengths >= thr)[0]
            if len(cand) >= 10 or thr == 0:
                core = cand
                break
        if len(core) > 4000:
            # Largest 4000, deterministic tie-break by FASTA order.
            core = core[np.argsort(-lengths[core], kind="stable")[:4000]]
            core = np.sort(core)
        if len(core) >= 2:
            from scipy.cluster.hierarchy import linkage, fcluster
            D = pairwise_distances(core, X, lc, lengths, ns)
            from scipy.spatial.distance import squareform
            Z = linkage(squareform(D, checks=False), method="average")
            lab = fcluster(Z, t=CUT, criterion="distance")
            labels = np.full(n, -1, dtype=np.int64)
            for pos, idx in enumerate(core):
                labels[idx] = int(lab[pos]) - 1
        elif len(core) == 1:
            labels = np.full(n, -1, dtype=np.int64)
            labels[core[0]] = 0
        else:
            labels = np.full(n, -1, dtype=np.int64)
        for _round in range(2):
            labels = merge_phase(labels, X, lc, lengths, ns)
            labels = assign_phase(labels, X, lc, lengths, ns, cov_present)
        if not np.any(labels >= 0):
            labels = np.full(n, -1, dtype=np.int64)
            labels[int(np.argmax(lengths))] = 0

        # Mate-pair refinement, if BAMs were supplied.
        bam_paths = read_manifest(manifest_path)
        if bam_paths:
            wanted = set(order)
            edges = collections.Counter()
            for p in bam_paths:
                if os.path.exists(p):
                    edges.update(parse_bam_edges(p, wanted))
            if edges:
                labels = refine_with_links(labels, order, X, lc, lengths,
                                           ns, cov_present, edges)

    # Renumber bins in FASTA order and write output.
    remap = {}
    rows = []
    for i, c in enumerate(order):
        if labels[i] < 0:
            continue
        key = int(labels[i])
        if key not in remap:
            remap[key] = len(remap) + 1
        rows.append(f"{c}\tbin{remap[key]}\n")
    if not rows:
        # Guarantee a valid (non-empty) output.
        rows = [f"{order[int(np.argmax(lengths))]}\tbin1\n"]
    parent = os.path.dirname(os.path.abspath(out_path))
    if parent:
        os.makedirs(parent, exist_ok=True)
    with open(out_path, "w", encoding="utf-8", newline="\n") as fh:
        fh.writelines(rows)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
