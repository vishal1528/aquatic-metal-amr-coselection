"""Mash/sourmash plasmid dereplication utilities."""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Callable, Iterable, Mapping
from dataclasses import dataclass

import pandas as pd
import sourmash


class UnionFind:
    """Disjoint-set union structure for single-linkage clustering."""

    def __init__(self, items: Iterable[str]) -> None:
        self.parent: dict[str, str] = {x: x for x in items}
        self.rank: dict[str, int] = {x: 0 for x in items}

    def find(self, x: str) -> str:
        """Find cluster root with path compression."""
        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]
        return x

    def union(self, a: str, b: str) -> None:
        """Merge clusters containing a and b."""
        ra = self.find(a)
        rb = self.find(b)
        if ra == rb:
            return
        if self.rank[ra] < self.rank[rb]:
            ra, rb = rb, ra
        self.parent[rb] = ra
        if self.rank[ra] == self.rank[rb]:
            self.rank[ra] += 1


@dataclass(frozen=True)
class DerepResult:
    """Outcome of plasmid dereplication."""

    kept_ids: list[str]
    dropped_df: pd.DataFrame
    n_input: int
    n_clusters: int
    n_removed: int
    max_cluster_size: int
    cluster_sizes: dict[str, int]


def default_metadata_priority(row: Mapping[str, object]) -> tuple[int, int, int, int, str]:
    """Deterministic metadata richness key (higher tuple wins; accession tie-break ascending).

    Prioritizes:
      1. Presence of collection year
      2. Granular sub-national location string (contains ':' or ',')
      3. RefSeq record (NC_/NZ_) over INSDC
      4. Sequence length
      5. Negated/lexicographical accession handled separately for deterministic sort
    """
    has_year = 1 if pd.notna(row.get("collection_year")) else 0
    raw_loc = str(row.get("raw_location") or "")
    has_subloc = 1 if (":" in raw_loc or "," in raw_loc) else 0
    acc = str(row.get("plasmid_accession") or "")
    is_refseq = 1 if acc.startswith(("NC_", "NZ_")) else 0
    length_bp = int(str(row.get("length_bp") or 0))
    return (has_year, has_subloc, is_refseq, length_bp, acc)


def cluster_redundant_plasmids(
    df: pd.DataFrame,
    id_col: str,
    edges: Iterable[tuple[str, str, float]],
    distance_threshold: float,
    priority_fn: Callable[
        [Mapping[str, object]], tuple[int, int, int, int, str]
    ] = default_metadata_priority,
) -> DerepResult:
    """Cluster plasmids by pairwise similarity edges <= threshold and retain best representative."""
    if df.empty:
        return DerepResult(
            kept_ids=[],
            dropped_df=pd.DataFrame(
                columns=[id_col, "representative_id", "cluster_size", "reason"]
            ),
            n_input=0,
            n_clusters=0,
            n_removed=0,
            max_cluster_size=0,
            cluster_sizes={},
        )

    ids = df[id_col].astype(str).tolist()
    id_set = set(ids)
    uf = UnionFind(ids)

    for a, b, dist in edges:
        if dist <= distance_threshold and a in id_set and b in id_set and a != b:
            uf.union(a, b)

    clusters: dict[str, list[str]] = defaultdict(list)
    for item_id in ids:
        clusters[uf.find(item_id)].append(item_id)

    row_map: dict[str, dict[str, object]] = {
        str(rec[id_col]): dict(rec) for rec in df.to_dict(orient="records")
    }

    kept_ids: list[str] = []
    dropped_records: list[dict[str, object]] = []
    cluster_sizes: dict[str, int] = {}

    for members in clusters.values():
        # Highest (has_year, has_subloc, is_refseq, length_bp), then lexicographically smallest accession
        members_sorted = sorted(
            members,
            key=lambda mid: (
                tuple(-x for x in priority_fn(row_map[mid])[:4]),
                str(priority_fn(row_map[mid])[4]),
            ),
        )
        rep = members_sorted[0]
        kept_ids.append(rep)
        csize = len(members_sorted)
        cluster_sizes[rep] = csize
        for dup in members_sorted[1:]:
            dropped_records.append(
                {
                    id_col: dup,
                    "representative_id": rep,
                    "cluster_size": csize,
                    "reason": f"Redundant clonal duplicate of {rep} (Mash/sourmash dist <= {distance_threshold})",
                }
            )

    kept_ids.sort()
    dropped_df = (
        pd.DataFrame(dropped_records)
        if dropped_records
        else pd.DataFrame(columns=[id_col, "representative_id", "cluster_size", "reason"])
    )
    max_csize = max(cluster_sizes.values()) if cluster_sizes else 0
    return DerepResult(
        kept_ids=kept_ids,
        dropped_df=dropped_df,
        n_input=len(ids),
        n_clusters=len(clusters),
        n_removed=len(dropped_records),
        max_cluster_size=max_csize,
        cluster_sizes=cluster_sizes,
    )


def compute_sourmash_redundant_pairs(
    sequences: Mapping[str, str],
    ksize: int = 21,
    scaled: int = 100,
    mash_distance_threshold: float = 0.001,
    min_length_ratio: float = 0.99,
) -> list[tuple[str, str, float]]:
    """Compute pairwise Mash-like k-mer distances via sourmash MinHash sketches.

    Only compares pairs whose sequence length ratio >= `min_length_ratio` (99% coverage proxy).
    Returns pairs `(id_a, id_b, est_distance)` with `est_distance <= mash_distance_threshold`.
    """
    if len(sequences) < 2:
        return []

    sketches: list[tuple[str, int, sourmash.MinHash]] = []
    for seq_id, seq in sorted(sequences.items()):
        seq_clean = seq.strip().upper()
        if not seq_clean:
            continue
        mh = sourmash.MinHash(n=0, ksize=ksize, scaled=scaled)
        mh.add_sequence(seq_clean, force=True)
        sketches.append((seq_id, len(seq_clean), mh))

    edges: list[tuple[str, str, float]] = []
    n = len(sketches)
    for i in range(n):
        id_a, len_a, mh_a = sketches[i]
        for j in range(i + 1, n):
            id_b, len_b, mh_b = sketches[j]
            ratio = min(len_a, len_b) / max(len_a, len_b)
            if ratio < min_length_ratio:
                continue
            jacc = mh_a.jaccard(mh_b)
            if jacc <= 0.0:
                continue
            # Mash distance approximation from k-mer Jaccard index: D = -(1/k) * ln(2J / (1 + J))
            import math

            mash_proxy = -math.log((2.0 * jacc) / (1.0 + jacc)) / float(ksize)
            mash_proxy = max(0.0, mash_proxy)
            if mash_proxy <= mash_distance_threshold:
                edges.append((id_a, id_b, mash_proxy))
    return edges
